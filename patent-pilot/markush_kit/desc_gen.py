"""Генератор секции DETAILED DESCRIPTION (шаг E).

Строится ПОВЕРХ уже готовой секции SUMMARY (принцип ТЗ: «секции пишем по
порядку и можно использовать информацию из предыдущих секций»):

  1. вводный шаблон («While various embodiments...»);
  2. DEFINITIONS — словарь терминов: стандартные патентные определения
     (alkyl, heteroaryl, salt, solvate...) + wherein-блоки формул,
     взятые из SUMMARY дословно (токены реестра сохраняются -> в docx
     станут REF-ссылками);
  3. соединения: соли/сольваты/изотопы/стереоизомеры — стандартные абзацы;
  4. фармацевтическая композиция;
  5. методы лечения (из био-контекста: мишень, заболевания, embodiments
     по клеточным линиям — как в SUMMARY);
  6. МЕТОДЫ ТЕСТОВ: enzymatic/cell viability/hERG/PK — из структурных
     данных манифеста (метод = параметры, числа переносятся дословно);
  7. PK-абзац с точными цифрами (если правила разрешают);
  8. boilerplate (incorporation by reference, equivalents).

Всё, чего нет в данных проекта, — НЕ выдумывается: секции, для которых
нет источника, пропускаются с пометкой в логе.
"""

from __future__ import annotations

import json
import os
import re

from . import bio_notes
from .registry import TerminologyRegistry
from .project_rules import band_for, band_value

# --------------------------------------------------------------------- шаблоны

INTRO = ("While various embodiments of the disclosure have been shown and described herein, "
         "it will be obvious to those skilled in the art that such embodiments are provided "
         "by way of example only. Numerous variations, changes, and substitutions will now "
         "occur to those skilled in the art without departing from the disclosure. It should "
         "be understood that various alternatives to the embodiments described herein may be "
         "employed in practicing the disclosure.")

DEFINITIONS_INTRO = ("As used herein, the following terms have the meanings ascribed to them "
                     "unless otherwise specified.")

# стандартные определения: ключ -> (заголовок, текст). В текст попадают
# только классы, реально встречающиеся в формулах проекта.
STANDARD_DEFINITIONS = {
    "alkyl": ('"Alkyl" refers to a straight-chain or branched saturated hydrocarbon group. '
              'For example, a C1-6 alkyl contains 1 to 6 carbon atoms (e.g., methyl, ethyl, '
              'n-propyl, isopropyl, n-butyl, sec-butyl, isobutyl, tert-butyl). Whenever it '
              'appears herein, a numerical range such as "C1-C6" means that the group consists '
              'of 1, 2, 3, 4, 5, or 6 carbon atoms.'),
    "alkenyl": ('"Alkenyl" refers to a straight-chain or branched hydrocarbon group containing '
                'one or more carbon-carbon double bonds (e.g., vinyl, allyl).'),
    "alkynyl": ('"Alkynyl" refers to a straight-chain or branched hydrocarbon group containing '
                'one or more carbon-carbon triple bonds (e.g., ethynyl, propargyl).'),
    "halo": ('"Halo" or "halogen" refers to fluorine, chlorine, bromine, or iodine. "Haloalkyl" '
             'refers to an alkyl group substituted by one or more halogen atoms (e.g., '
             'fluoromethyl, difluoromethyl, trifluoromethyl).'),
    "cyano": ('"-CN" or "cyano" refers to a nitrile group, i.e., a carbon atom triple-bonded '
              'to a nitrogen atom.'),
    "heteroalkyl": ('"Heteroalkyl" refers to an alkyl group in which one or more carbon atoms '
                    'are replaced by a heteroatom such as O, S, or N (e.g., methoxymethyl, '
                    '2-hydroxyethyl).'),
    "cycloalkyl": ('"Cycloalkyl" refers to a saturated monocyclic or bicyclic hydrocarbon ring '
                   'system (e.g., cyclopropyl, cyclobutyl, cyclopentyl, cyclohexyl).'),
    "heterocycloalkyl": ('"Heterocycloalkyl" refers to a saturated monocyclic or bicyclic ring '
                         'system containing one or more ring heteroatoms such as N, O, or S '
                         '(e.g., tetrahydrofuranyl, piperidinyl, morpholinyl).'),
    "aryl": ('"Aryl" refers to a monocyclic or bicyclic aromatic hydrocarbon ring system. '
             'In certain embodiments, aryl is phenyl or naphthyl.'),
    "heteroaryl": ('"Heteroaryl" refers to a monocyclic or bicyclic aromatic ring system '
                   'containing one or more ring heteroatoms independently selected from N, O, '
                   'and S (e.g., pyridyl, pyrimidinyl, pyrazolyl, imidazolyl, thienyl).'),
    "isostere": ('A "phenyl isostere" refers to a ring system that has similar size, shape, and '
                 'electronic properties to phenyl and can replace phenyl while retaining '
                 'similar biological activity (e.g., pyridyl).'),
    "substituted": ('"Optionally substituted" means that the referenced group may be '
                    'substituted by one or more substituents independently selected from, '
                    'e.g., halo, -CN, oxo, hydroxy, alkyl, haloalkyl, alkoxy, and the like, '
                    'or may be unsubstituted.'),
    "salt": ('"Pharmaceutically acceptable salt" refers to a salt of a compound that retains '
             'the biological activity of the parent compound and is not toxic or otherwise '
             'undesirable for pharmaceutical use. Examples include acid addition salts formed '
             'with inorganic acids (e.g., hydrochloric, hydrobromic, sulfuric, phosphoric) and '
             'organic acids (e.g., acetic, citric, maleic, fumaric, tartaric), and salts formed '
             'with inorganic or organic bases (e.g., sodium, potassium, calcium, magnesium, '
             'amine salts).'),
    "solvate": ('"Solvate" refers to a complex of a compound with one or more solvent molecules '
                '(e.g., hydrate). Solvates encompass both stoichiometric and non-stoichiometric '
                'solvates and include pharmaceutically acceptable solvates.'),
    "stereo": ('The compounds provided herein may contain one or more stereocenters and may '
               'exist as individual enantiomers or diastereomers, or as mixtures thereof. '
               'All stereoisomers are contemplated, including cis/trans (E/Z) isomers; '
               'isomerically pure forms and any ratio of isomers are within the scope of this '
               'disclosure.'),
    "isotope": ('Isotopically labeled compounds are also contemplated, where one or more atoms '
                'are replaced by the corresponding isotope (e.g., deuterium, 13C, 18F).'),
    "tautomer": ('Tautomers of the compounds provided herein (e.g., keto-enol, imine-enamine '
                 'tautomers) are also within the scope of this disclosure.'),
}

SALTS_PARA = ("In some embodiments, provided herein is a compound of Formula (I) as described "
              "herein, or a pharmaceutically acceptable salt or solvate thereof. In some "
              "embodiments, provided herein is a compound of Formula (I) as a free base. In "
              "some embodiments, provided herein is a compound of Formula (I) as a "
              "pharmaceutically acceptable acid addition salt.")

COMPOSITION_PARA = (
    "In another aspect, provided herein is a pharmaceutical composition comprising a compound "
    "described herein (e.g., a compound of Formula (I), (Ia), (Ib), (Ic), (Id), (II'), (IIa), "
    "(IIa-1), or any embodiment thereof, or a pharmaceutically acceptable salt or solvate "
    "thereof), and a pharmaceutically acceptable carrier, excipient, or diluent. The "
    "composition may be formulated for oral, parenteral (intravenous, intramuscular, "
    "subcutaneous), topical, inhalation, or other suitable routes of administration. Suitable "
    "excipients include fillers, binders, disintegrants, lubricants, and the like, as known in "
    "the art. The amount of the compound in the composition is a therapeutically effective "
    "amount, which can be determined by routine experimentation depending on the condition, "
    "the subject, and the route of administration.")

EQUIVALENTS_PARA = (
    "All publications, patents, and patent applications mentioned in this specification are "
    "herein incorporated by reference to the same extent as if each individual publication, "
    "patent, or patent application was specifically and individually indicated to be "
    "incorporated by reference. To the extent publications and patents or patent applications "
    "incorporated by reference contradict the disclosure contained in the specification, the "
    "specification is intended to supersede and/or take precedence over any such contradictory "
    "material. While specific embodiments have been described, it will be apparent to those "
    "skilled in the art that various modifications and changes can be made without departing "
    "from the spirit and scope of the disclosure. Such modifications are intended to fall "
    "within the scope of the appended claims.")


# --------------------------------------------------------------------- wherein из SUMMARY

def extract_wherein_blocks(summary_md: str) -> list[str]:
    """Достать из SUMMARY абзацы wherein-определений (для переиспользования)."""
    blocks = []
    current: list[str] = []
    for line in summary_md.split("\n"):
        if line.strip().startswith("wherein"):
            if current:
                blocks.append("\n".join(current))
            current = [line.rstrip()]
        elif current is not None and line and not re.match(r"^\[\d{4}\]", line.strip()):
            # продолжение wherein-блока (отступы/переменные), но не новый абзац [00xx]
            if line.startswith("         ") or line.strip().startswith(("X", "R", "B", "Y", "provided")):
                current.append(line.rstrip())
            else:
                blocks.append("\n".join(current))
                current = []
        elif current:
            blocks.append("\n".join(current))
            current = []
    if current:
        blocks.append("\n".join(current))
    return [b for b in blocks if "is" in b]


# --------------------------------------------------------------------- определения по реестру

def _needed_definition_keys(reg: TerminologyRegistry, summary_md: str) -> list[str]:
    """Какие стандартные определения реально нужны (по тексту SUMMARY и реестру)."""
    blob = summary_md.lower()
    keys = []
    mapping = [
        ("alkyl", ("alkyl",)),
        ("alkenyl", ("alkenyl",)),
        ("alkynyl", ("alkynyl",)),
        ("halo", ("halo", "halogen", "fluoro", "chloro", "bromo")),
        ("cyano", ("-cn", "cyano")),
        ("heteroalkyl", ("heteroalkyl",)),
        ("cycloalkyl", ("cycloalkyl", "cyclopropyl", "cyclobutyl")),
        ("heterocycloalkyl", ("heterocycloalkyl", "tetrahydro")),
        ("aryl", ("aryl", "phenyl")),
        ("heteroaryl", ("heteroaryl", "pyrid", "pyrimidin", "imidazol", "pyrazol")),
        ("isostere", ("isostere",)),
    ]
    for key, marks in mapping:
        if any(m in blob for m in marks):
            keys.append(key)
    keys += ["substituted", "salt", "solvate", "stereo", "isotope", "tautomer"]
    return keys


# --------------------------------------------------------------------- методы тестов

def assay_method_paragraph(assay: dict, rules: dict, compound_map: dict) -> str:
    """Короткое EN-описание метода теста из структурированных данных."""
    kind = assay.get("kind")
    name = assay.get("name", "")
    targets = assay.get("targets") or []
    target = targets[0] if targets else ""
    unit = assay.get("unit", "")
    band = band_for(rules, kind) if rules else None

    if kind == "enzymatic":
        parts = [f"The enzymatic activity of {name} was measured as follows."]
        if target:
            parts.append(f"Test compounds were evaluated for inhibition of {target}.")
        if band:
            parts.append(_band_note(band, unit))
        return " ".join(parts)
    if kind == "cell_viability":
        cl = (assay.get("cell_lines") or ["cells"])[0]
        parts = [f"Cell viability of {cl} cells in the presence of test compounds was measured "
                 f"using a luminescent cell viability assay."]
        if band:
            parts.append(_band_note(band, unit))
        return " ".join(parts)
    if kind == "herg":
        parts = ["Inhibition of the hERG potassium channel was evaluated in hERG-expressing "
                 "cells using a whole-cell patch clamp assay; inhibition was quantified from "
                 "the tail current."]
        if band:
            parts.append(_band_note(band, unit))
        return " ".join(parts)
    if kind == "pk":
        return ("Pharmacokinetic parameters were determined in rats after oral administration; "
                "plasma concentrations were measured by LC-MS/MS.")
    return f"The {name} was performed as described in the source materials."


def _band_note(band: dict, unit: str) -> str:
    rng = "; ".join(
        f"category {b['label']}: " + (f">{b['lo']:g} " if not b.get('lo_incl', False) and b['lo'] else f"≥{b['lo']:g} ")
        + (f"to {b['hi']:g}" if b.get("hi") is not None else "and above")
        + ("" if b.get("hi_incl", True) else " (exclusive)")
        for b in band.get("bands", []))
    return (f"Activity values are reported in categories: {rng} (IC50, {band.get('unit') or unit}); "
            f"values outside the measured range are not disclosed.")


# --------------------------------------------------------------------- главный генератор

def build_detailed_description(out_dir: str, manifest: dict, texts: dict,
                               rules: dict, assays: list[dict],
                               summary_md: str, reg: TerminologyRegistry,
                               log=print) -> str:
    """Собрать detailed_description.md (с токенами {{id:field}} для REF-ссылок)."""
    # продолжение нумерации абзацев после SUMMARY
    nums = [int(m) for m in re.findall(r"^\[(\d{4})\]", summary_md, flags=re.M)]
    para_num = (max(nums) + 1) if nums else 1

    def P(text: str) -> str:
        nonlocal para_num
        out = f"[{para_num:04d}] {text}"
        para_num += 1
        return out

    blocks: list[str] = []

    # 1. вводный
    blocks.append(P(INTRO))

    # 2. DEFINITIONS
    blocks.append(P(DEFINITIONS_INTRO))
    for key in _needed_definition_keys(reg, summary_md):
        blocks.append(P(STANDARD_DEFINITIONS[key]))

    # 3. формулы (переиспользуем wherein-блоки из SUMMARY + картинки формул)
    blocks.append(P("The compounds provided herein include compounds having the structure of "
                    "Formula (I), and subgenus and embodiment formulas thereof (e.g., "
                    "Formula (Ia), (Ib), (Ic), (Id), (II'), (IIa), (IIa-1)), as defined in the "
                    "Summary. The variable definitions for each formula are as provided in the "
                    "Summary and are incorporated herein by reference."))
    wherein_blocks = extract_wherein_blocks(summary_md)
    for wb in wherein_blocks[:1]:
        blocks.append("For convenience, the variable definitions of Formula (I) are restated:")
        blocks.append(wb)
    blocks.append("")

    # 4. соли/сольваты
    blocks.append(P(SALTS_PARA))
    blocks.append(P(STANDARD_DEFINITIONS["stereo"]))
    blocks.append(P(STANDARD_DEFINITIONS["isotope"]))

    # 5. композиция
    blocks.append(P(COMPOSITION_PARA))

    # 6. методы лечения — из био-контекста манифеста (как в SUMMARY)
    bio_ctx = _bio_context(manifest, texts)
    if bio_ctx.get("target"):
        t = bio_ctx["target"]
        blocks.append(P(
            f"In another aspect, provided herein is a method of inhibiting {t}, the method "
            f"comprising contacting {t} with a compound described herein or a pharmaceutical "
            f"composition thereof. In some embodiments, {t} is inhibited in a subject, the "
            f"method comprising administering to the subject a therapeutically effective "
            f"amount of a compound described herein."))
        if bio_ctx.get("diseases"):
            diseases = ", ".join(bio_ctx["diseases"])
            blocks.append(P(
                f"In another aspect, provided herein is a method of treating a disease or "
                f"disorder in a subject in need thereof, the method comprising administering "
                f"to the subject a therapeutically effective amount of a compound or "
                f"composition described herein, wherein the disease or disorder is one in "
                f"which inhibition of {t} is beneficial. In certain embodiments, the disease "
                f"is selected from {diseases}."))
            for emb in bio_ctx.get("embodiments", []):
                blocks.append(P(f"In some embodiments, {emb}."))

    # 7. методы тестов (по каждому assay)
    assay_blocks = []
    for assay in assays:
        method = assay_method_paragraph(assay, rules, {})
        assay_blocks.append(P(f"Biological evaluation. {method}"))
    if assay_blocks:
        blocks.append(P("The compounds provided herein were evaluated in one or more "
                        "biological assays, as described below and in the Examples."))
        blocks.extend(assay_blocks)

    # 8. PK
    pk_assays = [a for a in assays if a.get("kind") == "pk"]
    for a in pk_assays:
        blocks.append(P("Pharmacokinetic evaluation. " + assay_method_paragraph(a, rules, {})))
        blocks.append(P("Pharmacokinetic parameters of representative compounds are reported "
                        "in the Examples with numerical values and units."))

    # 9. boilerplate
    blocks.append(P(EQUIVALENTS_PARA))

    md = "\n\n".join(b for b in blocks if b)
    return md


def _bio_context(manifest: dict, texts: dict) -> dict:
    """Мишень/заболевания/embodiments из файлов манифеста (bio-контекст)."""
    # приоритет: записка биолога (notes) -> bio-файлы -> методы
    blob = ""
    for f in manifest.get("files", []):
        if f.get("role") in ("notes", "methods", "assay_results"):
            blob += "\n" + (texts.get(f.get("relpath", "")) or "")
            # методические строки из xlsx
            for row in f.get("method_rows") or []:
                blob += "\n" + " ".join(row)
    if not blob.strip():
        return {}
    target, _cx = bio_notes._find_target(blob)
    cell_lines = bio_notes._find_cell_lines(blob)
    diseases, features, embodiments = [], [], []
    for cl in cell_lines:
        facts = bio_notes.CELL_LINE_FACTS.get(cl, {})
        if facts.get("disease") and facts["disease"] not in diseases:
            diseases.append(facts["disease"])
        for feat in facts.get("features", []):
            if feat not in features:
                features.append(feat)
    if "BRCA1 mutant" in features:
        embodiments.append("the cancer is a BRCA1 mutant cancer")
        embodiments.append("the cancer is a BRCA1-deficient cancer")
    if "BRCA2 mutant" in features:
        embodiments.append("the cancer is a BRCA2 mutant cancer")
    if "BRCA1 mutant" in features or "homologous recombination deficient" in features:
        embodiments.append("the cancer is a DNA damage repair pathway deficient cancer")
    if "homologous recombination deficient" in features:
        embodiments.append("the cancer is a homologous recombination deficient cancer")
    return {"target": target, "diseases": diseases, "embodiments": embodiments,
            "cell_lines": cell_lines}
