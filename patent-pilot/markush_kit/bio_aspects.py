"""«Терапевтические аспекты» SUMMARY — блок [0024]-[0031] по образцу WO 2023/083285.

В патенте-образце после описания структур (лестница формул + embodiments
по переменным) идёт биологический блок, построенный на данных проекта:

    [0024] фармацевтическая композиция;
    [0025] метод модуляции мишени (USP1);
    [0026] метод ингибирования мишени;
    [0027] метод ингибирования/снижения репарации ДНК, модулируемой мишенью;
    [0028] метод лечения заболевания, связанного с мишенью;
    [0029] то же «associated with modulation of» + «the disease is cancer»;
    [0030] метод лечения рака + список локализаций + отдельные fallback-фразы;
    [0031] embodiments по подтипам: BRCA1/2 mutant, дефицит репарации ДНК...

Два контура записи этого блока:

  * детерминированный (offline, по умолчанию): шаблоны, куда подставляются
    факты из bio_notes.parse_notes. Список ракков берётся ИЗ ЗАПИСКИ
    (какие линии проверяли — такие заболевания и заявляем), а не из образца;
  * LLM (ollama / zai / openai): модель получает белый список фактов
    записки + стиль образца [0024]-[0031] и ПИШЕТ блок сама. Валидатор
    сверяет каждый термин с белым списком (клеточные линии, заболевания,
    биомаркеры, референс-ингибитор) и бракует текст при малейшем
    постороннем факте — биология не галлюцинируется.

Если LLM недоступна или её текст не прошёл валидацию — используется
детерминированный блок (результат тот же, что и раньше).
"""

from __future__ import annotations

import re

from .bio_notes import CELL_LINE_FACTS

# --------------------------------------------------------------------- образец стиля

# WO 2023/083285, SUMMARY [0024]-[0031] — дословно из PDF (few-shot для LLM).
SAMPLE_ASPECTS = """\
In one aspect, described herein is a pharmaceutical composition comprising a compound
described herein or a pharmaceutically acceptable salt or solvate thereof, and a
pharmaceutically acceptable carrier or excipient.
In one aspect, described herein is a method of modulating ubiquitin specific protease 1
(USP1) in a subject, the method comprising administering to a subject a compound described
herein, or a pharmaceutically acceptable salt or solvate thereof, or a pharmaceutical
composition of a compound described herein.
In one aspect, described herein is a method of inhibiting ubiquitin specific protease 1
(USP1) in a subject, the method comprising administering to the subject a compound
described herein, or a pharmaceutically acceptable salt or solvate thereof, or a
pharmaceutical composition of a compound described herein.
In one aspect, described herein is a method of inhibiting or reducing DNA repair
activity modulated by ubiquitin specific protease 1 (USP1) in a subject, the method
comprising administering to the subject in need thereof an effective amount of a compound
described herein, or a pharmaceutically acceptable salt or solvate thereof, or a
pharmaceutical composition of a compound described herein.
In one aspect, described herein is a method of treating a disease or disorder associated
with ubiquitin specific protease 1 (USP1) in a subject, the method comprising
administering to the subject a compound described herein, or a pharmaceutically
acceptable salt or solvate thereof, or a pharmaceutical composition of a compound
described herein.
In one aspect, described herein is a method of treating a disease or disorder associated
with modulation of ubiquitin specific protease 1 (USP1) in a subject, the method
comprising administering to the subject a compound described herein, or a
pharmaceutically acceptable salt or solvate thereof, or a pharmaceutical composition of a
compound described herein. In some embodiments, the disease or disorder is cancer.
In one aspect, described herein is a method of treating cancer in a subject, the method
comprising administering to the subject in need thereof an effective amount of a compound
described herein, or a pharmaceutically acceptable salt or solvate thereof, or a
pharmaceutical composition of a compound described herein. In some embodiments, the
cancer is selected from the group consisting of lung cancer, non-small cell lung cancer
(NSCLC), colon cancer, bladder cancer, osteosarcoma, ovarian cancer, skin cancer, and
breast cancer. In some embodiments, the cancer is ovarian cancer. In some embodiments,
the cancer is a breast cancer. In some embodiments, the cancer is a ovarian cancer or
breast cancer.
In some embodiments, the cancer comprises cancer cells with elevated levels of RAD18. In
some embodiments, the cancer is a DNA damage repair pathway deficient cancer. In some
embodiments, the cancer is a PARP inhibitor resistant or refractory cancer. In some
embodiments, the cancer is a BRCA1 mutant cancer and/or a BRCA2 mutant cancer. In some
embodiments, the cancer is a BRCA1-deficient cancer."""

# --------------------------------------------------------------------- белый список сущностей

# известные написания онкологий: если LLM употребит термин не из записки — брак
KNOWN_CANCER_TERMS = [
    "lung cancer", "non-small cell lung cancer", "nsclc", "colon cancer",
    "colorectal cancer", "bladder cancer", "osteosarcoma", "ovarian cancer",
    "skin cancer", "breast cancer", "prostate cancer", "pancreatic cancer",
    "liver cancer", "kidney cancer", "cervical cancer", "thyroid cancer",
    "stomach cancer", "leukemia", "lymphoma", "melanoma", "glioblastoma",
    "myeloma", "sarcoma",
]

# биомаркеры/субтипы: только те, что есть в записке (features клеточных линий)
KNOWN_BIOMARKERS = ["RAD18", "PARP", "BRCA1", "BRCA2", "ATM", "CHEK2", "PALB2",
                    "PTEN", "TP53", "KRAS", "EGFR", "ALK", "HER2", "ER", "AR"]

_BANNED_PATTERNS = [
    (r"\bML[- ]?323\b", "референс-ингибитор ML-323 (контроль assays, не наше соединение)"),
    (r"\bKSQ[- ]?4279\b", "референс-ингибитор KSQ-4279"),
    (r"\bIQ[- ]?1(?:[- ]?S)?\b", "референс-ингибитор IQ-1"),
]

# биология патента-ОБРАЗЦА (WO 2023/083285): упоминание допустимо ТОЛЬКО если
# она есть в записке биолога текущего проекта. Если нет — запрещаем, иначе
# LLM перетащит её из style example (классическая утечка образца).
_SAMPLE_PATENT_BIOLOGY = [
    (r"\bRAD[- ]?18\b", "RAD18"),
    (r"\bPARP\b", "PARP"),
]


def _banned_patterns(bio: dict) -> list[tuple[str, str]]:
    """Запреты для валидатора: референс-ингибиторы всегда; биология образца —
    только если её нет в записке текущего проекта (если PARP в записке — он
    разрешён, это факт проекта, а не утечка из образца)."""
    bio = bio or {}
    bans = list(_BANNED_PATTERNS)
    text = bio.get("text") or ""
    for pat, term in _SAMPLE_PATENT_BIOLOGY:
        if not re.search(pat, text, flags=re.IGNORECASE):
            descr = f"{term} (биология патента-образца, нет в записке биолога)"
            bans.append((pat, descr))
    return bans


def _target_short(target: str) -> str:
    m = re.search(r"\(([A-Za-z0-9]+)\)\s*$", target or "")
    return m.group(1) if m else (target or "").strip()


def allowed_facts(bio: dict, cfg: dict) -> dict:
    """Белый список сущностей: всё, что можно упоминать в био-блоке.

    Универсально: мишень и заболевания приходят из записки биолога (bio),
    затем из свойств SDF (cfg['sdf_focus']), затем из конфига; зашитых
    значений нет — при пустом вводе поля пустые, и текст пишется без
    названий мишени/заболеваний (ничего не выдумываем).
    """
    bio = bio or {}
    target = (cfg.get("target") or bio.get("target") or "").strip()
    diseases = list(bio.get("diseases") or [])
    if not diseases:
        diseases = [d for d in (cfg.get("disease_list") or []) if d]
    if not diseases:
        focus = cfg.get("sdf_focus") or {}
        if focus.get("disease"):
            diseases = [focus["disease"]]
    biomarkers = []
    for f in bio.get("features") or []:
        for bm in KNOWN_BIOMARKERS:
            if bm in f and bm not in biomarkers:
                biomarkers.append(bm)
    features = list(bio.get("features") or [])
    # контекст репарации ДНК: фичи линий (BRCA, HR deficient, DNA damage
    # repair...) — параграф «DNA repair activity modulated by target» пишем
    # только когда это действительно биология проекта
    dna_repair_context = any(
        ("repair" in f.lower()) or ("recombination" in f.lower()) or ("brca" in f.lower())
        for f in features
    )
    # онкологическая направленность: заболевания из записки/фокуса — раковые?
    _cancer_words = ("cancer", "leukemia", "lymphoma", "melanoma", "sarcoma",
                     "myeloma", "glioblastoma", "tumor", "tumour", "neoplasm")
    is_cancer = any(any(w in d.lower() for w in _cancer_words) for d in diseases)
    return {
        "target": target,
        "target_short": _target_short(target),
        "target_complex": bio.get("target_complex", ""),
        "diseases": diseases,
        "is_cancer": is_cancer,
        "dna_repair_context": dna_repair_context,
        "cell_lines": list(bio.get("cell_lines") or []),
        "biomarkers": biomarkers,
        "features": features,
    }


# --------------------------------------------------------------------- факты для промпта

def aspects_facts_block(bio: dict, cfg: dict) -> str:
    """Список фактов записки для промпта LLM: только белый список + явные запреты."""
    a = allowed_facts(bio, cfg)
    lines = ["BIOLOGIST'S NOTES FACTS (the ONLY biology you may use):"]
    if a["target"]:
        lines.append(f"- Target: {a['target']}"
                     + (f", assayed as the {a['target_complex']} complex" if a["target_complex"] else "") + ".")
    assay_bits = []
    assays = (bio or {}).get("assays") or {}
    if assays.get("enzymatic"):
        cx = a["target_complex"] or a["target_short"] or "the target"
        bit = (f"inhibition of the enzymatic activity of the {cx} complex"
               if a["target_complex"]
               else f"inhibition of the enzymatic activity of {cx}")
        if assays.get("substrate_name"):
            bit += f" (using the {assays['substrate_name']} substrate"
            if assays.get("fluorescence_readout"):
                bit += ", kinetic fluorescence readout"
            bit += ")"
        elif assays.get("ubiquitin_substrate"):
            bit += " (fluorescence substrate, kinetic readout)"
        assay_bits.append(bit)
    if assays.get("cell_viability") and a["cell_lines"]:
        assay_bits.append("cell viability assay (" + ", ".join(a["cell_lines"]) + " cells)")
    if assay_bits:
        lines.append("- Experiments in the notes: " + "; ".join(assay_bits) + ".")
    for cl in a["cell_lines"]:
        facts = (bio or {}).get("cell_line_facts", {}).get(cl, {})
        feats = facts.get("features") or []
        lines.append(f"- {cl} is a {facts.get('disease', 'model')} cell line"
                     + (f" ({'; '.join(feats)})" if feats else "") + ".")
    if a["is_cancer"]:
        lines.append(f"- ALLOWED cancer types: cancer (generic)"
                     + "".join(f", {d}" for d in a["diseases"]) + ".")
    elif a["diseases"]:
        lines.append("- ALLOWED diseases: " + ", ".join(a["diseases"]) + ".")
    if a["biomarkers"]:
        lines.append(f"- ALLOWED biomarkers/subtypes: {', '.join(a['biomarkers'])} mutant or deficient"
                     + ("; DNA damage repair pathway deficient; homologous recombination deficient"
                        if a["dna_repair_context"] else "")
                     + ("; triple negative" if "triple negative" in a["features"] else "") + ".")
    forbidden_bits = ["any reference/control inhibitor (or any other drug) as a compound of the invention",
                      "any other disease, cell line, biomarker, assay or drug name not listed above"]
    forbidden_bits += [f"{term} (biology of the style example, not ours)"
                       for _, term in _SAMPLE_PATENT_BIOLOGY
                       if not re.search(_, (bio or {}).get("text") or "", flags=re.IGNORECASE)]
    lines.append("- STRICTLY FORBIDDEN (do not mention): " + "; ".join(forbidden_bits) + ".")
    return "\n".join(lines)


# --------------------------------------------------------------------- детерминированный блок

def _disease_list_for(bio: dict, cfg: dict) -> list[str]:
    """Заболевания для метода лечения: из записки -> из конфига -> из свойств SDF."""
    bio = bio or {}
    if bio.get("has_bio_data") and bio.get("diseases"):
        return list(bio["diseases"])
    cfg_list = [d for d in (cfg.get("disease_list") or []) if d]
    if cfg_list:
        return cfg_list
    focus = cfg.get("sdf_focus") or {}
    if focus.get("disease"):
        return [focus["disease"]]
    return []


def deterministic_aspects(bio: dict, cfg: dict) -> list[str]:
    """Блок [0024]-[0031] без LLM: шаблоны + факты записки (offline-режим).

    Универсальная лестница (по убыванию фактуры):
    1. факты записки биолога + распознанная мишень — полный блок как в образце
       (модуляция, ингибирование, [опц.] репарация ДНК, лечение заболеваний);
       параграф про DNA repair и раковые списки пишутся ТОЛЬКО если это
       биология проекта (фичи клеточных линий / заболевания из записки);
    2. факты записки есть, но мишень не распознана — композиция + лечение
       заболеваний из записки (мишень не называется);
    3. фактов нет, но свойства SDF дают направленность (cfg['sdf_focus'],
       напр. «antiviral compounds» из Title) — композиция + лечение без
       выдумывания мишени;
    4. ничего не известно — композиция + нейтральный метод лечения
       «a disease or disorder» (никаких конкретных мишеней/заболеваний).
    """
    bio = bio or {}
    has_facts = bool(bio.get("has_bio_data"))
    focus = cfg.get("sdf_focus") or {}
    admin = ("a compound described herein, or a pharmaceutically acceptable salt or "
             "solvate thereof, or a pharmaceutical composition of a compound described herein")
    admin_eff = ("to the subject in need thereof an effective amount of a compound described "
                 "herein, or a pharmaceutically acceptable salt or solvate thereof, or a "
                 "pharmaceutical composition of a compound described herein")

    paras = []

    # [0024] композиция (как в образце: «described herein is a pharmaceutical composition»)
    paras.append("In one aspect, described herein is a pharmaceutical composition comprising "
                 "a compound described herein or a pharmaceutically acceptable salt or solvate "
                 "thereof, and a pharmaceutically acceptable carrier or excipient.")

    target = (cfg.get("target") or bio.get("target") or "").strip()
    facts = allowed_facts(bio, cfg) if has_facts else allowed_facts({}, cfg)
    diseases = facts["diseases"]

    if not has_facts and not target:
        # --- режим 3/4: без фактов записки мишень НЕ называем ---
        if focus.get("disease"):
            disease = focus["disease"]
            paras.append(f"In one aspect, described herein is a method of treating a "
                         f"{disease} in a subject, the method comprising administering "
                         f"{admin_eff}.")
            for emb in focus.get("embodiments") or []:
                paras.append(f"In some embodiments, {emb}.")
        else:
            paras.append("In one aspect, described herein is a method of treating a disease or "
                         "disorder in a subject, the method comprising administering "
                         f"{admin_eff}.")
        return paras

    # --- режим 1: есть факты записки (и/или распознанная мишень) ---
    if target:
        # [0025] модуляция
        paras.append(f"In one aspect, described herein is a method of modulating {target} in a "
                     f"subject, the method comprising administering to a subject {admin}.")

        # [0026] ингибирование
        paras.append(f"In one aspect, described herein is a method of inhibiting {target} in a "
                     f"subject, the method comprising administering to the subject {admin}.")

        # [0027] репарация ДНК — только если это биология проекта
        # (фичи клеточных линий: BRCA, HR deficient, DNA damage repair...)
        if facts["dna_repair_context"]:
            paras.append(f"In one aspect, described herein is a method of inhibiting or reducing DNA "
                         f"repair activity modulated by {target} in a subject, the method comprising "
                         f"administering {admin_eff}.")

        # [0028] лечение заболевания, связанного с мишенью (как в образце —
        # «administering to the subject a compound», без «in need thereof»)
        paras.append(f"In one aspect, described herein is a method of treating a disease or "
                     f"disorder associated with {target} in a subject, the method comprising "
                     f"administering to the subject {admin}.")

        # [0029] «associated with modulation of» + главное заболевание проекта
        p29 = (f"In one aspect, described herein is a method of treating a disease or "
               f"disorder associated with modulation of {target} in a subject, the method "
               f"comprising administering to the subject {admin}.")
        if facts["is_cancer"]:
            p29 += " In some embodiments, the disease or disorder is cancer."
        elif diseases:
            p29 += f" In some embodiments, the disease or disorder is {diseases[0]}."
        paras.append(p29)

    # [0030] лечение заболеваний: список из записки/конфига, стиль — как в образце
    if diseases:
        if facts["is_cancer"]:
            p30 = ("In one aspect, described herein is a method of treating cancer in a subject, "
                   f"the method comprising administering {admin_eff}.")
            if len(diseases) > 1:
                dl = ", ".join(diseases[:-1]) + f", and {diseases[-1]}"
                p30 += f" In some embodiments, the cancer is selected from the group consisting of {dl}."
            for c in diseases[:3]:
                p30 += f" In some embodiments, the cancer is {c}."
            if len(diseases) > 1:
                p30 += f" In some embodiments, the cancer is a {diseases[-1]} or {diseases[0]}."
            paras.append(p30)
        else:
            d0 = diseases[0]
            p30 = (f"In one aspect, described herein is a method of treating {d0} in a subject, "
                   f"the method comprising administering {admin_eff}.")
            for d in diseases[:3]:
                p30 += f" In some embodiments, the disease is {d}."
            paras.append(p30)
    elif not target:
        # факты записки без мишени и без заболеваний — нейтральный метод
        paras.append("In one aspect, described herein is a method of treating a disease or "
                     "disorder in a subject, the method comprising administering "
                     f"{admin_eff}.")

    # [0031] embodiments из записки — одним абзацем, как в образце/эталоне
    emb = [e for e in bio.get("cancer_embodiments") or []]
    if emb:
        paras.append(" ".join(f"In some embodiments, {e}." for e in emb))

    return paras


# --------------------------------------------------------------------- LLM-генерация

GENERATION_SYSTEM = """You are a patent drafting assistant writing the SUMMARY section of a patent
application about small-molecule inhibitors. You write formal patent prose in the exact style of
WIPO patent WO 2023/083285.

Absolute rules:
1. Use ONLY the facts listed in the BIOLOGIST'S NOTES FACTS block. Never import biology from the
   style example and never invent new cell lines, cancer types, biomarkers, assays, or drug names.
2. Never mention any reference/control inhibitor or any other drug as a compound of the invention.
3. Every paragraph must begin with "In one aspect, described herein is ..." or
   "In some embodiments, ...".
4. Do not number paragraphs. Do not use markdown, bullets, headings, or commentary.
5. Output ONLY the paragraphs of the requested block, nothing else."""


def build_generation_messages(bio: dict, cfg: dict) -> tuple[str, str]:
    """(system, user) для LLM: факты записки + стиль образца + задача.

    Список параграфов задачи строится по фактуре проекта: параграфы про
    мишень — только если мишень распознана; про DNA repair — только при
    репарационном контексте; раковые списки — только при онкологической
    направленности (иначе — заболевания проекта нейтральным текстом).
    """
    a = allowed_facts(bio, cfg)
    items = ["1. pharmaceutical composition aspect;"]
    n = 2
    if a["target"]:
        items.append(f"{n}. method of modulating {a['target']};")
        n += 1
        items.append(f"{n}. method of inhibiting {a['target']};")
        n += 1
        if a["dna_repair_context"]:
            items.append(f"{n}. method of inhibiting or reducing DNA repair activity modulated "
                         f"by {a['target']};")
            n += 1
        items.append(f"{n}. method of treating a disease or disorder associated with {a['target']};")
        n += 1
        if a["is_cancer"]:
            closing = '"In some embodiments, the disease or disorder is cancer."'
        elif a["diseases"]:
            closing = f'"In some embodiments, the disease or disorder is {a["diseases"][0]}."'
        else:
            closing = ('"In some embodiments, the disease or disorder is a disease amenable to '
                       'treatment by modulation of the target."')
        items.append(f"{n}. method of treating a disease or disorder associated with modulation of "
                     f"{a['target']}, ending that paragraph with the sentence {closing};")
        n += 1
    if a["diseases"]:
        if a["is_cancer"]:
            items.append(f"{n}. method of treating cancer in a subject, followed by \"In some embodiments\" "
                         "sentences naming ONLY the allowed cancer types. If the allowed list has a single "
                         "entry, write a simple \"In some embodiments, the cancer is <that type>.\" sentence and "
                         "do NOT use a \"selected from the group consisting of\" list; never list the generic "
                         "word \"cancer\" as a member of such a list;")
        else:
            items.append(f"{n}. method of treating {a['diseases'][0]} in a subject, followed by "
                         "\"In some embodiments\" sentences naming ONLY the allowed diseases;")
        n += 1
    if a["biomarkers"]:
        items.append(f"{n}. \"In some embodiments\" sentences for disease subtypes/biomarkers using ONLY the "
                     "allowed biomarkers (e.g. BRCA1 mutant cancer, BRCA1-deficient cancer, homologous "
                     "recombination deficient cancer, DNA damage repair pathway deficient cancer).")
        n += 1
    if len(items) == 1:
        # совсем нет фактуры — минимальный нейтральный блок
        items.append("2. method of treating a disease or disorder in a subject (generic, no specific "
                     "target or disease names).")
    user = "\n\n".join([
        aspects_facts_block(bio, cfg),
        "STYLE EXAMPLE (WO 2023/083285, [0024]-[0031]; mirror the structure and phrasing, "
        "but replace ITS biology with OUR facts above — its cancer list and biomarkers are "
        "NOT ours):\n\n" + SAMPLE_ASPECTS,
        "TASK — write the same block for OUR application as a sequence of paragraphs:\n"
        + "\n".join(items),
    ])
    return GENERATION_SYSTEM, user


def parse_paragraphs(text: str) -> list[str]:
    """Ответ LLM -> список абзацев.

    Устойчиво к форматированию модели: абзацы могут разделяться пустой
    строкой ИЛИ просто начинаться с патентного зачина на новой строке
    (как в PDF). Нумерация [0024], markdown-заборы и подводки
    («Here is the block:») отбрасываются.
    """
    text = re.sub(r"```[a-zA-Z]*\n?|```", "", text or "")
    opener = re.compile(r"(?i)^in (one|some|certain|another|various)\b")
    paras: list[str] = []
    current: list[str] = []
    for raw in text.split("\n"):
        line = re.sub(r"^\s*\[\d{4}\]\s*", "", raw.strip())
        if not line:
            if current:
                paras.append(" ".join(current))
                current = []
            continue
        if opener.match(line):
            if current:
                paras.append(" ".join(current))
            current = [line]
        elif current:
            current.append(line)  # продолжение текущего абзаца
        # else: подводка/заголовок до первого зачина — пропускаем
    if current:
        paras.append(" ".join(current))
    return paras


def validate_paragraphs(paras: list[str], bio: dict, cfg: dict) -> dict:
    """Сверка текста LLM с белым списком записки. Любое постороннее слово — брак."""
    problems = []
    if not paras:
        return {"ok": False, "problems": ["пустой ответ LLM"]}
    if not (2 <= len(paras) <= 18):
        problems.append(f"подозрительное число параграфов: {len(paras)}")
    a = allowed_facts(bio, cfg)
    text = " ".join(paras)
    low = text.lower()

    # обязательные элементы блока — по фактуре проекта (ничего не требуем
    # сверх того, что реально должно быть написано)
    required = [
        ("pharmaceutical composition", "фармацевтическая композиция [0024]"),
        ("treating", "метод лечения"),
    ]
    if a["target"]:
        required += [
            ("modulating", "метод модуляции"),
            ("inhibiting", "метод ингибирования"),
            (a["target_short"].lower(), f"мишень {a['target_short']}"),
        ]
    if a["dna_repair_context"]:
        required.append(("dna repair", "репарация ДНК (биология проекта)"))
    if a["is_cancer"]:
        required.append(("cancer", "онкологическая направленность проекта"))
    for phrase, descr in required:
        if phrase.lower() not in low:
            problems.append(f"нет обязательного элемента: {descr}")

    # запреты: референс-ингибиторы + чужая биология образца (динамически)
    for pat, descr in _banned_patterns(bio):
        if re.search(pat, text, flags=re.IGNORECASE):
            problems.append(f"запрещённое упоминание: {descr}")

    # клеточные линии: только из записки
    for cl in CELL_LINE_FACTS:
        cl_pat = re.escape(cl).replace(r"\-", r"[-\s]?")
        if re.search(cl_pat, text, flags=re.IGNORECASE) and cl not in a["cell_lines"]:
            problems.append(f"клеточная линия {cl} не из записки биолога")

    # заболевания: только разрешённые (+ generic «cancer» при онкопроекте)
    allowed_d = {d.lower() for d in a["diseases"]} | {"disease", "disorder"}
    if a["is_cancer"]:
        allowed_d |= {"cancer", "tumor", "tumour"}
    for term in KNOWN_CANCER_TERMS:
        if term in low and term not in allowed_d:
            problems.append(f"заболевание «{term}» не из записки биолога")

    # биомаркеры: только из фич записки
    for bm in KNOWN_BIOMARKERS:
        if re.search(rf"\b{bm}\b", text) and bm not in a["biomarkers"]:
            problems.append(f"биомаркер {bm} не из записки биолога")

    # стилистика [0030]: generic «cancer» не должен быть членом списка локализаций
    if a["is_cancer"] and re.search(r"(?i)consisting of cancer\b", text):
        problems.append("голое «cancer» внутри списка «group consisting of» "
                        "(нужны конкретные локализации из записки)")

    # чистота текста: без химии, плейсхолдеров, markdown
    if re.search(r"\b(?:CF3|CH3|OCH3|OMe|SMILES)\b", text):
        problems.append("голая химия в био-блоке")
    if "{{" in text or "}}" in text:
        problems.append("плейсхолдеры реестра в био-блоке")
    if re.search(r"(?m)^\s*#+\s|^\s*[-*]\s", text):
        problems.append("markdown-разметка в ответе LLM")

    return {"ok": not problems, "problems": problems}


def llm_generate_aspects(backend, bio: dict, cfg: dict) -> tuple[list[str] | None, dict]:
    """Полный контур: промпт -> LLM -> разбор -> валидация по белому списку.

    При браке — одна попытка самоисправления: модели возвращают её ошибки
    и она переписывает блок. Второй брак — окончательный (fallback на
    детерминированный шаблон).
    """
    system, user = build_generation_messages(bio, cfg)
    report: dict = {"status": "failed"}
    for attempt in (1, 2):
        try:
            raw = backend.chat(system, user, temperature=0.2 if attempt == 1 else 0.0)
        except Exception as e:
            report["error"] = str(e)[:300]
            return None, report
        paras = parse_paragraphs(raw)
        check = validate_paragraphs(paras, bio, cfg)
        report["n_paragraphs"] = len(paras)
        report["problems"] = check["problems"]
        report["attempt"] = attempt
        if check["ok"]:
            report["status"] = "generated"
            return paras, report
        if attempt == 1:
            user = (user + "\n\nYOUR PREVIOUS DRAFT WAS REJECTED by the validator:\n- "
                    + "\n- ".join(check["problems"][:10])
                    + "\n\nRewrite the block and fix every problem. If only one cancer type is "
                      "allowed, write \"In some embodiments, the cancer is <that type>.\" and do "
                      "not use a \"selected from the group consisting of\" list at all.")
    report["status"] = "rejected"
    return None, report
