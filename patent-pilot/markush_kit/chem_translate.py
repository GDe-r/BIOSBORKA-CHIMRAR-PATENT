"""Детерминированный переводчик химических процедур RU -> EN (для секции EXAMPLES).

Зачем: исходные синтезы приходят docx-ами на русском (лабораторный
жаргон стандартен), а патентная заявка — на английском. Отдавать
процедуры LLM целиком рискованно (галлюцинации в количествах/условиях),
поэтому перевод СТРОКО-ФРАЗОВЫЙ, по таблице шаблонов:

  1) фразовые правила: «К раствору X в Y при 0 °C добавили Z» ->
     «To a solution of X in Y at 0 °C was added Z» (X/Y/Z проходят как есть);
     правила АВТОСОртируются по специфичности (длинные составные рамки
     применяются раньше коротких фрагментов);
  2) единицы: мл -> mL, ммоль -> mmol, Гц -> Hz, ч -> h, ...;
  3) токен-словарь: номенклатурные фрагменты (трет-бутил -> tert-butyl,
     тетрагидро -> tetrahydro, ...) длиннейшие-первыми; короткие токены
     (в, с, и, ил, ол...) срабатывают только как отдельные слова;
  4) всё, что осталось кириллицей, — ЧЕСТНО флагается в untranslated
     (в LLM-режиме эти фразы может перевести модель, в offline — они
     помечаются и видны эксперту).

Словарь расширяется просто: добавить пару в PHRASE_RULES / CHEM_TOKENS.
"""

from __future__ import annotations

import re

# --------------------------------------------------------------------- единицы

_UNIT_RULES = [
    (re.compile(r"\b(\d+)\s*н\."), r"\1 N"),      # «8 н.» -> 8 N
    (re.compile(r"\b(\d)\s*Гц"), r"\1 Hz"),
    (re.compile(r"\bмкМ\b"), "µM"),
    (re.compile(r"\bмкм\b"), "µm"),
    (re.compile(r"\bнМ\b"), "nM"),
    (re.compile(r"\bммоль\b"), "mmol"),
    (re.compile(r"\bмкмоль\b"), "µmol"),
    (re.compile(r"\bмоль\b"), "mol"),
    (re.compile(r"\bмм\b"), "mm"),
    (re.compile(r"\bсм\b"), "cm"),
    (re.compile(r"\bнм\b"), "nm"),
    (re.compile(r"\bМГц\b"), "MHz"),
    (re.compile(r"\bГц\b"), "Hz"),
    (re.compile(r"\bмл\b"), "mL"),
    (re.compile(r"\bмг\b"), "mg"),
    (re.compile(r"\bмин\b"), "min"),
    (re.compile(r"\bмасс\.?\b"), "wt."),
    (re.compile(r"(\d)\s*ч\b"), r"\1 h"),
    (re.compile(r"(\d)\s*г\b"), r"\1 g"),
    (re.compile(r"(\d)\s*л\b"), r"\1 L"),
    (re.compile(r"\bоб\.?\s*/\s*мин\b"), "rpm"),
]

# --------------------------------------------------------------------- химические токены
# Ключи >= 4 символов матчатся внутри слов (номенклатура склеена: «изопропилпиридин»);
# короткие ключи — только как отдельные слова (см. _SHORT_TOKENS).

CHEM_TOKENS = {
    # комбинированные префиксы (раньше простых частей)
    "диметил": "dimethyl", "диэтил": "diethyl", "дифенил": "diphenyl",
    "дифтор": "difluoro", "дихлор": "dichloro", "дибром": "dibromo",
    "трифтор": "trifluoro", "трихлор": "trichloro", "трибром": "tribromo",
    "триметилсилил": "trimethylsilyl",
    "трифторметансульфоновый ангидрид": "trifluoromethanesulfonic anhydride",
    "трифторметансульфонат": "trifluoromethanesulfonate",
    "трет-бутил": "tert-butyl",
    "трифторметил": "trifluoromethyl",
    "дифторметил": "difluoromethyl",
    "изопропил": "isopropyl",
    "циклопропил": "cyclopropyl",
    "циклобутил": "cyclobutyl",
    "циклопентил": "cyclopentyl",
    "циклогексил": "cyclohexyl",
    "метокси": "methoxy",
    "этокси": "ethoxy",
    "пропокси": "propoxy",
    "тетрагидро": "tetrahydro",
    "дигидро": "dihydro",
    "карбоксилат": "carboxylate",
    "карбоновая кислота": "carboxylic acid",
    "бороновая кислота": "boronic acid",
    "бороновую кислоту": "boronic acid",
    "бороновая": "boronic", "бороновую": "boronic", "бороновой": "boronic",
    "диоксаборолан": "dioxaborolane",
    "сульфонат": "sulfonate",
    "гидрохлорид": "hydrochloride",
    "гидробромид": "hydrobromide",
    "пиразоло": "pyrazolo",
    "пиразол": "pyrazol",
    "пиримидин": "pyrimidin",
    "пиридинил": "pyridinyl",
    "пиридин": "pyridin",
    "пиридине": "pyridine",
    "имидазол": "imidazol",
    "имидазоле": "imidazole",
    "бензимидазол": "benzimidazol",
    "пиперидин": "piperidin",
    "пиперазин": "piperazin",
    "морфолин": "morpholin",
    "тиофен": "thiophene",
    "фуран": "furan",
    "бензол": "benzene",
    "бензил": "benzyl",
    "толуол": "toluene",
    "ацетон": "acetone",
    "этанол": "ethanol",
    "метанол": "methanol",
    "диоксан": "dioxane",
    "диоксане": "dioxane",
    "гексан": "hexane",
    "гептан": "heptane",
    "пентан": "pentane",
    "хлороформ": "chloroform",
    "ацетонитрил": "acetonitrile",
    "метилацетат": "methyl acetate",
    "этилацетат": "ethyl acetate",
    "триэтиламин": "triethylamine",
    "диизопропиламин": "diisopropylamine",
    "аммиак": "ammonia",
    "гидразин": "hydrazine",
    "формамид": "formamide",
    "ацетамид": "acetamide",
    "метил": "methyl",
    "метильных": "methyl", "метильного": "methyl", "метильной": "methyl",
    "этил": "ethyl",
    "этильных": "ethyl", "этильного": "ethyl",
    "пропил": "propyl",
    "бутил": "butyl",
    "пентил": "pentyl",
    "гексил": "hexyl",
    "фенил": "phenyl",
    "нафтил": "naphthyl",
    "бензоил": "benzoyl",
    "ацетил": "acetyl",
    "метан": "methan", "этан": "ethan", "пропан": "propan", "бутан": "butan",
    "йод": "iodo",
    "бром": "bromo",
    "хлор": "chloro",
    "фтор": "fluoro",
    "циан": "cyano",
    "нитро": "nitro",
    "амино": "amino",
    "гидрокси": "hydroxy",
    "меркапто": "mercapto",
    "азидо": "azido",
    "гидрид": "hydride",
    "оксид": "oxide",
    "ангидрид": "anhydride",
    "хлорид": "chloride",
    "бромид": "bromide",
    "йодид": "iodide",
    "фторид": "fluoride",
    "сульфат": "sulfate",
    "карбонат": "carbonate",
    "бикарбонат": "bicarbonate",
    "ацетат": "acetate",
    "формиат": "formate",
    "цитрат": "citrate",
    "тартрат": "tartrate",
    "фосфат": "phosphate",
    "тетрафторборат": "tetrafluoroborate",
    "гексафторфосфат": "hexafluorophosphate",
    "тетра": "tetra",
    "пента": "penta",
    "безводн": "anhydrous",
    "водным": "aqueous", "водной": "aqueous", "водная": "aqueous", "водный": "aqueous",
    "водн": "aqueous",
    "воде": "water", "водой": "water", "воду": "water", "воды": "water",
    "водной фазы": "aqueous phase",
    "рассол": "brine", "рассолом": "brine",
    "раствор": "solution", "растворе": "solution", "раствором": "solution",
    "раствора": "solution",
    "растворитель": "solvent", "растворителя": "solvent",
    "насыщенным раствором": "saturated solution",
    "порошок": "powder",
    "суспензия": "suspension", "суспензию": "suspension",
    "суспензии": "suspension",
    "смесь": "mixture", "смеси": "mixture",
    "остаток": "residue", "остатка": "residue",
    "фаза": "phase", "фазы": "phase", "фазу": "phase",
    "продукт": "product", "продукта": "product", "продукту": "product",
    "стадии": "step", "стадия": "step", "стадию": "step", "стадии": "step",
    "осадок": "solid", "осадка": "solid", "осадком": "solid",
    "фильтрат": "filtrate", "фильтрате": "filtrate",
    "органические": "organic", "органический": "organic",
    "органического": "organic", "органическая": "organic",
    "фракции": "fractions", "фракций": "fractions", "фракцию": "fraction",
    "обращённо-фазовой": "reverse-phase", "обращённо-фазовая": "reverse-phase",
    "хроматографией": "chromatography", "хроматография": "chromatography",
    "колоночной": "column",
    "Флэш-хроматография": "Flash chromatography", "флэш-хроматография": "flash chromatography",
    "дисперсия": "dispersion", "масле": "oil", "масла": "oil",
    "минеральном масле": "mineral oil",
    "упариванием": "by evaporation",
    "бензальдегид": "benzaldehyde", "бензальдегида": "benzaldehyde",
    "никотинальдегид": "nicotinaldehyde", "никотинальдегида": "nicotinaldehyde",
    "йодпропан": "iodopropane", "йодпропана": "iodopropane",
    "йодметан": "iodomethane", "йодметана": "iodomethane",
    "изомасляной": "isobutyric", "изомасляная": "isobutyric",
    "масляной": "butyric",
    "порошком": "powder",
    "синтезе": "synthesis", "аналитике": "analytics", "соединению": "compound", "соединения": "compound", "соединение": "compound",
    "силикагель": "silica gel", "силикагеле": "silica gel", "силикагелем": "silica gel",
    "слои": "layers", "слой": "layer", "объединённые": "combined",
    "фосфонат": "phosphonate",
    "снова": "again", "сухом": "anhydrous", "сухого": "anhydrous", "сухом DMF": "anhydrous DMF",
    "вода": "water",
    "экстракция": "extraction", "фильтрация": "filtration", "упаривание": "evaporation",
    "очистка": "purification", "методике": "procedure", "методикой": "procedure",
    "нагрев": "heating", "режим": "conditions", "фактическое": "actual", "время": "time",
    "температура": "temperature", "отдельно": "separately", "не": "not",
    "указаны": "specified", "указана": "specified", "прямо": "explicitly",
    "пиразин": "pyrazin", "пиразина": "pyrazin", "пиразинового": "pyrazine",
    "аналога": "analogue", "аналогичной": "analogous", "аналогичный": "analogous",
    "обработка": "workup", "завершающей": "final", "количества": "amounts",
    "добавить": "add", "получено": "obtained", "мас": "wt.",
    "промывка": "washing", "сушка": "drying", "дегазация": "degassing",
    "охлаждение": "cooling", "разбавление": "dilution", "медленно": "slowly",
    "микроволновом реакторе": "microwave reactor", "микроволновый": "microwave",
    "микроволнового": "microwave", "колонка": "column",
    "чистота": "purity", "выход": "yield",
    "карбальдегид": "carbaldehyde", "карбальдегида": "carbaldehyde",
    "пиридазин": "pyridazin", "пиридазина": "pyridazin",
    "метанольный": "methanolic", "метанольного": "methanolic",
    "кислоту": "acid", "кислоты": "acid", "кислоте": "acid",
    "гидразинил": "hydrazinyl", "гидразинила": "hydrazinyl",
    "концентрированной": "concentrated", "концентрированная": "concentrated",
    "концентрированного": "concentrated",
    "охлаждённому": "cooled", "охлаждённый": "cooled", "охлаждённого": "cooled",
    "уксусную": "acetic", "уксусной": "acetic", "уксусной кислоты": "acetic acid",
    "уксусную кислоту": "acetic acid",
    "сульфонил": "sulfonyl", "сульфонила": "sulfonyl",
    "йодэтан": "iodoethane", "йодэтана": "iodoethane", "вместо": "instead of",
    "течение": "the course of",
    "исходных данных": "source data", "согласуется": "consistent",
    "этой": "this", "по-прежнему": "still", "сохранены": "preserved",
    "стадиям": "steps", "стадиях": "steps", "схемы": "scheme", "уровне": "level",
    "записи": "records", "остались": "remain", "навесок": "amounts", "выходов": "yields",
    "точных": "exact", "нет": "none", "аналогии": "analogy",
    "получены": "obtained", "описаны": "described", "только": "only",
    "сырого": "crude", "сырой": "crude", "сырую": "crude",
    "соответствующей": "corresponding", "соответствующего": "corresponding",
    "соответствующая": "corresponding", "соответствующий": "corresponding",
    "затем": "then", "ещё": "another", "через": "after",
    "насыщенный": "saturated", "насыщенным": "saturated", "насыщенном": "saturated",
    "твёрдое": "solid", "вещество": "substance",
    "жидкость": "liquid",
    "масло": "oil", "маслом": "oil",
    "атмосфере": "atmosphere",
    "градиента": "gradient", "градиент": "gradient",
    "прогоне": "run",
    "количе": "",
    "амин": "amine",
    "амид": "amide",
    "имин": "imine",
    "аль": "al",
    "оз": "ose",
    "ил": "yl",
    "ол": "ol",
    "ин": "ine",
    "ан": "ane",
    "он": "one",
    "ен": "ene",
    # падежные формы суффиксов: «пропан-2-она» -> propan-2-one
    "ола": "ol", "олу": "ol", "олом": "ol", "оле": "ol",
    "ила": "yl", "илу": "yl", "илом": "yl", "иле": "yl",
    "ина": "ine", "ине": "ine", "ину": "ine", "ином": "ine",
    "она": "one", "ону": "one", "оном": "one", "оне": "one",
    "ане": "ane", "ану": "ane", "аном": "ane",
    "ене": "ene", "ену": "ene", "еном": "ene",
    "реагентов": "reagents", "реагенты": "reagents", "реагента": "reagent",
    "непосредственно": "directly", "после": "after", "охлаждения": "cooling",
    "кислотой": "acid", "кислоты": "acid", "кислоту": "acid",
    "Первые": "first", "первые": "first", "держим": "held",
    "потом": "then", "Трижды": "three times", "трижды": "three times",
    "следующей": "next", "следующий": "next", "следующую": "next",
    "остатку": "residue", "замена": "replacement", "частицы": "particles",
    "состав": "composition", "Старт": "start", "старт": "start",
    "изменения": "change", "без": "without", "обеих": "both",
    "прогон": "run", "записях": "records", "химиков": "chemists",
    "смотрите": "see", "понятно": "evident", "каким": "which", "снимали": "acquired",
    "МС": "MS",
    "три": "tri",
    "ди": "di",
    "моно": "mono",
    "изо": "iso",
    "втор": "sec",
    # глагольные фолбэки: если фразовое правило не покатило, глагол всё равно переведётся
    "отфильтровали": "filtered", "отфильтровал": "filtered",
    "упарили": "concentrated", "упарен": "concentrated",
    "промыли": "washed", "высушили": "dried", "высушен": "dried",
    "экстрагировали": "extracted", "разбавили": "diluted",
    "добавили": "added", "добавлен": "added",
    "охладили": "cooled", "перемешивали": "stirred",
    "получили": "obtained", "растворили": "dissolved",
    "погасили": "quenched", "очистили": "purified",
    "дегазировали": "degassed", "довели": "adjusted",
    "удалили": "removed", "разделили": "separated",
    "использовали": "used", "перемешивания": "of stirring",
    "перемешивание": "of stirring",
    "и": "and",
    "в": "in",
    "с": "with",
    "на": "on",
    "при": "at",
    "до": "to",
    "от": "from",
    "над": "over",
    "под": "under",
    "для": "for",
    "или": "or",
    "К": "to",
    "КТ": "RT",
}

# короткие токены — только как отдельные слова (не внутри «водным», «Упарили»...)
_SHORT_TOKENS = {k for k in CHEM_TOKENS if len(k) <= 3}

_CHEM_EMBEDDED_ALT = "|".join(
    re.escape(k) for k in sorted(
        (k for k in CHEM_TOKENS if len(k) >= 4), key=len, reverse=True)
)
_CHEM_EMBEDDED_RX = re.compile(_CHEM_EMBEDDED_ALT, re.IGNORECASE)

_SHORT_ALT = "|".join(
    re.escape(k) for k in sorted(_SHORT_TOKENS, key=len, reverse=True)
)
_CHEM_SHORT_RX = re.compile(rf"\b({_SHORT_ALT})\b", re.IGNORECASE)

# финальные «e» для номенклатурных основ в конце названия
_E_ENDINGS = ("pyridin", "pyrimidin", "imidazol", "pyrazol", "piperidin",
              "piperazin", "morpholin", "benzimidazol", "thiophen", "furan", "pyrazin", "pyridazin")

# --------------------------------------------------------------------- фразовые правила
# Сортируются автоматически по убыванию длины шаблона: составные рамки
# («Органический слой промыли X, высушили над Y, отфильтровали...»)
# применяются раньше своих фрагментов («промыли X»).

PHRASE_RULES: list[tuple[re.Pattern, str]] = [
    # заголовки и служебные
    (re.compile(r"^Стадия\s+(\d+)\.\s*Получение\s+(.+)$"), r"Step \1. Preparation of \2"),
    (re.compile(r"^Стадия\s+(\d+)\."), r"Step \1."),
    (re.compile(r"^Получение\s+(.+)$"), r"Preparation of \1"),
    (re.compile(r"^Название:\s*(.+)$"), r"Name: \1"),
    (re.compile(r"^Аналитика:\s*"), "Analytical data: "),
    (re.compile(r"старт градиента:"), "gradient start:"),
    # процедуры: составные рамки
    (re.compile(r"К раствору (.+?) в (.+?) при (.+?) добавили (.+?)\."),
     r"To a solution of \1 in \2 at \3 was added \4."),
    (re.compile(r"К раствору (.+?) в (.+?) добавили (.+?)\."),
     r"To a solution of \1 in \2 was added \3."),
    (re.compile(r"К смеси (.+?), (.+?) и (.+?) при (.+?) добавили (.+?)\."),
     r"To a mixture of \1, \2 and \3 at \4 was added \5."),
    (re.compile(r"К смеси (.+?) в (.+?) добавили (.+?)\."),
     r"To a mixture of \1 in \2 was added \3."),
    (re.compile(r"К суспензии (.+?) в (.+?) при (.+?) добавили (.+?)\."),
     r"To a suspension of \1 in \2 at \3 was added \4."),
    (re.compile(r"К суспензии (.+?) в (.+?) добавили (.+?)\."),
     r"To a suspension of \1 in \2 was added \3."),
    (re.compile(r"Смесь (.+?), (.+?), (.+?) и (.+?) в (.+?) перемешивали (.+?)\."),
     r"A mixture of \1, \2, \3 and \4 in \5 was stirred \6."),
    (re.compile(r"Смесь (.+?), (.+?) и (.+?) в (.+?) перемешивали (.+?)\."),
     r"A mixture of \1, \2 and \3 in \4 was stirred \5."),
    (re.compile(r"Смесь (.+?) и (.+?) в (.+?) перемешивали (.+?)\."),
     r"A mixture of \1 and \2 in \3 was stirred \4."),
    (re.compile(r"Смесь (.+?) в (.+?) перемешивали (.+?)\."),
     r"A mixture of \1 in \2 was stirred \3."),
    (re.compile(r"Раствор (.+?) в (.+?) перемешивали (.+?)\."),
     r"A solution of \1 in \2 was stirred \3."),
    (re.compile(r"^(.+?) растворили в (.+?) и (.+?)\.$"),
     r"\1 was dissolved in \2 and \3."),
    (re.compile(r"^(.+?) растворили в (.+?)\.$"), r"\1 was dissolved in \2."),
    (re.compile(r"\(продукт стадии (\d+)\)"), r"(product of step \1)"),
    (re.compile(r"^(.+?) \(сырой продукт\)"), r"\1 (crude product)"),
    # перемешивание
    (re.compile(r"Перемешивали при комнатной температуре \(КТ\) (\d+) ч\."),
     r"The mixture was stirred at room temperature (RT) for \1 h."),
    (re.compile(r"Перемешивали (\d+) ч при (.+?) в атмосфере (Ar|N\d)\."),
     r"The mixture was stirred for \1 h at \2 under \3."),
    (re.compile(r"Перемешивали при (.+?) (\d+) ч (?:под|в атмосфере) (Ar|N\d)\."),
     r"The mixture was stirred at \1 for \2 h under \3."),
    (re.compile(r"Перемешивали при (.+?) (\d+) ч\."),
     r"The mixture was stirred at \1 for \2 h."),
    (re.compile(r"Перемешивали (\d+) ч\."), r"The mixture was stirred for \1 h."),
    (re.compile(r"Перемешивали при КТ\."), r"The mixture was stirred at RT."),
    (re.compile(r"Трижды дегазировали (N\d|Ar), перемешивали при (.+?) (\d+) ч в микроволновом реакторе\."),
     r"Degassed with \1 three times, then stirred at \2 for \3 h in a microwave reactor."),
    (re.compile(r"в вакууме"), "in vacuo"),
    (re.compile(r"при пониженном давлении"), "under reduced pressure"),
    (re.compile(r"отфильтровали, упарили при пониженном давлении"),
     r"filtered and concentrated under reduced pressure"),
    (re.compile(r"Через (.+?) перемешивания (?:при|at) (.+?) добавили (.+?)\.(?=\s|$)"),
     r"After \1 of stirring at \2, \3 was added."),
    (re.compile(r"Порошком (.+?) довели pH (?:до|to) ([\d–\-.]+)"),
     r"With \1 powder, the pH was adjusted to \2"),
    (re.compile(r"Удалили (.+?) упариванием"), r"\1 was removed by evaporation"),
    (re.compile(r"очистили обращённо-фазовой колоночной хроматографией, (.+?)\.?$"),
     r"purified by reverse-phase column chromatography, \1."),
    (re.compile(r"[Оо]садок отфильтровали, промыли (.+?), высушили"),
     r"the solid was filtered, washed with \1, and dried"),
    (re.compile(r"погасили водой \(([^)]+)\)"), r"quenched with water (\1)"),
    (re.compile(r"остаток растворили в (.+?)\.?$"), r"the residue was dissolved in \1."),
    (re.compile(r"^По аналогии[:\s]"), "By analogy: "),
    (re.compile(r"точных навесок и выходов нет"), "no exact amounts and yields are available"),
    (re.compile(r"^Записи о синтезе и аналитике по этому соединению.*$"),
     "[Synthesis and analytical records for this compound are not yet available]"),
    (re.compile(r"^Осталось только получить финальный аналитический профиль.*$"),
     "[Only the final analytical profile remains to be obtained]"),
    # охлаждение/гашение/экстракция (продолжение)
    (re.compile(r"Охладили до КТ, разбавили водой \(([^)]+)\), экстрагировали (.+?)\."),
     r"Cooled to RT, diluted with water (\1), and extracted with \2."),
    (re.compile(r"разбавили водой \(([^)]+)\)"), r"diluted with water (\1)"),
    (re.compile(r"Охладили до КТ, погасили (.+?), экстрагировали (.+?)\."),
     r"Cooled to RT, quenched with \1, and extracted with \2."),
    (re.compile(r"Охладили до КТ, добавили воду \(([^)]+)\), экстрагировали (.+?)\."),
     r"Cooled to RT, water (\1) was added, and the mixture was extracted with \2."),
    (re.compile(r"Охладили до КТ\."), r"Cooled to RT."),
    (re.compile(r"Погасили ледяной водой \(([^)]+)\)"), r"Quenched with ice-water (\1)"),
    (re.compile(r"погасили водным (.+?) \(([^)]+)\)"), r"quenched with aqueous \1 (\2)"),
    (re.compile(r"Разбавили водой \(([^)]+)\), экстрагировали (.+?)\."),
     r"Diluted with water (\1) and extracted with \2."),
    (re.compile(r"Разбавили (.+?)\."), r"Diluted with \1."),
    (re.compile(r"экстрагировали (.+?) \(([^)]+)\)"), r"extracted with \1 (\2)"),
    (re.compile(r"Экстрагировали (.+?)\."), r"Extracted with \1."),
    # промывка/сушка/упарка: одна гибкая рамка на всё семейство вариантов
    (re.compile(r"(?:[Оо]бъединённые\s+)?[Оо]рганическ\w+\s+(?:слой|слои|фракции|фазы|фазу) промыли рассолом \(([^)]+)\), высушили над (.+?), отфильтровали,?\s*(?:и\s*)?упарили(?:\s+в\s+вакууме|\s+при\s+пониженном\s+давлении)?\."),
     r"the organic layers were washed with brine (\1), dried over \2, filtered and concentrated."),
    (re.compile(r"[Оо]рганическ\w+\s+(?:слой|слои|фракции|фазы|фазу) промыли рассолом \(([^)]+)\), высушили над (.+?), отфильтровали и упарили при пониженном давлении\."),
     r"the organic layer was washed with brine (\1), dried over \2, filtered and concentrated under reduced pressure."),
    (re.compile(r"Упарили растворитель, остаток разбавили (.+?), промыли рассолом \(([^)]+)\), высушили над (.+?)\.?$"),
     r"The solvent was evaporated, the residue was diluted with \1, washed with brine (\2), dried over \3."),
    (re.compile(r"Упарили и растворили в (.+?)\.?$"), r"Evaporated and dissolved in \1."),
    (re.compile(r"остаток разбавили (.+?),"), r"the residue was diluted with \1,"),
    (re.compile(r"остаток разбавили (.+?)\.?$"), r"the residue was diluted with \1."),
    (re.compile(r"промыли рассолом \(([^)]+)\)"), r"washed with brine (\1)"),
    (re.compile(r"высушили над безводным (.+?)\.?$"), r"dried over anhydrous \1."),
    (re.compile(r"высушили над (.+?)\.?$"), r"dried over \1."),
    (re.compile(r"отфильтровали и упарили при пониженном давлении\.?"),
     r"filtered and concentrated under reduced pressure."),
    (re.compile(r"отфильтровали, упарили в вакууме\.?"),
     r"filtered and concentrated in vacuo."),
    (re.compile(r"отфильтровали и упарили\.?"), r"filtered and concentrated."),
    (re.compile(r"отфильтровали и упарили,"), r"filtered and concentrated,"),
    (re.compile(r"упарили при пониженном давлении\.?"), r"concentrated under reduced pressure."),
    (re.compile(r"упарили в вакууме\.?"), r"concentrated in vacuo."),
    (re.compile(r"^Упарили\.?$"), r"Evaporated."),
    # очистка
    (re.compile(r"Перекристаллизовали из (.+?) \(([^)]+)\)\."),
     r"Recrystallized from \1 (\2)."),
    (re.compile(r"Перекристаллизовали из (.+?)\.?$"), r"Recrystallized from \1."),
    (re.compile(r"Колонка с силикагелем, (.+?)\.?$"),
     r"Column chromatography on silica gel, \1."),
    (re.compile(r"по каплям"), "dropwise"),
    (re.compile(r"в течение"), "over"),
    (re.compile(r"^Силикагель, (.+?)\.?$"), r"Silica gel chromatography, \1."),
    (re.compile(r"(?<=[.\s])Силикагель, ([^,.]+(?:,[^,.]+)*?)(?=\.|$)"), r"silica gel chromatography, \1."),
    (re.compile(r"[Пп]репаративная ТСХ, (.+?)\.?$"), r"preparative TLC, \1."),
    (re.compile(r"очистили на силикагеле, (.+?)(?:\.|$)"), r"purified on silica gel, \1"),
    (re.compile(r"Два (.*?) региоизомера разделили на силикагеле, (.+?)\."),
     r"The two \1 regioisomers were separated on silica gel, \2."),
    (re.compile(r"Суспензию отфильтровали, промыли (.+?) \(([^)]+)\), высушили осадок\."),
     r"The suspension was filtered, washed with \1 (\2), and the solid was dried."),
    (re.compile(r"Смесь использовали на следующей стадии без обработки\."),
     r"The mixture was used in the next step without workup."),
    (re.compile(r"использовали непосредственно далее\.?"),
     r"used directly in the next step."),
    (re.compile(r"Добавили порошок (.+?) до pH ([\d–\-.]+), отфильтровали суспензию, упарили фильтрат\."),
     r"\1 powder was added until pH \2, the suspension was filtered, and the filtrate was evaporated."),
    (re.compile(r"довели pH до ([\d–\-.]+) насыщенным раствором (.+?)\."),
     r"the pH was adjusted to \1 with a saturated solution of \2."),
    (re.compile(r"Довели pH до ([\d–\-.]+) раствором (.+?)\."),
     r"The pH was adjusted to \1 with \2."),
    (re.compile(r"Добавили (.+?)\.(?=\s|$)"), r"\1 was added."),
    (re.compile(r"^По некоторым стадиям остались записи.*$"),
     "[For some steps, synthesis records exist only at the scheme level; the rest is by analogy; no exact amounts and yields.]"),
    (re.compile(r"оставлено без изменения"), "left unchanged"),
    (re.compile(r"^Колонка C18, (.+?)\.?$"), r"C18 column chromatography, \1."),
    (re.compile(r"светло-жёлтое твёрдое вещество"), "a light yellow solid"),
    (re.compile(r"светло-жёлтое масло"), "a light yellow oil"),
    (re.compile(r"по аналогичной методике"), "by an analogous procedure"),
    (re.compile(r"режим аналогичной реакции"), "conditions analogous to that reaction"),
    (re.compile(r"^Количества, выход и аналитика не указаны\.?$"), "Amounts, yield and analytical data are not specified."),
    (re.compile(r"выход и аналитика не указаны"), "yield and analytical data are not specified"),
    (re.compile(r"^Получено\s+"), "Obtained "),
    # выходы
    (re.compile(r"Получено (.+?) \(([^,]+), ([\d.,]+)%\), (.+?)\."),
     r"Obtained \1 (\2, \3%) as \4."),
    (re.compile(r"Получено (.+?) \(([^,]+), ([\d.,]+)%\)\."),
     r"Obtained \1 (\2, \3%)."),
    (re.compile(r"Получено (.+?) сырого продукта, (.+?); использовали непосредственно далее\."),
     r"Obtained \1 of crude product as \2; used directly in the next step."),
    (re.compile(r"Сырой продукт (.+?) \(([^,]+), ([\d.,]+)%\), (.+?)\."),
     r"Crude product \1 (\2, \3%) as \4."),
    (re.compile(r"Чистый продукт (.+?)\.?$"), r"Pure product \1."),
    # вещества
    (re.compile(r"белое твёрдое вещество"), "a white solid"),
    (re.compile(r"жёлтое твёрдое вещество"), "a yellow solid"),
    (re.compile(r"коричневое твёрдое вещество"), "a brown solid"),
    (re.compile(r"бледно-жёлтое масло"), "a pale yellow oil"),
    (re.compile(r"светло-жёлтое масло"), "a light yellow oil"),
    (re.compile(r"жёлтое масло"), "a yellow oil"),
    (re.compile(r"коричневое масло"), "a brown oil"),
    (re.compile(r"бесцветное масло"), "a colorless oil"),
    (re.compile(r"бесцветная жидкость"), "a colorless liquid"),
    (re.compile(r"белый порошок"), "a white powder"),
    # аналитика
    (re.compile(r"¹H ЯМР:?\s*\((\d+) МГц, (.+?)\)"), r"1H NMR (\1 MHz, \2)"),
    (re.compile(r"ЯМР:?\s*\((\d+) МГц, (.+?)\)"), r"NMR (\1 MHz, \2)"),
    (re.compile(r"\(МС соответствующей бороновой кислоты\)"), "(MS of the corresponding boronic acid)"),
    (re.compile(r"LC-MS\(ESI\+\): m/z (.+?) \((M\+H)\+"),
     r"LC-MS (ESI+): m/z \1 (\2)+"),
    (re.compile(r"\((M\+H)\s*\+ ?\)"), r"(\1)+"),
]

# автосортировка: специфичные (длинные) рамки раньше фрагментов
PHRASE_RULES.sort(key=lambda pair: len(pair[0].pattern), reverse=True)

_CYRILLIC_RE = re.compile(r"[а-яёА-ЯЁ]")


# --------------------------------------------------------------------- проходы

def _units_pass(s: str) -> str:
    for rx, repl in _UNIT_RULES:
        s = rx.sub(repl, s)
    return s


def _token_lookup(matched: str) -> str:
    """Значение токена без учёта регистра («Упарили» -> «concentrated»)."""
    if matched in CHEM_TOKENS:
        return CHEM_TOKENS[matched]
    low = matched.lower()
    if low in CHEM_TOKENS:
        return CHEM_TOKENS[low]
    # Ё/Е-варианты
    alt = low.replace("ё", "е")
    return CHEM_TOKENS.get(alt, matched)


def _token_pass(s: str) -> str:
    # 1) длинные номенклатурные токены — где угодно
    s = _CHEM_EMBEDDED_RX.sub(lambda m: _token_lookup(m.group(0)), s)
    # 2) короткие — только отдельными словами
    s = _CHEM_SHORT_RX.sub(lambda m: _token_lookup(m.group(1)), s)
    # 3) склеенные суффиксы перед уже переведённой частью: «-илtrifluoro...»
    s = re.sub(r"(?<=[\-(\[\s])[илн]{2}(?=[A-Za-z])", lambda m: CHEM_TOKENS.get(m.group(0), m.group(0)), s)
    # 4) осиротевшие падежные окончания у латинских основ: «carboxylateа» -> «carboxylate»
    s = re.sub(r"(?<=[a-zA-Z])[а-яё]{1,3}\b", "", s)
    return s


def _fix_name_endings(s: str) -> str:
    """pyridin (конец строки/скобки) -> pyridine."""
    for stem in _E_ENDINGS:
        s = re.sub(rf"{re.escape(stem)}(?=[).,;: ]|$)", stem + "e", s)
    return s


def translate_line(line: str) -> str:
    """Одна строка -> EN: фразовые правила, затем единицы, затем токены."""
    s = line.strip()
    for rx, repl in PHRASE_RULES:
        s = rx.sub(repl, s)
    s = _units_pass(s)
    s = _token_pass(s)
    s = _fix_name_endings(s)
    # пунктуационные фиксы: двойные точки, пропущенные «for» перед временем
    s = re.sub(r"\.\.+$", ".", s)
    s = re.sub(r"([°C\d])\s+(\d+)\s+h\s+under\b", r"\1 for \2 h under", s)
    s = re.sub(r"(\d)\s+Obtained\b", r"\1. Obtained", s)
    # предложение может начинаться со строчной (после середины строки) — поднимем букву
    if s and s[0].islower():
        s = s[0].upper() + s[1:]
    return s


def translate_chem_name(name: str) -> str:
    """Русское химическое название -> английское (токенный проход)."""
    s = _token_pass(name.strip())
    s = _fix_name_endings(s)
    return s


def translate_text(text: str) -> tuple[str, list[str]]:
    """Абзац -> (перевод, список непереведённых фраз с кириллицей)."""
    out_lines = []
    problems = []
    for line in (text or "").split("\n"):
        if not line.strip():
            out_lines.append(line)
            continue
        tr = translate_line(line)
        if _CYRILLIC_RE.search(tr):
            problems.append(line.strip())
        out_lines.append(tr)
    return "\n".join(out_lines), problems
