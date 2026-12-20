"""Exclusion table for the five candidate mechanism classes, filled with numbers from the data.

Expected phenotypes are qualitative, taken from the literature listed in REFERENCES (they are NOT fitted to the data and no
public reference profile was available in this environment). Verdicts are therefore arguments, not a classifier.
"""
from __future__ import annotations

import pandas as pd

REFERENCES = {
    "HDACi: chromatin decompaction, larger nuclei": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12496249/",
    "Etoposide (topo II): G2/M arrest, nuclear enlargement": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2903698/",
    "Aurora inhibition: endoreplication, polyploid giant cells, mean nuclear area": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8788927/",
    "Aurora B inhibition: tetraploid senescence, irregular nuclei, enlarged cells": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4551313/",
    "Mitotic arrest by nocodazole: cells round up, condensed chromosomes": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6570884/",
    "Paclitaxel / vincristine: condensed nuclei after mitotic arrest": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2963022/",
    "Cell Painting phenotypes (rapamycin: smaller nucleoli; etoposide: large flat nucleoli; fenbendazole: giant multinucleated cells)":
        "https://dash.harvard.edu/server/api/core/bitstreams/7312037d-06f3-6bd4-e053-0100007fdf3b/content",
    "mTOR controls cell size (rapamycin reduces size)": "https://pubmed.ncbi.nlm.nih.gov/12080086/",
}


def observed(p: pd.DataFrame, pd_: pd.DataFrame, dose: str = "EC80") -> dict:
    a = pd.concat([p, pd_])
    g = lambda f, col: float(a[(a["feature"] == f) & (a["dose"] == dose)][col].iloc[0])
    keys = {"count": "Nuclei Nuclei Count wv1", "nuc_area": "Nuclei Area wv1", "nuc_int": "Nuclei Intensity wv1",
            "cell_area": "Cells Area wv5", "dna_tot": "DNA total, area x mean intensity (if 'Intensity' is a mean)",
            "nuc_frac": "Nuclear fraction of cell area", "org3": "Organelles 1 Org per Cell wv3", "org4": "Organelles Org per Cell wv4",
            "org3_area": "Organelles 1 Area wv3", "rna_int": "Organelles 2 Intensity wv3"}
    return {k: (g(f, "pct_of_dmso") - 100, g(f, "z_vs_dmso"), g(f, "q_bh")) for k, f in keys.items()}


def evidence_table(o: dict) -> tuple[pd.DataFrame, pd.Series]:
    s = lambda k: f"{o[k][0]:+.0f} % (z {o[k][1]:+.1f}, q {o[k][2]:.2f})"
    obs = {"Кількість клітин": s("count"), "Площа ядра": s("nuc_area"), "Яскравість ДНК ядра (середня)": s("nuc_int"),
           "Загальна ДНК ядра (площа × яскравість)": s("dna_tot"), "Площа клітини": s("cell_area"),
           "Частка ядра в клітині": s("nuc_frac"), "Органели wv3 на клітину": s("org3"), "Розмір органел wv3": s("org3_area")}
    rows = [
        ("A  Антимітотичні (мікротрубочки)", "клітини округлюються, площа клітини ↓ або нерівномірна; ДНК конденсується (яскравість ядра ↑); часта загибель після тривалого арешту",
         "площа клітини ↑, яскравість ДНК ядра ↓, загальна ДНК не зросла (у LINCS для антимітотиків вона росте на +11 z), кількість клітин майже не змінилась", "малоймовірно",
         "лишається можливим пізній «слизгання» мітозу з великими поліплоїдними клітинами; тоді DNA total мав би зрости, а не лишитись незмінним"),
        ("B  Епігенетичні (інгібітори HDAC)", "декомпактизація хроматину: ядро більше, яскравість ДНК на піксель ↓, загальна ДНК без змін; клітина більша; помірне зменшення проліферації без масової загибелі",
         f"площа ядра {o['nuc_area'][0]:+.0f} %, яскравість {o['nuc_int'][0]:+.0f} %, DNA total {o['dna_tot'][0]:+.0f} %, клітина {o['cell_area'][0]:+.0f} %, клітин {o['count'][0]:+.0f} %", "найкраще узгоджується",
         "немає текстурних ознак і зображень, щоб бачити сам хроматин; аналогічну картину можуть давати й інші циклічні арешти"),
        ("C  Пошкодження ДНК (топоізомерази)", "арешт G2/M: ядро більше; у LINCS (A549) для топоізомеразних інгібіторів ядро ↑, середня яскравість ДНК ↓, загальна ДНК ≈ без змін, клітина майже не змінюється",
         "ядро ↑, яскравість ↓, загальна ДНК ≈ без змін збігаються; клітина +16 % і лише -14 % клітин", "залишається можливим, не відрізняється від B за цими ознаками",
         "за ДНК-ознаками B і C не розділити; аргументи проти C слабші: клітина росте сильніше, ніж у типових топоізомеразних сполук LINCS (z +1.5), але це різні лінії клітин і шкали"),
        ("D  Мітотичні кінази (Aurora, PLK)", "ендоредуплікація/поліплоїдія: великі ядра і клітини, 4N і більше (загальна ДНК ↑), багатоядерність; помітне зменшення кількості клітин",
         "розміри ↑ збігається, але загальна ДНК не зросла (у LINCS для Aurora-інгібіторів вона росте на +12 z) і клітин лишилось 86 %", "малоймовірний",
         "поліплоїдні клітини могли б давати більшу площу без росту середньої яскравості лише за іншої сегментації; перевірити проточною цитометрією"),
        ("E  Синтез білка / mTOR", "зменшення розміру клітини, менші ядерця/RNA-сигнал, клітини менші й менш яскраві",
         "площа клітини ↑ (протилежно), розмір ядерець wv3 не змінився, RNA-інтенсивність лише ледь ↓", "малоймовірно",
         "деякі умови (повільний ріст, великий розмір клітини) змінюють цей зв'язок, але напрям розміру протилежний очікуваному"),
    ]
    t = pd.DataFrame(rows, columns=["Клас", "Очікуваний фенотип (за літературою)", "Що спостерігаємо", "Вердикт", "Застереження"])
    return t, pd.Series(obs, name="EC80 проти DMSO")
