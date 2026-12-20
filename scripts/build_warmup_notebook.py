import nbformat as nbf
from pathlib import Path
nb = nbf.v4.new_notebook()
M = lambda s: nb.cells.append(nbf.v4.new_markdown_cell(s))
C = lambda s: nb.cells.append(nbf.v4.new_code_cell(s))

M("""# Warm-up: підготовка даних (кроки 1-6)
Мета: перетворити 52 лунки × 238 ознак на чисту таблицю, де видно, **які умови дають відтворюваний сигнал**. Це «ворота» для основної задачі.
Кожен крок закінчується перевіркою (PASS/FAIL). Логіка в `src/cellpaint/`.""")
BOOT = """# перевірка бібліотек: докачує лише те, чого бракує (потім можна запускати далі без перезапуску ядра)
import importlib.util, sys
_need = {"numpy": "numpy", "pandas": "pandas", "scipy": "scipy", "sklearn": "scikit-learn", "matplotlib": "matplotlib",
         "plotly": "plotly", "openpyxl": "openpyxl", "nbformat": "nbformat"}
_missing = [pkg for mod, pkg in _need.items() if importlib.util.find_spec(mod) is None]
if _missing:
    print("встановлюю:", _missing)
    get_ipython().run_line_magic("pip", "install -q " + " ".join(_missing))
    importlib.invalidate_caches()
else:
    print("усі потрібні бібліотеки є")"""
C(BOOT)
C("""import sys, warnings
from pathlib import Path
ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src")); warnings.filterwarnings("ignore")
for _m in [m for m in sys.modules if m.startswith("cellpaint")]: del sys.modules[_m]   # завжди беремо свіжий код з src/
import numpy as np, pandas as pd
from IPython.display import Image, display, HTML
pd.set_option("display.width", 220, "display.max_columns", 30, "display.float_format", "{:.3f}".format)
from cellpaint.data import load_main, CONDITION_ORDER, LETTER_OF
from cellpaint.pipeline import run_warmup
from cellpaint import warmup_plots as wp
from cellpaint.profiles import feature_effect_by_group
RAW = ROOT / "data" / "raw" / "main-task"; FIG = ROOT / "results" / "figures" / "warmup"; FIG.mkdir(parents=True, exist_ok=True)
plate = load_main(RAW / "CP_4T1summary_by_well_raw_data_main_task.csv", RAW / "CP_4T1_main_task_plate_map.xlsx")
w = run_warmup(plate)
print("\\n".join(w.checks))""")
M("""**Групи = літери рядків планшета**: B = DMSO; C/D/E = Piperine EC90/50/20; F/G/H = Cmpd 1; I/J/O = Cmpd 2; L/M/N = Cmpd 3.
> Примітка: у файлах рядка K немає, а Cmpd 2 EC20 підписано **O**. За даними лабораторії група «O» фізично і є **K** (порядок I=EC90, J=EC50, K=EC20). З файлів це перевірити неможливо; на числа не впливає. В таблицях лишаємо літеру з CSV («O»), фізична літера в `meta.row_physical`.""")
M("## Крок 1: кількість клітин")
C("""wp.counts_plot(w, FIG); display(Image(FIG / "w2_cell_counts.png"))
w.table[["letter","compound","dose","n_wells","mean_cells","cv_cells_pct","pct_dmso"]]""")
M("""**Що на графіку.** Стовпчик = середня кількість клітин у групі (4 лунки), колір = сполука (сірий DMSO, синій Piperine, жовтий Cmpd 1, зелений Cmpd 2, рожевий Cmpd 3). Чорні крапки = окремі лунки (видно розкид). Пунктир = середнє DMSO (100 %). Число над групою = % від DMSO. Підпис осі: літера рядка планшета + умова. У таблиці: n_wells = число лунок, mean_cells = середнє, cv_cells_pct = CV у % (стандартне відхилення, поділене на середнє: розкид між лунками).""")
M("## Крок 2: відбір ознак (a: нульова дисперсія, b: CV у DMSO < 0.1 %, в: |r| > 0.95)")
C("""stages = wp.funnel(w, FIG); display(Image(FIG / "w1_feature_funnel.png")); print(stages)""")
M("""**Що на графіку.** Кожен рядок = крок фільтрації ознак, число праворуч = скільки ознак лишилось. а) ознаки з нульовою дисперсією, б) ознаки майже без розкиду в DMSO (CV < 0.1 %), в) дублікати: пари з |r| > 0.95, з кожної пари прибирається та ознака, що в середньому сильніше корелює з рештою. Лунки на цьому етапі не вилучаються.""")
M("## Крок 3: z-score відносно DMSO. Перевірка: у лунках DMSO середнє z ≈ 0")
C("""wp.dmso_check(w, FIG); display(Image(FIG / "w3_dmso_check.png"))""")
M("""**Що на графіку.** Ліва гістограма: усі значення z у 4 лунках DMSO (4 × 106 значень), їх розподіл має бути навколо 0. Права: середнє z кожної ознаки по лунках DMSO, воно має бути рівно 0, бо z рахується відносно середнього тих самих лунок (перевірка коректності нормалізації, а не результат).""")
M(r"""## Кроки 4-5: профіль умови і сила ефекту (формули з файлу завдання)

Для ознаки $i$ і лунки $w$: $z_{w,i}=(x_{w,i}-\mathrm{mean}_{DMSO,i})/\mathrm{sd}_{DMSO,i}$ (крок 3).

**Крок 4.** «Медіана z-score по чотирьох реплікатах для кожної ознаки»: $p_{g,i}=\operatorname{median}_{w\in g} z_{w,i}$.

**Крок 5.** «Корінь із середнього квадрата z-score профілю по всіх ознаках»:
$$\mathrm{effect\_strength}_g=\sqrt{\frac{1}{N}\sum_{i=1}^{N}p_{g,i}^{2}},\qquad N=%d\ \text{ознак}.$$

Внесок однієї ознаки: $e_{g,i}=\sqrt{p_{g,i}^2}=|p_{g,i}|$. Розділ «Профіль умови» каже «усереднений по реплікатах», а крок 4 каже «медіана»; рахуємо за кроком 4 (медіана) і для порівняння показуємо середнє (різниця невелика, див. таблицю).""" % 106)
C("""order = [c for c in CONDITION_ORDER if c != "DMSO"]
L = {c: LETTER_OF[c] for c in order}
r = feature_effect_by_group(w.Z, plate.meta, order)
med = r["median_z"].rename(columns=L); mean = r["mean_z"].rename(columns=L); ab = r["effect_abs_median_z"].rename(columns=L)
summ = pd.DataFrame({"condition": order,
    "effect_strength (median, крок 4-5)": np.sqrt((med**2).mean()).values,
    "effect_strength (mean replicates)": np.sqrt((mean**2).mean()).values,
    "mean |z| по ознаках": ab.mean().values, "max |z|": ab.max().values,
    "top ознака": [ab[l].idxmax() for l in med.columns]}, index=med.columns); summ.index.name = "літера"
assert np.allclose(summ.iloc[:,1].values, w.table.set_index("letter").loc[med.columns,"effect_strength"].values)
summ""")
M("### Ефект по кожній ознаці окремо для кожної літери (медіана z, крок 4)")
C("""display(med.round(2))
print("таблиці збережено в results/warmup_effect_per_feature_*.csv")""")
C("""wp.feature_heatmap(med, {c: c for c in med.columns}, FIG); display(Image(FIG / "w5_feature_by_letter.png"))
print("інтерактивна версія (наведення показує ознаку): results/figures/warmup/w5_feature_by_letter.html")
share = wp.top_contrib(ab, {c: c for c in ab.columns}, FIG); display(Image(FIG / "w6_top_feature_share.png"))""")
M("""**Що на графіках вище.**
1. *Теплокарта ознаки × літери:* рядок = одна з 106 ознак (відсортовано за максимальним |z|), стовпець = група (літера рядка), колір = медіана z по 4 лунках (червоний вище DMSO, синій нижче, шкала обрізана ±10). Наведення в HTML-версії показує назву ознаки.
2. *Частка Σz² від топ-5 ознак:* стовпчик = яку частку «сили ефекту» (сума квадратів z) несуть 5 найсильніших ознак групи. Висока частка означає, що ефект тримається на кількох ознаках.""")
M("""## Ефект по каналах (wv1-wv5): середнє по кожній групі
Канали: wv1 = DNA, wv2 = ER, wv3 = RNA, wv4 = AGP (актин, Гольджі, плазмалема), wv5 = Mito. Кожна ознака належить одному каналу (в дужках n = скільки ознак у каналі серед 106). Для кожної групи (літери) беремо медіани z з таблиці вище (крок 4) і усереднюємо по ознаках каналу трьома способами:
- **RMS z** = корінь із середнього p² (та сама формула, що effect_strength, але лише по ознаках цього каналу);
- **середнє |z|** = середня величина зсуву;
- **середнє z зі знаком** = напрям (вище/нижче DMSO); якщо ознаки йдуть у різні боки, знак зменшує середнє.""")
C("""from cellpaint.profiles import channel_by_group
from cellpaint.features import annotate_features
chan = channel_by_group(med, annotate_features(list(med.index))["channel"])
for k, d in chan.items(): chan[k] = d
# перевірка: RMS по каналах, зважений на n ознак, дає загальний effect_strength
n = annotate_features(list(med.index))["channel"].value_counts().sort_index().values
tot = np.sqrt((chan["rms_z"].values ** 2 * n[:, None]).sum(0) / n.sum())
assert np.allclose(tot, summ.iloc[:, 1].values), "канали не збігаються із загальним effect_strength"
print("PASS: RMS по каналах (зважений на кількість ознак) = загальний effect_strength")
display(chan["rms_z"].round(2))""")
C("""display(chan["mean_abs_z"].round(2)); display(chan["mean_signed_z"].round(2))
wp.channel_heatmaps(chan, FIG); display(Image(FIG / "w7_channel_by_letter.png"))""")
M("""**Що на графіку.** Три теплокарти, рядок = канал, стовпець = група (літера). Ліва: RMS z, середня: середнє |z| (обидві від 0, світліше = сильніший ефект), права: середнє z зі знаком (червоний = ознаки каналу в середньому вищі за DMSO, синій = нижчі). Число в клітинці = значення. Таблиці збережено в `results/warmup_channel_by_letter_*.csv`.""")
M("""## Яку таблицю брати для ознак: mean, median чи ABS, і де ознаки надійні
У нас три версії таблиці «ознака × літера»: **mean** (середнє z по 4 лунках), **median** (медіана, як у кроці 4 завдання), **abs** (|медіана z|, внесок ознаки в effect_strength). Для кожної ознаки в кожній групі додатково дивимось, чи реплікати узгоджені:
- `n_same_sign`: у скількох із 4 лунок знак такий самий, як у медіани (4 = усі лунки показують однаковий напрям);
- `snr` = |медіана| / розкид між 4 лунками;
- `gap_rel` = |mean − median| / |median|: велике, якщо одна лунка «тягне» середнє;
- **надійна ознака** = |медіана z| ≥ 3, усі 4 лунки одного знака, snr ≥ 2 і mean відрізняється від median менш ніж на 50 %.""")
C("""from cellpaint.reliability import feature_reliability, variant_comparison, dose_dependent_features
from cellpaint.data import COMPOUNDS
rel = feature_reliability(w.Z, plate.meta, order, LETTER_OF)
var = variant_comparison(rel)
rel.round(4).to_csv(ROOT / "results" / "warmup_feature_reliability.csv", index=False)
var.round(2)""")
M("""**Як читати таблицю.** Рядок = група. `spearman_|mean|_vs_|median|` = наскільки однаково mean і median ранжують ознаки (1 = ідентично); `top10_overlap` = частка спільних ознак у топ-10 за mean і за median; `sign_flips` = скільки ознак мають протилежні знаки mean і median (середнє тягне одна лунка); `outlier_driven_mean` = сильні ознаки, де mean сильно відрізняється від median; `strong_features` / `reliable_features` = скільки ознак сильні і скільки з них надійні; `4_of_4_same_sign` = скільки з 106 ознак мають однаковий знак у всіх 4 лунках.""")
C("""wp.reliability_figs(rel, FIG); display(Image(FIG / "w8_reliable_feature_counts.png"))""")
M("""**Що на графіку.** Для кожної групи три стовпчики: сірий = скільки з 106 ознак мають однаковий знак у всіх 4 лунках; жовтий = скільки ознак сильні (|медіана z| ≥ 3); зелений = скільки з них надійні за всіма критеріями. Чим більше зелений, тим більше ознак, на які можна спиратися.""")
C("""display(Image(FIG / "w9_relevant_features.png"))""")
M("""**Що на графіку.** Рядки = найрелевантніші ознаки (по 4 найсильніші надійні в кожній групі), стовпці = групи. Колір і число = медіана z (червоний вище DMSO, синій нижче, шкала обрізана ±15). **Жирне число** = надійно в цій групі, **сіре** = ознака тут ненадійна (лунки розходяться, один викид або слабкий ефект). Дозволяє порівняти силу кожної ознаки між групами C, D, E, F ... одразу.""")
C("""top5 = (rel[rel["reliable"]].sort_values(["letter","abs_median_z"], ascending=[True, False]).groupby("letter").head(5))
order_l = list(dict.fromkeys(rel["letter"]))
top5.assign(l=pd.Categorical(top5["letter"], order_l, ordered=True)).sort_values(["l","abs_median_z"], ascending=[True, False])[
    ["letter","condition","feature","median_z","mean_z","sd_rep","n_same_sign","snr"]].round(2)""")
M("""**Що в таблиці.** По 5 найсильніших надійних ознак кожної групи з медіаною, середнім, розкидом між лунками та числом лунок одного знака.""")
C("""display(Image(FIG / "w10_mean_vs_median.png"))""")
M("""**Що на графіку.** Кожна точка = ознака в одній групі (1272 = 106 × 12). Вісь x = медіана, вісь y = середнє; пунктир = діагональ, на якій вони збігаються. Зелені = надійні ознаки (майже завжди на діагоналі). Точки далеко від діагоналі або по інший бік від нуля = одна лунка спотворила середнє.""")
C("""dd = dose_dependent_features(rel, COMPOUNDS)
dd.to_csv(ROOT / "results" / "warmup_dose_dependent_features.csv", index=False)
print("ознак із зростанням |z| EC20 < EC50 < EC90 з однаковим знаком:"); print(dd.groupby("compound").size().to_string())
dd[dd["reliable_EC90"]].assign(a=lambda x: x["z_EC90"].abs()).sort_values("a", ascending=False).groupby("compound").head(4).drop(columns="a").round(1)""")
M("""**Що в таблиці.** Ознаки, у яких ефект із зростанням концентрації зростає за модулем і не змінює знака (EC20 → EC50 → EC90); показано по 4 найсильніші на сполуку, надійні на EC90. Це найпереконливіші кандидати на «ознаки дії сполуки».""")
M("""### Який варіант таблиці кращий і коли
| Варіант | Коли кращий | Коли гірший |
|---|---|---|
| **median z** (крок 4) | основний вибір: стійкий до однієї лунки-викиду, зберігає знак, збігається з формулою effect_strength | при 4 лунках медіана = середнє двох середніх значень, тому не бачить випадку, коли дві лунки розходяться |
| **mean z** | коли 4 лунки узгоджені (сильні групи C, F, I, J, L, M): тоді практично збігається з median і використовує всю інформацію | коли одна лунка екстремальна: середнє тягне до неї і навіть міняє знак (приклади в `warmup_feature_reliability.csv`, колонка `sign_flip_mean_vs_median`); у слабких EC20 групах |
| **abs (|медіана z|)** | коли порівнюємо силу ознак між групами/структурами, усереднюємо по ознаках, будуємо RMS і рейтинги, бо знаки не гасять один одного | коли важливий напрям (вище/нижче DMSO): знак втрачено, треба дивитись у median |

**Практичне правило:** рейтинг і порівняння сили робити по **abs**, напрям брати з **median**, а **mean** використовувати лише як перевірку: якщо mean і median розходяться (gap_rel > 50 % або різні знаки), ознаку не довіряти.""")
M("## Крок 6: відтворюваність та підсумкова таблиця (13 рядків)")
C("""wp.effect_repro(w, FIG); display(Image(FIG / "w4_effect_reproducibility.png"))
w.table[["letter","compound","dose","mean_cells","pct_dmso","effect_strength","reproducibility","signal","flag"]]""")
M("""**Що на графіках вище.** Ліворуч: стовпчик = effect_strength групи (корінь із середнього z² по 106 ознаках), колір = сполука. Праворуч: кожна точка = умова, вісь x = effect_strength, вісь y = відтворюваність (медіана 6 попарних кореляцій Пірсона між z-профілями 4 лунок). Колір = сполука, форма: коло EC20, квадрат EC50, трикутник EC90, літера біля точки = група. Червоний пунктир = поріг 0.8: вище нього умова дає відтворюваний сигнал.""")
M("""## Висновки для слайда
- Після відбору лишилось **106 ознак** з 238.
- Відтворюваний сигнал (r ≥ 0.8) у 8 з 12 умов; усі чотири EC20 його не мають (очікувано за завданням).
- Рядок DMSO використано для z-score, тому його відтворюваність у вибірці не інформативна (довідкова).
- Кілька ознак несуть велику частку Σz² (див. графік частки), тож ефект чутливий до нормалізації на 4 контрольних лунках.""")
nbf.write(nb, "notebooks/01_warmup.ipynb")
