# Cell Painting: профілювання фенотипу (Winter Omics Hackathon, Enamine)

Аналіз даних Cell Painting для чотирьох сполук на клітинах 4T1 (піперин, Cmpd 1-3) і бонусна сполука X на клітинах MDA-MB-231. Умова завдання: `docs/enamine_task.pdf`.

## Що зроблено
| Частина | Що в ній | Де дивитись |
|---|---|---|
| Warm-up | кроки 1-6 за умовою: кількість клітин, відбір ознак (238 → 106), z-score відносно DMSO, профіль умови, сила ефекту, відтворюваність. Таблиця з 13 умов. Жодну лунку не видалено | `notebooks/01_warmup.ipynb`, `results/warmup_conditions.csv` |
| Основне завдання | міра відмінності від контролю (сила ефекту, Махаланобіс, тести перестановок), залежність від дози, внесок каналів і структур, чи розрізняються сполуки, PCA і теплова карта | `notebooks/02_main.ipynb`, `results/profiles_main.csv` |
| Бонус | профіль X для трьох доз, контроль густини клітин, вибір класу механізму методом виключення з опорою на публічні дані LINCS | `notebooks/03_bonus.ipynb`, `results/bonus_profile_X.csv` |
| Звіт і пояснення | підсумок, обмеження, джерела; простий путівник по проєкту | `docs/report.md`, `docs/PROJECT_GUIDE.md` |
| Презентація | 5 анімованих слайдів на білому тлі з режимом показу; графіки з `results/`. Відкрити `Presentation/index.html`, перебудувати `python Presentation/build/build.py` | `Presentation/`, `docs/SPEECH_SCRIPT.md` |

Головні висновки й застереження (коротко): 8 з 12 умов відтворювані, усі EC20 ні; Cmpd 3 має немонотонну залежність від дози; лунку правильно відносять до сполуки в 75 % випадків, але це здебільшого впізнавання рядка планшета; для дози, якої модель не бачила, точність 15 % (випадково 20 %), тобто профіль однієї дози не переноситься на іншу; у бонусі класи A, D і E виключені, а B (інгібітори HDAC) і C (топоізомерази) за 19 ознаками повністю не розділяються. Кожна умова лежить в одному рядку планшета, тому ефект сполуки й положення змішані. Подробиці: `docs/report.md`.

## Дивитись результати (запускати нічого не треба)
Усі три ноутбуки вже виконані: кожна клітинка має збережений результат, таблиці й графіки видно прямо в браузері на GitHub. Просто відкрийте посилання:

| Ноутбук | Що всередині |
|---|---|
| [`notebooks/01_warmup.ipynb`](notebooks/01_warmup.ipynb) | Warm-up: кількість клітин, відбір ознак, z-score, профіль умови, відтворюваність |
| [`notebooks/02_main.ipynb`](notebooks/02_main.ipynb) | Основне завдання: доза-ефект, канали й структури, чи розрізняються сполуки |
| [`notebooks/03_bonus.ipynb`](notebooks/03_bonus.ipynb) | Бонусне завдання: сполука X на клітинах MDA-MB-231, вибір класу механізму дії |

Готові таблиці лежать у [`results/`](results/) (CSV, JSON), графіки в [`results/figures/`](results/figures/), звіт у [`docs/report.md`](docs/report.md).

## Запуск через Python (за бажанням)
Потрібно лише якщо хочете самі перерахувати результати. Перевірено на Python 3.12.10 (Windows), потрібен Python 3.11 або новіший.

**Вхідні дані не входять до репозиторію.** Папка `data/raw/` тут порожня (є лише структура тек). Щоб запустити скрипти, ноутбуки й перевірку (`pytest`), спершу додайте туди дані від організаторів із такими іменами:
- `data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv` і `CP_4T1_main_task_plate_map.xlsx`;
- `data/raw/bonus-task/CP_MDA_MB_231_summary_by_well_bonus_task.csv` і `CP-MDA-MB_231_plate_map.xlsx`.

Без цих файлів нічого не перерахується, але готові ноутбуки й таблиці `results/` можна переглядати й так, дані для цього не потрібні.

```bash
pip install -r requirements.txt   # або requirements.lock.txt: там точні версії, з якими все перевірено

python scripts/run_all.py                # усе одним запуском: таблиці, графіки й тести (близько 2 хвилин)
```

Або покроково:

```bash
python scripts/run_warmup.py            # warm-up -> results/warmup_*.csv, z_*.csv
python scripts/run_warmup_effect.py     # ефект по ознаках і каналах -> results/warmup_*
python scripts/run_feature_reliability.py
python scripts/run_main.py              # main problem -> results/profiles_main.csv, main_*.csv, figures/
python scripts/run_bonus.py             # бонус -> results/bonus_*, figures/bonus/

pytest -q                               # автотести
```
Ноутбуки викликають той самий код. Щоб запустити їх самому, відкрийте `notebooks/01_warmup`, `02_main`, `03_bonus` і виберіть Run All (першою клітинкою доставляються бібліотеки, яких бракує).

Необов'язково (перевірка бонусу на публічних даних, потрібен інтернет, ~58 МБ у `data/external/`, тека в `.gitignore`):
```bash
python scripts/run_bonus_reference.py     # завантаження LINCS
python scripts/run_bonus_classifier.py    # малий класифікатор на LINCS (CPU)
python scripts/run_piperine_vs_poster.py  # порівняння піперину з постером Enamine
```

## Структура
```
data/raw/            сюди кладуться вхідні CSV і карти планшетів (самі файли не в репозиторії)
src/cellpaint/       код: завантаження, відбір ознак, пайплайн, статистика, графіки, бонус
scripts/             запуск етапів (run_*.py) і збірка ноутбуків (build_*.py)
notebooks/           01_warmup, 02_main, 03_bonus
results/             таблиці (CSV/JSON); results/figures/ графіки
docs/                умова, звіт, путівник, сценарій доповіді
Presentation/        анімована презентація (index.html) і скрипт збірки
tests/               автотести пайплайна
```

## Важливі рішення
- z-score = (x - середнє DMSO) / sd DMSO (ddof=1), як у завданні. Варіанти з іншою нормалізацією: `results/main_sensitivity_*.csv`.
- Фільтр дублікатів (|r| > 0,95) прибирає з пари ту ознаку, що сильніше корелює з рештою: лишається 106 ознак.
- У файлах немає рядка K, а Cmpd 2 EC20 позначено літерою O. Беремо O = фізичний рядок K (запис у `PHYSICAL_ROW`, `src/cellpaint/data.py`); числа від цього не змінюються.
- Відтворюваність: випадкові числа зафіксовано (`SEED` у `src/cellpaint/analysis.py`). На чистому середовищі (Python 3.10, Linux) `scripts/run_all.py` і три ноутбуки (Run All) виконуються без помилок і дають ті самі таблиці `results/` з точністю до округлення. Стиль коду перевіряє `ruff check src scripts tests` (налаштування в `ruff.toml`).
- Піперин використано як літературний референс, а не підтверджений позитивний контроль.
