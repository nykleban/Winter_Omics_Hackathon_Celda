# Winter Omics Hackathon · Enamine · Cell Painting → Mechanism of Action

**Майстер-документ дослідження.** Усе, що потрібно знати перед написанням коду: постановка, дані з точними шляхами, пайплайн, метрики, стан справ у літературі, реалістичні очікування і план дій з оригінальною стратегією.

Останнє оновлення: 2026-12-17.

---

## Зміст

1. [Постановка задачі та чому вона складна](#1-постановка)
2. [Реалістичні очікування: цифри, які задають планку](#2-планка)
3. [Дані: повний реєстр з шляхами](#3-дані)
4. [Пайплайн: від профілів до передбачення](#4-пайплайн)
5. [Корекція батч-ефектів](#5-батч)
6. [Метрики та протокол оцінки](#6-метрики)
7. [Біологія: що морфологія бачить і що ні](#7-біологія)
8. [Моделі та представлення](#8-моделі)
9. [Чим виграють змагання: уроки переможців](#9-уроки)
10. [Стратегія: що робимо ми](#10-стратегія)
11. [План ноутбуків](#11-ноутбуки)
12. [Відкриті питання та ризики](#12-ризики)

---

<a name="1-постановка"></a>
## 1. Постановка задачі та чому вона складна

Формулювання кейсу: за даними cell painting assay визначити, як клітини реагують на хімічний подразник, і передбачити механізм дії невідомої молекули.

### 1.1 Що таке Cell Painting

Протокол фіксує морфологічний відбиток клітини після обробки сполукою. Канонічна версія ([Bray et al. 2016, *Nature Protocols*](https://doi.org/10.1038/nprot.2016.105)): шість флуоресцентних барвників, знятих у п'яти каналах, що підсвічують вісім клітинних компонентів, і приблизно 1 500 морфологічних ознак на клітину.

Точна відповідність канал → барвник → компартмент ([Cimini et al. 2023, *Nature Protocols*](https://doi.org/10.1038/s41596-023-00840-9)):

| Канал | Барвник | Що видно |
|---|---|---|
| DNA | Hoechst 33342 | ядро |
| ER | Concanavalin A / Alexa 488 | ендоплазматичний ретикулум |
| RNA | SYTO 14 | ядерця і цитоплазматична РНК |
| AGP | Phalloidin/Alexa 568 + WGA/Alexa 555 | F-актин, Гольджі, плазматична мембрана |
| Mito | MitoTracker Deep Red | мітохондрії |

Первісна ідея ([Gustafsdottir et al. 2013, *PLoS ONE*](https://doi.org/10.1371/journal.pone.0080999)): у пілотному скринінгу біоактивних сполук профілі кластеризувалися за анотованою білковою мішенню, **хоча самі мішені не фарбуються**. Це і є базова передумова всього кейсу.

### 1.2 Правильна постановка: retrieval, а не класифікація

Задача формулюється не як «навчити класифікатор на N класів», а як **пошук у еталонній базі**: профіль невідомої молекули порівнюється з профілями анотованих сполук, і механізм приписується за найближчими сусідами. Саме так її ставить консорціум JUMP: щоб невелика серія сполук у окремому типі клітин могла передбачити механізм дії запитом до наявної бази, без паралельного скринінгу повної референсної бібліотеки.

Чому класифікація погано працює: механізмів тисячі, анотації неповні й мультилейбльні, а «невідома молекула» за визначенням може мати механізм, якого немає у словнику класів. Тому правильна система має вміти сказати не лише «ось MoA», а й «це щось нове» і «це просто цитотоксичність».

### 1.3 Чотири причини, чому це складно

1. **Батч-ефекти домінують над біологією.** Технічна варіація між плашками, партіями, мікроскопами і лабораторіями зазвичай більша за різницю між механізмами.
2. **Більшість сполук нічого не роблять.** У повному наборі JUMP фенотипно активними виявилися лише **15,2 % зі 112 462 сполук** (FDR < 0,10).
3. **Цитотоксичність маскує механізм.** У високих концентраціях спрацьовує «цитотоксичний сплеск», який активує одразу кілька стресових відповідей замість однієї мішені.
4. **Різні механізми сходяться на однаковому фенотипі.** Нижчерозташовані і стресові відповіді роблять класи нерозрізнюваними, і це задокументовано (розділ 7).

### 1.4 Дизайн експерименту, закладений у дані

Протокол ([Bray et al. 2016](https://doi.org/10.1038/nprot.2016.105), вільний текст [PMC5223290](https://pmc.ncbi.nlm.nih.gov/articles/PMC5223290/)) прописує дизайн, і більшість публічних наборів йому слідують. Знати це треба, бо саме звідси випливає, чому оцінка має виглядати так, як у розділі 6.

| Параметр | Рекомендація протоколу |
|---|---|
| Біологічні репліки | **щонайменше чотири**, автори брали п'ять і більше; при меншій кількості якість помітно падає |
| Негативні контролі | **близько 30 лунок DMSO на 384-лункову плашку** |
| Розкладка | репліки і контролі **розкидані по плашці, не по краях** |
| Позиція реплік | **не класти репліку в ту саму позицію лунки на кожній плашці** |
| Плашки-репліки | **рознесені по різних партіях обробки** |
| Зйомка | за замовчуванням **дев'ять сайтів у сітці 3×3 при 20×**, краї лунки не знімаються, один мікроскоп на весь експеримент |
| Час обробки | сполуки 24 або 48 год; **у обмеженому тестуванні 48 год дали більшу частку сполук, відрізнюваних від контролю**. RNAi 96 год, надекспресія 72 год |
| Конфлюентність | приблизно **80 % на момент фіксації** |
| Нормалізація | по плашці, медіана і MAD **з референсних клітин**: DMSO для хімічних скринінгів, необроблені для RNAi і надекспресії. **Ознаки з нульовим MAD хоча б на одній плашці викидаються** |
| QC зображень | виключати розфокусовані і насичені; типовий максимум інтенсивності тримати біля **32 000 на 16-бітній шкалі** |

Два рядки тут безпосередньо пояснюють наш протокол оцінки: вимога не ставити репліку в ту саму позицію лунки і вимога рознести плашки-репліки по партіях існують саме тому, що інакше позиція і партія стають ярликом, за яким модель вгадує відповідь. Ми це міряємо у 5.4 і блокуємо через `pos_diffby` у 6.3.

**Заявлені самими авторами обмеження:**

- частина біології **просто не дає помітного морфологічного фенотипу** за обраних барвників, типу клітин чи таймпойнта; автори радять ортогональні аналізи. Явного списку «цей клас невидимий» вони не дають
- барвники підібрані так, щоб ловити широкий діапазон ефектів, а не один шлях, і **відмінності можуть проявитися навіть тоді, коли барвники не націлені на збурений шлях**. Це і є підстава сподіватися на передбачення механізму
- **RNAi непридатний**: через off-target ефекти реагенти проти того самого гена рідко схожі між собою більше, ніж реагенти проти різних генів. Автори перейшли на надекспресію; CRISPR на момент написання широко не тестувався
- **округлі клітини і ті, що нашаровуються, несуть менше інформації**; неадгезивні лінії гірше підходять. Частина протестованих ліній, серед них SW480 і DLD-1, не пройшла критеріїв
- аналітичні проблеми, названі прямо: висока розмірність, перенавчання, хибні кореляції, множинні порівняння
- **поєднання окремо проведених експериментів складне**, і протоколу контролю посіву, росту і батч-ефектів на той момент не існувало. Саме цю прогалину потім закрили роботи з розділу 5


---

<a name="2-планка"></a>
## 2. Реалістичні очікування: цифри, які задають планку

Це найважливіший розділ. Без нього легко або здатися, побачивши 10 % точності, або повірити у власні 95 %, які насправді є витоком батчу.

### 2.1 На повному JUMP ретривал слабкий

З препринту [JUMP Cell Painting chemical dataset](https://doi.org/10.1101/2023.03.23.534023): найближчий сусід поділяє MoA у **21,2 %** випадків проти **1,3 %** при перемішаних мітках, тобто приблизно 16-кратне збагачення. Сигнал реальний, але слабкий.

З бенчмарку PhenoAIR ([arXiv 2609.36406](https://arxiv.org/abs/2609.36406)), побудованого на cpg0016 з мітками Drug Repurposing Hub, **26 класів MoA**, kNN з K=5:

| Метод | Top-1, % | Any-match, % |
|---|---|---|
| Випадково | 3,5 | 12,3 |
| kNN на CellProfiler-профілях | **9,5** | 23,5 |
| kNN на CellCLIP-ембедингах | 14,0 | 26,5 |
| **kNN на ECFP (лише структура!)** | **23,0** | 41,0 |
| LLM лише по структурі (GPT-5.1) | 43,5 | 59,0 |
| PhenoAIR (агентний, з калібруванням) | 62,6 | 74,6 |

**Висновок, який визначає нашу стратегію: морфологія сама по собі програє хімічному фінгерпринту.** Хто будує тільки на зображеннях, програє тому, хто додав ECFP.

### 2.2 На малих наборах цифри високі, але набори насичені

BBBC021, **103 пари сполука-концентрація, 38 сполук, 12 класів MoA**, протокол 1-NN:

| Метод | NSC | NSCB |
|---|---|---|
| Factor analysis + means ([Ljosa 2013](https://doi.org/10.1177/1087057113503553)) | 94 % | 77 % |
| Means | 83 % | – |
| KS-статистика | 83 % | – |
| TVN ([Ando 2017](https://doi.org/10.1101/161422)) | 96 % | **95 %** |
| UMM Discovery, unsupervised ([Bioinformatics 2021](https://academic.oup.com/bioinformatics/article/37/23/4548/6317826)) | 97,09 % | – |
| WS-DINO ([arXiv 2209.07819](https://arxiv.org/abs/2209.07819)) | 98 % | 96 % |

Падіння factor analysis з 94 % до 77 % при переході NSC → NSCB - це 17 пунктів, які були чистим витоком батчу. TVN падає лише на 1 пункт. **Це найчистіша демонстрація у літературі, що NSC занадто легкий, а NSCB - чесна метрика.**

### 2.3 На середніх наборах з багатьма класами точність низька

- **BBBC022** (1 600 біоактивних, U2OS, багато класів): відбір ознак підняв точність MoA з **17,66 % до 20,19 %**. Не 90 %, а 20 %.
- **10 класів інгібіторів кіназ** ([Dee et al. 2024, *iScience*](https://doi.org/10.1016/j.isci.2024.110511)): найкраща модель, тримодальний fusion, дає **69,79 % accuracy / 70,56 % macro-F1**.
- **1 008 сполук, 83 MoA, 15 репортерних ліній** (Cox et al. 2020, [*Sci Rep*](https://doi.org/10.1038/s41598-020-69354-8)): **20 MoA розрізняються у найкращій одній лінії, 41 - у всіх разом**. Тобто приблизно 24 % класів в одній лінії і 49 % у панелі з 15 ліній. Це найчистіша опублікована відповідь на питання «скільки механізмів взагалі роздільні».
- Крос-модальний retrieval Recall@1 на 2 115 невидимих сполуках: приблизно **1 %** (CellCLIP).

### 2.4 Класичні ознаки досі конкурентні

[MorphoHELM](https://arxiv.org/abs/2605.15383) (Microsoft, бенчмарк на cpg0016 і BBBC036, тестує кожну задачу на кількох рівнях батч-ефекту): **жодна наявна модель не перевершує класичні комп'ютерно-зорові підходи в усіх налаштуваннях.**

[JUMP-lite](https://arxiv.org/html/2608.07632v1) (базові лінії, середній бал):

| Представлення | Бал |
|---|---|
| MorphEM | 0,944 |
| **CellProfiler** | **0,936** |
| DINOv2 | 0,721 |
| SubCell | 0,715 |
| OpenPhenom | 0,688 |
| Cell Count | 0,402 |
| ViT з випадковими вагами | 0,252 |

CellProfiler відстає від найкращої глибинної моделі менш ніж на один пункт і випереджає DINOv2 на 21 пункт. **Baseline на класичних ознаках - не формальність, а серйозний конкурент.**

Водночас пропускна здатність: глибинні моделі **218–379 зображень/хв** проти **1,3 зображень/хв** для класичного Cellpose + cp_measure, тобто приблизно у 200 разів швидше. Вузьке місце - витяг ознак, а не моделювання.

---

<a name="3-дані"></a>
## 3. Дані: повний реєстр з шляхами

### 3.1 Головне правило

**Ніколи не торкайтеся сирих зображень.** cpg0016 - це 358,4 ТБ. Зображення cpg0004 - 65,7 ТБ. Повний RxRx3 - 83 ТБ. Навіть один zip плашки BBBC021 важить близько 750 МБ, а їх 55.

Усе, що потрібно, існує у вигляді попередньо порахованих профілів розміром у десятки мегабайт.

### 3.2 Cell Painting Gallery

Парасолькова публікація: [Weisbart et al. 2024, *Nature Methods* 21(10):1775–1777](https://doi.org/10.1038/s41592-024-02399-z), препринт [arXiv 2402.02203](https://arxiv.org/pdf/2402.02203).

| Поле | Значення |
|---|---|
| Реєстр | https://registry.opendata.aws/cellpainting-gallery/ |
| Бакет | `s3://cellpainting-gallery/`, регіон us-east-1 |
| Ліцензія | **CC0 1.0 Universal** |
| Документація | https://broadinstitute.github.io/cellpainting-gallery/ |
| Структура папок | https://github.com/broadinstitute/cellpainting-gallery/blob/main/folder_structure.md |
| Повний індекс | https://broadinstitute.github.io/cellpainting-gallery/complete_datasets.html |

Структура: `<project>/<source>/` з підпапками `images/`, `workspace/`, `workspace_dl/`.
- профілі CellProfiler у gzip CSV: `workspace/profiles/<batch>/<plate>/<plate>.csv.gz` і `<plate>_normalized.csv.gz`
- parquet-профілі: `workspace/profiles_assembled/<subset>/<version>/<variant>.parquet`
- глибинні ембединги: `workspace_dl/profiles/<model>/<batch>/<plate>/<plate>.parquet`

Команди:
```bash
aws s3 ls --no-sign-request s3://cellpainting-gallery/cpg0000-jump-pilot/
aws s3 cp --recursive s3://cellpainting-gallery/cpg0000-jump-pilot/ . --no-sign-request --dryrun
```

### 3.3 Реєстр акцесій з розмірами

| Акцесія | Вміст | Розмір |
|---|---|---|
| cpg0000-jump-pilot | CPJUMP1: 300+ сполук і 160+ генів, A549 і U2OS, два таймпойнти | 12,3 ТБ |
| cpg0001-cellpainting-protocol | 300+ сполук, U2OS, варіанти протоколу | 40,3 ТБ |
| cpg0002-jump-scope | 90 сполук (JUMP-MOA) на різних мікроскопах | 16,7 ТБ |
| cpg0003-rosetta | Гени + сполуки, Cell Painting **плюс L1000** | 8,5 ГБ |
| **cpg0004-lincs** | **1 571 сполука × 6 доз, A549** | 65,7 ТБ |
| cpg0005-gerry-bioactivity | 30 споріднених сполук × 6 доз, U2OS | 356 ГБ |
| cpg0010-caie-drugresponse | = джерело BBBC021, MCF-7, 113 сполук × 8 конц. | 239,2 ГБ |
| cpg0011-lipocyteprofiler | Ліпоцити, метаболічні стани | 1,2 ТБ |
| **cpg0012-wawer** | **30 000 сполук, U2OS** (Bray 2017) | 10,7 ТБ |
| cpg0015-heterogeneity | 2 200+ сполук, 200+ генів, U2OS | 204 ГБ |
| **cpg0016-jump** | **116 000+ сполук, 15 000+ генів, U2OS, 8+ млн зображень** | 358,4 ТБ |
| cpg0017-rohban-pathways | 323 надекспресовані гени (= BBBC037) | 321 ГБ |
| cpg0018-singh-seedseq | 315 послідовностей shRNA | 247,1 ГБ |
| cpg0019-moshkov-deepprofiler | 8,3 млн одиночних клітин для representation learning | 522 ГБ |
| cpg0021-periscope | 20 000 пулованих нокаутів, A549/HeLa | 56,0 ТБ |
| cpg0022-cmqtl | 297 ліній iPSC | 3,7 ТБ |
| cpg0026-lacoste_haghighi | Локалізація білка при місенс-варіантах, HeLa | 11 ТБ |
| cpg0028-kelley-resistance | Бортезоміб-резистентні клони HCT116 | 4,1 ТБ |
| cpg0029-chroma-pilot | Альтернативні барвники | 1,5 ТБ |
| cpg0030-gustafsdottir | = BBBC022, U2OS, 1 600 біоактивних | 234 ГБ |
| cpg0031-caicedo-cmvip | Надекспресія ORF, 596 алелів, A549 | 2,2 ТБ |
| cpg0034-arevalo-su-motive | Графовий набір ознак ген/сполука | 4,5 ГБ |
| **cpg0036-EU-OS-bioactives** | **2 464 сполуки EU-OPENSCREEN, HepG2 + U2OS** | 3,5 ТБ |
| cpg0038-tegtmeyer-neuropainting | Різні типи клітин мозку | 2,0 ТБ |
| cpg0039-garcia-fossa | Live Cell Painting, Huh7 | 70 ГБ |
| cpg0046-microrna | 2 565 людських + 1 900 мишачих міміків miRNA, 5 ліній | ~10 ТБ |
| cpg0049-ipsc-diff | iPSC → ендодерма / панкреатичний прогенітор | 17,5 ТБ |

### 3.4 ⭐ Tier 1: завантажується і моделюється за годину

#### 3.4.1 LINCS consensus profiles (cpg0004) - найкраща стартова точка

Стаття: [Way et al. 2022, *Cell Systems* 13(11):911–923.e9](https://doi.org/10.1016/j.cels.2022.10.001) - 1 327 сполук Drug Repurposing Hub × шість доз у A549, профільовані **одночасно L1000 і Cell Painting**.

```bash
git clone https://github.com/broadinstitute/lincs-cell-painting.git
cd lincs-cell-painting
git lfs pull --include "consensus/2016_04_01_a549_48hr_batch1/*"
```

**Критично: це Git-LFS.** Zenodo-архів на 110,9 МБ містить лише LFS-покажчики, не дані.

Готові consensus-файли, один рядок на сполуку × дозу, база
`https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/consensus/2016_04_01_a549_48hr_batch1/`:

| Файл | Розмір |
|---|---|
| `..._consensus_modz.csv.gz` | 69,5 МБ |
| `..._consensus_median.csv.gz` | 58,9 МБ |
| `..._consensus_modz_dmso.csv.gz` | 69,4 МБ |
| **`..._consensus_median_dmso.csv.gz`** | 58,8 МБ |

Чотири файли = {median, MODZ} × {z-score по плашці, z-score по DMSO}. Дефолт: `modz_dmso`.

Обробка: pycytominer, агрегація = медіана по лунці, нормалізація = `mad_robustize`, відбір ознак = `variance_threshold, correlation_threshold, drop_na_columns, drop_outliers`, сферизація по батчу, consensus = median або MODZ.

#### 3.4.2 ⭐ Файл міток MoA, без авторизації, CC0

```bash
curl -LO https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/metadata/moa/repurposing_info_external_moa_map_resolved.tsv
```
220 784 байт, **1 570 сполук**. Колонки: `broad_sample, broad_id, pert_iname, InChIKey14, moa, target, broad_date, clinical_phase, alternative_moa, alternative_target`. Поле `moa` мультилейбльне, розділене вертикальною рискою.

Це канонічна карта MoA і для LINCS, і для JUMP-MOA. Сам Drug Repurposing Hub ([Corsello et al. 2017, *Nature Medicine*](https://doi.org/10.1038/nm.4306), https://clue.io/repurposing) вимагає логіну і **дозволяє лише некомерційне використання**, тож користуємося цим дзеркалом.

#### 3.4.3 BBBC021 - еталонний набір для оцінки

https://bbbc.broadinstitute.org/BBBC021
```bash
curl -LO https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_moa.csv
curl -LO https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_image.csv
curl -LO https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_compound.csv
```
MCF-7, 113 сполук × 8 концентрацій, 3 канали (DNA, F-актин, β-тубулін), 39 600 TIFF з 13 200 полів, 10 тижнів. Анотація: **103 пари сполука-концентрація з 38 сполук, 12 класів MoA**; лише 6 класів ідентифіковані візуально (actin disruptors, Aurora kinase, Eg5, microtubule destabilizers, microtubule stabilizers, epithelial), решта з літератури.

**⚠️ Ліцензія: зображення і ground truth - власність AstraZeneca.** Перевірити перед поданням на приз. Та сама вибірка у IDR як [idr0035](https://idr.openmicroscopy.org/study/idr0035/) під CC BY 4.0 і у Gallery як cpg0010.

Первинна стаття: [Caie et al. 2010, *Mol Cancer Ther*](https://doi.org/10.1158/1535-7163.MCT-09-1148). Набір зображень: [Ljosa et al. 2012](https://doi.org/10.1038/nmeth.2083).

#### 3.4.4 BBBC036 - у 15 разів більший MoA-набір

https://bbbc.broadinstitute.org/BBBC036 - U2OS, **1 553 сполуки з анотованим MoA**, 5 каналів.
```bash
curl -LO https://data.broadinstitute.org/bbbc/BBBC036/BBBC036_v1_DatasetGroundTruth.csv   # 132 КБ
```
Профілі: GigaDB http://gigadb.org/dataset/100351. Ліцензія CC BY 3.0. Це MoA-бенчмарк MorphoHELM, тож наші числа будуть прямо зіставні зі свіжою бенчмарк-статтею.

#### 3.4.5 JUMP-MOA - чистий контрольний набір

https://github.com/jump-cellpainting/JUMP-MOA (гілка `master`, не `main`)
```bash
curl -LO https://raw.githubusercontent.com/jump-cellpainting/JUMP-MOA/master/JUMP-MOA_compound_metadata.tsv
```
**90 сполук з 47 класів MoA на одній 384-лунковій плашці, 4 репліки кожна**, концентрація 3 мкМ, плюс 24 лунки DMSO. Репліки розкидані по позиціях, тож retrieval не сплутаний з позицією в плашці. Зйомка цих 90 сполук - cpg0002-jump-scope.

#### 3.4.6 EU-OPENSCREEN (cpg0036) - недооцінений ресурс

Стаття: [Wolff et al. 2025, *iScience* 28(5):112445](https://doi.org/10.1016/j.isci.2025.112445), препринт [bioRxiv 2024.08.27.609964](https://doi.org/10.1101/2024.08.27.609964).

Zenodo: https://zenodo.org/record/13309565, DOI [10.5281/zenodo.19347244](https://doi.org/10.5281/zenodo.19347244), версія 3.0.0, **CC BY 4.0**, усього 5,1 ГБ. Ключовий файл `Aggregated_Profiles.zip` - **1,3 ГБ**.

**2 464 біоактивні сполуки**, серед них 681 схвалений препарат і 385 хімічних зондів; **близько 96 % мають щонайменше одну анотовану мішень, медіана 6 мішеней**. Два типи клітин (Hep G2 основний, U-2 OS), **чотири центри зйомки**. Найкраще співвідношення ліцензія/розмір/анотація після LINCS.

### 3.5 Tier 2: стрімінг, не завантаження

#### 3.5.1 ⭐ JUMP cpg0016 через lazy parquet

Маніфест (перевірений):
`https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/manifests/profile_index.csv`, колонки `subset,url,etag`.

База: `https://cellpainting-gallery.s3.amazonaws.com/cpg0016-jump-assembled/source_all/workspace/profiles/jump-profiling-recipe_2024_a917fa7/`

| subset | шлях |
|---|---|
| **compound** | `COMPOUND/profiles_var_mad_int_featselect_harmony/profiles_var_mad_int_featselect_harmony.parquet` |
| orf | `ORF/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony/...parquet` |
| crispr | `CRISPR/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony_PCA_corrected/...parquet` |
| compound_interpretable | `COMPOUND/profiles_var_mad_int_featselect_harmony/profiles_var_mad_int.parquet` |

Версії `_interpretable` - до корекції батчів і в рази більші. Беремо `_harmony`.

```python
import polars as pl
idx = pl.read_csv("https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/manifests/profile_index.csv")
url = idx.filter(pl.col("subset") == "compound")["url"][0]
lf = pl.scan_parquet(url)
print(lf.select(pl.len()).collect().item())
```

Новіший маніфест у JSON: `https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.11.0/manifests/profile_index.json`.

Метадані, база `https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/metadata/`: `compound.csv.gz` (8,6 МБ, **115 797 рядків**, колонки `Metadata_JCP2022, Metadata_InChIKey, Metadata_InChI, Metadata_SMILES`), `well.csv.gz`, `plate.csv.gz`, `crispr.csv.gz`, `orf.csv.gz`, `microscope_config.csv`. Ліцензія CC0.

**⚠️ У метаданих cpg0016 немає колонки MoA.** Треба join за InChIKey до карти Repurposing (3.4.2) або запит до ChEMBL.

Альтернативні готові профілі з методів JUMP-статті:
```
https://cellpainting-gallery.s3.amazonaws.com/cpg0042-chandrasekaran-jump/source_all/workspace/profiles_assembled/compound_no_source7/v1.0/profiles_var_mad_int_featselect_harmony.parquet
https://cellpainting-gallery.s3.amazonaws.com/cpg0042-chandrasekaran-jump/source_all/workspace/profiles_assembled/compound_DL_EFNET/v1.0/profiles_dropna_var_mad_int_featselect_harmony.parquet
```

#### 3.5.2 ⭐⭐ JUMP-lite - найкращий компроміс, якщо треба зображення

[arXiv 2608.07632](https://arxiv.org/html/2608.07632v1), код https://github.com/afermg/JUMP_lite, Zenodo https://zenodo.org/records/21779243.

**Приблизно 116 ГБ, у тисячу разів менше за оригінальні 115 ТБ.** v1.0: 6 джерел JUMP, 30 партій, 551 плашка, 163 776 лунок, 24 356 ідентичностей збурень, 655 101 сайт зображення, 5 каналів, 2 530 688 масок Cellpose, **29 142 курованих рядки анотацій RefChemDB для 1 526 збурень**, 16 варіантів ембедингів.

Варіанти зображень: lossless Zstd 4,8 ТБ, JPEG XL HQ 237,7 ГБ, **MQ 92,0 ГБ, D20 16,2 ГБ**. Втрата якості від стиснення: −1,2 % (HQ), −6,5 % (MQ), −19,3 % (d20).

Шляхи: корінь `s3://cellpainting-gallery/cpg0016-jump/source_all/`, індекс сайтів `.../workspace/publication_data/2026_jump_lite/metadata/v1.0/jump_lite_site_index.parquet`.

#### 3.5.3 RxRx3-core з Hugging Face

https://huggingface.co/datasets/recursionpharma/rxrx3-core - 222 601 зображення, 1 674 сполуки у 8 концентраціях, 736 нокаутів, HUVEC, 6 каналів, приблизно 18–23 ГБ. **Містить готові ембединги OpenPhenom, MAE-L/8 і MAE-G/8.** Стаття: [arXiv 2503.20158](https://arxiv.org/abs/2503.20158), LMRL Workshop @ ICLR 2025. **⚠️ Ліцензія Recursion, некомерційна.**

```python
from datasets import load_dataset
ds = load_dataset("recursionpharma/rxrx3-core")
```

### 3.6 Tier 3: не намагатися за 48 годин

Сирі зображення cpg0016 (358 ТБ), cpg0004 (65,7 ТБ), повний RxRx3 (83 ТБ), cpg0001 (40 ТБ), cpg0021 periscope (56 ТБ), повне відтворення MorphoHELM.

### 3.7 Джерела анотацій мішеней і механізмів

- **Drug Repurposing Hub** - канонічне джерело; дзеркало у 3.4.2
- **ChEMBL** - у цій сесії доступний MCP-інструмент `get_mechanism`, прямий шлях збагатити список InChIKey механізмами
- **RefChemDB** - використаний у JUMP-lite, 29 142 рядки для 1 526 збурень
- Для гено-генних зв'язків: Reactome, CORUM, HuMAP, SIGNOR, StringDB
- **JUMP-Target** https://github.com/jump-cellpainting/JUMP-Target - 301 сполука, з них 46 контролів, 5 мкМ; **має колонку `target_list`, а не `moa`**. Версія Target-2 використана у продакшені JUMP

### 3.8 Пов'язані ресурси

- **PERISCOPE** - [Ramezani et al. 2025, *Nature Methods* 22(3):621–633](https://doi.org/10.1038/s41592-024-02537-7): нокаути понад 20 000 генів у понад 30 млн клітин. Карта для запиту «який нокаут гена схожий на мою сполуку».
- **Rosetta** - [Haghighi et al. 2022, *Nature Methods* 19(12):1550–1557](https://doi.org/10.1038/s41592-022-01667-0): чотири парні набори L1000 + Cell Painting, понад 28 000 збурень. Дані: https://broad.io/rosetta/
- **Bray 2017** - [*GigaScience* 6(12), giw014](https://doi.org/10.1093/gigascience/giw014): 919 265 полів зору, 30 616 сполук, U2OS. Профілі: [GigaDB 10.5524/100351](https://doi.org/10.5524/100351)

---

<a name="4-пайплайн"></a>
## 4. Пайплайн: від профілів до передбачення

Канонічний стек: **CellProfiler (або cp_measure) → CytoTable → pycytominer → корекція батчів → copairs mAP + 1-NN з NSCB**.

### 4.1 Інструменти

| Інструмент | Посилання | Призначення |
|---|---|---|
| CellProfiler 4 | [Stirling et al. 2021, *BMC Bioinformatics* 22:433](https://doi.org/10.1186/s12859-021-04344-9) | витяг ознак |
| **pycytominer** | [Serrano et al. 2025, *Nature Methods* 22(4):677–680](https://doi.org/10.1038/s41592-025-02611-8), https://github.com/cytomining/pycytominer | нормалізація, агрегація, відбір ознак |
| **copairs** | [Kalinin et al. 2025, *Nature Communications* 16:5181](https://doi.org/10.1038/s41467-025-60306-2), https://github.com/cytomining/copairs | оцінка через mAP |
| cp_measure | [arXiv 2507.01163](https://arxiv.org/abs/2507.01163), https://github.com/afermg/cp_measure, `pip install "cp-measure[numba]"` | ознаки CellProfiler як Python API |
| CytoTable | https://github.com/cytomining/CytoTable, `pip install cytotable` | CellProfiler → parquet |
| DeepProfiler | https://github.com/cytomining/DeepProfiler | Cell Painting CNN (EfficientNet-B0) |
| profiling-recipe | https://github.com/cytomining/profiling-recipe | канонічний YAML-конфіг пайплайна |
| jump-profiling-recipe | https://github.com/broadinstitute/jump-profiling-recipe | саме те, чим оброблено JUMP |
| Distributed-CellProfiler | https://github.com/DistributedScience/Distributed-CellProfiler | CellProfiler на AWS |
| profiling handbook | https://cytomining.github.io/profiling-handbook/ | повна інструкція |
| **JUMP Hub** | https://broadinstitute.github.io/jump_hub/ | робочі ноутбуки |


### 4.1.1 Довідники і навчальні ресурси

- ⭐ **[Guide to Cell Painting for Biologists](https://ciminilab.github.io/GuideToCellPainting/)** - добірка від Cimini Lab (Broad Institute), впорядкована за питаннями, а не за темами. Десять розділів: що таке Cell Painting, що він вміє, модифікації аналізу, власний аналіз зображень, побудова профілів з витягнутих ознак, дослідження біології у профілях, розуміння ознак, пошук опублікованих даних, pooled Cell Painting, де шукати допомоги. Найдетальніша частина - аналіз зображень. Їхні власні поради: починати з протокольної статті; якщо немає кількісного біо-імиджингового бекграунду, спершу прочитати Bioimaging Guide; брати **продакшен-пайплайни JUMP як стандартну відправну точку**; робити QC і корекцію освітлення частиною робочого процесу; нормалізувати ознаки до побудови профілів; судити про якість профілю за метриками сили, узгодженості й відмінності; **припиняти тюнінг пайплайна, коли він достатньо добрий**, замість нескінченної оптимізації
- **Image Based Profiling Handbook** - https://cytomining.github.io/profiling-handbook/
- **forum.image.sc** - форум спільноти; туди ж радить звертатися довідник Cimini Lab
- **COBA** - відеоматеріали, https://www.youtube.com/c/COBACenterforOpenBioimageAnalysis/videos

Ноутбуки JUMP Hub, з яких варто починати:
- [11_retrieve_profiles](https://broadinstitute.github.io/jump_hub/howto/notebooks/11_retrieve_profiles.html)
- [12_add_metadata](https://broadinstitute.github.io/jump_hub/howto/notebooks/12_add_metadata.html)
- [13_calculate_activity](https://broadinstitute.github.io/jump_hub/howto/notebooks/13_calculate_activity.html)
- [15_explore_distance_clusters](https://broadinstitute.github.io/jump_hub/howto/notebooks/15_explore_distance_clusters.html)

### 4.2 Простір ознак

Угода про іменування: `<Compartment>_<MeasurementClass>_<...>`, компартменти `Cells`, `Cytoplasm`, `Nuclei`. Класи вимірювань: `AreaShape`, `Intensity`, `Texture`, `Granularity`, `Correlation` (Manders, RWC, Costes, Pearson, Overlap), `RadialDistribution`, `Neighbors`, `ObjectSkeleton`.

Кількість ознак: Bray 2016 каже приблизно 1 500; методи Arevalo 2024 кажуть, що профілі JUMP мають **4 762 ознаки**; CPJUMP1 - **5 792 ознаки на клітину**.

Параметри продакшен-пайплайна JUMP (`JUMP_analysis_v3.cppipe`, 611 рядків):
- `IdentifyPrimaryObjects` (ядра, на `CorrBlue`): діаметр **15–90 px**, declump за Shape, лінії поділу за Intensity, згладжування 10, пригнічення локальних максимумів ближче 8 px
- `IdentifySecondaryObjects` (клітини): Watershed-Image на каналі **RNA**, розширення на 10 px, регуляризація 0,05
- `MeasureGranularity`: субдискретизація 0,5, радіус структурного елемента 10, діапазон спектра 16
- `MeasureTexture`: **256 рівнів сірого**, масштаби **3, 5, 10**
- `MeasureObjectIntensityDistribution`: максимальний момент Церніке 9

Готові пайплайни: https://github.com/broadinstitute/imaging-platform-pipelines (папки `JUMP_production`, `bbbc021_mcf7_20x_imagexpress`, `cellpainting_u2os_20x_imagexpress`).

#### 4.2.1 Офіційний перелік ознак протоколу, і чому йому не можна довіряти як схемі

Супровідні файли Bray 2016 живуть у репозиторії [carpenterlab/2016_bray_natprot](https://github.com/carpenterlab/2016_bray_natprot). Перевірено, що всі чотири віддаються через `raw.githubusercontent.com` (через `github.com` проксі може блокувати):

| Файл | Розмір | Що це |
|---|---|---|
| [`cellprofiler_feature_listing.pdf`](https://raw.githubusercontent.com/carpenterlab/2016_bray_natprot/master/supplementary_files/cellprofiler_feature_listing.pdf) | 141 КБ, 51 сторінка | перелік усіх ознак, на який посилається текст протоколу |
| [`cell_painting_pipelines.zip`](https://raw.githubusercontent.com/carpenterlab/2016_bray_natprot/master/supplementary_files/cell_painting_pipelines.zip) | 16 КБ | три пайплайни: корекція освітлення, QC, витяг ознак |
| [`illumination_correction_images.zip`](https://raw.githubusercontent.com/carpenterlab/2016_bray_natprot/master/supplementary_files/illumination_correction_images.zip) | 6,9 МБ | приклади зображень корекції освітлення для U2OS |
| [`ImageXpress_CellPainting_plate_acqusition_settings.zip`](https://raw.githubusercontent.com/carpenterlab/2016_bray_natprot/master/supplementary_files/ImageXpress_CellPainting_plate_acqusition_settings.zip) | 3,4 КБ | налаштування зйомки ImageXpress (орфографія `acqusition` у назві саме така) |

**⚠️ Пайплайни з цього архіву зроблено під CellProfiler 2.1.1 і вони застарілі.** Для будь-якої роботи з сучасними даними беріть продакшен-пайплайни JUMP (`JUMP_analysis_v3.cppipe`), параметри яких наведено вище.

**Що показав розбір самого PDF.** Його заголовок заявляє **1474 ознаки** з компартментів cell body, nuclear і cytoplasmic. Розбір дає рівно 1474 рядки, але серед них лише **1272 унікальні назви**: **202 рядки повністю дублюють сусідній рядок**, і всі дублі припадають на канал з назвою `DNA`. Рядок `RNA` у всьому файлі не трапляється **жодного разу**, тоді як `DNA` трапляється 490 разів, а канали представлені лише чотирма іменами: DNA, ER, Mito, AGP.

Дублікати йдуть сусідніми парами всередині кожного сімейства ознак, тобто у п'ятипозиційному блоці каналів п'ята позиція надрукована як `DNA` замість `RNA`. Найімовірніше пояснення: **ознаки RNA-каналу у цьому PDF підписані міткою DNA**. Це інтерпретація, а не встановлений факт, але структура дублів іншого прочитання майже не лишає.

Розподіл за 1272 унікальними назвами:

| Категорія | Ознак | Частка |
|---|---|---|
| Texture | 504 | 39,6 % |
| Granularity | 192 | 15,1 % |
| Intensity | 180 | 14,2 % |
| AreaShape | 144 | 11,3 % |
| RadialDistribution | 144 | 11,3 % |
| Location | 54 | 4,2 % |
| Correlation | 27 | 2,1 % |
| Neighbors | 21 | 1,7 % |
| Parent / Children | 3 / 3 | 0,2 % / 0,2 % |

За компартментами: Cells 431, Nuclei 424, Cytoplasm 417. Texture, Granularity, Intensity, AreaShape, RadialDistribution, Location і Correlation розподілені між трьома компартментами порівну; Neighbors є лише у Cells (14) і Nuclei (7).

**Практичний висновок: не використовуйте цей PDF як авторитетну схему ознак.** Беріть назви колонок з тих parquet-файлів, які реально завантажили, і звіряйте кількість каналів самостійно. Та сама обережність стосується будь-якого довідника ознак: у JUMP їх 4 762, у CPJUMP1 - 5 792 на клітину, тобто простір ознак змінювався від версії до версії пайплайна.

**Неперевірені посилання з того ж переліку:** набір сирих зображень RNAi-експерименту в U2OS BBBC025 (`bbbc.broadinstitute.org/BBBC025`, стара адреса `www.broadinstitute.org/bbbc/BBBC025/`) і CSV профілів по лунках (`pubs.broadinstitute.org/bray_natprot_2016/suppl/online/profiles.zip`). Обидва хости ця мережа не пропускає, тож статус їх невідомий; перевірте зі свого браузера.


### 4.3 pycytominer API

П'ять основних функцій: `aggregate`, `annotate`, `normalize`, `feature_select`, `consensus`.

`normalize(...)`: методи `["standardize", "robustize", "mad_robustize", "spherize", "inverse_normal"]`; `spherize_method` за замовчуванням `"ZCA-cor"`; `inverse_normal_method ∈ {"quantile","blom","tukey","van_der_waerden","hazen"}`. Параметр `samples=` приймає рядок запиту pandas, наприклад `samples="Metadata_broad_sample == 'DMSO'"` - **саме так робиться нормалізація по DMSO**.

`Spherize`: методи `["PCA", "ZCA", "PCA-cor", "ZCA-cor"]`, `epsilon=1e-6`, `center=True` (обов'язковий для `-cor` варіантів).

`feature_select(...)`: операції `["variance_threshold","frequency_threshold","correlation_threshold","drop_na_columns","blocklist","drop_outliers","noise_removal"]`; дефолти `na_cutoff=0.05`, `corr_threshold=0.9`, `corr_method="pearson"`, `outlier_cutoff=500.0`, `min_variance=1e-6`.

Блок-лист (55 ознак): https://raw.githubusercontent.com/cytomining/pycytominer/main/pycytominer/data/blocklist_features.txt - це `Nuclei_Correlation_Manders_*` і `Nuclei_Correlation_RWC_*` для всіх 20 пар каналів плюс `Nuclei_Granularity_14/15/16_<channel>`.

Дефолти profiling-recipe, що кодують best practice:
```yaml
compartments: [cells, cytoplasm, nuclei]
aggregate:  {plate_column: Metadata_Plate, well_column: Metadata_Well, method: median, fields: all}
normalize:  {method: mad_robustize, features: infer, mad_robustize_fudge_factor: 0, image_features: true}
normalize_negcon: {...той самий блок, але по негативних контролях}
feature_select: {level: batch, operations: [variance_threshold, correlation_threshold, drop_na_columns, blocklist]}
```

### 4.4 Впорядкований рецепт

**Етап A - завантаження**
1. `cytotable.convert(...)` → parquet, якщо стартуємо з виходу CellProfiler
2. `pycytominer.cyto_utils.load_profiles(path)`
3. Альтернатива без CellProfiler: сегментація Cellpose → `cp_measure` на масивах (images, masks)

**Етап B - одиночні клітини → лунки**
4. `aggregate(profiles, strata=["Metadata_Plate","Metadata_Well"], features="infer", operation="median")`
5. `annotate(profiles, platemap=..., join_on=["Metadata_well_position","Metadata_Well"])`, сюди ж join міток MoA

**Етап C - нормалізація, по плашці, на контролях**
6. Фільтр варіації: викинути ознаки з `|MAD/median| < 1e-3`, пораховано **по плашці лише на контрольних лунках**
7. `normalize(profiles, samples="Metadata_control_type == 'negcon'", method="mad_robustize", mad_robustize_fudge_factor=0)`; паралельно другий трек із `samples="all"`
8. Опційно, ранговий inverse normal transform: `normalize(..., method="inverse_normal", inverse_normal_method="blom")`

**Етап D - відбір ознак**
9. `feature_select(..., operation=["variance_threshold","correlation_threshold","drop_na_columns","blocklist"], corr_threshold=0.9, na_cutoff=0.05)` на **рівні батчу**, не плашки
10. Перевірка: 4 762 сирих ознаки зазвичай падають до кількох сотень або приблизно 1 500

**Етап E - корекція батчів** (розділ 5)

**Етап F - оцінити дані до моделювання** (розділ 6)

**Етап G - передбачення MoA**
- `consensus(profiles, replicate_columns=[...], operation="median")` → один профіль на обробку
- для невідомої молекули: той самий пайплайн → фільтр фенотипної активності → ретривал найближчих сусідів → **збагачення з odds ratio і p-value Фішера, а не голий top-1**

### 4.5 Точна 4-крокова baseline-рецептура Arevalo

Дослівно з методів [Arevalo et al. 2024](https://doi.org/10.1038/s41467-024-50613-5), стартуючи з 4 762 ознак CellProfiler:

1. **Фільтр варіації.** Абсолютний коефіцієнт варіації `C_var = |σ̃ / X̃|`, де `X̃ = median(X)`, `σ̃ = median(|Xᵢ − X̃|)`. Пораховано по плашці лише на контролях. Викинути ознаки з `C_var < 1e-3`.
2. **MAD-нормалізація.** По плашці, `X̃` і `σ̃` з контрольних лунок, потім `X̂ᵢ = (Xᵢ − X̃) / σ̃` для всіх лунок.
3. **Ранговий inverse normal transform.** `Yᵢ = Φ⁻¹((rᵢ − c)/(N − 2c + 1))`, `c = 3/8` за Бломом.
4. **Відбір ознак.** `correlation_threshold`: для пар з кореляцією понад 0,9 викинути ту ознаку, що має більшу сумарну кореляцію з усіма іншими.

---

<a name="5-батч"></a>
## 5. Корекція батч-ефектів

**Це коштує більше, ніж вибір моделі.** Moshkov et al.: сферизація дає приблизно **50 % середнього покращення downstream-результату**. Картка OpenPhenom прямо вимагає PCA-CenterScale або TVN.

### 5.1 Бенчмарк

[Arevalo et al. 2024, *Nature Communications* 15:6516](https://doi.org/10.1038/s41467-024-50613-5) - десять методів з scRNA-seq на JUMP, п'ять сценаріїв зростаючої складності.

Методи: лінійні (**Combat**, **Sphering**), нейронні (**scVI**, **DESC**), сумішеві (**Harmony**), MNN-сімейство (**MNN**, **fastMNN**, **Scanorama**, **Seurat-CCA**, **Seurat-RPCA**).

**Вердикт: Harmony і Seurat RPCA стабільно входять у топ-3 у всіх сценаріях і при цьому обчислювально дешеві.** Seurat CCA дав найкращий результат у найважчому сценарії, але не масштабується: оцінка авторів - 17 днів на повний JUMP. Seurat RPCA і fastMNN існують лише в R.

Важливі застереження:
- **Sphering і DESC працювали гірше за некоректований baseline** у сценарії з різними мікроскопами
- MNN і Combat майже не відрізнялися від baseline у сценаріях 2–4
- **Найсильніший конфаундер - тип мікроскопа**, не лабораторія
- Усі методи, крім sphering, потребують міток батчу; **sphering потребує лише негативних контролів**; DESC додатково потребує біологічних міток
- fastMNN, MNN, Scanorama і Harmony треба переганяти на всьому наборі при надходженні нових даних

У самій JUMP-статті **Harmony зменшив батч-ефект у 3,5 раза** для ознак CellProfiler. Корекція розкладки плашки не знадобилась, регресія щільності клітин не допомогла.

### 5.2 Метрики корекції

Чотири метрики видалення батчу і шість збереження біології, усі в пакеті `scib`, кожна нормалізована у [0,1], підсумковий бал = **0,4 × batch + 0,6 × bio**:
- Silhouette Label і Silhouette Batch
- Graph connectivity
- LISI batch і LISI label
- kBET
- Leiden ARI і Leiden NMI
- mAP як біо-метрика, у двох варіантах: `mAP nonrep` і `mAP control`

### 5.3 TVN

[Ando et al. 2017](https://doi.org/10.1101/161422) - процедура:
1. PCA на ембедингах **лише негативних контролів**, без зниження розмірності
2. Нормалізація кожної осі PCA до нульового середнього і одиничної дисперсії
3. **CORAL**: вирівняти коваріацію негативних контролів кожного батчу до коваріації всього експерименту, застосувати те саме перетворення до оброблених лунок
4. Застосувати і до контролів, і до оброблених

Відстані: **косинусна для класифікації, евклідова для дозової відповіді.**

Результат: TVN 96 % NSC і 95 % NSCB проти 94 % / 77 % у factor analysis.

### 5.4 Ефекти позиції в лунці - кількісно

З [Kalinin et al. 2025](https://doi.org/10.1038/s41467-025-60306-2), набір Cell Health, метрика «percent retrieved»:

| Умова | Глобальна стандартизація | MAD robustize по плашці |
|---|---|---|
| Інша позиція **і** інша плашка | 28 % | **55 %** |
| Та сама позиція в лунці | 46 % | **88 %** |
| Та сама плашка | 44 % | 51 % |

**88 % проти 55 % - це і є ефект позиції, який MAD-нормалізація не прибирає.** Якщо репліки ділять позицію в лунці, ваша метрика ретривалу завищена. Треба блокувати це через `pos_diffby` на `Metadata_Well`.

### 5.5 Невикористана ідея, яку Arevalo сам позначає

Усі сценарії використовували **одну мітку батчу**, хоча ієрархія насправді `well → plate → batch → source/microscope`. Автори пишуть: корекція на кількох рівнях, наприклад через **ітеративне злиття**, де дані спершу вирівнюються по плашках, потім по партіях і так далі, потенційно могла б покращити результати. **Це нереалізована в літературі ідея, доступна за 48 годин.**

---

<a name="6-метрики"></a>
## 6. Метрики та протокол оцінки

### 6.1 Чому випадковий спліт - це самообман

Три підтвердження, які можна цитувати:
1. **Ando 2017**: перехід NSC → NSCB збив factor analysis з 94 % до 77 % лише через заборону збігів у тій самій партії
2. **Kalinin 2025**: репліки з тією самою позицією в лунці дають 88 % проти 55 % для інших позицій і плашок при ідентичній обробці
3. **Arevalo 2024**: непрямий підхід може не виявити батч-ефектів, коли експериментальні коваріати, як-от ID плашки, корелюють з мітками downstream-задачі

Pycytominer-стаття навмисне будує **три holdout-и**: ціла плашка, ціла обробка, окремі лунки, і звітує окремо. Holdout по обробці виявився значно важчим.

**Наш протокол: leave-one-compound-out як мінімум, leave-one-plate-out і leave-one-batch-out як стрес-тести, плюс модель на перемішаних ознаках як нульова база.**

### 6.2 NSC і NSCB

- **NSC** (not-same-compound): найближчий сусід не може бути тією самою сполукою
- **NSCB** (not-same-compound-or-batch): не може бути ні тією самою сполукою, ні будь-якою сполукою з тієї ж партії або тижня

Для багатоцентрових даних JUMP аналоги - **NSB** (not-same-batch) і **NSS** (not-same-source).

### 6.3 mAP через copairs

Три задачі з [Kalinin et al. 2025](https://doi.org/10.1038/s41467-025-60306-2):
- **Фенотипна активність**: чи знаходить збурення власні репліки на тлі негативних контролів. Потрібно мінімум дві репліки
- **Фенотипна узгодженість**: чи знаходять одне одного збурення зі спільною анотацією, наприклад тим самим MoA
- **Фенотипна відмінність**: репліки проти всіх інших активних збурень

AP: взяти одну репліку як запит, ранжувати решту за спаданням схожості (дефолт - косинусна), бінаризувати, порахувати Precision@k і Recall@k, усереднити precision по рангах з позитивами. Значущість: односторонній перестановочний тест плюс FDR Бенжаміні-Хохберга. **«Percent retrieved» - відсоток зразків, чий mAP має скориговане p < 0,05.**

API:
```python
from copairs.map import average_precision, mean_average_precision

ap = average_precision(
    meta, feats,
    pos_sameby=["Metadata_broad_sample"],
    pos_diffby=["Metadata_Plate", "Metadata_Well"],   # так реалізується NSCB-блокування
    neg_sameby=[],
    neg_diffby=["Metadata_broad_sample"],
    distance="cosine",
)
res = mean_average_precision(ap, sameby=["Metadata_broad_sample"], null_size=10000, threshold=0.05)
```

Для MoA: `pos_sameby=["Metadata_moa"]`, `pos_diffby=["Metadata_broad_sample","Metadata_Batch"]` - це NSCB, виражений як метрика ретривалу, і сучасна форма того самого тесту.

### 6.4 Опорні числа для порівняння

| Набір | Метрика | Значення |
|---|---|---|
| cpg0004, 1 327 сполук, A549 | фенотипно активні | **34 %** |
| cpg0004 | мішені фенотипно узгоджені | 32 % |
| cpg0016 ORF, 15 136 ORF | активні | 56 % |
| cpg0016 ORF | комплекси CORUM узгоджені | **лише 4 %** |
| Cell Health CRISPR | активність по лініях | 31–70 %, середнє 49 % |
| Cell Health | гайди на той самий ген узгоджені | 54–92 % |

Важливий висновок з симуляцій: **усі методи не досягають 20 % recall, коли збурено лише кілька ознак**. Звідси пряма рекомендація статті: робити зниження розмірності і відбір ознак **до** оцінки профілів. Косинусна відстань перемогла Пірсона і евклідову.

### 6.5 Старі метрики, які досі звітують

- **Percent replicating**: частка лунок, чия кореляція з ідентично обробленою лункою в **іншій позиції плашки** перевищує 95-й перцентиль нульового розподілу з приблизно 10 000 випадкових незбіжних пар лунок. Односторонній.
- **Percent matching**: те саме, але для різних обробок, які вважаються такими, що діють на ту саму біологію. Для плашки JUMP-MOA односторонній (>95-го), для JUMP-Target двосторонній. Випадкове очікування **5 % і 10 %** відповідно.
- **Enrichment** через `cytominer_eval` (пакет застарілий): точний тест Фішера на порозі перцентиля топ-зв'язків, повертає odds ratio і p-value
- **Grit**: сила фенотипу вздовж двох осей, схожість до збурень тієї самої групи проти схожості до контролів

---

<a name="7-біологія"></a>
## 7. Біологія: що морфологія бачить і що ні

### 7.1 Класи, які читаються надійно

**Мікротрубочки - єдиний клас, з яким згодні всі.** [Akbarzadeh et al. 2022, *Cell Chemical Biology*](https://doi.org/10.1016/j.chembiol.2021.12.009): Cell Painting виявляє модулятори тубуліну у високопродуктивному режимі, включно з неанотованими класами з неспорідненими хемотипами; малі молекули, що зв'язують тубулін, **мають схожі відбитки CPA**. Контекст: зв'язування тубуліну - одна з найчастіших off-target активностей, і in vitro тести з тубуліном не відображають клітинного контексту.

Інші класи, що детектуються часто: ДНК-пошкоджувальні агенти, деполяризація мітохондріальної мембрани, інгібітори Na⁺-помпи плазматичної мембрани.

З [Lavrinenko et al. 2025, *PLoS ONE*](https://doi.org/10.1371/journal.pone.0334025) (196 сполук у HCT116, t-SNE + щільнісна кластеризація, 18 кластерів): добре окреслені кластери вийшли для **інгібіторів mTOR/PI3K, веретенних отрут і транскрипційних блокаторів CDK**.

### 7.2 Класи, які зливаються, з поясненням чому

- **DHODH.** [Schölermann et al. 2022, *ChemBioChem*](https://doi.org/10.1002/cbic.202200475): CPA відрізняє порушення піримідинового метаболізму від фолатного, але морфологічна сигнатура DHODH **спільна з інгібіторами комплексу III дихального ланцюга і з UMP-синтазою**. Це задокументована і механістично пояснена нерозрізнюваність.
- **«Мітохондріальний» - це не один клас.** [Rezaei Adariani et al. 2024, *J Med Chem*](https://doi.org/10.1021/acs.jmedchem.4c01183): CPA детектує мітохондріальний стрес з інтегрованою стресовою відповіддю; цей фенотип спільний для сполук, що б'ють по різних мішенях, і **не поділяється прямими інгібіторами електронно-транспортного ланцюга**.
- **Лізосомотропізм.** [Tandon et al. 2024, *RSC Med Chem*](https://doi.org/10.1039/d4md00107a): лише **35 %** сполук з відповідними фізико-хімічними властивостями (ліпофільність плюс основність) насправді дають лізосомотропний фенотип; аналіз парних молекул не знайшов ключової підструктури. Пояснюване ML виділило вищий logP, основність, молекулярну масу і **нижчу TPSA**.
- **Загальний результат HCT116**: більшість кластерів лише частково збігалися з класифікацією за мішенню; сполуки з різних класів MoA сходилися на схожих фенотипах. Сполуки, що впливають на реплікацію ДНК, мітоз або транскрипційний контроль, **розкидані по кількох кластерах**.

### 7.3 Критично: відповідь залежить від типу клітин

Найважливіший результат з [EU-OPENSCREEN препринту](https://doi.org/10.1101/2024.08.27.609964): у **Hep G2 сполуки з анотацією тубуліну кластеризуються з позитивним контролем нокодазолом і не виглядають переважно токсичними; у U-2 OS ті самі сполуки кластеризуються з токсичними і читаються як загальна цитотоксичність.**

Інші числа звідти: percent replication 84–94 %; токсичних сполук 3–7 %; низькоактивних **28 % у U-2 OS проти 61–72 % у Hep G2**; 78 % токсичних у Hep G2 також токсичні у U-2 OS; **лише приблизно 26 % порівнюваних сполук показали значущо підвищене парування між двома лініями**.

Підтвердження з іншого боку: [Caie et al. 2010](https://doi.org/10.1158/1535-7163.MCT-09-1148) встановлює, що різні ракові лінії дають різні сигнатури відповіді на препарат. І [Willis, Nyffeler, Harrill 2020, *SLAS Discovery*](https://doi.org/10.1177/2472555220928004): 14 фенотипних референсних хімікатів у концентраційній відповіді на **шести лініях** (U-2 OS, MCF7, HepG2, A549, HTB-9, ARPE-19) з ідентичною цитохімією; налаштування зйомки і сегментації треба переоптимізовувати під кожен тип клітин. **Ця панель з 14 хімікатів - правильний набір позитивних контролів.**

### 7.4 Цитотоксичність і nuisance-сполуки

**Головна стаття про цей конфаунд**: [Dahlin et al. 2023, *Nature Communications* 14:1364](https://doi.org/10.1038/s41467-023-36829-x) - Cell Painting плюс профілі здоров'я клітин для **218 прототипових цитотоксичних і nuisance-сполук у U-2 OS у концентраційній відповіді** (0,6–20 мкМ). Різноманітні механізми пошкодження дають біоактивні морфології: цитоскелетні отрути, генотоксини, неспецифічні електрофіли, редокс-активні сполуки. Показано, що менш якісні інгібітори лізин-ацетилтрансфераз і неспецифічні електрофіли **можна відрізнити** від селективніших аналогів.

Вікно концентрацій: [Nyffeler et al. 2023, *Toxicol Appl Pharmacol*](https://doi.org/10.1016/j.taap.2023.116513) на 1 201 хімікаті ToxCast - фенотип-змінні концентрації (PAC) **вищі за нижню межу потенції з таргетних панелей HTS, але нижчі за пороги цитотоксичності**. Cell Painting читає **субцитотоксичне вікно**.

Вибір порогу «чи сполука взагалі активна»: [Nyffeler et al. 2021, *SLAS Discovery*](https://doi.org/10.1177/2472555220950245) - систематичне порівняння стратегій hit-calling: підгонка кривих на рівні ознаки, категорії ознак і глобально; евклідова і **махаланобісова** відстані; власні ознаки; одноконцентраційна загальна магнітуда ефекту.

**Dark chemical matter**: [Pahl et al. 2024, *J Med Chem*](https://doi.org/10.1021/acs.jmedchem.4c00160) - DCM це сполуки, неактивні у **понад 100 різних аналізах**; морфологічне профілювання знайшло серед них біоактивні і підтвердило модулятори мікротрубочок, синтезу ДНК і піримідинового біосинтезу. Визначення DCM: [Wassermann et al. 2015, *Nature Chemical Biology*](https://doi.org/10.1038/nchembio.1936).

### 7.5 ⭐ Subprofile analysis - найкорисніша методична ідея

[Pahl et al. 2023, *Cell Chemical Biology* 30(7):839–853.e7](https://doi.org/10.1016/j.chembiol.2023.06.003) - **найбільш прямо застосовна методична стаття для цього кейсу.**

Ідея: визначити кластери MoA і витягти **субпрофілі кластера, що містять лише підмножину морфологічних ознак**, що дозволяє приписувати сполуки до наразі дванадцяти мішеней або механізмів. Мотивація: подібність за **повним** профілем провалюється через неповну анотацію біоактивності і невідомі активності референсних сполук.

Підтверджено двічі у подальшій хімії:
- [Aoyama et al. 2024, *Chem Eur J*](https://doi.org/10.1002/chem.202303027): субпрофільний аналіз показав клас псевдо-природних продуктів, збагачений модуляторами тубуліну, що підтвердили додаткові тести
- [Hoock et al. 2025, *ChemBioChem*](https://doi.org/10.1002/cbic.202500182): повні профілі сказали «різні», субпрофільний аналіз сказав «схожі морфології зберігаються», і біологія погодилася з субпрофілями

**Це наша головна методична ставка. Див. розділ 10.**

### 7.6 Межа роздільності - цифри для чесності

- Cell health виводиться лише помірно: відсоток мертвих клітин **R² = 0,62**, S-фаза 0,64, ДНК-пошкодження у G1 0,51, апоптоз 0,37 ([Way et al. 2021, *Mol Biol Cell*](https://doi.org/10.1091/mbc.E20-12-0784))
- Найкраща попередня робота з 10 класами ([bioRxiv 2022.10.04.510834](https://www.biorxiv.org/content/10.1101/2022.10.04.510834.full.pdf), 12 582 зображення для 231 сполуки) дає per-class F1: зображення EfficientNet від **0,48 (Aurora kinase)** до 0,98 (protein synthesis і retinoid receptor agonist); лише структура від 0,08 (JAK) до 1,00 (retinoid receptor agonist); **комбінована глобальна модель від 0,68 (ATPase) до 1,00**, macro-F1 **0,92**, приріст від fusion **+0,11 F1**
- **Дві модальності провалюються на різних класах.** Aurora kinase - найважчий клас для зображень, а структура ідеально бере retinoid receptor agonists. Саме тому fusion виграє
- Ніхто не опублікував остаточного списку «цей клас невидимий»

### 7.7 Мультимодальність: числа, якими аргументувати

| Робота | Результат |
|---|---|
| [Moshkov et al. 2023, *Nat Commun* 14:1967](https://doi.org/10.1038/s41467-023-37570-1) | 16 170 сполук × 270 аналізів = 585 439 зчитувань. Кожна окрема модальність передбачає активність лише для **6–10 % аналізів**; разом - **21 % з високою точністю**, тобто у 2–3 рази вищий успіх. При нижчій планці покриття зростає з **37 % (лише структура) до 64 %** |
| [Seal et al. 2023, *J Cheminform* 15:56](https://doi.org/10.1186/s13321-023-00723-x) | Злиття, зважене **схожістю до тренувальних даних**: 79/177 аналізів при AUC>0,70 проти 65/177 лише структурних і 50/177 лише Cell Painting, тобто **+20 % аналізів** |
| [Trapotsi et al. 2021, *J Chem Inf Model*](https://doi.org/10.1021/acs.jcim.0c00864) | BMF Macau перевершив RF на 159/224 мішенях (71 %) при використанні зображень. **β-катенін краще передбачається зображеннями, GPCR родини 1 - фінгерпринтами** |
| [Way et al. 2022, *Cell Systems*](https://doi.org/10.1016/j.cels.2022.10.001) | Профілі Cell Painting відтворюваніші й різноманітніші, але міряють менше окремих груп ознак; дві модальності дають частково спільну, частково комплементарну інформацію |
| [Seal et al. 2022, *Commun Biol* 5:858](https://doi.org/10.1038/s42003-022-03763-5) | Мітохондріальні токсиканти відокремлюються у морфологічному просторі й утворюють кластери різних механізмів. Cell Painting + експресія + Morgan-фінгерпринти **покращили F1 на 60 % на зовнішньому тесті з 244 сполук** |

Суміжна модальність, яку варто тримати на увазі: **DRUG-seq** - дешева транскриптомна альтернатива для скринінгу у 384 і 1536 лунках, яку позиціонують як доповнення до Cell Painting поряд з L1000. Зустрічається переважно у матеріалах постачальників, наприклад у [оглядовій сторінці Alithea Genomics](https://alitheagenomics.com/what-is-cell-painting/), і там же заявлено, що транскриптоміка це «єдина практична альтернатива» Cell Painting. **Це маркетингове твердження без посилання, тож на нього спиратися не варто.** Сам опис аналізу на тій сторінці збігається зі стандартними джерелами, нічого нового порівняно з Bray 2016 і Cimini 2023 там немає. Для нас релевантне лише те, що парні транскриптомно-морфологічні набори існують і вже використані: cpg0003-rosetta і cpg0004-lincs мають парні дані L1000.

### 7.8 Трансферне передбачення між наборами

[Bao et al. 2026, *Nature Biotechnology* 44(5):862–872](https://doi.org/10.1038/s41587-025-02729-2) - контрастивний фреймворк, що використовує **розріджені перекривні профілі як реперні точки** для вирівнювання різнорідних HCS-наборів у спільному латентному просторі. Функція неохарактеризованої сполуки, знятої в одному наборі, передбачається порівнянням зі схарактеризованими сполуками з **інших** наборів. Прямо застосовно, якщо дані Enamine треба приєднати до JUMP або LINCS.

---

<a name="8-моделі"></a>
## 8. Моделі та представлення

### 8.1 Три твердження у конфлікті: яке сімейство SSL виграє

| Робота | Висновок |
|---|---|
| [Kraus et al., CVPR 2024](https://arxiv.org/abs/2404.10242) | **MAE перевершують weakly supervised**, +11,5 % відносно; у [версії 2023](https://arxiv.org/abs/2309.16064) +28 % |
| [Abdelmoula et al. 2026, *Nature Methods* 23(11):2181–2194](https://doi.org/10.1038/s41592-026-03270-z) | Найбільше контрольоване порівняння: 119 876 сполук, ~1,77 млн зображень, 7 лабораторій. **DINO і DINOv2 стабільно б'ють masked-моделі на всіх бенчмарках**, +31–37 % mAP на MoA-ретривалі EU-OPENSCREEN |
| [Kim et al. 2025, *Sci Rep* 15:4876](https://doi.org/10.1038/s41598-025-88825-4) | Незалежно: **DINO > MAE > SimCLR** |

**На поточних доказах DINO/DINOv2 - кращий вибір, ніж MAE.** Але OpenPhenom (а це MAE) має найлегші відкриті ваги.

### 8.2 Готові відкриті ваги - практичний шортліст

| Ресурс | Посилання | Деталі |
|---|---|---|
| **OpenPhenom-S/16** ⭐ | https://huggingface.co/recursionpharma/OpenPhenom | CA-MAE, ViT-S/16 з канальною крос-увагою. Навчений на RxRx3 + JUMP ORF + JUMP CRISPR. Вхід uint8 (batch, C, 256, 256), C ∈ {1,4,6,11}. Вихід **384 ознаки**, або 384 × C з `return_channelwise_embeddings=True`. **Ліцензія некомерційна.** Картка моделі прямо вимагає PCA-CenterScale або TVN після витягу |
| **SubCellPortable** | https://github.com/CellProfiling/SubCellPortable | [SubCell](https://doi.org/10.1101/2024.12.06.627299) навчений на HPA (1,13 млн клітин, 13 141 ген, 37 ліній), **ніколи не бачив Cell Painting**, але на JUMP-Pilot перевершив CellProfiler, DeepProfiler і DINO4Cells на ретривалі реплік і MoA у U2OS та A549, знайшовши **26 класів MoA, які CellProfiler пропустив** |
| **Cell-DINO** | https://github.com/facebookresearch/dinov2 (`docs/README_CELL_DINO.md`), https://github.com/CaicedoLab/cell-painting-devbench | [PLoS Comput Biol 21(12):e1013828](https://doi.org/10.1371/journal.pcbi.1013828). ~5 млн зображень Cell Painting. MoA AUPRC 7,67 проти 7,32 у CP-CNN |
| DINO4Cells | https://github.com/broadinstitute/DINO4Cells_code | [bioRxiv](https://doi.org/10.1101/2023.06.16.545359). На BBBC036: **PR-AUC приблизно +10 % над CellProfiler, +2 % над Cell Painting CNN** |
| **CellCLIP** | https://github.com/suinleelab/CellCLIP | NeurIPS 2025, [arXiv 2506.06290](https://arxiv.org/abs/2506.06290). Replicate detection mAP: **CellCLIP 0,663, CLOOME 0,575, OpenPhenom-S/16 0,357** |
| ChanSFormer | https://github.com/cvlab-stonybrook/ChanSFormer | [arXiv 2611.06015](https://arxiv.org/abs/2611.06015). Канально-агностичний, +3,93–4,27 % точності на JUMP-CP, +55–313 % пропускної здатності |
| Cell-Vision Fusion | https://github.com/williamdee1/Cell-Vision-Fusion | **Найближчий код до нашої задачі** |
| MorphoHELM | https://github.com/microsoft/MorphoHELM | Бенчмарк і дані |
| copairs | https://github.com/cytomining/copairs | Оцінка |
| InfoCORE | https://github.com/uhlerlab/InfoCORE | ICLR 2024, прибирання батч-конфаундерів з мультимодальних представлень |

Використання OpenPhenom:
```python
from transformers import AutoModel
model = AutoModel.from_pretrained("recursionpharma/OpenPhenom",
                                  trust_remote_code=True, device_map="auto")
```

### 8.3 Baseline, який треба бити

[Moshkov et al. 2024, *Nature Communications* 15:1594](https://doi.org/10.1038/s41467-024-45999-1) - **Cell Painting CNN / DeepProfiler**. EfficientNet-B0, weakly supervised класифікація 128×128 кропів одиночних клітин за обробкою; 488 обробок плюс 2 класи контролів з п'яти публічних джерел, приблизно 8,4 млн клітин, **672-вимірні ознаки**.

Приріст mAP над CellProfiler: **+7 % (BBBC037), +8 % (BBBC022), +23 % (BBBC036)**; folds-of-enrichment +6 %, +7 %, +30 %. **Сферизація покращує downstream у середньому приблизно на 50 %** над некоректованими ознаками.

### 8.4 Мультимодальні архітектури

| Модель | Деталі |
|---|---|
| **CLOOME** | [Sanchez-Fernandez et al. 2023, *Nat Commun* 14:7339](https://doi.org/10.1038/s41467-023-42328-w). CLIP для Cell Painting: зображення і структури в один простір. Знаходить правильне зображення для структури з приблизно 2 000 кандидатів з top-1 у **понад 70 разів вище випадкового**. За оглядом: **61,3 % top-10 проти 24,5 % у CellProfiler** на zero-shot MoA |
| **MolPhenix** | [NeurIPS 2024, arXiv 2409.08302](https://arxiv.org/abs/2409.08302). Уні-модальна передтренована phenomics-модель + лосс, чутливий до між-зразкової схожості, + **кондиціонування на представленні концентрації**. **77,33 % top-1 % для zero-shot ретривалу активних молекул, у 8,1 раза краще за попередній SOTA** |
| **MICON** ⭐ | [Yu et al. 2026, *PLoS Comput Biol* 22(7):e1014483](https://doi.org/10.1371/journal.pcbi.1014483). Моделює сполуки як **обробки, що індукують трансформацію фенотипу**, а не вирівнює зображення і сполуки в спільному просторі. **Моделювання обробок б'є пряме вирівнювання**, тобто б'є саму рамку CLOOME/CellCLIP на цій осі. Сильний результат на відтворюваності між незалежними центрами |
| InfoAlign | [ICLR 2025, arXiv 2406.12056](https://arxiv.org/abs/2406.12056). Інформаційне вузьке місце: мінімальність викидає надлишкову структурну інформацію, достатність вирівнює представлення з сусідами у контекстному графі |
| MorphoCLIP | [arXiv 2608.22690](https://arxiv.org/abs/2608.22690). **Заморожені бекбони, тренується лише компактний крос-канальний модуль і проєкції, вміщається в одну споживчу GPU.** Чесні негативні результати: лосс вирівнювання реплік покращує узгодженість реплік, але **не надійне ген-сполука зіставлення** |

### 8.5 Інше, що варто знати

- **CWA-MSN** ([arXiv 2509.19896](https://arxiv.org/abs/2509.19896)): вирівнює ембединги клітин під тим самим збуренням **у різних лунках**, щоб побороти батч-ефекти. **+29 % над OpenPhenom і +9 % над CellCLIP на ретривалі ген-генних зв'язків, при 22 млн параметрів проти 1,48 млрд у CellCLIP**, навчено на ~0,2 млн зображень. Найкраще співвідношення обчислень до вигоди
- **CellPainTR** ([arXiv 2509.06986](https://arxiv.org/abs/2509.06986)): трансформер з **контекстними токенами джерела**, б'є ComBat і Harmony на JUMP
- **Anomaly detection** ⭐ ([Shpigler et al. 2025, *Cell Systems* 16(11):101429](https://doi.org/10.1016/j.cels.2025.101429)): використовує **надлишок контрольних лунок**, щоб вивчити in-distribution контролів, потім будує self-supervised реконструкційне **аномальне представлення**. На чотирьох публічних наборах покращило і відтворюваність, і **класифікацію MoA**, і **доповнило** класичні ознаки. Непідконтрольна пояснюваність показує, які саме міжознакові залежності спричинили аномалію. **Диференціююча, інтерпретована ідея, яка ще й використовує DMSO-лунки, що зазвичай викидаються**
- Генеративні (ймовірно, не для цього кейсу): [MorphoDiff, ICLR 2025](https://github.com/bowang-lab/MorphoDiff); [IMPA, *Nat Commun* 16:505](https://doi.org/10.1038/s41467-024-55707-8); [CellFlux, ICML 2025](https://github.com/yuhui-zh15/CellFlux) (+12 % точності MoA, −35 % FID); [MONET](https://arxiv.org/abs/2512.11928) (віртуальне фарбування з brightfield досягає приблизно 90 % AUC справжнього Cell Painting на 47 MoA)

---

<a name="9-уроки"></a>
## 9. Чим виграють змагання: уроки переможців

### 9.1 Kaggle «Mechanisms of Action» (lish-moa, 2020)

https://www.kaggle.com/c/lish-moa. **Увага: це транскриптомні L1000 + життєздатність, не зображення.** Переносяться уроки моделювання, не біологія.

Дані (за сторонніми розборами, офіційні сторінки не віддаються фетчеру): 23 814 тренувальних рядків, 3 982 тестових; 772 ознаки `g-` плюс 100 ознак `c-`; **206 оцінюваних MoA-мішеней**; мультилейбл; метрика - усереднений log loss.

**1 місце, «Hungry for Gold»**: https://github.com/guitarmind/kaggle_moa_winner_hungry_for_gold

Що насправді виграло: бленд **архітектурно різноманітних** моделей - багатостадійні MLP, TabNet, ResNet/ResNeSt і **DeepInsight** (табличні дані → зображення → CNN). Записи EfficientNet/ResNeSt - це DeepInsight-CNN на 10 фолдах.

Рецепт з відтворення: **квантильний трансформер + PCA-ознаки + мультилейбл-стратифікований 10-фолд × 5 сідів = 50 моделей**, найкращий ансамбль OOF 0,01564 проти бейзлайна Classifier-Chain RF 0,02193. Згадується **передтренування 1-D CNN на 33 неоцінюваних MoA, найбільш корельованих з оцінюваними**, тобто допоміжні мітки дали реальну перевагу.

**Переноситься:** (1) важке й **архітектурно різноманітне** ансамблювання; (2) мультилейбл-стратифікований K-fold × кілька сідів; (3) квантильна/рангова нормалізація ознак; (4) label smoothing і допоміжні мітки як цілі передтренування; (5) **перемога була з відривом 0,0001–0,0002 log loss, тобто дисципліна крос-валідації важила більше за новизну моделі.**

### 9.2 Recursion CellSignal / RxRx1 (NeurIPS 2019 + Kaggle)

Понад 860 команд. Задача: визначити генетичний контекст на зображеннях у **відкладених тестових експериментах**, знятих тижнями й місяцями пізніше, понад 1 000 генетичних контекстів. Це **точно та сама постановка, що й «невідома молекула»**.

**1 місце, Maciej Sypetkowski**: https://github.com/maciej-sypetkowski/kaggle-rcic-1st
- **130 епох з косинусним розкладом LR** (`--lr cosine,1.5e-4,90,6e-5,150,0`)
- **псевдорозмітка з 90-ї епохи** з розкладом розміру (`--pl-epoch 90 --pl-size-func 0.6*x+0.4`)
- змішана точність fp16, **8× test-time augmentation**
- ансамбль з **двох сідів** з усередненням сирих логітів
- Результат: сід 0 = 0,99658 private, сід 1 = 0,99623, **ансамбль = 0,99784**

**Ключовий прийом - «витік плашки»**: кожна плашка містить відому підмножину класів, що перетворює передбачення на **задачу призначення з обмеженнями** на інференсі. Публічне ядро: https://www.kaggle.com/code/zaharch/keras-model-boosted-with-plates-leak

**Урок: виграшна перевага була у (а) використанні структури експерименту як обмеження на інференсі, (б) псевдорозмітці на тесті, (в) довгих косинусних розкладах + TTA + скромному ансамблі сідів. Не в екзотичних архітектурах.**

Стаття набору: [Sypetkowski et al., CVPR Workshops 2023](https://arxiv.org/abs/2301.05768) - 125 510 зображень, 4 типи клітин, 1 138 генетичних збурень, **51 експериментальна партія**.

---

<a name="10-стратегія"></a>
## 10. Стратегія: що робимо ми

### 10.1 Де є реальна прогалина

Переглянувши весь стан справ, прогалина не в архітектурі. Прогалина у **формі виходу**.

Практично всі опубліковані системи видають голий top-1 MoA з фіксованого словника. Але реальна постановка «невідома молекула» має три різні режими відмови, і жодна система їх не розділяє:

1. молекула має механізм, який **є** у референсі → треба назвати його з калібрований впевненістю
2. молекула має механізм, якого **немає** у референсі → треба сказати «нове», а не назвати найближчий невірний клас
3. молекула просто **цитотоксична** у цій концентрації → морфологія є, але вона не про механізм

Бенчмарк PhenoAIR - єдина робота, що взагалі міряє режим 2 (novel precision 99,0 %, але recall лише 59,8 %), і режим 3 ніхто не міряє окремо.

### 10.2 Наша пропозиція

**Калібрована субпрофільна система ретривалу MoA з явними каналами цитотоксичності і новизни.**

Вихід на молекулу - не мітка, а структурована відповідь:
```
{
  "phenotypically_active": true,          # пройшла фільтр активності з p-value
  "cytotoxicity_score": 0.18,             # близькість до Dahlin-референсу пошкодження
  "sub_cytotoxic_dose": "3 uM",           # вибрана доза, де є фенотип без загибелі
  "moa_candidates": [
    {"moa": "tubulin polymerization inhibitor", "score": 0.71, "subprofile": "tubulin_cluster_v1",
     "evidence_n": 7, "fisher_p": 2.1e-5, "odds_ratio": 14.3},
    {"moa": "HDAC inhibitor", "score": 0.22, ...}
  ],
  "novelty": 0.31,                        # ймовірність, що механізму немає у референсі
  "abstain": false,
  "cell_line_caveat": "signature cell-line dependent; validated in U2OS only"
}
```

Шість компонентів, кожен спирається на опубліковану, але **недовикористану** ідею:

**(1) Субпрофільний ретривал замість повнопрофільного.** Реалізувати [Pahl et al. 2023](https://doi.org/10.1016/j.chembiol.2023.06.003): для кожного кластера MoA навчити, **яка підмножина ознак** його визначає, і міряти схожість лише в цьому підпросторі. Обґрунтування: повнопрофільна схожість провалюється через неповну анотацію. Підтверджено двічі експериментально. Наскільки нам відомо, цього **ніхто не зробив на масштабі JUMP** - лише на 12 мішенях.

**(2) Злиття морфології і структури, зважене схожістю до тренувальних даних.** Не рівномірний бленд, а схема [Seal et al. 2023](https://doi.org/10.1186/s13321-023-00723-x): +20 % аналізів. Підкріплено тим, що ECFP сам по собі б'є морфологію (23 % проти 9,5 %) і що модальності провалюються на різних класах (Aurora kinase F1 0,48 на зображеннях, retinoid receptor 1,00 на структурі). Якщо вистачить часу, спробувати рамку **MICON**: моделювати сполуку як обробку, що трансформує фенотип, а не вирівнювати в спільному просторі.

**(3) Цитотоксичність як конкурентна гіпотеза, не шум.** Побудувати окремий класифікатор на 218 референсних сполук [Dahlin 2023](https://doi.org/10.1038/s41467-023-36829-x) і повертати його бал поруч з MoA. Вибирати дозу у субцитотоксичному вікні за логікою PAC ([Nyffeler 2023](https://doi.org/10.1016/j.taap.2023.116513)). Це напряму б'є по найчастішій причині хибних передбачень.

**(4) Аномальне представлення на DMSO-лунках.** [Shpigler et al. 2025](https://doi.org/10.1016/j.cels.2025.101429): навчити in-distribution контролів і використати реконструкційну похибку як додатковий канал ознак. Покращує і відтворюваність, і класифікацію MoA, і **доповнює** класичні ознаки, тобто додається, а не заміняє. Бонус: дає непідконтрольну пояснюваність того, які міжознакові залежності зламалися.

**(5) Ієрархічна корекція батчів.** Реалізувати **ітеративне злиття**, яке [Arevalo 2024](https://doi.org/10.1038/s41467-024-50613-5) сам позначає як неспробуване: вирівняти спершу по плашках, потім по партіях, потім по джерелах, замість однієї мітки батчу. Дешево, і це прямо названа у літературі відкрита ідея.

**(6) Обмеження плану експерименту на інференсі.** Прийом переможця RxRx1: якщо плашка містить відому підмножину механізмів або відому кількість контролів, перетворити передбачення на **задачу призначення з обмеженнями** замість незалежних top-1. Найбільший задокументований немодельний приріст у цій предметній області.

### 10.3 Чим це виграє, а не просто бере участь

- **Чесна оцінка.** Показати обидві цифри: випадковий спліт і NSS/NSCB, і назвати розрив. Журі фенотипного скринінгу це впізнає миттєво.
- **Квантифікувати, чого ми не можемо.** Подання, яке каже «ось 9 класів, які ми називаємо надійно, ось 14, де ми утримуємося, і ось чому», виглядає переконливіше за те, що заявляє 95 %.
- **Структурований вихід замість мітки.** Це те, що реально потрібно хіміку Enamine, і чого немає в жодній опублікованій системі.
- **Інтерпретованість.** Які канал × компартмент × тип ознаки рухають кожне передбачення. Приклад підходу - стаття про лізосомотропізм.

### 10.4 Почасовий план

| Години | Що |
|---|---|
| 0–2 | `profile_index.csv` → parquet cpg0016 через `pl.scan_parquet`. Join метаданих і карти MoA за InChIKey. Побудувати спліти за сполукою **і** за джерелом |
| 2–4 | Baseline: kNN на косинусній відстані. copairs mAP + top-1/top-5 NSS. **Очікувати приблизно 10 % top-1 - це норма, не баг** |
| 4–6 | Фільтр фенотипної активності (прибрати неактивні до будь-чого downstream). Діагностика позиції в лунці: прогнати mAP з `pos_diffby` = тільки Well, тільки Plate, обидва |
| 6–10 | Додати ECFP як другу модальність. Fusion, зважений схожістю. **Має бити обидві модальності окремо** |
| 10–14 | Субпрофільний аналіз: per-MoA підмножини ознак |
| 14–18 | Канали цитотоксичності і новизни. Калібрування впевненості, abstention |
| 18–22 | Один з: ембединги OpenPhenom/SubCell; ієрархічна корекція батчів; обмеження призначення на інференсі |
| 22–24 | Інтерпретованість, фігури, чесна таблиця «що працює / що ні» |

### 10.5 Другий набір для заяви про генералізацію

Після JUMP прогнати той самий пайплайн на **EU-OPENSCREEN (cpg0036)**: дві лінії клітин, чотири центри, CC BY 4.0, 1,3 ГБ. Це дає заяву про крос-лінійну і крос-центрову генералізацію, яку майже ніхто на хакатоні не зробить. І там є готовий шокуючий результат для слайда: **ті самі тубулінові сполуки читаються як «тубулін» у Hep G2 і як «загальна токсичність» у U-2 OS.**

---

<a name="11-ноутбуки"></a>
## 11. План ноутбуків

```
notebooks/
  01_data_download.ipynb        # маніфести, parquet через polars, метадані, join MoA
  02_eda_profiles.ipynb         # структура ознак, пропуски, розподіли по джерелах
  03_batch_diagnostics.ipynb    # UMAP/PCA за плашкою і джерелом, mAP по батч-мітках
  04_preprocessing.ipynb        # 4-крокова рецептура Arevalo + pycytominer
  05_batch_correction.ipynb     # Harmony, sphering, TVN, ієрархічне злиття
  06_evaluation_framework.ipynb # copairs mAP, NSS/NSCB, percent retrieved, спліти
  07_baseline_knn.ipynb         # косинусний kNN, центроїди MoA
  08_chem_fusion.ipynb          # ECFP, злиття зважене схожістю
  09_subprofiles.ipynb          # per-MoA підмножини ознак (Pahl 2023)
  10_cytotox_novelty.ipynb      # канали цитотоксичності і новизни, abstention
  11_deep_embeddings.ipynb      # OpenPhenom / SubCell, якщо є GPU
  12_final_report.ipynb         # фігури, таблиці, чесні межі
src/
  data/      io.py  manifests.py  annotations.py
  preprocess/ normalize.py  features.py  batch.py
  eval/      copairs_wrappers.py  splits.py  metrics.py
  models/    knn.py  fusion.py  subprofile.py  novelty.py
```

**Правила для коду:**
- спліти завжди групуються за сполукою; джерело і партія - окремі осі стрес-тесту
- жодного `random_state` без фіксації; кожен експеримент пише метрики у `results/` як JSON
- для кожної моделі обов'язковий прогін на перемішаних ознаках як нульова база
- усі профілі стрімляться через `pl.scan_parquet`, не завантажуються

---

<a name="12-ризики"></a>
## 12. Відкриті питання та ризики

### 12.1 Що треба з'ясувати в організаторів

1. **Які саме дані дають.** Готові профілі чи сирі зображення? Якщо зображення, то скільки плашок і в якому форматі?
2. **Який словник MoA.** Скільки класів, звідки анотації, чи мультилейбл?
3. **Як оцінюють.** Яка метрика, який спліт, чи є прихований тест?
4. **Чи є сполуки Enamine у даних** і чи треба приєднувати зовнішні публічні набори.
5. **Ліцензійні обмеження на приз.** BBBC021 - власність AstraZeneca; OpenPhenom, RxRx3 і Drug Repurposing Hub - некомерційні ліцензії.

### 12.2 Чого ми не знайшли

- **Офіційної сторінки цього хакатону.** Пошук англійською і українською нічого не дав. Найближча знайдена подія - [scverse × Cell Painting hackathon](https://scverse.org/cellpainting2026/), 2–4 вересня 2026, MDC Берлін, разом з CytoData і EU-OPENSCREEN. Це **не** цей хакатон, але список його воркстрімів фактично є картою того, де поле бачить відкриті проблеми: аналіз виходу CellProfiler у scverse, optical pooled screens, **квантифікація невизначеності для Cell Painting**, крос-модальна інтеграція морфологія↔транскриптоміка, scPortrait, pertpy. Назва папки репозиторію натякає на серію «Unifying Omics Hackathon», згадану на тій сторінці; варто уточнити зв'язок
- **Enamine не є партнером консорціуму JUMP** (перевірено за [офіційною сторінкою партнерів](https://jump-cellpainting.broadinstitute.org/partners): Broad і Ksilink як неприбуткові; Amgen, AstraZeneca, Bayer, Biogen, Eisai, Janssen, Merck KGaA, Pfizer, Servier, Takeda як фарма; Ardigen, Google Research, Revvity, Nomic, Verily як підтримуючі)
- **Жодної публікації Enamine про морфологічне профілювання.** Сторінка HTS-сервісів Enamine не згадує high-content imaging взагалі: там біохімічні, біофізичні й планшет-рідерні клітинні аналізи. Практичний висновок: дані Cell Painting для кейсу майже напевно **не** згенеровані самим Enamine, тож очікуємо публічні дані плюс список сполук Enamine
- **Жодного публічного набору Cell Painting зі сполуками Enamine** під такою назвою
- Первинної статті про морфологічну сигнатуру HDAC, протеасоми, HSP90 чи Eg5/кінезину окремо; вони є лише **як класи всередині бенчмарків**
- Нічого про морфологічні сигнатури іонних каналів і транспортерів ефлюксу

### 12.3 Релевантні бібліотеки Enamine

Якщо набір сполук береться з каталогів Enamine, корисні:

| Код | Назва | N |
|---|---|---|
| **PSL-5760** | [Phenotypic Screening Library](https://enamine.net/compound-libraries/bioactive-libraries/phenotypic-screening-library) - схвалені препарати і близькі аналоги з відомим MoA (поріг схожості T > 85–87 %) плюс потужні інгібітори різних мішеней, з анотацією поліфармакології. **Явно побудована для «пошуку нових механізмів дії»** | 5 760 |
| **PAINS-320** | бібліотека PAINS, частих хіттерів | 320 |
| **CONS** | Collection of Nuisance Compounds, куровані часті хіттери | 83 |
| BRL-2405 | Bioreference Compound Library | 2 405 |
| FAD-1123 | схвалені FDA препарати | 1 123 |
| BAC-1282 | біоактивна підбібліотека | 1 282 |
| CLOUD-299 | покриває структурну і таргетну різноманітність схвалених препаратів | 299 |

**PAINS-320 і CONS-83 - готові негативні/декойні класи** для частини з nuisance-сполуками.

### 12.4 Технічні ризики

| Ризик | Пом'якшення |
|---|---|
| Git-LFS: Zenodo-архів LINCS на 110,9 МБ не містить даних | `git clone` + `git lfs pull`, або S3 |
| Гілка `master`, не `main`, у JUMP-MOA і JUMP-Target | перевіряти обидві при 404 |
| У метаданих cpg0016 немає колонки MoA | join за InChIKey до карти Repurposing або ChEMBL |
| Варіанти `_interpretable` у рази більші | брати `_harmony` |
| Prefix S3 міг змінитися: профілі переїхали у нову структуру `profiles_assembled` у версії v0.11.0 | звіряти з маніфестом поточної версії |
| BBBC043 у попередніх планах - **схоже, не існує**: немає в індексі BBBC, URL дає помилку | викинути з плану |

### 12.5 Розбіжності у числах, які трапляються в джерелах

- Кількість сполук LINCS: 1 327 (стаття Way 2022, набір профільований **обома** аналізами) проти 1 571 (репозиторій і Gallery, лише морфологія) проти 1 570 рядків у файлі MoA. Для морфології брати **1 571**
- Кількість сполук JUMP: 115 796 (заголовок і файл метаданих, точно) проти 116 750 (методи препринту) проти «понад 116 000» (результати) проти ~115 795 (JUMP Hub). Кількість лабораторій 12 проти 11 **у тому самому препринті**
- siRNA у RxRx1: 1 108 проти 1 138 на одній і тій самій сторінці; розмір наводиться як ~296 ГБ, ~46 ГБ і 45 ГБ там само
- Роки цитування BBBC036 і BBBC037 суперечливі на їхніх власних сторінках («Bray 2018» / «Rohban 2018» у рекомендованому цитуванні проти 2017 у записі публікації). Цитувати **2017**
- JUMP-MOA: заявлено 47 класів MoA, у колонці `moa` 48 унікальних значень; імовірно зайве - контроль або `NA`

---

## Додатки

Повні, неущільнені дослідницькі звіти з усіма перевіреними посиланнями лежать у `research/appendix/`:

| Файл | Зміст |
|---|---|
| `A1-datasets-and-benchmarks.md` | Повний реєстр наборів і бенчмарків з точними шляхами доступу, розмірами, ліцензіями і командами завантаження |
| `A2-models-and-representations.md` | Foundation-моделі, SSL, мультимодальні, генеративні, трансформерні й агентні підходи з числами |
| `A3-pipeline-and-batch-effects.md` | Класичний пайплайн, параметри CellProfiler, API pycytominer, корекція батчів, метрики, точні команди |
| `A4-biology-enamine-competitions.md` | Біологія MoA-зчитування, контекст Enamine, розбори переможців змагань |

Кожен додаток має власний розділ про те, що **не** вдалося перевірити. Читайте його перед цитуванням числа.
