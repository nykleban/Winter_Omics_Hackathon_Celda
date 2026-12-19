# Cell Painting / MoA prediction — DATASETS & BENCHMARKS, with exact access paths

Scope: public datasets + benchmarks for image-based morphological profiling and MoA prediction, and exactly how to get the data. Everything below was verified by a tool result in this session (PubMed MCP, WebFetch of the live page, or `curl`). Items I could **not** verify are marked **[UNVERIFIED]** at the end.

Attribution note: all PMID/DOI metadata below came from **PubMed** via the PubMed MCP tool; DOI links are given as required.

---

## 1. Umbrella resource: Cell Painting Gallery (AWS Open Data)

| field | value |
|---|---|
| Paper | **Cell Painting Gallery: an open resource for image-based profiling** |
| Authors | Weisbart E, Kumar A, Arevalo J, Carpenter AE, Cimini BA, Singh S (2024) |
| Venue | *Nature Methods* 21(10):1775–1777 |
| DOI | https://doi.org/10.1038/s41592-024-02399-z (PMID 39223397, PMC11466682) |
| Preprint | arXiv 2402.02203 → https://arxiv.org/pdf/2402.02203 (PMID 38351939, PMC10862924) |
| Registry | https://registry.opendata.aws/cellpainting-gallery/ |
| Bucket | `arn:aws:s3:::cellpainting-gallery` → `s3://cellpainting-gallery/`, region **us-east-1** |
| Licence | **CC0 1.0 Universal**; the registry asks you to cite the publication for each dataset |
| Docs | https://github.com/broadinstitute/cellpainting-gallery · https://broadinstitute.github.io/cellpainting-gallery/ (wiki shortlink: https://broad.io/cellpaintingwiki) |

**Folder layout** (from https://broadinstitute.github.io/cellpainting-gallery/data_structure.html):
- Top level `<project>/<source>/` with `images/`, `workspace/`, `workspace_dl/`. Some sources anonymised (`source_1`, `source_2`); aggregated data can sit under an `assembled` source.
- Raw images: `images/YYYY_MM_DD_<batch>/images/<full-plate-name>/...`
  Verified example path: `s3://cellpainting-gallery/cpg0000-jump-pilot/broad/images/2020_11_04_CPJUMP1/images/BR00116991__2020-11-05T19_51_35-Measurement1/Images/r01c01f01p01-ch5sk1fk1fl1.tiff`
- Illumination functions: `images/YYYY_MM_DD_<batch>/illum/<plate>/<plate>_Illum<Channel>.npy`
- **CellProfiler profiles (gzipped CSV, not parquet):** `workspace/profiles/<batch>/<plate>/<plate>.csv.gz` and `<plate>_normalized.csv.gz`
- Other workspace dirs: `analysis/`, `backend/` (SQLite + per-well CSV), `load_data_csv/`, `metadata/`, `metadata_harmonized/`, `quality_control/`, `publication_data/`, `segmentation/`
- **Parquet profiles:** `workspace/profiles_assembled/<subset>/<version>/<variant>.parquet` (e.g. `profiles_assembled/compound_no_source7/v1.0/profiles_var_mad_int_featselect.parquet`)
- **Deep-learning embeddings:** `workspace_dl/profiles/<model>/<batch>/<plate>/<plate>.parquet`, `workspace_dl/collated/<model>/collated.parquet`, `workspace_dl/consensus/<model>/consensus.parquet`, `workspace_dl/embeddings/<model>/<batch>/<plate>/<well-site>/embedding.parquet`

**Download commands actually shown on the pages:**
```bash
# listing (from the GitHub README)
aws s3 ls --no-sign-request s3://cellpainting-gallery/cpg0000-jump-pilot/

# from https://broadinstitute.github.io/cellpainting-gallery/download_instructions.html
DATASET=cpg0000-jump-pilot
aws s3 cp --recursive s3://cellpainting-gallery/${DATASET}/ . --no-sign-request --dryrun
# one plate of images
aws s3 cp --recursive s3://cellpainting-gallery/cpg0000-jump-pilot/source_4/images/2020_11_04_CPJUMP1/images/BR00116991__2020-11-05T19_51_35-Measurement1/ . --no-sign-request --dryrun
# platemaps
aws s3 cp --recursive s3://cellpainting-gallery/cpg0000-jump-pilot/source_4/workspace/metadata/platemaps/ platemap/ --no-sign-request --dryrun
# all backend CSVs
aws s3 cp --recursive s3://cellpainting-gallery/cpg0000-jump-pilot/source_4/workspace/backend/ backend/ --exclude "*" --include "*.csv" --no-sign-request --dryrun
# generic template
aws s3 cp --recursive "CPG_LOCATION" "LOCAL_DESTINATION" --no-sign-request
```
Remove `--dryrun` to actually download. `--no-sign-request` only needed if you have no AWS account. Quilt/Python equivalent given as `b.fetch("CPG_LOCATION", "LOCAL_DESTINATION")`. Note: CellProfiler built from source can read `load_data.csv` S3 URLs directly but **needs AWS credentials** (no unsigned requests).

### Full accession list with sizes (verified from the GitHub README table)

| Accession | Content | Size |
|---|---|---|
| cpg0000-jump-pilot | Compounds + CRISPR genes in A549 and U2OS (**CPJUMP1**) | 12.3 TB |
| cpg0001-cellpainting-protocol | Compounds in U2OS, several protocol variants | 40.3 TB |
| cpg0002-jump-scope | 90 compounds on different microscopes | 16.7 TB |
| cpg0003-rosetta | Genes + compounds, Cell Painting **plus L1000** | 8.5 GB |
| **cpg0004-lincs** | **1,571 compounds × 6 doses in A549** | 65.7 TB |
| cpg0005-gerry-bioactivity | 30 related compounds × 6 doses, U2OS | 356 GB |
| cpg0010-caie-drugresponse | MCF-7, 113 small molecules × 8 conc. (= **BBBC021 source**) | 239.2 GB |
| cpg0011-lipocyteprofiler | Lipocytes, metabolic states | 1.2 TB |
| **cpg0012-wawer-bioactivecompoundprofiling** | **30,000 compounds in U2OS** (Bray 2017) | 10.7 TB |
| cpg0015-heterogeneity | 2,200+ compounds, 200+ genes, U2OS | 204 GB |
| **cpg0016-jump** | **116,000+ compounds, 15,000+ genes, U2OS** | 358.4 TB |
| cpg0017-rohban-pathways | 323 overexpressed genes, U2OS (= BBBC037) | 321 GB |
| cpg0018-singh-seedseq | U2OS, 315 shRNA sequences | 247.1 GB |
| cpg0019-moshkov-deepprofiler | 8.3M single cells for representation learning | 522 GB |
| cpg0021-periscope | 20,000 pooled single-gene KOs, A549/HeLa | 56.0 TB |
| cpg0022-cmqtl | 297 iPSC lines | 3.7 TB |
| cpg0026-lacoste_haghighi-rare-diseases | Missense-variant protein localisation, HeLa | 11 TB |
| cpg0028-kelley-resistance | Bortezomib-resistant HCT116 clones | 4.1 TB |
| cpg0029-chroma-pilot | Alternative Cell Painting dyes | 1.5 TB |
| cpg0030-gustafsdottir-cellpainting | U2OS, 1,600 bioactive compounds (= BBBC022) | 234 GB |
| cpg0031-caicedo-cmvip | ORF overexpression, 596 alleles, A549 | 2.2 TB |
| cpg0034-arevalo-su-motive | Graph dataset of gene/compound features | 4.5 GB |
| cpg0036-EU-OS-bioactives | 2,464 EU-OPENSCREEN compounds, HepG2 + U2OS | 3.5 TB |
| cpg0038-tegtmeyer-neuropainting | Multiple brain cell types | 2.0 TB |
| cpg0039-garcia-fossa-livecellpainting | Live Cell Painting, Huh7 + Ag nanoparticles | 70 GB |
| cpg0046-microrna | 2,565 human + 1,900 mouse miRNA mimics, 5 cell lines | ~10 TB |
| cpg0049-ipsc-diff-pancreatic-progenitor | iPSC → endoderm / pancreatic progenitor | 17.5 TB |

---

## 2. BBBC021 — the classic MoA benchmark

| field | value |
|---|---|
| Title | **Human MCF7 cells – compound-profiling experiment** (BBBC021_v1) |
| Page | https://bbbc.broadinstitute.org/BBBC021 |
| Content | MCF-7 breast cancer, 24 h treatment; **113 small molecules × 8 concentrations** (not all included); **39,600 TIFFs** from **13,200 fields**, 3 channels (DNA, F-actin, β-tubulin); packaged as **55 ZIPs, one per plate, ~750 MB each** |
| **MoA ground truth** | `BBBC021_v1_moa.csv` covers **103 compound–concentration pairs from 38 compounds** (1–7 concentrations each), **12 primary MoA classes**. Only **6** were identifiable visually (actin disruptors, Aurora kinase inhibitors, Eg5 inhibitors, microtubule destabilizers, microtubule stabilizers, epithelial); the other 6 came from the literature. |
| Downloads (exact) | `https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_image.csv`<br>`https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_compound.csv`<br>`https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_moa.csv`<br>`https://data.broadinstitute.org/bbbc/BBBC021/analysis.cppipe`<br>`https://data.broadinstitute.org/bbbc/BBBC021/illum.cppipe`<br>images: `https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_images_Week1_22123.zip` … `BBBC021_v1_images_Week10_40119.zip` (55 files) |
| Licence | **No open licence.** Images and ground truth are **copyright AstraZeneca Pharmaceuticals**; site © Broad Institute 2021. ⚠️ check this before any commercial/hackathon-prize use. |
| Primary paper | Caie PD et al. 2010, *Mol Cancer Ther* — https://doi.org/10.1158/1535-7163.MCT-09-1148 |
| Cite-the-imageset paper | Ljosa V et al. 2012, *Nature Methods* — https://doi.org/10.1038/nmeth.2083 |
| Same data in IDR | **idr0035** (`idr0035-caie-drugresponse/screenA`), released 2018-02-12, **CC BY 4.0** (but page still says images © AstraZeneca). https://idr.openmicroscopy.org/study/idr0035/ ; JSON metadata at `https://idr.openmicroscopy.org/study/idr0035/json/`; OME-Zarr via BioImage Archive **S-BIAD847**; annotation CSV at `github.com/IDR/idr-metadata` → `idr0035-caie-drugresponse/screenA/idr0035-screenA-annotation.csv`; tabular Parquet for BioFile Finder |
| Same data in CPG | `s3://cellpainting-gallery/cpg0010-caie-drugresponse/` (239.2 GB) |

**The canonical BBBC021 MoA-accuracy benchmark paper** (this is where "94% MoA accuracy / NSC leave-one-compound-out" comes from):
- **Comparison of methods for image-based profiling of cellular morphological responses to small-molecule treatment** — Ljosa V, Caie PD, ter Horst R, …, Carpenter AE (2013), *J Biomol Screen* 18(10):1321–9. DOI https://doi.org/10.1177/1087057113503553 (PMID 24045582, PMC3884769). Factor analysis + population means predicted MoA correctly for **94% of treatments** in the ground-truth set; authors released ground-truth + test data and open-source implementations.

---

## 3. Broad Bioimage Benchmark Collection — the Cell Painting / profiling subsets

Index: https://bbbc.broadinstitute.org/image_sets — "Image-based Profiling" category contains **BBBC017, BBBC021, BBBC022, BBBC036, BBBC037, BBBC047**; Cell Painting also appears in BBBC025 (RNAi Cell Painting, under segmentation).

### BBBC022 — Human U2OS cells, compound-profiling Cell Painting
- Page: https://bbbc.broadinstitute.org/BBBC022
- **1,600 known bioactive compounds**, 20 × 384-well plates, 9 fields/well = **69,120 fields**, **5 channels** → **345,600 16-bit TIFFs**; 20× (0.656 µm/px). Channels listed: Hoechst 33342, con A, SYTO 14, WGA+phalloidin, MitoTracker Deep Red.
- Downloads: pattern `https://data.broadinstitute.org/bbbc/BBBC022/BBBC022_v1_images_<PLATE>w<CHANNEL>.zip` (100 zips). Plates: 20585, 20586, 20589, 20590, 20591, 20592, 20593, 20594, 20595, 20596, 20607, 20608, 20625, 20626, 20630, 20633, 20639, 20640, 20641, 20646; channels w1–w5. Full URL list: `https://data.broadinstitute.org/bbbc/BBBC022/BBBC022_v1_images_urls.txt`. Metadata: `https://data.broadinstitute.org/bbbc/BBBC022/BBBC022_v1_image.csv` (~35 MB).
- Licence: **CC0 1.0**.
- Paper: Gustafsdottir SM et al. 2013, *PLoS ONE* 8(12):e80999, "Multiplex cytological profiling assay to measure diverse cellular states" — https://doi.org/10.1371/journal.pone.0080999 (PMID 24312513, PMC3847047).

### BBBC036 — U2OS, profiling bioactive compounds using Cell Painting ⭐ MoA ground truth
- Page: https://bbbc.broadinstitute.org/BBBC036
- **1,553 compounds annotated with known MoA(s)** in the ground truth. 5 channels (AGP, DNA, ER, Mito, RNA), 6 fields/well, ImageXpress Micro XLS, 20×, 16-bit TIF per channel.
- **Ground truth: `https://data.broadinstitute.org/bbbc/BBBC036/BBBC036_v1_DatasetGroundTruth.csv` (132 KB)** ← the key MoA label file, tiny, grab it immediately.
- Images: http://www.cellimagelibrary.org/pages/project_20269
- Licence: **CC BY 3.0** (Mark Bray).
- Paper: Bray M-A et al., *GigaScience* 6(12):1–5 — https://doi.org/10.1093/gigascience/giw014
- ⚠️ The BBBC036 page's own recommended citation says "Bray et al. 2018" while the publication entry says 2017 — use 2017.
- This is the split used by **MorphoHELM** (see §8).

### BBBC037 — U2OS, gene overexpression profiling
- Page: https://bbbc.broadinstitute.org/BBBC037
- ORF overexpression, each gene annotated with its **biological pathway** in the ground-truth CSV. 5 channels (AGP, DNA, ER, Mito, RNA), 9 sites/well, 20× ImageXpress Micro, 16-bit TIF. Number of genes **not stated on the page**.
- Ground truth: `https://data.broadinstitute.org/bbbc/BBBC037/BBBC037_v1_DatasetGroundTruth.csv` (8 KB). IDR: https://idr.openmicroscopy.org/webclient/?show=screen-1751
- Licence: **CC0 1.0** (Jesse Boehm).
- Paper: Rohban MH et al. 2017, *eLife* 6:e24060 — https://doi.org/10.7554/eLife.24060 (PMID 28315521, PMC5386591). Page's citation line says "Rohban et al. 2018" — the publication listing says 2017.
- Same data in CPG: `cpg0017-rohban-pathways` (321 GB).

### BBBC047 — the 30,000-compound Cell Painting dataset
- Page: https://bbbc.broadinstitute.org/BBBC047
- Downloads exactly as shown: images `https://idr.openmicroscopy.org/webclient/?show=screen-1251`; **image-based profiles `http://gigadb.org/dataset/100351`**; code `https://github.com/gigascience/paper-bray2017`
- Licence: **CC BY 3.0**, commercial use allowed. No DOI shown on the page for the dataset itself.

### BBBC043 — **COULD NOT VERIFY / probably does not exist**
Not listed anywhere on https://bbbc.broadinstitute.org/image_sets, and `https://bbbc.broadinstitute.org/BBBC043` returned a client error. **Treat the BBBC043 reference in the brief as wrong.** The BBBC accessions actually present near it are BBBC041, BBBC042, BBBC044, BBBC045, BBBC046.

---

## 4. Bray 2017 — "30,000 small-molecule treatments" (cpg0012 / BBBC047 / idr0016)

| field | value |
|---|---|
| Title | **A dataset of images and morphological profiles of 30 000 small-molecule treatments using the Cell Painting assay** |
| Authors | Bray M-A, Gustafsdottir SM, Rohban MH, Singh S, Ljosa V, Sokolnicki KL, Bittker JA, Bodycombe NE, Dančík V, Hasaka TP, Hon CS, Kemp MM, Li K, Walpita D, Wawer MJ, Golub TR, Schreiber SL, Clemons PA, Shamji AF, Carpenter AE (2017) |
| Venue | *GigaScience* 6(12):1–5, article **giw014** (Data Note), online 7 Jan 2017 |
| DOI | https://doi.org/10.1093/gigascience/giw014 (PMID 28327978, PMC5721342) |
| Content | **919,265 five-channel fields of view**, **30,616 tested compounds**, U2OS in 384-well plates, quadruplicate, 20×, 6 sites/well, 406 plates, 16-bit grayscale TIF. Compound breakdown: 10,080 MLSMR, 2,260 bioactive/known, 269 MLP screening hits, 18,051 diversity-oriented synthesis. Channels: Hoechst (nucleus), ConA (ER), SYTO 14 (RNA), phalloidin + WGA (actin/Golgi/membrane), MitoTracker Deep Red (mito). |
| Also includes | single-cell **and** per-well morphological features, CellProfiler pipelines, illumination functions, QC metadata, chemical annotations (names, SMILES, PubChem IDs) |
| Raw images | The Cell Image Library project 20269: http://www.cellimagelibrary.org/pages/project_20269 (plates CIL 24277–26795; some raw images unretrievable) · IDR **idr0016**: http://idr.openmicroscopy.org/webclient/?show=screen-1251 |
| **Processed profiles** | **GigaDB, DOI https://doi.org/10.5524/100351** → http://gigadb.org/dataset/100351 |
| Code | https://github.com/gigascience/paper-bray2017 (GPL v3) · protocol updates https://github.com/carpenterlab/2016_bray_natprot |
| In CPG | `s3://cellpainting-gallery/cpg0012-wawer-bioactivecompoundprofiling/` (10.7 TB) |

---

## 5. LINCS Cell Painting (cpg0004) ⭐⭐ best hackathon dataset

| field | value |
|---|---|
| Data paper | **Morphology and gene expression profiling provide complementary information for mapping cell state** — Way GP, Natoli T, Adeboye A, Litichevskiy L, Yang A, Lu X, Caicedo JC, Cimini BA, Karhohs K, Logan DJ, Rohban MH, Kost-Alimova M, Hartland K, Bornholdt M, Chandrasekaran SN, Haghighi M, Weisbart E, Singh S, Subramanian A, Carpenter AE (2022), *Cell Systems* 13(11):911–923.e9 |
| DOI | https://doi.org/10.1016/j.cels.2022.10.001 (PMID 36395727, PMC10246468) |
| Content (paper) | **A549** lung cancer cells perturbed with **1,327 small molecules from the Drug Repurposing Hub across six doses**, profiled with **both L1000 (gene expression) and Cell Painting (morphology)**; includes dose–response from both assays. Finding: Cell Painting profiles are more reproducible and more diverse but measure fewer distinct feature groups; the two assays give a partially shared but complementary view of MoA / gene targets. |
| Repo | **https://github.com/broadinstitute/lincs-cell-painting** — "Processed Cell Painting Data for the LINCS Drug Repurposing Project". **1,571 compounds, 6 doses, 5 technical replicates, A549**; 136 × 384-well plates (LINCS Pilot 1) + 135 plates (LKCP batch 2). Levels 3–5 in `profiles/`, plus `consensus/` and `spherized_profiles/`. Dirs: `.dvc`, `comparison`, `consensus`, `metadata`, `profiles`, `spherized_profiles`, `utils`. |
| Licence | **dual: BSD 3-Clause for code, CC0 1.0 for data/results/figures** |
| Zenodo | DOI https://doi.org/10.5281/zenodo.5008187 — record title "broadinstitute/lincs-cell-painting: Full release of LINCS Cell Painting dataset", 13 authors (Natoli, Way, Lu, Cimini, Logan, Karhohs, Caicedo, Alimova, Hartland, Golub, Carpenter, Singh, Subramanian), licence "Other (Open)", single file `broadinstitute/lincs-cell-painting-v1.zip` **110.9 MB** |
| ⚠️ | **The Zenodo zip is only 110.9 MB because the data files are Git-LFS pointers.** Verified: e.g. the spherized profile file resolves to a git-lfs pointer with `size 489546758` (~490 MB). You must `git clone` + `git lfs pull`, or pull from `s3://cellpainting-gallery/cpg0004-lincs/` |
| Upstream | Morphology Connectivity Hub https://clue.io/morphology ; compound explorer https://clue.io/repurposing-app |
| In CPG | `s3://cellpainting-gallery/cpg0004-lincs/` (65.7 TB for images) |

**Verified consensus-profile files (ready-to-model, ~60–70 MB each, one row per compound–dose):**
base `https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/consensus/2016_04_01_a549_48hr_batch1/`
| file | LFS size |
|---|---|
| `2016_04_01_a549_48hr_batch1_consensus_modz.csv.gz` | 69,504,577 B |
| `2016_04_01_a549_48hr_batch1_consensus_median.csv.gz` | 58,890,894 B |
| `2016_04_01_a549_48hr_batch1_consensus_modz_dmso.csv.gz` | 69,418,581 B |
| `2016_04_01_a549_48hr_batch1_consensus_median_dmso.csv.gz` | 58,833,815 B |

Four files = {median, MODZ} × {whole-plate z-score, DMSO z-score}. Pipeline: pycytominer; aggregation = per-well median; normalization = `mad_robustize`; feature selection = `variance_threshold, correlation_threshold, drop_na_columns, drop_outliers`; spherizing (whitening) applied per full batch; consensus = median or MODZ. Per-well DMSO consensus signatures are kept separately (24 DMSO consensus profiles per plate) so you can assess plate batch effects.

Also verified present: `metadata/platemaps/2016_04_01_a549_48hr_batch1/barcode_platemap.csv` (5,939 B).

**⭐ The MoA label file itself (verified, 220,784 B, 1,570 compounds + header):**
```
https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/metadata/moa/repurposing_info_external_moa_map_resolved.tsv
```
Columns: `broad_sample, broad_id, pert_iname, InChIKey14, moa, target, broad_date, clinical_phase, alternative_moa, alternative_target`. Example row: `BRD-A00147595-001-01-5 | balaglitazone | moa = "insulin sensitizer|PPAR receptor partial agonist" | target = PPARG | Phase 3`. Note `moa` is pipe-delimited multi-label.

---

## 6. JUMP-CP (cpg0000 CPJUMP1 + cpg0016) ⭐⭐

### 6a. CPJUMP1 — cpg0000-jump-pilot (matched chemical ↔ genetic)
| field | value |
|---|---|
| Title | **Three million images and morphological profiles of cells treated with matched chemical and genetic perturbations** |
| Authors | Chandrasekaran SN, Cimini BA, Goodale A, Miller L, Kost-Alimova M, Jamali N, Doench JG, Fritchman B, Skepner A, Melanson M, Kalinin AA, Arevalo J, Haghighi M, Caicedo JC, Kuhn D, Hernandez D, Berstler J, Shafqat-Abbasi H, Root DE, Swalley SE, Garg S, Singh S, Carpenter AE (2024) |
| Venue | *Nature Methods* 21(6):1114–1121 (online 9 Apr 2024) |
| DOI | https://doi.org/10.1038/s41592-024-02241-6 (PMID 38594452, PMC11166567) |
| Design | **CPJUMP1**: each perturbed gene's product is a **known target of ≥2 chemical compounds** in the dataset. A549 + U2OS. Explicitly framed as "a benchmark for evaluating methods that measure perturbation similarities and impact" and for learning cellular-state representations. Headline finding: **matching chemical ↔ genetic perturbations is a hard task**. |
| Data | `s3://cellpainting-gallery/cpg0000-jump-pilot/` (12.3 TB) — images, single-cell profiles and **all levels of well-level profiles** are available |

### 6b. cpg0016-jump — the full chemical dataset
| field | value |
|---|---|
| Title | **JUMP Cell Painting chemical dataset: Morphological map of 115,796 compounds in human cells** |
| Authors | Chandrasekaran SN, Seal S, Ackerman J, …, Singh S, Carpenter AE (large consortium, 18 industry + non-profit partners) |
| Venue | bioRxiv preprint, posted (this version) 2026-11-03 |
| DOI | https://doi.org/10.1101/2023.03.23.534023 (PMID 43060252, PMC13780496) |
| Content | Cell Painting images and **1.53 billion single-cell profiles for 115,796 compounds** in human **osteosarcoma (U2OS)** cells, from **12 data-generating laboratories**. >15% of compounds show statistically significant phenotypic activity; reproducibility drops only 34% vs single-lab data; **compounds sharing biological targets often show similar image-based profiles**. |
| ⚠️ numbers | v2 full text says **116,750 unique nominated compounds** (Methods) / ">116,000 chemical perturbations" (Results); the Methods say **12 production sites** while Results say **11** — the page is internally inconsistent. The title/abstract number 115,796 matches the metadata file exactly (see below). |
| Data availability (quoted from v2) | cpg0000, cpg0001, cpg0002: "Images, single-cell profiles and all levels of well-level profiles". For cpg0016: "**Only images, single cell profiles and aggregated well-level profiles from ten sources are available**"; "The remaining data in cpg0016 will be released after we complete data validation." Download details → https://github.com/jump-cellpainting/datasets ; extra source_4 ORF profiles → https://github.com/jump-cellpainting/jump-orf-data |
| Size | 358.4 TB for the raw dataset |

### 6c. ⭐ The actual parquet URLs (VERIFIED by curl of the manifest)

`https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/manifests/profile_index.csv` — columns `subset,url,etag`. Full verified contents, base `https://cellpainting-gallery.s3.amazonaws.com/cpg0016-jump-assembled/source_all/workspace/profiles/jump-profiling-recipe_2024_a917fa7/`:

| subset | path under that base |
|---|---|
| `orf` | `ORF/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony.parquet` |
| `crispr` | `CRISPR/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony_PCA_corrected/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony_PCA_corrected.parquet` |
| **`compound`** | **`COMPOUND/profiles_var_mad_int_featselect_harmony/profiles_var_mad_int_featselect_harmony.parquet`** |
| `orf_interpretable` | `ORF/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony/profiles_wellpos_cc_var_mad_outlier.parquet` |
| `crispr_interpretable` | `CRISPR/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony_PCA_corrected/profiles_wellpos_cc_var_mad_outlier.parquet` |
| `compound_interpretable` | `COMPOUND/profiles_var_mad_int_featselect_harmony/profiles_var_mad_int.parquet` |
| `all` | *(different recipe commit `jump-profiling-recipe_2024_0224e0f`)* `ALL/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony.parquet` |
| `all_interpretable` | `…_0224e0f/ALL/profiles_wellpos_cc_var_mad_outlier_featselect_sphering_harmony/profiles_wellpos_cc_var_mad_outlier_featselect.parquet` |

From the ETags (multipart part counts) the compound file is by far the largest (338 parts for `compound`, 1,444 for `compound_interpretable`) — expect tens of GB; the `_interpretable` variants are pre-batch-correction and much bigger. **Use `pl.scan_parquet(url)` (polars lazy) rather than downloading** — this is exactly what the official how-to does:
https://broadinstitute.github.io/jump_hub/howto/11_retrieve_profiles.html (loads `profile_index.csv` with polars, filters `subset ∈ {crispr, orf, compound}`, drops `etag`, builds a dict, then `pl.scan_parquet(...).select(pl.len()).collect().item()`).

**JUMP Hub** (= https://broad.io/jump → https://broadinstitute.github.io/jump_hub/), titled "JUMP documentation and examples" / "JUMP Cell Painting Hub". Pages: Dataset Overview; FAQ; Quirks and details; Available genes in JUMP; Available chemicals in JUMP; JUMP production metadata; Glossary; **Retrieve JUMP profiles; Add metadata to profiles; Calculate phenotypic activity; Display perturbation images; Explore perturbation clusters; Query genes for more info; protein localization with MisLocus**; JUMP_rr tutorial; Creating a Project Manifest; Mirroring Zenodo Datasets to CPG; Cite.
Dataset overview states: ~115,795 compounds (~5 replicates each, 1–2 replicates at 3–5 sites); ORF reagents for ~12k genes (~5k overlapping CRISPR targets); CRISPR knockdowns of ~8k genes; main cell line U2OS; 12 data-generating centers for cpg0016; 8 positive-control compounds per sample plate. JUMP_rr tables are named `X_features.parquet`, `X_gallery.parquet`, `X_cosinesim….parquet`, `X…significance….parquet` ("full" = all data points).

### 6d. ⭐ JUMP metadata files (all verified HTTP 200)
Base `https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/metadata/`: `compound.csv.gz`, `well.csv.gz`, `plate.csv.gz`, `crispr.csv.gz`, `orf.csv.gz`, `microscope_config.csv`.
- `compound.csv.gz` verified: **8,595,537 bytes, 115,797 lines (= 115,796 compounds + header)**. Columns: `Metadata_JCP2022, Metadata_InChIKey, Metadata_InChI, Metadata_SMILES`. **It contains NO MoA/target column** — you must join to an external annotation source (see §7).
- Repo licence: **CC0 1.0**. Citation: Chandrasekaran et al. 2023, doi:10.1101/2023.03.23.534023, plus the CPG citation guide for individual datasets.
- Repo Zenodo badge: `https://zenodo.org/badge/latestdoi/552371375`. Consortium partners named: Ksilink, Amgen, AstraZeneca, Bayer, Biogen, Broad, Eisai, Janssen, Merck KGaA, Pfizer, Servier, Takeda; supporting: Ardigen, Google Research, Nomic Bio, PerkinElmer, Verily.

### 6e. ⭐⭐ JUMP-MOA — the single best small MoA-labelled control set
- Repo: **https://github.com/jump-cellpainting/JUMP-MOA** (default branch `master`, **not** `main`)
- **90 compounds from 47 distinct MOA classes, on one 384-well plate, 4 replicates per compound** (so replicate retrieval is unconfounded by plate position), recommended concentration **3 µM**. MOA annotations from https://clue.io/repurposing.
- File verified: `https://raw.githubusercontent.com/jump-cellpainting/JUMP-MOA/master/JUMP-MOA_compound_metadata.tsv` — **91 lines (90 compounds + header), 48 distinct values in the `moa` column** (the extra value vs the stated 47 is presumably the control/`NA` level — note the discrepancy). Columns: `broad_sample, InChIKey, pert_iname, pubchem_cid, moa, pert_type, control_type, smiles, InChI`. Also `JUMP-MOA_compound_platemap.tsv` (`well_position, broad_sample, solvent`).
- README explicitly states `moa` is "derived from Broad Drug Repurposing Hub and curated [at] `lincs-cell-painting/.../repurposing_info_external_moa_map_resolved.tsv`" — i.e. the §5 file is the canonical MoA map for both.
- SMILES standardised with the JUMP-CP Standardizer: https://github.com/broadinstitute/monorepo/blob/912315df698cc0f3e9daadcd6ef994a7af94fbdd/libs/smiles/src/smiles/standardize_smiles.py
- The imaging for these 90 compounds is `cpg0002-jump-scope` (16.7 TB, "90 compounds imaged on different microscopes").

### 6f. JUMP-Target
- Repo: **https://github.com/jump-cellpainting/JUMP-Target** (branch `master`). Three lists: JUMP-Target-Compound, JUMP-Target-ORF, JUMP-Target-CRISPR. ORF/CRISPR cover **160 genes** that are targets of the compounds (+15 extra negative-control genes for ORF). Each list fits one 384-well plate.
- **301 compounds total**, of which 46 are controls: `poscon_orf` (6 compounds / 3 genes), `poscon_cp` (26 compounds / 13 genes, from ChemicalProbes.org), `poscon_diverse` (7 pairs = 14 compounds), `negcon` = DMSO. Recommended concentration **5 µM**. n=2 replicates for each of 14 poscon_diverse, n=64 DMSO wells, n=1 for the rest.
- Three versions of the compound list; **JUMP-Target-2-Compound is the one used in JUMP production** — use that layout to avoid layout confounding; match across versions via `InChIKey`.
- Verified file: `https://raw.githubusercontent.com/jump-cellpainting/JUMP-Target/master/JUMP-Target-1_compound_metadata.tsv` (308 lines = 307 compounds + header). Columns: `broad_sample, InChIKey, pert_iname, pubchem_cid, target_list, pert_type, control_type, smiles, InChI`. **⚠️ This file has `target_list` (pipe-delimited gene symbols), NOT `moa`** — I checked programmatically: 0 `moa` and 0 `target` columns. Also present: `JUMP-Target-2_compound_metadata.tsv`. Target annotations from https://clue.io/repurposing.

---

## 7. MoA / target label sources

### Drug Repurposing Hub (CLUE) — the MoA label source
| field | value |
|---|---|
| Paper | **The Drug Repurposing Hub: a next-generation drug library and information resource** — Corsello SM, Bittker JA, Liu Z, Gould J, McCarren P, Hirschman JE, Johnston SE, Vrcic A, Wong B, Khan M, Asiedu J, Narayan R, Mader CC, Subramanian A, Golub TR (2017), *Nature Medicine* 23(4):405–408 |
| DOI | https://doi.org/10.1038/nm.4306 (PMID 28388612, PMC5568558) |
| Portal | https://clue.io/repurposing (app: https://clue.io/repurposing-app) |
| Current stats on page | **4,737 unique compounds, 6,883 total samples, 2,062 protein targets, 641 drug indications**; text mentions ">3,000 clinical drugs" and ">6,000 compound samples" |
| ⚠️ Access | The page **lists no download file names or URLs and no release date**. Subsets of the data tables are exported at intervals and **login is required for download**; real-time access is via a data API needing a user-specific registration key. Exports from some proprietary sources **cannot** be provided due to licensing. |
| ⚠️ Terms | **Non-commercial use only**; commercial applications require contacting `repurposing@broad…`. |
| 👉 Practical workaround | Use the mirrored, login-free, CC0-licensed MoA map in the LINCS repo (§5): `repurposing_info_external_moa_map_resolved.tsv`, 1,570 compounds, verified downloadable. |

### ChEMBL / other annotation sources
The EFAAR benchmarking repo (§8) names its relationship/annotation sources: **Reactome, HuMAP, CORUM, SIGNOR, StringDB** for gene–gene, and **ChEMBL, BindingDB, Guide to Pharmacology** for compound–target. It cites e.g. Reactome 2022 (https://doi.org/10.1093/nar/gkab1028) and CORUM 2019 (https://doi.org/10.1093/nar/gky973). MorphoHELM uses CORUM, HuMAP, REACTOME, SIGNOR, StringDB for the CRISPR pathway-enrichment task.
You also have a **ChEMBL MCP server** available in this session (`mcp__ChEMBL__get_mechanism`, `compound_search`, `target_search`) — the `get_mechanism` tool is the direct route to mechanism-of-action per compound, keyed by ChEMBL ID. I did not need to call it for this dataset inventory, but it is the obvious way to enrich an InChIKey/SMILES list with MoA at hackathon time.

---

## 8. MoA-prediction benchmarks, leaderboards and methods papers

### MorphoHELM (the newest comprehensive benchmark) ⭐
| field | value |
|---|---|
| Title | **MorphoHELM: A Comprehensive Benchmark for Evaluating Representations for Microscopy-Based Morphology Assays** |
| Authors | Emre Hayir, Lorin Crawford, Alex X. Lu |
| Submitted | 2026-05-18 (v1); v2 dated 2026-11-23 |
| arXiv | https://arxiv.org/abs/2605.15383 · PDF https://arxiv.org/pdf/2605.15383v2 |
| Code | **https://github.com/microsoft/MorphoHELM** (MIT licence) |
| Datasets used | **CPG0016** (splits: `cpg-tgt2`, `cpg-crispr`, `cpg-compound`, `cpg-moa`) and **BBBC036** |
| Tasks | **MoA enrichment (BBBC036 + cpg-MoA)**; CRISPR pathway enrichment (CORUM, HuMAP, REACTOME, SIGNOR, StringDB); kNN replicate retrieval (Recall@1); replicate mAP; negative-control mAP. Each task is evaluated **at several levels of batch effect**. |
| Models compared | DINOv2 (ViT-B/14, CLS + patch tokens, + a 448 variant), ResNet-101, untrained ResNet-101, VGG19 (disabled in streamlined config), **OpenPhenom, CLOOME, SubCell**, and **CellProfiler** features |
| Headline finding | Models strong on some kinds of biological signal are weaker on others; **no existing model beats classic computer-vision approaches across all settings** |
| Pipeline (exact commands on the README) | `python data_installation/download_illum_corrected.py --dataset cpg0016 --metadata-root … --cpg-output-root … --plates … --validate` (use `--dataset bbbc036` + `--bbbc036-output-root` for BBBC036) → `python raw_to_huggingface/transform_dataset.py --dataset … --raw-root … --output-root … --plate …` → `python feature-extraction/src/run_inference_splits.py --config feature-extraction/configs/inference_splits.yaml --splits cpg-tgt2,bbbc036` (checkpoints in `feature-extraction/checkpoints/`) → `aggregate_splits.py` + `data-preprocessing/src/normalize_splits.py` → `benchmarks/enrichment/run_enrichment_sweep.py`, `benchmarks/replicate_analysis/run_replicate_analysis_sweep.py`, `paper/Cellprofiling_Benchmark/scripts/generate_paper_graphs.py`. Deps in `requirements.txt`. Repo also contains `MorphoHELM_preprint.pdf`. |
| ⚠️ | The repo has **no description text** and the README does not state the number of MoA classes. |

### EFAAR benchmarking (Recursion)
- Repo: **https://github.com/recursionpharma/EFAAR_benchmarking** — "External repo for the EFAAR benchmarking paper". **Apache-2.0** (annotation sources and `notebooks/data` have separate LICENSE files). Install: `pip install efaar_benchmarking` (also on PyPI).
- Builds + benchmarks whole-genome perturbation maps for **GWPS, cpg0016, cpg0021**; ships **128-dim PCA-TVN maps** for each. RxRx3 embeddings come as per-plate parquet in a separate `embeddings.tar`; all but 733 genes are anonymised there.
- Paper link given on the repo: **https://www.biorxiv.org/content/10.1101/2022.12.09.519400v1**
- ⚠️ The repo never expands the acronym "EFAAR", and does not itself mention a compound–gene activity benchmark (only ChEMBL/BindingDB/GtoPdb as annotation sources).

### RxRx3-core (zero-shot drug–target interaction benchmark)
| field | value |
|---|---|
| Title | **RxRx3-core: Benchmarking drug-target interactions in High-Content Microscopy** |
| Authors | Oren Kraus, Federico Comitani, John Urbanik, Kian Kenyon-Dean, Lakshmanan Arumugam, Saber Saberian, Cas Wognum, Safiye Celik, Imran S. Haque |
| Venue | **LMRL Workshop @ ICLR 2025**; arXiv:2503.20158 (q-bio.QM), v1 26 Mar 2025, v2 30 May 2025 |
| arXiv | https://arxiv.org/abs/2503.20158 |
| Content | Curated/compressed subset of RxRx3, ~18 GB: **222,601 microscopy images, 736 CRISPR knockouts, 1,674 compounds at 8 concentrations**, HUVEC, 6-channel |
| Task | **Zero-shot drug–target interaction (DTI) prediction** |
| Benchmark code | EFAAR_benchmarking repo; also on **Polaris** as `rxrx-compound-gene-activity-benchmark` |

### Kaggle competitions
- **Mechanisms of Action (MoA) Prediction** — https://www.kaggle.com/competitions/lish-moa — verified title and tagline ("Can you improve the algorithm that classifies drugs based on their biological activity?"). **⚠️ I could not verify the data files, feature counts (g-/c-), number of MoA target columns, sample counts, prize or metric** — Kaggle serves only page metadata to fetchers. Note this competition uses **L1000 gene expression + cell-viability features, not Cell Painting images** — relevant as a modelling template (multi-label MoA, log-loss) rather than as morphology data. A 4th-place solution repo is public: https://github.com/e-mon/lish-moa
- **Recursion Cellular Image Classification** (the NeurIPS 2019 **CellSignal** competition, built on RxRx1) — https://www.kaggle.com/c/recursion-cellular-image-classification (URL as given on rxrx.ai). 1st-place solution: https://github.com/yusuf1759/kaggle-rcic-1st. NeurIPS listing: https://nips.cc/virtual/2019/15914. **⚠️ metric/prize not verified.**

### Other directly relevant MoA-prediction papers (all PubMed-verified)
| Paper | Key facts | DOI |
|---|---|---|
| **Cell-vision fusion: A Swin transformer-based approach for predicting kinase inhibitor mechanism of action from Cell Painting data** — Dee W, Sequeira I, Lobley A, Slabaugh G (2024), *iScience* 27(8):110511 | SwinV2 predicts MoA of **10 kinase inhibitors** straight from images, beating image-based profiles (IBPs). Fusion of images + IBPs + chemical structure: **69.79% accuracy, 70.56% F1**, +4.20%/+5.49% over best IBP method. Gives 3 Cell-Painting-specific training techniques and batch-effect countermeasures. **Closest published analogue to the Enamine task.** | https://doi.org/10.1016/j.isci.2024.110511 |
| **From Retrieval to Reasoning: Agentic Mechanism Prediction from Cell Painting Profiles** — Chen J, Yu B, Liu T, Pham T-H, Wu M, Zhang P (2026-09-29), arXiv:2609.36406 (cs.AI); also NeurIPS 2026 poster https://neurips.cc/virtual/2026/poster/155655 | Reframes Cell Painting MoA prediction as **calibrated evidence reasoning** rather than nearest-neighbour representation matching; retrieved neighbours are treated as rejectable evidence. System = **PhenoAIR**, a reliability-aware multi-agent framework with candidate-centric evidence memory, controller-guided refinement, offline reference-set calibration. **Benchmark built from JUMP Cell Painting profiles + annotations**, evaluated in controlled, realistic and open-world discovery settings; beats representation-matching and LLM baselines in all. ⚠️ No MoA-class count, metrics or code URL on the abstract page. | https://arxiv.org/abs/2609.36406 |
| **CP-Agent: Context-Aware Multimodal Reasoning for Cellular Morphological Profiling under Chemical Perturbations** — Zhang Y, Li Y, Ho PS, See S, Wu Z, Tsia K (2026-06-02), **ICLR 2026** (proceedings: https://proceedings.iclr.cc/paper_files/paper/2026/hash/3441fdbc5c043bff964cbaa029a42686-Abstract-Conference.html) | Agentic multimodal LLM producing mechanism-relevant rationales. Core = **CP-CLIP**, context-aware alignment jointly embedding high-content images + experimental metadata (cell line, dosing schedule). Tasks: treatment discrimination, **MoA discrimination**, rationale/report generation. **Max F1 = 0.896.** ⚠️ Datasets not named in abstract; no code/data URLs; CC BY-NC-ND 4.0. | https://arxiv.org/abs/2606.03435 |
| **Learning representations for image-based profiling of perturbations** — Moshkov N, Bornholdt M, Benoit S, Smith M, McQuin C, Goodman A, Senft RA, Han Y, Babadi M, Horvath P, Cimini BA, Carpenter AE, Singh S, Caicedo JC (2024), *Nat Commun* 15:1594 | Weakly-supervised learning → **Cell Painting CNN**, a reusable conv-net for image-based profiling, trained on images from **five studies**. Evaluated on **three public Cell Painting datasets**; improves downstream performance **up to 30% over classical features** while being more compute-efficient. Training data = `cpg0019-moshkov-deepprofiler` (522 GB, 8.3M single cells). | https://doi.org/10.1038/s41467-024-45999-1 |
| **Cell Painting-based bioactivity prediction boosts high-throughput screening hit-rates and compound diversity** — Fredin Haslum J, Lardeau C-H, Karlsson J, Turkki R, Leuchowius K-J, Smith K, Müllers E (2024), *Nat Commun* 15:3470 | Deep learning on Cell Painting + unrefined single-concentration readouts predicts compound activity across **140 diverse assays**; mean **ROC-AUC 0.744 ± 0.108**, 62% of assays ≥0.7, 30% ≥0.8, 7% ≥0.9. Often achievable from **brightfield alone**. Cell-based assays and **kinase targets** are particularly predictable. | https://doi.org/10.1038/s41467-024-47171-1 |
| **Cell Painting in activated cells illuminates phenotypic dark space and drug mechanisms of action** — Zietek MA, Lohith A, Terciano D, Rabbitts BM, Khadilkar A, MacMillan JB, Lokey RS (2026), *Nat Commun* 17(1):9756 | A549 + **8,387 compounds at 1 and 10 µM**, in resting **and** PMA-activated states → phenotypic effects detectable for **up to 40%** of compounds; combined fingerprints reveal phenotypes for **565 compounds inactive in the resting condition alone**. Introduces CP QC measures. Case study: 2-methoxycinnamaldehyde clusters with glucocorticoid-receptor modulators. **Directly argues that activation state expands MoA-detectable space.** Earlier preprints: bioRxiv https://doi.org/10.1101/2025.05.23.655853 (PMID 40501955) and Research Square https://doi.org/10.21203/rs.3.rs-6734784/v1 (PMID 40678216) — the preprints say ">1,000 compounds" where the final paper says 565; cite the Nat Commun version. | https://doi.org/10.1038/s41467-026-76252-6 |
| **Computational prediction of mutagenicity through comprehensive cell painting analysis** — Cerisier N, Truong E, Watanabe T, Oshiro T, Takahashi T, Ito S, Taboureau O (2025), *Mutagenesis* 40(4):560–574 | Uses the **Broad 30,000-molecule dataset** + a **US-EPA dataset of 1,200 chemicals at multiple concentrations**. XGBoost > RF/SVM; selecting the **phenotypic altering concentration (PAC)** per compound significantly improved accuracy; beat VEGA and CompTox QSAR for most compounds. Useful precedent for the "pick the right dose per compound" trick. | https://doi.org/10.1093/mutage/geaf014 |
| **CHAMMI: A benchmark for channel-adaptive models in microscopy imaging** — Chen Z, Pham C, Wang S, Doron M, Moshkov N, Plummer BA, Caicedo JC | arXiv:2310.19224 (cs.CV), v1 2023-10-30, v2 2024-01-16; **NeurIPS 2023 Datasets & Benchmarks** (https://proceedings.neurips.cc/paper_files/paper/2023/hash/3ecca655ac67685fdc2155da0eceda6b-Abstract-Datasets_and_Benchmarks.html). Varied-channel single-cell images + biologically relevant evaluation framework; channel-adaptive models generalise better out-of-domain and can be more compute-efficient. **Dataset: https://doi.org/10.5281/zenodo.7988357 ; evaluation API: https://github.com/broadinstitute/MorphEm.git** ⚠️ The arXiv abstract page does not name WTC-11/HPA/CP or give image counts. | https://arxiv.org/abs/2310.19224 |
| **Improving Phenotypic Measurements in High-Content Imaging Screens** — Ando DM et al. (Google), the **TVN (typical variation normalization)** paper; bioRxiv https://www.biorxiv.org/content/10.1101/161422 , Google Research listing https://research.google/pubs/improving-phenotypic-measurements-in-high-content-imaging-screens/ . Established the strong BBBC021 MoA-accuracy result via deep embeddings + TVN. **⚠️ DOI/author list/abstract NOT verified — WebFetch quota exhausted before I could open the page.** | — | **[UNVERIFIED]** |

---

## 9. Recursion RxRx family

From https://www.rxrx.ai/datasets (verified table; note there is **no RxRx3 entry on that page** and `https://www.rxrx.ai/rxrx3` returned a client error):

| Dataset | Perturbations (page text) | Cell types | Compressed size | Licence | Download |
|---|---|---|---|---|---|
| **RxRx3-core** (Nov 2024) | "222,601 microscopy images spanning 736 CRISPR knockouts and 1,674 compounds at 8 concentrations" | HUVEC | 17.5 GB | **Recursion Commercial License** | https://www.rxrx.ai/rxrx3-core ; HF below |
| **RxRx2** (Aug 2020) | "434 soluble factors at 6 concentrations" | HUVEC | ~185 GB | **CC-BY-NC-SA** | https://rxrx.ai/rxrx2#Download |
| **RxRx19b** (Aug 2020) | "1,856 small molecules at 4-6 concentrations in three COVID-19-associated cytokine storm conditions" | HUVEC | ~409 GB | **CC-BY** | https://rxrx.ai/rxrx19b#Download |
| **RxRx19a** (Apr 2020) | "Three viral conditions (active virus, irradiated, mock)" | HRCE, VERO | ~450 GB | **CC-BY** | https://rxrx.ai/rxrx19a#Download |
| **RxRx1** (Jun 2019) | "1,138 siRNAs" | HUVEC, RPE, U2OS, HepG2 | ~46 GB | **Recursion Custom Commercial License** | https://rxrx.ai/rxrx1#Download |

### RxRx1 detail (https://www.rxrx.ai/rxrx1)
**125,510 images**; download is 8-bit PNG, **512×512, 6 channels**; **1,108 siRNAs** each targeting a different gene (⚠️ the same page's comparison table says 1,138 — the page is internally inconsistent); **51 experimental batches**: HUVEC 24, RPE 11, HepG2 11, U2OS 5. 4 × 384-well plates per experiment, 308 wells used per plate, 2 sites per well. Channels: nucleus, ER, actin, nucleolus, mitochondria, Golgi (Hoechst, ConA, Phalloidin, Syto14, MitoTracker, WGA). Originals 2048×2048×6, downsampled 2× then centre-cropped to 512×512. Size: intro says ~296 GB, table says ~46 GB compressed, images zip is 45 GB. **Licence CC BY-NC-SA 4.0.** Exact download URLs:
```
https://storage.googleapis.com/rxrx/rxrx1/rxrx1-metadata.zip          (1 MB)
https://storage.googleapis.com/rxrx/rxrx1/rxrx1-dl-embeddings.zip     (51 MB)
https://storage.googleapis.com/rxrx/rxrx1/rxrx1-images.zip            (45 GB)
```
Schema README: https://github.com/recursionpharma/rxrx-datasets/blob/trunk/rxrx1/README.md . Associated with the NeurIPS 2019 **CellSignal** competition (Kaggle `recursion-cellular-image-classification`). Staining protocol cites Bray et al. 2016. **The rxrx.ai page names no dedicated RxRx1 paper.**

### RxRx3 (full) — from https://github.com/recursionpharma/rxrx-datasets/blob/trunk/rxrx3/README.md
**17,063 genes** (16,328 anonymised; Recursion "may de-anonymize genes in this dataset in the future"), **1,674 known chemical entities at 8 doses**, **HUVEC**, perturbation types CRISPR | COMPOUND, plates 1–48, wells A01–AF48. Images: **2048×2048 16-bit PNG, 6 channels (w1–w6), one site per well, 0.65 µm/px — full download ≈ 83 TB**. Embeddings: `embeddings.tar` (~1.82 GB), parquet per plate with `well_id` + 128 embedding columns, path pattern `gene-001/Plate1/embeddings.parquet`. Metadata: `metadata.csv` with `well_id, experiment_name, plate, address, gene, treatment, SMILES, concentration, perturbation_type, cell_type`. Downloads at **https://rxrx3.rxrx.ai/downloads**. **Licence: Recursion Non-Commercial End User License Agreement** (https://rxrx3.rxrx.ai/static/). Contact info@rxrx.ai. Initial release Jan 2023.
Paper: **Fay MM et al. (2023), "RxRx3: Phenomics Map of Biology", bioRxiv 2023.02.07.527350** → https://www.biorxiv.org/content/10.1101/2023.02.07.527350 . The full text gives: **~2.2 million 6-channel images / 2,222,103 experimental wells**, 17,063 CRISPR knockouts, 1,674 compounds at **8 doses from 0.003 to 10 µM**, HUVEC, 6 channels (Hoechst 33342, Concanavalin A, Phalloidin, SYTO 14, MitoTracker Deep Red, agglutinin). ⚠️ The biorxiv v1 landing page I fetched served only intro/methods excerpts — exact title/author line and DOI string were **not** on that page; title+first author come from the rxrx-datasets README citation, and the DOI is the standard bioRxiv form `10.1101/2023.02.07.527350`. Treat the DOI as **inferred, not directly verified**.

### RxRx3-core on Hugging Face ⭐ best quick-start for images
**https://huggingface.co/datasets/recursionpharma/rxrx3-core**
- ~1.34M rows (1,335,606 — likely 6 channel-images × 222,601 wells; page doesn't state the image count directly). **1,674 compounds, 735 genes** (abstract says 736 — one off), HUVEC, 6-channel Cell Painting.
- Ships **precomputed image embeddings from OpenPhenom, MAE-L/8 and MAE-G/8**.
- Size: description says "less than 18Gb", the file-size field shows **23.1 GB**. ⚠️ **Licence not stated on the dataset card** (the rxrx.ai table says "Recursion Commercial License").
- Load:
```python
from datasets import load_dataset
rxrx3_core = load_dataset("recursionpharma/rxrx3-core")
# embeddings + metadata load separately:
# hf_hub_download(... "metadata_rxrx3_core.csv")
# hf_hub_download(... "OpenPhenom_rxrx3_core_embeddings.parquet")  -> pandas
```

---

## 10. Tooling you'll need

| Tool | Reference |
|---|---|
| **Pycytominer** — the profiling library | **Reproducible image-based profiling with Pycytominer** — Serrano E, Chandrasekaran SN, Bunten D, …, Singh S, Way GP (2025), *Nature Methods* 22(4):677–680. DOI https://doi.org/10.1038/s41592-025-02611-8 (PMID 40032995, PMC12121495). Preprint arXiv:2311.13417. Repo https://github.com/cytomining/pycytominer |
| **Cell Painting protocol** (what the 5 channels/~1,500 features are) | **Cell Painting, a high-content image-based assay for morphological profiling using multiplexed fluorescent dyes** — Bray M-A, Singh S, Han H, Davis CT, Borgeson B, Hartland C, Kost-Alimova M, Gustafsdottir SM, Gibson CC, Carpenter AE (2016), *Nature Protocols* 11(9):1757–74. DOI https://doi.org/10.1038/nprot.2016.105 (PMID 27560178, PMC5223290). **6 dyes, 5 channels, 8 cellular components, ~1,500 morphological features per cell.** |
| **OpenPhenom-S/16** — open foundation model for Cell Painting ⭐ | https://huggingface.co/recursionpharma/OpenPhenom . Channel-agnostic masked autoencoder (**CA-MAE**) with **ViT-S/16** encoder, channelwise cross-attention giving a per-channel representation. Trained on **RxRx3 + JUMP-CP ORF + JUMP-CP CRISPR**. Input **uint8 (batch, C, 256, 256)**, tested with C = 1, 4, 6, 11; output **384 features/image**, or 384 × C with `return_channelwise_embeddings=True`. Can predict missing Cell Painting channels. **Licence: Non-Commercial End User License Agreement.** Load: `AutoModel.from_pretrained("recursionpharma/OpenPhenom", trust_remote_code=True, device_map="auto")`. Paper: Kraus O, Kenyon-Dean K, Saberian S, Fallah M, McLean P, Leung J, Sharma V, Khan A, Balakrishnan J, Celik S, et al., **"Masked Autoencoders for Microscopy are Scalable Learners of Cellular Biology", CVPR 2024, pp. 11757–11768** — https://openaccess.thecvf.com/content/CVPR2024/html/Kraus_Masked_Autoencoders_for_Microscopy_are_Scalable_Learners_of_Cellular_Biology_CVPR_2024_paper.html |
| Others listed on the AWS registry | DeepProfiler https://github.com/cytomining/DeepProfiler · Distributed-CellProfiler https://github.com/CellProfiler/Distributed-CellProfiler · profiling-recipe https://github.com/cytomining/profiling-recipe · profiling handbook https://cytomining.github.io/profiling-handbook/ · BBBC021 Morpheus exercise https://github.com/broadinstitute/BBBC021_Morpheus_Exercise/blob/main/MorpheusExerciseWritten.pdf · forum https://forum.image.sc · COBA videos https://www.youtube.com/c/COBACenterforOpenBioimageAnalysis/videos |
| JUMP-CP download helpers (third-party) | https://github.com/gwatkinson/jump_download · PyPI `jump-image-datasets` https://pypi.org/p/jump-image-datasets · a JUMP_CPG Zenodo mirror https://zenodo.org/records/19368952 **[contents not verified]** · https://github.com/srijitseal/JUMPCPdatasets **[contents not verified]** |

---

## 11. EU-OPENSCREEN bioactives (cpg0036) — an underused, MoA-annotated, right-sized resource ⭐

| field | value |
|---|---|
| Paper | **Morphological profiling data resource enables prediction of chemical compound properties** — Wolff C, Neuenschwander M, Beese CJ, Sitani D, Ramos MC, Srovnalova A, Varela MJ, Polishchuk P, Skopelitou KE, Škuta C, Stechmann B, Brea J, Clausen MH, Dzubak P, Fernández-Godino R, Genilloud O, Hajduch M, Loza MI, Lehmann M, Peter von Kries J, Sun H, **Schmied C** (2025), *iScience* 28(5):112445 |
| DOI | https://doi.org/10.1016/j.isci.2025.112445 (PMID 40384930, PMC12084007) |
| Content | Cell Painting profiles for the **curated, well-annotated EU-OPENSCREEN Bioactive compound collection**, generated at **four imaging sites** on high-throughput confocal microscopes in **Hep G2 and U2 OS**. Profiles are correlated with overall activity, cellular toxicity, **several specific MOAs, and protein targets** — the paper explicitly pitches the dataset for MOA exploration. |
| Preprint | https://www.biorxiv.org/content/10.1101/2024.08.27.609964 — "Morphological Profiling Dataset of EU-OPENSCREEN Bioactive Compounds Over Multiple Imaging Sites and Cell Lines" |
| ⭐ Zenodo (processed profiles) | https://zenodo.org/record/13309565 — **DOI https://doi.org/10.5281/zenodo.19347244**, version **3.0.0**, published 31 Mar 2026, **CC BY 4.0**, total **5.1 GB**. Files: `Aggregated_Profiles.zip` (1.3 GB), `Profile_Analysis.zip` (29.5 MB), `Profile_Analysis_Figures.zip` (41.9 MB), `Profile_Analysis_Results.zip` (3.6 GB), `QC_Correlation_Controls.zip` (11.7 MB), `QC_Platemaps.zip` (11.3 MB), `Suplementary_Material.zip` (7.2 MB). ⚠️ Zenodo lists the author as **Christopher Schmied** only (the iScience paper has 22 authors), and the record does not state the compound/profile/well counts. There is a sibling record https://zenodo.org/records/13309566 I did not open. |
| Images | `s3://cellpainting-gallery/cpg0036-EU-OS-bioactives/` — **2,464 EU-OPENSCREEN compounds, HepG2 + U2OS, 3.5 TB** |
| Why it matters here | **1.3 GB of aggregated profiles, CC BY 4.0, two cell lines, four sites, with MOA and target annotations.** This is arguably the best licence/size/annotation trade-off in the whole list after the LINCS consensus files. |

---

## 12. ⭐ What is realistically usable in a 24–48 h hackathon

**Rule of thumb: never touch raw images.** cpg0016 is 358 TB; cpg0004 images are 65.7 TB; RxRx3 full is 83 TB. Even one BBBC021 plate ZIP is ~750 MB × 55.

### Tier 1 — download and model within the first hour (precomputed profiles, tens of MB)

1. **LINCS consensus profiles (cpg0004) — the single best starting point.**
   ```bash
   git clone https://github.com/broadinstitute/lincs-cell-painting.git
   cd lincs-cell-painting && git lfs pull --include "consensus/2016_04_01_a549_48hr_batch1/*"
   ```
   Gives ~60–70 MB per file, one row per **compound × dose**, A549, 1,571 compounds, 6 doses, pycytominer-normalised and feature-selected. Pick `..._consensus_modz_dmso.csv.gz` (MODZ aggregation + DMSO normalisation) as the default.
   Then join MoA labels (no auth needed, CC0):
   ```bash
   curl -LO https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/metadata/moa/repurposing_info_external_moa_map_resolved.tsv
   ```
   You now have a **supervised multi-label MoA classification problem on ~1,570 compounds**, ready in minutes. This mirrors Way et al. 2022 exactly, so you have a published baseline to compare against.
   ⚠️ Git-LFS, not plain `git clone`. The Zenodo zip (110.9 MB) will **not** contain the real data.

2. **BBBC021 MoA labels + metadata** — 3 tiny CSVs, no auth:
   ```bash
   curl -LO https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_moa.csv
   curl -LO https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_image.csv
   curl -LO https://data.broadinstitute.org/bbbc/BBBC021/BBBC021_v1_compound.csv
   ```
   103 compound–concentration pairs, 38 compounds, 12 MoA. Use as the **evaluation/leaderboard set** (every paper since 2013 reports NSC leave-one-compound-out accuracy on it) rather than as training data — 38 compounds is too few to train on. **Licence caveat: © AstraZeneca; verify before prize submission.** Profiles: `s3://cellpainting-gallery/cpg0010-caie-drugresponse/.../workspace/profiles/<batch>/<plate>/<plate>_normalized.csv.gz`.

3. **BBBC036 ground truth** — `curl -LO https://data.broadinstitute.org/bbbc/BBBC036/BBBC036_v1_DatasetGroundTruth.csv` (132 KB, **1,553 MoA-annotated compounds**). Pair with the GigaDB profiles at http://gigadb.org/dataset/100351 for a U2OS MoA set that's an order of magnitude bigger than BBBC021. This is MorphoHELM's MoA-enrichment benchmark, so your numbers are directly comparable to a 2026 benchmark paper.

4. **JUMP-MOA labels** — `curl -LO https://raw.githubusercontent.com/jump-cellpainting/JUMP-MOA/master/JUMP-MOA_compound_metadata.tsv` (90 compounds, 47 MoA classes, 4 intra-plate replicates). Tiny but it is the clean, position-unconfounded replicate-retrieval control set. Mind the `master` branch.

5. **EU-OPENSCREEN `Aggregated_Profiles.zip`** (1.3 GB, CC BY 4.0) from https://zenodo.org/record/13309565 — two cell lines, four sites, MOA + target annotations. Good second dataset for a cross-cell-line generalisation claim.

### Tier 2 — feasible in a few hours if you stream, don't download

6. **JUMP cpg0016 compound profiles via lazy parquet.** Do **not** `aws s3 cp` this. Instead:
   ```python
   import polars as pl
   idx = pl.read_csv("https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/manifests/profile_index.csv")
   url = idx.filter(pl.col("subset") == "compound")["url"][0]
   # = https://cellpainting-gallery.s3.amazonaws.com/cpg0016-jump-assembled/source_all/workspace/
   #   profiles/jump-profiling-recipe_2024_a917fa7/COMPOUND/profiles_var_mad_int_featselect_harmony/
   #   profiles_var_mad_int_featselect_harmony.parquet
   lf = pl.scan_parquet(url)
   print(lf.select(pl.len()).collect().item())
   ```
   Then `curl -LO https://raw.githubusercontent.com/jump-cellpainting/datasets/v0.9.0/metadata/compound.csv.gz` (8.6 MB, 115,796 rows, `Metadata_JCP2022 / InChIKey / InChI / SMILES`) and `well.csv.gz`, `plate.csv.gz` for the joins. **cpg0016 metadata has no MoA column** — join by InChIKey to the Repurposing MoA map (§5/§7) or query ChEMBL `get_mechanism`. Use the batch-corrected (`…_harmony`) variant, not `_interpretable`, unless you specifically need pre-correction features (which are several times larger).

7. **RxRx3-core from Hugging Face** (~18–23 GB) if you want actual images or Recursion's precomputed OpenPhenom/MAE embeddings. The embeddings parquet alone is small and lets you skip GPU feature extraction entirely. **Non-commercial licence.**

8. **Images for a handful of plates only**, e.g.
   ```bash
   aws s3 cp --recursive s3://cellpainting-gallery/cpg0000-jump-pilot/source_4/images/2020_11_04_CPJUMP1/images/BR00116991__2020-11-05T19_51_35-Measurement1/ . --no-sign-request
   ```
   One plate is enough for a demo/figure. Don't plan a 48 h project on raw-image training.

### Tier 3 — do NOT attempt in 48 h
cpg0016 raw images (358 TB), cpg0004 raw images (65.7 TB), RxRx3 full (83 TB), cpg0001 (40 TB), cpg0021 periscope (56 TB), full MorphoHELM reproduction (it re-downloads and re-corrects cpg0016 plates and runs inference with 8+ models).

### Recommended 48 h plan
LINCS consensus MODZ-DMSO profiles + Repurposing MoA map → multi-label MoA classifier (baseline: k-NN / cosine-similarity retrieval, then gradient boosting, then a shallow MLP) → evaluate with **replicate mAP and MoA-enrichment / NSC leave-one-compound-out** (the metrics MorphoHELM and Ljosa 2013 use, so your numbers are comparable) → validate transfer on **BBBC036** (U2OS, 1,553 compounds) and report the **BBBC021 12-MoA** number as the recognised headline figure → if GPU time allows, add **OpenPhenom embeddings** on a few JUMP plates and show a fusion model, following the Cell-vision fusion recipe (images + profiles + chemical structure, which is exactly Enamine's "predict MoA of an unknown molecule" framing). Guard against batch effects explicitly (spherizing / Harmony / TVN) — every benchmark paper above identifies it as the dominant failure mode.

---

## 13. Explicitly NOT verified / corrections to the brief

- **BBBC043 does not appear to exist.** Absent from the BBBC index; the URL errored. Remove it from the plan.
- **LINCS compound count**: the brief says 1,327; the Way 2022 paper abstract says **1,327 small molecules**, the lincs-cell-painting repo says **1,571 compounds**, the CPG README says **1,571**, and the MoA map file has **1,570 rows**. Both numbers are "correct" for different slices (1,327 is likely the profiled-in-both-assays set). Use 1,571 for the morphology-only dataset.
- **JUMP compound count** varies by source: 115,796 (title/metadata file, exact), 116,750 (preprint Methods), ">116,000" (Results), "116,000+" (CPG README), "~115,795" (JUMP Hub). Lab count 12 vs 11 is inconsistent within the same preprint.
- **RxRx1 siRNA count** is 1,108 vs 1,138 on the same rxrx.ai page; **RxRx1 size** is quoted as ~296 GB, ~46 GB and 45 GB on the same page; **RxRx3-core gene count** is 735 (HF card) vs 736 (arXiv abstract); **RxRx3-core size** is "<18 GB" vs 23.1 GB on the same HF page.
- **Kaggle lish-moa and recursion-cellular-image-classification**: only titles/URLs verified. Data files, feature counts, class counts, metrics and prizes **not verified** — Kaggle serves fetchers metadata only.
- **Ando et al. TVN paper**: title, bioRxiv URL and Google Research URL seen in search results, but I hit the WebFetch quota before opening the page. **DOI, authors and abstract unverified.**
- **RxRx3 (full) DOI** `10.1101/2023.02.07.527350`: inferred from the bioRxiv URL path and the rxrx-datasets README citation, **not directly read off a DOI field**.
- **Drug Repurposing Hub**: no download URLs or file names are published on https://clue.io/repurposing; login required; **non-commercial only**. Use the CC0 LINCS mirror instead.
- **S3 listings could not be exercised directly** — the agent proxy in this session blocks `cellpainting-gallery.s3.amazonaws.com` and `github.com` API hosts (`raw.githubusercontent.com` works). All S3 paths above come from the official documentation pages or the verified `profile_index.csv`, not from a live `aws s3 ls`. Verify prefixes with `aws s3 ls --no-sign-request` on an unrestricted network.
- **`https://broadinstitute.github.io/cellpainting-gallery/datasets.html`** could not be read (client error) — the per-dataset S3-prefix/data-type table from that page is missing from this report. The accession/size table in §1 comes from the GitHub README instead.
- The AWS registry page lists one odd documentation link, `https://scigantic.com/archive/c93d12b0-...` — I did not open it and cannot vouch for it. Treat with caution.
- **cpg0016 parquet file sizes** are inferred from S3 multipart ETag part counts, not from a `Content-Length`.
- **BBBC036 / BBBC037 citation years** are inconsistent on their own BBBC pages ("Bray et al. 2018" / "Rohban et al. 2018" in the recommended-citation text vs 2017 in the publication entries). Cite 2017 for both.

No files were written to disk for this task beyond throwaway downloads under `/tmp` on the cloud workspace (`/tmp/moa.tsv`, `/tmp/rp.tsv`, `/tmp/c.gz`, `/tmp/jt1.tsv`), which are not deliverables and are not on the user's computer.
