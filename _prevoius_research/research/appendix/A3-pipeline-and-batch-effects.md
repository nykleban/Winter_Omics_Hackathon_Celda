# Cell Painting → MoA: the CLASSICAL / ENGINEERING pipeline — verified source pack

All DOIs/URLs below came from tool results I actually saw (PubMed MCP metadata + full text, WebFetch of the publisher/preprint page, or `raw.githubusercontent.com` fetches of the actual file). Anything I could **not** verify is explicitly marked **[UNVERIFIED]**. Attribution note required by the PubMed tool: article metadata and full texts below were retrieved **from PubMed / PubMed Central**, and each DOI is linked.

---

## 0. TL;DR for the hackathon team

1. The whole classical stack is: **CellProfiler (or cp_measure) → CytoTable → pycytominer (aggregate → annotate → normalize → feature_select → consensus) → batch correction (Harmony / Seurat RPCA / sphering) → copairs mAP + 1-NN MoA with NSCB matching.**
2. The single most load-bearing recent paper for you is **Arevalo et al., Nat Commun 2024** — it defines a 4-step "Baseline" preprocessing recipe with exact formulas and says **Harmony and Seurat RPCA** are the methods to pick.
3. The single most load-bearing evaluation paper is **Kalinin et al., Nat Commun 2025** (mAP framework + `copairs`), which gives you **phenotypic activity**, **phenotypic consistency**, **percent retrieved**, and permutation p-values with BH-FDR.
4. For the MoA task specifically: use **NSCB (not-same-compound-not-same-batch) 1-NN** on BBBC021-style data, and **leave-one-compound-out** grouping everywhere — random well splits leak because replicates of the same compound sit in the same plate/well position.

---

## 1. Feature extraction: CellProfiler and the Cell Painting feature set

### 1.1 CellProfiler (original)
- **"CellProfiler: image analysis software for identifying and quantifying cell phenotypes."** Carpenter AE, Jones TR, Lamprecht MR, Clarke C, Kang IH, Friman O, Guertin DA, Chang JH, Lindquist RA, Moffat J, Golland P, Sabatini DM. *Genome Biology* **7**(10):R100, 2006. PMID 17076895, PMC1794559.
- DOI: https://doi.org/10.1186/gb-2006-7-10-r100
- The first free, open-source system for flexible high-throughput cell image analysis; it covers both standard assays (cell count, size, per-cell protein levels) and complex morphological assays (cell/organelle shape, subcellular DNA or protein staining patterns).

### 1.2 CellProfiler 4
- **"CellProfiler 4: improvements in speed, utility and usability."** Stirling DR, Swain-Bowden MJ, Lucas AM, Carpenter AE, Cimini BA, Goodman A. *BMC Bioinformatics* **22**(1):433, 2021. PMID 34507520, PMC8431850.
- DOI: https://doi.org/10.1186/s12859-021-04344-9
- Preprint (where the concrete numbers are stated, fetched and read): https://www.biorxiv.org/content/10.1101/2021.06.30.450416v3
- Concrete numbers from the preprint page: ~**10-fold reduction in total CPU time per image** on a Cell Painting pipeline (measured on 48 image sets); ~**50 % speed-up** on the 3D monolayer tutorial pipeline; `MeasureTexture` per-object measurements went **from minutes down to seconds per image** with unchanged results; the new "faster" Costes colocalization mode returns the same thresholds **in seconds rather than hours**. New/restored modules: `CombineObjects`, `RunImageJMacro`, Sauvola adaptive thresholding + log-transform thresholding option, **up to 60 new shape measurements per object** in `MeasureObjectSizeShape`, rebuilt Workspace Viewer and Test Mode slider.
- Software: https://cellprofiler.org/ ; source: https://github.com/CellProfiler/CellProfiler **[UNVERIFIED — I could not fetch the GitHub repo page; `gh` API is blocked in this session. The canonical pipelines repo below IS verified.]**

### 1.3 The Cell Painting assay and its channels
- **"Cell Painting, a high-content image-based assay for morphological profiling using multiplexed fluorescent dyes."** Bray M-A, Singh S, Han H, Davis CT, Borgeson B, Hartland C, Kost-Alimova M, Gustafsdottir SM, Gibson CC, Carpenter AE. *Nature Protocols* **11**(9):1757–74, 2016. PMID 27560178, PMC5223290.
- DOI: https://doi.org/10.1038/nprot.2016.105
- From the abstract: multiplexes **six fluorescent dyes imaged in five channels**, revealing **eight** cellular components/organelles; automated image analysis measures **~1,500 morphological features** (size, shape, texture, intensity, etc.) per cell. Cell culture + image acquisition = 2 weeks; feature extraction + data analysis = a further 1–2 weeks.

- **"Optimizing the Cell Painting assay for image-based profiling."** Cimini BA, Chandrasekaran SN, Kost-Alimova M, Miller L, Goodale A, Fritchman B, Byrne P, Garg S, Jamali N, Logan DJ, Concannon JB, Lardeau C-H, Mouchet E, Singh S, Shafqat Abbasi H, … Carpenter AE. *Nature Protocols* **18**(7):1981–2013, 2023. PMID 37344608, PMC10536784.
- DOI: https://doi.org/10.1038/s41596-023-00840-9
- Full text read at https://pmc.ncbi.nlm.nih.gov/articles/PMC10536784/ . **The exact channel→stain→compartment table:**
  - **DNA** — Hoechst 33342 (nucleus)
  - **ER** — Concanavalin A / Alexa Fluor 488 (endoplasmic reticulum)
  - **RNA** — SYTO 14 (nucleoli + cytoplasmic RNA)
  - **AGP** — Phalloidin/Alexa 568 **plus** WGA/Alexa 555 (F-actin, Golgi, plasma membrane)
  - **Mito** — MitoTracker Deep Red (mitochondria)
  - Eight compartments total: DNA, cytoplasmic RNA, nucleoli, actin, Golgi, plasma membrane, ER, mitochondria.
- Introduces **Cell Painting v3**: some steps simplified, several stain concentrations reduced (cost saving); two vendors' dyes work equivalently; assay output is robust to many protocol changes. Also: SQLite allows only **2,000 columns per table** (practical constraint on feature table design).

### 1.4 The actual production CellProfiler pipelines (verified files)
- Repo (README fetched and read): https://raw.githubusercontent.com/broadinstitute/imaging-platform-pipelines/master/README.md → https://github.com/broadinstitute/imaging-platform-pipelines
- Folder list (fetched from the repo page): `JUMP_production`, `bbbc021_mcf7_20x_imagexpress`, `cellpainting_a549_20x_imagexpress`, `cellpainting_a549_20x_phenix_bin1`, `cellpainting_a549_20x_with_bf_phenix_bin1`, `cellpainting_a549_20x_with_bf_with_qc_phenix_bin1`, `cellpainting_u2os_20x_imagexpress`, `cellpainting_u2os_20x_imagexpress_cdrp`, `cellpainting_u2os_63x_phenix_bin2`, `cellpainting_KP4_20x_phenix_bin1`, `cellpainting_UMUC9_20x_phenix_bin1`, `cellpainting_adipocytes_20x_phenix_bin2`, `cellpainting_astrocyte_20x_phenix`, `cellpainting_ipsc_20x_phenix_with_bf_bin1{,_cp3,_cp4}`, `cellpainting_min6_63x_phenix_bin2`, `cellpainting_neuralprogenitor_20x_phenix`, `cellpainting_neuron_20x_phenix`, `cellpainting_neuron_63x_phenix`, `cellpainting_snu761_20x_phenix_bin1`, `segmentation_paramorama`, `tracking_neutrophiles_matrix_comparison`.
- **Verified-to-exist pipeline files (HTTP 200 on raw.githubusercontent.com):**
  - https://raw.githubusercontent.com/broadinstitute/imaging-platform-pipelines/master/JUMP_production/JUMP_illum_LoadData_v1.cppipe
  - https://raw.githubusercontent.com/broadinstitute/imaging-platform-pipelines/master/JUMP_production/JUMP_analysis_v3.cppipe
  - https://raw.githubusercontent.com/broadinstitute/imaging-platform-pipelines/master/cellpainting_a549_20x_phenix_bin1/illum_without_batchfile.cppipe
  - https://raw.githubusercontent.com/broadinstitute/imaging-platform-pipelines/master/cellpainting_a549_20x_phenix_bin1/analysis_without_batchfile.cppipe
- **I downloaded and parsed `JUMP_analysis_v3.cppipe` (611 lines). Exact module inventory:**
  `CorrectIlluminationApply` ×2, `IdentifyPrimaryObjects` ×1, `IdentifySecondaryObjects` ×1, `IdentifyTertiaryObjects` ×1, `MaskImage` ×8, `MeasureColocalization` ×1, `MeasureGranularity` ×1, `MeasureImageIntensity` ×1, `MeasureImageQuality` ×2, `MeasureObjectIntensity` ×1, `MeasureObjectIntensityDistribution` ×2, `MeasureObjectNeighbors` ×3, `MeasureObjectSizeShape` ×1, `MeasureObjectSkeleton` ×1, `MeasureTexture` ×1, `Threshold` ×1, `FlagImage` ×1, `OverlayOutlines` ×2, `SaveImages` ×2, `ExportToSpreadsheet` ×1.
  Channel image names in the pipeline: `OrigDNA, OrigER, OrigRNA, OrigAGP, OrigMito, OrigBrightfield`.
  **Exact parameters** (copy these for your own pipeline):
  - `IdentifyPrimaryObjects` (nuclei, on `CorrBlue`): typical diameter **15–90 px**, discard outside range = Yes, declump by **Shape**, dividing lines by **Intensity**, smoothing filter size **10**, suppress local maxima closer than **8 px**, fill holes "After declumping only". Nuclei touching the border are identified but filtered later.
  - `IdentifySecondaryObjects` (cells): **Watershed – Image** on the **RNA** channel, expand primary objects by **10 px**, regularization factor **0.05**.
  - `MeasureGranularity`: images `AGP, BFHigh, BFLow, Brightfield, DNA, ER, Mito, RNA`; objects `Nuclei, Cytoplasm, Cells`; subsampling factor **0.5**, background subsampling **0.5**, structuring element radius **10**, granular spectrum range **16**.
  - `MeasureTexture`: **256 gray levels**, measured on **both whole images and objects**, texture scales **3, 5, 10**.
  - `MeasureObjectIntensityDistribution`: Zernikes = None in the main module, **max Zernike moment 9**, run per compartment (Nuclei, Cytoplasm, Cells).
  - Also 5 extra modules for "special mitochondrial features" including `EnhanceOrSuppressFeatures` → `mito_tubeness` and a radial-distribution measurement on the enhanced Mito image.
- **Feature-set naming convention** you must respect downstream: `<Compartment>_<MeasurementClass>_<...>` with compartments `Cells`, `Cytoplasm`, `Nuclei` (plus optional "non-canonical" compartments which must be `Newcompartment`-style capitalisation — camel case breaks the pipeline; see profiling-recipe README). Measurement classes seen in the pipeline and the feature names: `AreaShape`, `Intensity`, `Texture`, `Granularity`, `Correlation` (colocalization: Manders, RWC, Costes, Pearson, Overlap), `RadialDistribution`, `Neighbors`, `ObjectSkeleton`.
- **Feature count, two verified numbers:** Bray 2016 says **~1,500** features; Arevalo et al. 2024 Methods says the JUMP CellProfiler profiles have **4,762 features** measuring "shape, color, texture, and pixel statistics".

### 1.5 cp_measure — CellProfiler features as a Python API (newer, very useful for a hackathon)
- **"cp_measure: API-first feature extraction for image-based profiling workflows."** Muñoz AF, Treis T, Kalinin AA, Dasgupta S, Theis F, Carpenter AE, Singh S. arXiv **2507.01163v1**, submitted 1 July 2025 (ICML 2025 CODEML workshop).
- https://arxiv.org/abs/2507.01163
- GitHub: https://github.com/afermg/cp_measure ; PyPI `pip install "cp-measure[numba]"` ; docs https://cp-measure.readthedocs.io
- From the README (fetched): measures cells "the way CellProfiler does: **size and shape, intensity, texture, granularity, radial distribution and colocalization**, for every cell and every channel. You give it images and segmentation masks as arrays, and it returns a table with one row per cell, so you don't need to build a CellProfiler pipeline." The abstract claims "high fidelity" with CellProfiler features; the abstract page does **not** quantify that agreement **[UNVERIFIED: exact fidelity numbers and total feature count]**.
- **Practical hackathon note:** this is the fastest route from raw images + Cellpose masks to CellProfiler-comparable features inside a notebook.

### 1.6 DeepProfiler (the deep alternative in the same ecosystem)
- GitHub README fetched: https://github.com/cytomining/DeepProfiler
- v0.5.1 is maintenance-only: **training, the plugin system and CometML were removed; the only supported use case is feature extraction with the Cell Painting CNN v1 checkpoint (EfficientNet B0)**. Requires Python 3.11 and TensorFlow 2.10–2.15. For training, use the `v0.3.0` tag.
- Cell Painting CNN weights on Zenodo: https://doi.org/10.5281/zenodo.7114558 ; example data https://doi.org/10.5281/zenodo.7515132
- Handbook: https://cytomining.github.io/DeepProfiler-handbook/ ; examples https://github.com/broadinstitute/DeepProfilerExperiments
- Paper linked from the README: Nature Communications https://www.nature.com/articles/s41467-024-45999-1 (Cell Painting CNN / DeepProfiler) **[UNVERIFIED: I did not fetch that article's metadata, so treat the author list/title as unconfirmed.]**

---

## 2. pycytominer — the bioinformatics layer

- **"Reproducible image-based profiling with Pycytominer."** Serrano E, Chandrasekaran SN, Bunten D, Brewer KI, Tomkinson J, Kern R, Bornholdt M, Fleming SJ, Pei R, Arevalo J, Tsang H, Rubinetti V, Tromans-Coia C, Becker T, Weisbart E, Bunne C, Kalinin AA, Senft R, Taylor SJ, Jamali N, Adeboye A, Abbasi HS, Goodman A, Caicedo JC, Carpenter AE, Cimini BA, Singh S, Way GP. *Nature Methods* **22**(4):677–680, 2025. PMID 40032995, PMC12121495. (Earlier arXiv/preprint version PMID 38045474, arXiv 2311.13417.)
- DOI: https://doi.org/10.1038/s41592-025-02611-8
- GitHub: https://github.com/cytomining/pycytominer ; docs https://pycytominer.readthedocs.io/ ; single-cell walkthrough https://pycytominer.readthedocs.io/en/latest/walkthroughs/single_cell_usage.html ; profiling recipe https://github.com/cytomining/profiling-recipe ; handbook https://cytomining.github.io/profiling-handbook/01-overview.htm ; demo ML repo https://github.com/WayScience/predicting-cell-injury-compounds
- BSD-3-Clause, **95 % test coverage** at time of writing. Built on Pandas, Apache Parquet, SQLAlchemy. Supports Parquet, Parquet dataset dirs, compressed text (`.csv.gz`) and `anndata` (`pip install pycytominer[anndata]`, h5ad/zarr).
- Has processed **CPJUMP1, LINCS and EU-OPENSCREEN**, and "the majority of the currently 31 Cell Painting datasets in the Cell Painting Gallery". Accepts CellProfiler output, and also In Carta and Harmony (the PerkinElmer software) outputs.
- Demo result in the paper: 15-class cell-injury logistic regression; feature selection with `na_cutoff` 5 % + correlation threshold 0.9 **removed 20 features, leaving 352** for training; three independent holdouts (whole plate = 10 random plates, whole treatment, individual wells = 15 per plate); remaining **13,502 wells** split 80/20 (10,801 train / 2,701 test) stratified. Transferred to CPJUMP1 (**19,498 well-level profiles, 781 perturbations**) via **221 common morphology features**, and correctly predicted **22 of 24** ground-truth cytoskeletal-injury wells.

### 2.1 pycytominer API — exactly what I read in the source

Five core functions (from the README): **`aggregate`, `annotate`, `normalize`, `feature_select`, `consensus`** (the paper's Fig. 1C text also calls out the `spherize` utility as "a non-parametric batch effect correction algorithm to adjust for technical variation").

Profile levels: single-cell (one row per cell) → aggregated (one row per well) → consensus (one row per condition).

**`normalize(...)` — verified from `pycytominer/normalize.py`:**
- `avail_methods = ["standardize", "robustize", "mad_robustize", "spherize", "inverse_normal"]`
- defaults: `method="standardize"`, `spherize_method="ZCA-cor"`, `inverse_normal_method="quantile"`
- `inverse_normal_method ∈ {"quantile", "blom", "tukey", "van_der_waerden", "hazen"}`
- `samples=` takes a pandas query string, e.g. `samples="Metadata_broad_sample == 'DMSO'"` — **this is how you do DMSO/negcon-based normalisation.**
- `mad_robustize_fudge_factor` is only used when `method="mad_robustize"`.

**`Spherize` transformer — verified from `pycytominer/operations/transform.py`:**
- `avail_methods = ["PCA", "ZCA", "PCA-cor", "ZCA-cor"]`, default `method="ZCA"` in the class / `"ZCA-cor"` via `normalize()`, `epsilon=1e-6`, `center=True`. `PCA-cor`/`ZCA-cor` **require** `center=True`. Based on a custom ZCA function (https://github.com/mwv/zca) and the whitening formulation in arXiv:1512.00809.

**`feature_select(...)` — verified from `pycytominer/feature_select.py`:**
- `all_ops = ["variance_threshold", "frequency_threshold", "correlation_threshold", "drop_na_columns", "blocklist", "drop_outliers", "noise_removal"]`
- defaults: `na_cutoff=0.05`, `corr_threshold=0.9`, `corr_method="pearson"`, `freq_cut=0.05`, `unique_cut=0.01`, `outlier_cutoff=500.0`, `min_variance=1e-6`, `operation="variance_threshold"`
- `noise_removal` requires **both** `noise_removal_perturb_groups` and `noise_removal_stdev_cutoff`.
- `variance_threshold(profiles, features="infer", samples="all", min_variance=1e-6)` wraps sklearn `VarianceThreshold`.
- `correlation_threshold(..., threshold=0.9, method="pearson")` — "Exclude features that have correlations above a certain threshold".
- `get_na_columns(..., cutoff=0.05)` — drops features whose NA proportion exceeds the cutoff (cutoff must be in [0,1]).
- Blocklist: `Blocklist` class in `pycytominer.cyto_utils.blocklist` supports custom YAML registries and combining named lists with explicit feature exclusions.

**The actual blocklist file (downloaded, 56 lines = header + 55 features):** https://raw.githubusercontent.com/cytomining/pycytominer/main/pycytominer/data/blocklist_features.txt
It consists of **`Nuclei_Correlation_Manders_*` and `Nuclei_Correlation_RWC_*` for all 20 ordered channel pairs (AGP/DNA/ER/Mito/RNA), plus `Nuclei_Granularity_14/15/16_<channel>`** — i.e. the known-unstable Manders/RWC colocalization measures on nuclei and the highest granularity spectrum bins.

**CLI (verified in README):** `pycytominer aggregate|annotate|normalize|feature_select|consensus`, list args comma-delimited (`--features`, `--strata`, `--replicate_columns`, `--operation`), output format inferred from `--output_file` extension (`.csv`/`.tsv`/`.gz` → CSV, `.h5ad`/`.zarr` → AnnData, else Parquet), override with `--output_type`. Example invocations in the README:
```
pycytominer aggregate --strata Metadata_Plate,Metadata_Well
pycytominer annotate  --platemap ... --join_on Metadata_well_position,Metadata_Well
pycytominer normalize --samples "Metadata_treatment == 'control'" --method standardize
pycytominer feature_select --operation variance_threshold,correlation_threshold
pycytominer consensus --replicate_columns Metadata_Plate,Metadata_Well --operation median
```
Loaders: `pycytominer.cyto_utils.load_profiles()` and `load_cytotable_profiles(path, table_name="joined_profiles")`.
Extras: `pip install "pycytominer[collate]"` (needs `cytominer-database==0.3.4`, which is **deprecated**), `pip install "pycytominer[cell_locations]"`.

### 2.2 profiling-recipe — the canonical YAML pipeline config
- https://github.com/cytomining/profiling-recipe (README fetched in full)
- Pipeline functions `pipeline_aggregate()`, `pipeline_annotate()`, `pipeline_normalize()`, `pipeline_feature_select()` wrap the corresponding pycytominer functions.
- **The defaults that encode community best practice:**
  - `compartments: [cells, cytoplasm, nuclei]`
  - `aggregate: {plate_column: Metadata_Plate, well_column: Metadata_Well, method: median, fields: all}` — aggregation via `pycytominer.cyto_utils.cells.SingleCells()`; optional `image_feature_categories: [Count, Intensity]`
  - `normalize: {method: mad_robustize, features: infer, mad_robustize_fudge_factor: 0, image_features: true}` — **whole-plate normalisation**
  - `normalize_negcon:` same block but **normalised to the negative control wells** → produces a parallel `_negcon` output track
  - `feature_select: {level: batch, operations: [variance_threshold, correlation_threshold, drop_na_columns, blocklist]}` — feature selection can be done at `plate`, `batch` or `all` level; **`batch` is the default**
  - `options: {compression: gzip, float_format: "%.5g", samples: all}`
- Output file naming (useful to know what public profiles mean): `<PLATE>_normalized.csv.gz` (whole-plate), `<PLATE>_normalized_negcon.csv.gz`, `<PLATE>_normalized_feature_select_<LEVEL>.csv.gz`, `<BATCH>_normalized_feature_select_<LEVEL>.{csv.gz,gct}` and the `_negcon` variants.
- Metadata inputs: `barcode_platemap.csv` (columns `Assay_Plate_Barcode`, `Plate_Map_Name`, names must not change) and `platemap.txt` (tab-separated, column `well_position` + a user-named perturbation ID column).

### 2.3 CytoTable — getting CellProfiler output into analysis-ready tables
- https://github.com/cytomining/CytoTable (README fetched)
- Manuscript DOI badge in the README: https://doi.org/10.1016/j.patter.2026.101514 (*Patterns*) ; software DOI https://doi.org/10.5281/zenodo.14888111
- `pip install cytotable`
- "harmonizing **CellProfiler (`.csv` or `.sqlite`), cytominer-database (`.sqlite`), DeepProfiler (`.npz`)**, or other sources such as IN Carta output data at scale" → writes **Parquet or AnnData** with a documented data model and referenceable schema, for input into pycytominer.

### 2.4 Distributed-CellProfiler
- https://github.com/DistributedScience/Distributed-CellProfiler (README fetched); docs https://distributedscience.github.io/Distributed-CellProfiler
- Runs dockerised CellProfiler on AWS. Four minimum components: an **SQS queue, an ECS cluster, an S3 bucket, a spot fleet of EC2 instances**. Workflow: `python run.py setup` → `python run.py submitJob files/exampleJob.json` (or `run_batch_general.py`) → `python run.py startCluster files/exampleFleet.json` → `python run.py monitor files/APP_NAMESpotFleetRequestId.json` (keep the monitor running to auto-shutdown). Tasks = CellProfiler **groups**, run in parallel; CloudWatch logging/alarms included.
- The pipelines README explains why each pipeline ships twice: one version with `CreateBatchFiles` **enabled** (`analysis.cppipe`) for the batch-file creation script, one **disabled** (`analysis_without_batchfile.cppipe`) for Distributed-CellProfiler. It also prescribes exact `ExportToSpreadsheet` settings (comma delimiter, no image metadata columns on object files, no Excel size limit, `Representation of Nan/Inf: NaN`, export all measurement types, use object name for file name).

---

## 3. Batch-effect correction

### 3.1 THE benchmark paper
- **"Evaluating batch correction methods for image-based cell profiling."** Arevalo J, Su E, Ewald JD, van Dijk R, Carpenter AE, Singh S. *Nature Communications* **15**(1):6516, 2024. PMID 39095341, PMC11297288.
- DOI: https://doi.org/10.1038/s41467-024-50613-5
- Preprint (earlier, 7 methods, "Harmony consistently outperformed"): https://doi.org/10.1101/2023.09.15.558001 (PMID 37745478) — **note the published version changed the conclusion to Harmony *and* Seurat RPCA.**
- **Ten methods benchmarked** (all borrowed from scRNA-seq), grouped by family:
  - linear: **Combat**, **Sphering**
  - neural: **scVI**, **DESC**
  - mixture-model: **Harmony**
  - mutual-nearest-neighbour: **MNN**, **fastMNN**, **Scanorama**, **Seurat-CCA**, **Seurat-RPCA**
  - BBKNN was **excluded** because it does not correct the underlying data.
- **Requirements that matter operationally:** all methods except Sphering need **batch labels**; **Sphering alone needs negative-control samples**; only **DESC** additionally needs **biological labels** (often unknown at correction time). **fastMNN, MNN, Scanorama and Harmony must re-run over the whole dataset when new profiles arrive**; Sphering, Combat, scVI and DESC do not.
- **Verdict (quoted sense from the Discussion):** nearest-neighbour approaches (Seurat, fastMNN, Scanorama) win on **batch-correction metrics**; **Harmony and Seurat consistently perform well on bio-metrics**; "**We consider Harmony and Seurat RPCA to be noteworthy, obtaining top-three best mean rank metrics for all the scenarios we tested and being computationally efficient.**" **Seurat CCA** gave the best quantitative result in the hardest scenario **but does not scale — they estimate 17 days to process the whole JUMP dataset.** **Seurat RPCA and FastMNN are R-only**, a real adoption barrier for a Python-based team. **Sphering and DESC underperformed the uncorrected Baseline** in the multi-microscope scenario; **MNN and Combat did not differ substantially from Baseline** in Scenarios 2–4.
- **Five scenarios** of increasing difficulty: (1) 13 batches from a single lab (source_6) on the 302-compound Target2 plates, median 21 replicates/compound, batch variable = experimental run; (2–3) across labs; (4) across **microscope types** — "the introduction of multiple microscope types had a strong impact"; (5) laboratory ID as batch variable across five labs — **differences between microscopes were the strongest confounding factor**.
- **Metrics — 4 batch-removal + 6 bio-conservation, all implemented in the `scib` package, each normalised to [0,1], mean-aggregated per category, overall score = 0.4 × batch + 0.6 × bio:**
  - ASW-based: **Silhouette Label** (cluster ID = compound) and **Silhouette Batch** (cluster ID = confounder)
  - **Graph connectivity** (kNN graph connectivity within a compound)
  - **LISI batch** and **LISI label** (Local Inverse Simpson's Index; LISI label is near-constant, variance <1e-3 — they keep it only for completeness)
  - **kBET** (k-nearest-neighbour batch effect test: local vs global distribution of the confounder)
  - **Leiden ARI** and **Leiden NMI** (agreement of Leiden clusters with compound annotations)
  - plus **mAP** as a bio-metric, with cosine similarity, in two flavours: **mAP nonrep** (negatives = wells on the same plate with a different compound) and **mAP control** (negatives = negative controls on the same plate)
  - UMAP used only qualitatively, with an explicit caveat about distortion by extreme dimensionality reduction.
- They also survey alternative direct approaches: Sypetkowski et al.'s **batch generalization** and **batch classification accuracy**, and Kim et al.'s silhouette + graph connectivity + LISI.
- **Pseudo-bulk only:** "we used pseudo-bulk profiles and did not attempt batch correction at the single-cell level due to the computational time required to process up to billions of cells."
- Limitation they flag and you could exploit: all scenarios used **a single batch label**, although the hierarchy is well → plate → batch → source/microscope. "Performing correction at multiple levels, for example, through **iterative merging** where data are first aligned across plates, then across batches, etc., could potentially improve results."

### 3.2 The exact 4-step "Baseline" preprocessing recipe (verbatim from the Methods, this is your default)
Starting from **4,762 CellProfiler features**:
1. **Variation filtering.** Absolute coefficient of variation `C_var = | σ̃ / X̃ |` where `X̃ = median(X)` and `σ̃ = median(|Xᵢ − X̃|)` (i.e. MAD/median). Computed **plate-wise using control wells only**. **Discard any feature with C_var < 1e-3.**
2. **MAD normalisation (robust z-score).** Per plate, compute `X̃` and `σ̃` **from control wells only**, then transform every well: `X̂ᵢ = (Xᵢ − X̃) / σ̃`.
3. **Rank-based inverse normal transformation (INT).** `Yᵢ = Φ⁻¹((rᵢ − c)/(N − 2c + 1))` with `rᵢ` the rank, `N` the number of samples, and **`c = 3/8`** as suggested by Blom.
4. **Feature selection.** `correlation_threshold` from pycytominer: **for feature pairs with correlation > 0.9, drop the feature with the highest total correlation to all other features.**
No data were excluded other than features removed in step 4.

### 3.3 Typical Variation Normalization (TVN) — the other normalisation you must know
- **"Improving Phenotypic Measurements in High-Content Imaging Screens."** Ando DM et al. bioRxiv, 2017. DOI: https://doi.org/10.1101/161422 — page read: https://www.biorxiv.org/content/10.1101/161422v1.full (the page itself did not render the title/author block, so **author list beyond "Ando" is [UNVERIFIED]**, but the method description and numbers below are from the page text).
- **TVN procedure, exactly as described:** compute the transform **only from the negative-control (DMSO) embeddings**, then apply it to all embeddings. (1) **PCA on the negative-control embeddings with no dimensionality reduction** — captures "the axes of variation". (2) **Normalise each PCA axis to zero mean and unit variance** (whitening) — shrinks high-variance axes, amplifies low-variance ones. (3) Apply **correlation alignment (CORAL)** so each batch's negative-control covariance matches the whole-experiment covariance, applying the same alignment to treated embeddings in that batch. (4) Apply to control and treated embeddings alike. Distances: **cosine for classification, Euclidean for dose-response.** (No Mahalanobis distance despite the common description.)
- **Reported 1-NN MoA accuracy with NSC matching: TVN 96 %, Factor Analysis 94 %, "means of" variants 91 % / 90 % / 83 %. Under the stricter NSCB, TVN drops only 96 % → 95 %, whereas Factor Analysis collapses 94 % → 77 %.** This is the clearest demonstration in the literature that **NSC alone is too easy and NSCB is the honest metric.**
- Their image preprocessing (also useful): per-plate per-channel flatfield correction using the **10th percentile** (not the median), Gaussian-blurred with **σ = 50**; divide each image by its flatfield; natural log after setting the minimum to 1.0; clip maximum at 5; rescale to 8-bit. Cell crops = **128×128 patches centred on segmented nuclei**.

### 3.4 Well-position / plate-layout effects (quantified)
From **Kalinin et al. 2025** (Cell Health dataset, 100 CRISPR guides × 6 replicates = 2 replicates in each of 3 plates, 3 cell lines), using mAP "percent retrieved" (share of mAP scores with BH-corrected p < 0.05):
- Global **standardization**: retrieving replicates in a **different well position AND different plate** = **28 %** retrieved (averaged over cell lines); sharing the **same well position** = 46 %; sharing the **same plate** = 44 %.
- Per-plate **MAD robustize**: different-well-different-plate improves to **55 %**, same-plate-different-well **51 %**, but **same-well-position-different-plate inflates to 88 %** — "demonstrating that **well position effects were not addressed by this pre-processing** and may affect downstream analyses."
- **Takeaway for your evaluation design:** if replicates share a well position, your retrieval metric is inflated. Use `pos_diffby`/`neg_diffby` on `Metadata_Well` (and on plate/batch) to block it out.
From **Cimini et al. 2023**: percent matching "is usually less influenced by plate position effects, such as edge effects," which can inflate percent replicating when replicates share well positions. **Barrier wells** (edge reservoirs to even humidity) showed **no consistent difference** in percent replicating or matching between plate manufacturers, and were skipped on cost grounds.

---

## 4. Evaluation: mAP, copairs, and the MoA protocol

### 4.1 The mAP framework
- **"A versatile information retrieval framework for evaluating profile strength and similarity."** Kalinin AA, Arevalo J, Serrano E, Vulliard L, Tsang H, Bornholdt M, Muñoz AF, Sivagurunathan S, Rajwa B, Carpenter AE, Way GP, Singh S. *Nature Communications* **16**(1):5181, 2025. PMID 40467541, PMC12137819.
- DOI: https://doi.org/10.1038/s41467-025-60306-2 — earlier preprint https://doi.org/10.1101/2024.04.01.587631
- Software: `pip install copairs` (Python ≥ 3.11). Repo now at **https://github.com/cytomining/copairs** (the `alxndrkalinin/copairs` README I fetched is the same project and links to the cytomining docs). Docs: https://cytominer.github.io/... → actually **https://cytomining.github.io/copairs/** with sub-pages `examples/`, `map-nulls/`, `ap-null-sampling/`, `ap-performance/`, `api/`.
- **The three tasks, as defined in the paper:**
  - **Phenotypic activity** — does a perturbation retrieve **its own replicates against negative controls**? Needs a minimum of **two replicates** per perturbation. Use it to filter out inactive perturbations and to sanity-check the whole dataset.
  - **Phenotypic consistency** — do perturbations **sharing an annotation (e.g. a known MoA)** retrieve each other **against perturbations with other annotations**? Replicates are first aggregated per perturbation (median per feature).
  - **Phenotypic distinctiveness** — retrieve a perturbation's replicates against **all other active perturbations**.
- **AP definition:** pick one replicate as query, rank the rest by **decreasing similarity (default cosine)**, binarise (replicates = 1, controls = 0), compute Precision@k and Recall@k, then average precision over the ranks containing positives (non-interpolated AUPRC). Average the per-replicate APs → mAP per perturbation.
- **Significance:** one-sided **permutation test** (reshuffle the rank list, p = fraction of permuted mAPs ≥ observed), then **Benjamini–Hochberg FDR**. **"Percent retrieved" = the percentage of samples whose mAP has a corrected p-value below 0.05.** Nominal cutoff 0.05. "Very low values of percent retrieved can indicate widespread assay insensitivity, suboptimal feature extraction, or uncontrolled experimental variation."
- **Benchmarked against** the multidimensional perturbation value (**mp-value**, PCA + Mahalanobis + permutation), **maximum mean discrepancy (MMD)** and **k-means clustering** on simulated data: perturbations with **2–4 replicates**, **12/24/36 controls**, **100–5,000 features**, **1–64 %** of features shifted from 𝒩(0,1) to 𝒩(1,1), 100 simulated perturbations per condition. **mAP matched or beat all three in most scenarios**, and uniquely **improved with more features** whereas mp-value and MMD stagnated or declined. **All methods failed to reach 20 % recall when only a few features were perturbed** → the paper's explicit recommendation: **do dimensionality reduction and feature selection before profile evaluation.** Cosine distance beat Pearson and Euclidean.
- **Real-data anchors you can quote as baselines:** Cell Health CRISPR phenotypic activity **31–70 % retrieved** by cell line (**49 %** average across the three cell lines with all channels); phenotypic consistency of guides targeting the same gene **54–92 %**; `cpg0004` small molecules (1,327 compounds, A549) **34 %** phenotypically active and **32 %** of target genes phenotypically consistent; JUMP `cpg0016[orf]` (15,136 ORFs, 12,602 genes, U2OS) **56 %** active but only **4 %** of CORUM protein complexes consistent. Also: per-channel ablation (drop-one-channel vs only-one-channel) is done with the same mAP machinery; mAP significance was **somewhat negatively correlated with CERES gene-essentiality scores**.

### 4.2 copairs API — verified from the source
```python
from copairs.map import average_precision, mean_average_precision
```
`average_precision(meta, feats, pos_sameby, pos_diffby, neg_sameby, neg_diffby, batch_size=20000, distance="cosine", progress_bar=True, return_pairs=False, backend="numpy"|"numba"|"cuda", max_workers=None)`
- `pos_sameby` — metadata columns defining positive pairs (e.g. the compound ID column).
- `pos_diffby` — "typically left empty", but set it to e.g. batch/plate/well columns **to force positives to come from different batches** (this is how you implement NSCB-style blocking).
- `neg_sameby` — typically empty.
- `neg_diffby` — columns that must differ for a negative pair (e.g. the compound column and treatment index, so negatives are compound-vs-DMSO and not compound-vs-compound).
- Values must be finite; cosine/abs-cosine need non-zero rows, correlation needs non-constant rows.

`mean_average_precision(ap_scores, sameby, null_size, threshold, seed=0, progress_bar=True, max_workers=None, pos_pairs=None, null="permutation", pairs=None, backend=None, max_reference_profiles=16384, pool_memory_budget=4GiB, key_table_memory_budget=256MiB)` — groups the AP scores by `sameby`, builds the null, and applies **Benjamini–Hochberg FDR**; `threshold` is the p-value cutoff. With `null_size=0` the statistics are NaN and correction is skipped.
Other public pieces: `copairs.map.multilabel`, `apply_fdr_correction`, `apply_hierarchical_fdr_correction`, `mean_average_precision_hierarchical`, `get_map_pvalue`, and `copairs.matching.Matcher` / `MatcherMultilabel` / `find_pairs` / `assign_reference_index` (DuckDB-backed pair finding).

### 4.3 cytominer-eval (deprecated but still the clearest source for enrichment/grit)
- https://github.com/cytomining/cytominer-eval — **README opens with "This package is deprecated and will no longer be supported. Please use at your own risk!"** Docs: https://cytominer-eval.readthedocs.io/en/latest/ ; demos https://github.com/cytomining/cytominer-eval/tree/master/demos ; `pip install cytominer-eval`
- Single API: `evaluate(profiles, features, meta_features, replicate_groups, operation=...)`.
- Metric operations listed in the README: **replicate reproducibility, precision/recall, mp-value, grit, enrichment, hit@k**.
- From the source I read:
  - `enrichment(similarity_melted_df, replicate_groups, percentile)` — "**based on the fisher exact odds score** … calculates how much better the distribution of correct connections is compared to random". Thresholds the similarity matrix at the given **percentile of top connections** and returns **percentile, threshold, odds ratio and p value**. (This is the "folds of enrichment" style metric.)
  - `grit(similarity_melted_df, control_perts, profile_col, replicate_group_col, replicate_summary_method="mean")` — "phenotype strength of replicate profiles along two distinct axes: similarity to other perturbations that target the same larger group (e.g. gene, MOA), with respect to similarity to control perturbations". `control_perts` defines the null; `replicate_group_col` is the higher-order grouping (target gene) vs `profile_col` (guide).
  - `precision_recall(similarity_melted_df, replicate_groups, groupby_columns, k)` — precision/recall at k; the docstring notes you can compute it **per sample (default) or at the MoA level**.
  - Everything consumes the long-format matrix from `cytominer_eval.transform.transform.metric_melt`.
  - `hit_at_k.py` is **not** at that path (404) — **[UNVERIFIED: the exact module path for hit@k.]**

### 4.4 percent replicating / percent matching (the older, still widely used metrics)
Definitions read in full at https://pmc.ncbi.nlm.nih.gov/articles/PMC10536784/ (Cimini et al. 2023, DOI https://doi.org/10.1038/s41596-023-00840-9):
- **Percent replicating** = the fraction of wells whose correlation with an **identically treated well in a different plate position** exceeds the **95th percentile of a null distribution** built from **~10,000 random non-matching well pairs**. **One-tailed**, because identical treatments are expected to correlate positively.
- **Percent matching** = same null-distribution machinery, but for **different treatments believed to act on the same biology**. Fraction of treatments below the 5th percentile, above the 95th, or both. **JUMP-MOA plate → one-tailed (>95th); JUMP-Target plates → two-tailed (<5th or >95th)** because perturbations may increase or decrease gene function. **Random expectation: 5 % one-tailed, 10 % two-tailed.**
- **JUMP-MOA plate composition:** 384 wells, **24 DMSO wells + 90 compounds × 4 replicates, spanning 47 MOA classes.**
- The original "percent replicating" formulation comes from **Way GP, Natoli T, Adeboye A, Litichevskiy L, Yang A, Lu X, Caicedo JC, Cimini BA, Karhohs K, Logan DJ, Rohban MH, Kost-Alimova M, Hartland K, Bornholdt M, Chandrasekaran SN, Haghighi M, Weisbart E, Singh S, Subramanian A, Carpenter AE, "Morphology and gene expression profiling provide complementary information for mapping cell state", *Cell Systems* 13(11):911–923.e9, 2022**, PMID 36395727, DOI https://doi.org/10.1016/j.cels.2022.10.001 — **1,327 small molecules from the Drug Repurposing Hub × six doses in A549, profiled by both Cell Painting and L1000**; Cell Painting profiles were **more reproducible and more diverse but measured fewer distinct groups of features**; the two assays give a partially shared, partially complementary view of MoA and gene target. **This is the dose-response + MoA-prediction resource dataset (= `cpg0004`).**

### 4.5 NSC / NSCB and the BBBC021 MoA benchmark
- **"Comparison of Methods for Image-Based Profiling of Cellular Morphological Responses to Small-Molecule Treatment."** Ljosa V, Caie PD, ter Horst R, Sokolnicki KL, Jenkins EL, Daya S, Roberts ME, Jones TR, Singh S, Genovesio A, Clemons PA, Carragher NO, Carpenter AE. *Journal of Biomolecular Screening* **18**(10):1321–1329, 2013. DOI: https://doi.org/10.1177/1087057113503553 (page fetched).
- **Benchmark size (the BBBC021 ground truth everyone uses): 38 compounds at active concentrations → 103 treatments (compound × concentration) across 12 mechanistic classes**, drawn from a wider screen of 113 compounds at eight concentrations.
- **MoA classification accuracies (Table 1):** Factor analysis + means **94 %**; Means **83 %**; KS statistic **83 %**; distribution over Gaussian mixture components **83 %**; normal vector to SVM hyperplane **81 %**; SVM with recursive feature elimination **64 %**.
- **[PARTLY UNVERIFIED]** The NSC ("not-same-compound") matching rule is universally attributed to this paper, but the page text I fetched did not surface the term, so I could not confirm the wording there. The **NSCB ("not-same-compound-or-batch")** variant **is** explicitly defined, with numbers, in **Ando et al. 2017** (§3.3 above) — use that as your citable source for NSCB.
- The matching CellProfiler pipeline for this dataset exists in the pipelines repo as the folder **`bbbc021_mcf7_20x_imagexpress`** (verified in the repo folder listing).
- **[UNVERIFIED]** I could not reach `bbbc.broadinstitute.org` — the agent proxy rejected it (HTTP 403, host not allowed in this session). So the BBBC021 download URL and its exact image/metadata layout are unverified by me; get them from the BBBC site directly.

### 4.6 Why random splits leak, and what to do instead
Evidence I verified, which you can cite directly:
- **Ando 2017:** moving from NSC to NSCB knocked Factor Analysis from 94 % to 77 % — a 17-point drop purely from forbidding same-batch matches. Any split that does not exclude the same batch is measuring batch identity.
- **Kalinin 2025 (§3.4):** same-well-position replicates reach 88 % retrieved vs 55 % for different-well-different-plate after identical preprocessing. Plate position is a shortcut feature.
- **Arevalo 2024, Methods:** "Used in isolation, this indirect approach may fail to detect the presence of batch effects in situations where the experimental covariates (e.g. plate ID) correlate with the labels of the downstream task (e.g. samples' replicates)."
- **Serrano/Pycytominer 2025:** they deliberately build **three** holdouts — whole plate, whole treatment, individual wells — and report performance separately. Treatment holdout was much harder ("high performance for predicting genotoxin injuries, but poor performance for others such as miscellaneous and kinase"). **Replicate this structure: group-by-compound (leave-one-compound-out) at minimum, leave-one-plate-out and leave-one-batch-out as stress tests.**

---

## 5. Single-cell vs well-level, and SPACe

- **"SPACe: an open-source, single-cell analysis of Cell Painting data."** Stossi F, Singh PK, Marini M, Safari K, Szafran AT, Rivera Tostado A, Candler CD, Mancini MG, Mosa EA, Bolt MJ, Labate D, Mancini MA. *Nature Communications* **15**(1):10170, 2024. PMID 39580445, PMC11585637.
- DOI: https://doi.org/10.1038/s41467-024-54264-4
- SPACe = **Swift Phenotypic Analysis of Cells.** Motivation: existing open-source software "requires computational resources usually not available to most laboratories", and **cell-to-cell variation within a population is collected but then averaged away and unused.** Claimed advantages: processing **speed**, **accuracy in mechanism-of-action recognition**, **reproducibility across biological replicates**, applicability to multiple models, **sensitivity to variable cell-to-cell responses**, and **biological interpretability** of image-based features. Demonstrated on a screen of cell-metabolism small-molecule inhibitors across **seven cell lines**. **[UNVERIFIED: the GitHub URL, the exact speed factor, and the MoA accuracy numbers — I read the abstract/metadata only, not the full text.]**
- Contrast with the batch-correction consensus: **Arevalo 2024 explicitly did batch correction on pseudo-bulk, not single cells**, for compute reasons. So a defensible hackathon position is: **single-cell for heterogeneity features (percentiles, dispersion, subpopulation fractions), well-level pseudo-bulk for retrieval/MoA scoring.**
- **Aggregation defaults to verify against:** profiling-recipe aggregates single cells → wells with **`method: median`** over **all fields of view**; pycytominer `consensus` collapses replicates with **`--operation median`**; Kalinin 2025 likewise aggregates replicates "by taking the median value for each feature".

---

## 6. Datasets and where the profiles live

- **Cell Painting Gallery.** Weisbart E, Kumar A, Arevalo J, Carpenter AE, Cimini BA, Singh S. "Cell Painting Gallery: an open resource for image-based profiling." *Nature Methods* **21**(10):1775–1777, 2024. PMID 39223397, PMC11466682. DOI: https://doi.org/10.1038/s41592-024-02399-z
  - AWS Registry of Open Data: https://registry.opendata.aws/cellpainting-gallery ; bucket `s3://cellpainting-gallery` ; browse at https://cellpainting-gallery.s3.amazonaws.com/index.html
  - Docs: https://broadinstitute.github.io/cellpainting-gallery/ (sub-pages: `browsing_data`, `download_instructions.html`, `contributing_to_cpg`, `citing.html`); harmonized metadata https://broadinstitute.github.io/cellpainting-gallery-metadata/
  - Repo: https://github.com/broadinstitute/cellpainting-gallery — all data CC0 1.0; accession = first seven characters of the dataset name; list with `aws s3 ls --no-sign-request s3://cellpainting-gallery/cpg0000-jump-pilot/`
  - Verified dataset rows from the README: `cpg0000-jump-pilot` (300+ compounds, 160+ genes CRISPR-KO and ORF, A549 + U2OS, two timepoints; 12.3 TB total / 6.1 TB images / 6.1 TB numerical; Cell Painting **v2.5**; cite Chandrasekaran et al. 2024, https://doi.org/10.1038/s41592-024-02241-6); `cpg0001-cellpainting-protocol` (300+ compounds in U2OS across protocol variants; 40.3 TB / 18.7 TB / 21.6 TB; Cell Painting **v3**; cite Cimini et al. 2023).
- **CPJUMP1.** Chandrasekaran SN, Cimini BA, Goodale A, Miller L, Kost-Alimova M, Jamali N, Doench JG, Fritchman B, Skepner A, Melanson M, Kalinin AA, Arevalo J, Haghighi M, Caicedo JC, Kuhn D, Hernandez D, Berstler J, Shafqat-Abbasi H, Root DE, Swalley SE, Garg S, Singh S, Carpenter AE. "Three million images and morphological profiles of cells treated with matched chemical and genetic perturbations." *Nature Methods* **21**(6):1114–1121, 2024. PMID 38594452, PMC11166567. DOI: https://doi.org/10.1038/s41592-024-02241-6
  - Design: **each perturbed gene's product is a known target of at least two chemical compounds in the dataset** → the canonical benchmark for chemical↔genetic matching. Their own finding: **"identifying matches between chemical and genetic perturbations is a challenging task."** Profiles path used by the pycytominer paper: `cpg0000-jump-pilot/source_4/workspace/profiles/2020_11_04_CPJUMP1` (**19,498 well-level profiles, 781 perturbations**).
- **JUMP chemical dataset.** Chandrasekaran SN, Seal S, Ackerman J, … Singh S, Carpenter AE. "JUMP Cell Painting chemical dataset: Morphological map of 115,796 compounds in human human cells." bioRxiv, PMID 43060252, PMC13780496. DOI: https://doi.org/10.1101/2023.03.23.534023
  - **115,796 compounds, 1.53 billion single-cell profiles**, U2OS; **12 data-generating laboratories**; **>15 % of compounds show statistically significant phenotypic activity**; **reproducibility drops only 34 % versus single-laboratory data**; compounds sharing biological targets often have similar profiles.
  - From Arevalo 2024's dataset description: `cpg0016-jump` spans **13 sources** and contains a compound set (**116,753 perturbations**), an ORF overexpression set (**15,142**) and a CRISPR KO set (**7,977**). The **JUMP-Target-2-Compound ("Target2") plate of 302 diverse compounds was run with every batch** — it is the alignment/control plate, including for datasets generated outside the consortium. **DMSO wells are the negative controls** used for plate-to-plate correction and as the activity baseline.
  - Metadata repo: https://github.com/jump-cellpainting/datasets (metadata/ folder); hub https://broad.io/jump
- **Morphmap (JUMP ORF + CRISPR).** https://github.com/jump-cellpainting/2024_Chandrasekaran_Morphmap (README fetched) — ORF images from `source_4`, CRISPR from `source_13`; published in *Nature Methods*: https://www.nature.com/articles/s41592-025-02753-9 ; preprint https://www.biorxiv.org/content/10.1101/2024.12.02.624527
- **JUMP-lite — strongly recommended for a hackathon.** Muñoz AF, Fredin Haslum J, Shen R, Carpenter AE, Singh S. "JUMP-lite: Compact, reproducible benchmarking of cell representations." arXiv **2608.07632v1** — https://arxiv.org/html/2608.07632v1 ; code https://github.com/afermg/JUMP_lite ; Zenodo https://zenodo.org/records/21779243
  - **~116 GB, roughly 1000× smaller than the 115 TB original.** v1.0 (released 2026-10-19) from the README: **6 JUMP sources** (`source_2,4,6,7,8,13`), **30 batches, 551 plates, 163,776 wells, 24,356 modality identities incl. controls (24,347 treatments + 9 control identities), 655,101 image sites**, ≤4 sites per well, **5 channels AGP/DNA/ER/Mito/RNA**, 2,530,688 Cellpose cell+nuclei mask arrays, **29,142 curated RefChemDB annotation rows across 1,526 perturbations**, 16 embedding variants. Image variants: lossless Zstd **4.8 TB**, JPEG XL **HQ 237.7 GB**, **MQ 92.0 GB**, **D20 16.2 GB**.
  - **Three retrieval tasks, matching the mAP framework:** phenotypic activity (PA; replicates vs negative controls **on the same plate**), phenotypic consistency (PC; same-target vs different-target, RefChem annotations), and cross-modality **recall@K against MOTIVE** annotations (CG/CC/GG graphs). Scores are **Normalized Average Precision (NAP)**, or recall@1 % for MOTIVE; the headline summary is **balanced PA/PC = their product**.
  - **Baselines on uncompressed data (mean score): MorphEM 0.944, CellProfiler 0.936, DINOv2 0.721, SubCell 0.715, OpenPhenom 0.688, Cell Count 0.402, random-weight ViT 0.252.** Note **CellProfiler is within 1 point of the best deep model** — a very quotable result for a classical-pipeline team.
  - Compression cost: mean change from raw **−1.2 % (HQ), −6.5 % (MQ), −19.3 % (d20)**. Throughput: deep models **218–379 images/min** vs **1.3 images/min** for the classical Cellpose + cp_measure pipeline (**~200× faster**) — i.e. feature extraction, not modelling, is your bottleneck.
  - Public paths (verified in README): root `s3://cellpainting-gallery/cpg0016-jump/source_all/`; site index Parquet at `.../workspace/publication_data/2026_jump_lite/metadata/v1.0/jump_lite_site_index.parquet`; compressed images at `images/jump_lite_v1.0/images_compressed/<codec>.zarr/`; masks at `.../segmentation/2026_jump_lite_v1.0/{cell_masks,nuclei_masks}/{zstd,jpegxl_lossy_mq}.zarr/`.
  - **[UNVERIFIED]** The arXiv HTML page did not show a date or arXiv ID in the fetch, and did not describe train/test splits.

---

## 7. Reviews worth reading end-to-end

- **"Data-analysis strategies for image-based cell profiling."** Caicedo JC, Cooper S, Heigwer F, Warchal S, Qiu P, Molnar C, Vasilevich AS, Barry JD, Bansal HS, Kraus O, Wawer M, Paavolainen L, Herrmann MD, Rohban M, Hung J, Hennig H, Concannon J, Smith I, Clemons PA, Singh S, Rees P, Horvath P, Linington RG, Carpenter AE. *Nature Methods* **14**(9):849–863, 2017. PMID 28858338. DOI: https://doi.org/10.1038/nmeth.4397 — the step-by-step canonical workflow, built on the experience of **20 laboratories worldwide**. **This is the single best structural template for your methods section.**
- **"Cell Painting: a decade of discovery and innovation in cellular imaging."** Seal S, Trapotsi M-A, Spjuth O, Singh S, Carreras-Puigvert J, Greene N, Bender A, Carpenter AE. *Nature Methods* **22**(2):254–268, 2025 (online 5 Dec 2024). PMID 39639168, PMC11810604. DOI: https://doi.org/10.1038/s41592-024-02528-8 (correction: *Nat Methods* 22(2):447, https://doi.org/10.1038/s41592-024-02578-y) — reviews improvements in **feature extraction, quality control, and batch-effect correction**, and MoA / toxicity applications.
- **"Progress and new challenges in image-based profiling."** Serrano E, Peters J, Wagner J, Graham RE, Chen Z, Feng B, Miranda G, Kalinin AA, Vulliard L, Tomkinson J, Mattson C, Lippincott MJ, Kang Z, Sitani D, Bunten D, Seal S, Carragher NO, Carpenter AE, Singh S, Marin Zapata PA, Caicedo JC, Way GP. arXiv 2508.05800 / PMC12340881, 2025; **published version: *Molecular Systems Biology* 22(5):624–658, 2026, DOI https://doi.org/10.1038/s44320-026-00197-7** (PMID 41896452). Reviews the computational landscape, limitations and future directions; explicitly covers single-cell analysis and batch-effect correction "drawing inspiration from single-cell transcriptomics", plus open-source ecosystems and community standards. **This is the most up-to-date roadmap and should be cited in your intro.**

---

## 8. The pipeline recipe — ordered, with the actual function names

Assume you start from **downloaded well-level profiles** in the Cell Painting Gallery (`*_augmented.csv.gz` or `*_normalized.csv.gz`) or from your own CellProfiler output.

**Stage A — ingest (if starting from CellProfiler output)**
1. `cytotable.convert(...)` → harmonise the per-plate `.sqlite`/`.csv` into Parquet with a documented schema. (`pip install cytotable`; https://github.com/cytomining/CytoTable)
2. Load with `pycytominer.cyto_utils.load_profiles(path)` or `load_cytotable_profiles(root, table_name="joined_profiles")`.
   *Alternative with no CellProfiler at all:* segment with Cellpose, then `cp_measure` on `(images, masks)` arrays → one row per cell.

**Stage B — single cell → well**
3. `pycytominer.aggregate(profiles, strata=["Metadata_Plate","Metadata_Well"], features="infer", operation="median")` — median over all fields of view (profiling-recipe default). Optionally add whole-image features (`Count`, `Intensity` categories).
4. `pycytominer.annotate(profiles, platemap=..., join_on=["Metadata_well_position","Metadata_Well"])` — attach the platemap, and optionally external metadata (MoA / target annotations) merged on the perturbation-ID column.
   → this is the `*_augmented` level.

**Stage C — normalise (do this per plate, on controls)**
5. Variation filter first: drop features with absolute coefficient of variation `|MAD/median| < 1e-3`, computed **plate-wise on control wells only** (Arevalo step 1; implement directly, or approximate with `pycytominer.feature_select(..., operation="variance_threshold", min_variance=1e-6)`).
6. `pycytominer.normalize(profiles, features="infer", samples="Metadata_control_type == 'negcon'", method="mad_robustize", mad_robustize_fudge_factor=0)` — the **DMSO-anchored robust z-score**, per plate. Run the whole-plate variant (`samples="all"`) in parallel as the second track, exactly as profiling-recipe does (`normalize` + `normalize_negcon`).
7. **Optional but recommended (Arevalo step 3):** rank-based inverse normal transformation — `pycytominer.normalize(..., method="inverse_normal", inverse_normal_method="blom")` gives Blom's `c = 3/8` constant. (Rank-based INT methods require `samples="all"`; the source raises a `ValueError` otherwise.)

**Stage D — feature selection**
8. `pycytominer.feature_select(profiles, features="infer", operation=["variance_threshold","correlation_threshold","drop_na_columns","blocklist"], corr_threshold=0.9, corr_method="pearson", na_cutoff=0.05, min_variance=1e-6, blocklist_name=...)` — run at **batch level** (profiling-recipe default `level: batch`), not per plate, so the feature space is consistent across the batch. The blocklist drops the 55 unstable `Nuclei_Correlation_Manders_*`, `Nuclei_Correlation_RWC_*` and `Nuclei_Granularity_14/15/16_*` features.
9. Sanity check: 4,762 raw CellProfiler features typically fall to a few hundred to ~1,500 after this.

**Stage E — batch correction (on pseudo-bulk, not single cells)**
10. Pick by scenario:
    - Same lab, few batches → the Baseline (steps 5–8) may be enough; Combat/MNN gave only slight gains in Arevalo's Scenario 1.
    - Across batches/labs/microscopes → **Harmony** (Python, `harmonypy`, mixture-model, needs batch labels, must re-fit on the whole dataset when new data arrives) as the default, and **Seurat RPCA** (R-only) as the quality ceiling if you can afford the R hop.
    - If you only have negative controls and no batch labels → **sphering**: `pycytominer.normalize(..., method="spherize", spherize_method="ZCA-cor", spherize_center=True, samples="<negcon query>")`, i.e. whiten on the controls. Be aware Arevalo found sphering **underperformed the uncorrected baseline** in the multi-microscope scenarios.
    - If you are on deep embeddings rather than CellProfiler features → **TVN** (PCA on controls, no dim reduction → unit-variance each axis → CORAL per batch), per Ando 2017.
    - Consider the **hierarchical/iterative merge** Arevalo flags as untried: correct across plates, then batches, then sources.
11. Collapse replicates: `pycytominer.consensus(profiles, replicate_columns=[...], features="infer", operation="median")` → one profile per treatment (compound × dose).

**Stage F — evaluate the data before you model it**
12. **Phenotypic activity** with copairs: `average_precision(meta, feats, pos_sameby=["Metadata_broad_sample"], pos_diffby=["Metadata_Plate","Metadata_Well"], neg_sameby=[], neg_diffby=["Metadata_broad_sample"], distance="cosine")` then `mean_average_precision(ap, sameby=["Metadata_broad_sample"], null_size=10000, threshold=0.05)`. Report **percent retrieved**. Benchmarks to compare against: 34 % (cpg0004 compounds), 56 % (JUMP ORFs), ~49 % (Cell Health guides).
13. Run the same thing with `pos_diffby` set to only `Metadata_Well`, only `Metadata_Plate`, and both, and compare the percent-retrieved — **this is the diagnostic for well-position and plate effects** (Kalinin's 28 % / 46 % / 44 % / 55 % / 88 % table). Fix the pipeline until different-well-different-plate retrieval is respectable.
14. **Filter out phenotypically inactive perturbations** before anything downstream, so later similarities are not driven by shared inactivity.
15. Optionally also compute the legacy metrics for comparability: **percent replicating** (95th percentile of ~10,000 random non-matching well-pair correlations, one-tailed) and **percent matching** (one- or two-tailed; random expectation 5 % / 10 %), and `cytominer_eval.evaluate(..., operation="enrichment"|"grit"|"precision_recall"|"replicate_reproducibility")` — noting the package is deprecated.

**Stage G — MoA prediction and its evaluation**
16. **Phenotypic consistency** with copairs on the consensus profiles: `pos_sameby=["Metadata_moa"]`, negatives = perturbations with other MoAs. This tells you whether MoA is learnable at all in your representation (Kalinin's analogues: 32 % of target genes in cpg0004, 4 % of CORUM complexes in the ORF set).
17. **1-nearest-neighbour MoA classification with NSCB matching** on BBBC021-style data: for each treatment, find the most cosine-similar treatment **excluding the same compound AND the same batch**, and take its MoA. Targets to beat: **TVN 96 % NSC / 95 % NSCB; factor-analysis-plus-means 94 % NSC but 77 % NSCB; plain means 83 %** (Ljosa 2013 / Ando 2017; 103 treatments, 38 compounds, 12 MoA classes).
18. **Also report the strict mAP version:** mAP with `pos_sameby=["Metadata_moa"]` and `pos_diffby=["Metadata_broad_sample","Metadata_Batch"]` — this is NSCB expressed as a retrieval metric and is the modern form of the same test.
19. For a supervised classifier (if you train one): **leave-one-compound-out** CV as the baseline, plus **leave-one-plate-out** and **leave-one-batch-out** as stress tests, exactly the three-holdout structure of the pycytominer paper. Add a **shuffled-features model** as the null baseline (they did; it is cheap and makes your numbers credible). Multi-class logistic regression with `RandomizedSearchCV` over L1/L2/ElasticNet, C ∈ {1e-4, 1e-2, 0.1, 1, 10, 100}, l1_ratio ∈ {0.1,0.3,0.5,0.7,0.9}, `class_weight="balanced"` is a published, defensible baseline.
20. For a novel/unknown molecule: compute its consensus profile through the identical pipeline, require it to pass the **phenotypic activity** significance filter, then retrieve its nearest neighbours in the reference compendium (JUMP / cpg0004 / LINCS) by cosine similarity and read off the enriched MoA annotations — with enrichment odds ratios + Fisher p-values rather than a bare top-1.
21. Dose: use the **cpg0004 six-dose design** (Way 2022) as the template — profile strength should be monotone-ish in dose, and Ando's Euclidean log-distance dose-response curve is a cheap sanity plot.

---

## 9. Explicit gaps / unverified items (so nobody cites them blind)

- `github.com/CellProfiler/CellProfiler` repo page — not fetched; `gh` API is blocked for all repos in this session, and GitHub HTML pages are partly `robots_disallowed`. I verified individual files via `raw.githubusercontent.com` instead.
- `bbbc.broadinstitute.org` is **blocked by this session's network policy (HTTP 403 from the agent proxy)** — the BBBC021 download page, image manifest and `BBBC021_v1_moa.csv` are therefore unverified by me.
- **Ando et al. 2017**: full author list, exact year of record and venue (it appears to be a bioRxiv preprint only, 10.1101/161422). The method description and all accuracy numbers above ARE from the page text.
- **Ljosa 2013**: the literal phrase "not-same-compound" did not appear in the page content returned to me, although Table 1 and the benchmark size did.
- **SPACe**: GitHub URL, speed factor and MoA accuracy numbers (abstract only).
- **DeepProfiler's Nature Communications paper**: title/authors unconfirmed (I only saw the README's link to `nature.com/articles/s41467-024-45999-1`).
- **cytominer-eval `hit_at_k`**: module path not found at the expected location.
- **cp_measure**: exact feature count and the quantitative CellProfiler-fidelity claim (abstract page only).
- **JUMP-lite**: no date/arXiv ID on the HTML page I read, and no train/test splits described; the arXiv number `2608.07632` came from a web-search result title plus the page URL.
- `cytomining/profiling-recipe` and `cytomining/CytoTable` use `master`/`main` branch and lower-case `readme.md` respectively — if a raw URL 404s, flip the branch name or the filename case.

No files were written to disk as deliverables; the only artefacts are throwaway fetches under `/tmp` in the cloud workspace (`/tmp/bc.txt`, `/tmp/map.txt`, `/tmp/jump_an.cppipe`, `/tmp/ghreadmes/*.md`), which are not on the user's computer and can be ignored.
