# Deep-learning representation learning & foundation models for Cell Painting / MoA prediction — source dossier

Scope covered: self-supervised/foundation models, weakly-supervised & metric learning, multimodal chemistry↔image, generative models, transformer MoA classifiers, agentic/LLM, reviews, benchmarks, and ready-to-use tooling.

**Verification note:** every DOI / arXiv ID / repo URL below was seen in a tool result (WebSearch result list, WebFetch of the page, or PubMed metadata). Where a page did not state datasets or numbers, I say so explicitly rather than filling the gap. Items flagged **[UNVERIFIED-DETAIL]** have a confirmed identity but a detail I could not read. Bibliographic data for Kraus, Caicedo, Doron, Moutakanni, Dee, Wong, Palma, Navidi, Kalinin, Abdelmoula, Kim, Yu, Sanchez-Fernandez came from pages I fetched; PubMed was the source for five records as noted.

---

## 1. FOUNDATION / SELF-SUPERVISED MODELS

### 1.1 Kraus et al. — Masked Autoencoders for Microscopy (CA-MAE / Phenom lineage) ⭐ core paper
- **Title:** "Masked Autoencoders for Microscopy are Scalable Learners of Cellular Biology"
- **Authors:** Oren Kraus, Kian Kenyon-Dean, Saber Saberian, Maryam Fallah, Peter McLean, Jess Leung, Vasudev Sharma, Ayla Khan, Jia Balakrishnan, Safiye Celik, Dominique Beaini, Maciej Sypetkowski, Chi Vicky Cheng, Kristen Morse, Maureen Makes, Ben Mabey, Berton Earnshaw
- **Year / venue:** 2024, **CVPR 2024 (Highlight)**
- **URLs:** https://arxiv.org/abs/2404.10242 · DOI https://doi.org/10.48550/arXiv.2404.10242 · published DOI `10.1109/CVPR52733.2024.01117` · open-access PDF https://openaccess.thecvf.com/content/CVPR2024/papers/Kraus_Masked_Autoencoders_for_Microscopy_are_Scalable_Learners_of_Cellular_Biology_CVPR_2024_paper.pdf
- **What it does:** Compares weakly supervised classifiers vs. self-supervised MAEs as both backbone and dataset scale. Introduces a **channel-agnostic MAE (CA-MAE)** that accepts images with varying numbers/orders of channels at inference. Pretrained on Recursion's **RPI-93M**; generalises zero-shot to **JUMP-CP**, which has a different channel structure.
- **Numbers (as stated on the abstract page):** up to **+11.5% relative improvement** over weakly supervised classifiers at recalling known biological relationships curated from public databases.

### 1.2 Kraus et al. — earlier version (ViT-L/8 scaling, GenBio workshop)
- **Title:** "Masked Autoencoders are Scalable Learners of Cellular Morphology"
- **Same author group (Dominique Beaini not listed on this version).**
- **Year / venue:** 2023, **NeurIPS 2023 GenBio Workshop (spotlight)**
- **URLs:** https://arxiv.org/abs/2309.16064 · OpenReview https://openreview.net/forum?id=jasx3fgu4G
- **Details:** trained on **>3.5 billion unique crops sampled from 93 million microscopy images**; largest model **ViT-L/8**.
- **Numbers:** **up to +28% relative improvement** over the best weakly supervised baseline at inferring known biological relationships. (This is the stronger headline number of the two Kraus papers — useful to cite alongside the CVPR one.)

### 1.3 OpenPhenom-S/16 — **open weights, the single most practical model for a hackathon**
- **HuggingFace:** https://huggingface.co/recursionpharma/OpenPhenom
- **What it is:** channel-agnostic masked autoencoder (CA-MAE), **ViT-S/16 backbone with channelwise cross-attention over patch tokens**, built for Cell Painting. Brightfield and out-of-domain medical images (H&E) are explicitly out of scope.
- **Trained on:** three datasets — **RxRx3, JUMP-CP overexpression, JUMP-CP gene-knockouts.**
- **Install / usage (exact lines from the model card):**
  - Requires **Python ≥ 3.10.4**; from a clone of the repo: `pip install -e .`
  ```python
  from transformers import pipeline
  pipe = pipeline("feature-extraction", model="recursionpharma/OpenPhenom", trust_remote_code=True)
  ```
  ```python
  from transformers import AutoModel
  model = AutoModel.from_pretrained("recursionpharma/OpenPhenom", trust_remote_code=True, device_map="auto")
  ```
  - `return_channelwise_embeddings=True` → **384 dims per channel**; otherwise **384 dims total**.
- **Critical post-processing advice from the card:** apply at minimum **PCA-CenterScale batch correction**, preferably **Typical Variation Normalization (TVN)**, before using embeddings. *(Do not skip this at the hackathon — it is the difference between signal and batch effect.)*
- **License: Non-Commercial End User License Agreement** — fine for a hackathon, check before any commercial claim.

### 1.4 Phenom-Beta / Phenom series (Recursion, closed weights)
- **Source:** https://recursion.com/news/how-phenomic-foundation-models-are-empowering-the-brightfield-comeback
- **Details stated:** Phenom series = vision transformers trained with masked autoencoders, **>1.8 billion parameters**, trained on **nearly 100 million microscopy images**; datasets named in its Fig. 1: **RxRx1, RxRx3, RPI-52M, RPI-93M**. Phenom-Beta served via **NVIDIA BioNeMo**.
- **Brightfield result:** after fine-tuning on brightfield, the model captures **~95% of the genetic perturbations** seen with CellPaint and **~94% of the perturbation relationships**; a shallow decoder can predict CellPaint images from brightfield, including for cell types not in training.
- **[UNVERIFIED-DETAIL]** I found **no page naming "Phenom-1" or "Phenom-2" as such**. Searches surfaced only "Phenom-Beta" plus Recursion investor materials. Do **not** cite Phenom-1/Phenom-2 as paper names. Two related USPTO patents exist: https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/12119090 and .../12119091 ("Utilizing masked autoencoder generative models to extract microscopy representation autoencoder embeddings").

### 1.5 DINO4Cells — Doron et al.
- **Title:** "Unbiased single-cell morphology with self-supervised vision transformers"
- **Authors:** Michael Doron, Théo Moutakanni, Zitong S. Chen, Nikita Moshkov, Mathilde Caron, Hugo Touvron, Piotr Bojanowski, Wolfgang M. Pernice, Juan C. Caicedo
- **Year:** 2023 (bioRxiv preprint) · **DOI:** https://doi.org/10.1101/2023.06.16.545359 · PMC: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10312751/
- **Repos:** https://github.com/broadinstitute/DINO4Cells_code (training/feature extraction) · https://github.com/broadinstitute/Dino4Cells_analysis (analysis/figures)
- **Trained on:** WTC-11 hiPSC (Allen Institute) single cells; Human Protein Atlas (whole-image and single-cell separately); a combined collection of Cell Painting datasets.
- **Numbers (from the full text):**
  - HPA cell-line classification: **DINO 0.93 accuracy vs 0.69 for a supervised CNN**
  - HPA protein localization (Kaggle): within **0.03** (whole-image) / **0.08** (single-cell) absolute of a fully supervised CNN
  - Cell Painting **BBBC036 bioactivity: PR-AUC ~+10% over CellProfiler, +2% over the Cell Painting CNN**; predicted bioactivity for **23% / 16% more assays** respectively
  - WTC-11 cell-cycle classification: WTC11-trained DINO ~**+0.9%** over engineered features; ImageNet-DINO ~**+18% relative**
  - LINCS MoA: DINO beat CNN features (figure only, no number in text)

### 1.6 Cell-DINO (DINOv2 adapted to cells) — **peer-reviewed successor to DINO4Cells, open weights**
- **Title:** "Cell-DINO: Self-supervised image-based embeddings for cell fluorescent microscopy"
- **Authors:** Théo Moutakanni, Camille Couprie, Seungeun Yi, Michael Doron, Zitong S. Chen, Nikita Moshkov, Elouan Gardes, Mathilde Caron, Hugo Touvron, Armand Joulin, Piotr Bojanowski, Wolfgang M. Pernice, Juan C. Caicedo
- **Venue:** **PLoS Computational Biology 21(12): e1013828**, published 29 Dec 2025
- **DOI:** https://doi.org/10.1371/journal.pcbi.1013828 · PMC https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12826486/ · PDF https://journals.plos.org/ploscompbiol/article/file?id=10.1371/journal.pcbi.1013828&type=printable
- **Trained on:** ~200K HPA field-of-view images, ~500K HPA single-cell images, **~5M combined Cell Painting images**. **ViT-Large for HPA, ViT-Small for Cell Painting.** `Cell-DINO+` initialises from natural-image DINOv2 weights.
- **Numbers:** with **1% of annotations** on single-cell protein localization, **70% better than a supervised strategy** (~24% better than another SSL method). MoA **AUPRC 7.67 vs 7.32** for the CP-CNN with batch correction (Table 4). Learned embeddings beat CellProfiler engineered features on MoA (exact CellProfiler values only in Fig 7 box plots).
- **Code / data:** HPA code in https://github.com/facebookresearch/dinov2 (`docs/README_CELL_DINO.md`); Cell Painting code https://github.com/CaicedoLab/cell-painting-devbench; processed data BioImage Archive **S-BIAD2443**, DOI 10.6019/S-BIAD2443. Weights stated as open-sourced but no direct link was on the page.

### 1.7 SubCell — proteome-aware vision foundation models ⭐ strong Cell Painting transfer result
- **Title:** "SubCell: Proteome-aware vision foundation models for microscopy capture single-cell biology"
- **Authors:** Ankit Gupta, Zoe Wefers, Konstantin Kahnert, Jan N. Hansen, Mohini K. Misra, Will Leineweber, Anthony Cesnik, Dan Lu, Ulrika Axelsson, Frederic Ballllosera, Russ B. Altman, Theofanis Karaletsos, Emma Lundberg
- **Year:** 2026 (v3) · **DOI:** https://doi.org/10.1101/2024.12.06.627299 · PMC https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12636579/ · v3 full text https://www.biorxiv.org/content/10.1101/2024.12.06.627299v3.full
- **Trained on:** **HPA v23 — ~1.13M single-cell images, 13,141 genes, 37 human cell lines**; ViT-B (~86.4M params); three objectives (reconstruction, cell-specific, protein-specific). A protein-only variant **SubCell-P** was also released.
- **Cell Painting relevance (key for the hackathon):** on the **JUMP-Pilot Cell Painting subset**, SubCell outperformed **CellProfiler, DeepProfiler and DINO4Cells-CP on replicate retrieval and MoA retrieval**, in both U2OS and A549 — **without ever being trained on Cell Painting**, by feeding Cell Painting stains into its protein channel. It retrieved more significant MoA classes than any other method, **including 26 that CellProfiler missed in U2OS**.
- **Other benchmarks:** beat DINO4Cells-HPA and a weakly supervised ViT on HPA/Kaggle protein localization (slightly below the supervised "bestfitting" Kaggle winner on rare classes); competitive on OpenCell and yeast; beat DINO-based models on AllenCell cell cycle; better drug-treatment classification on CM4AI than bestfitting and DINO.
- **Repos:** https://github.com/CellProfiling/subcell-analysis · https://github.com/CellProfiling/SubCellPortable *(the second is the "portable" inference package — worth trying first)*

### 1.8 Abdelmoula et al. (J&J) — largest systematic SSL comparison, **pretrained FMs released** ⭐
- **Title:** "Advancing morphological profiling with self-supervised learning through comparative insights into representation learning of cellular perturbations"
- **Authors:** Walid M. Abdelmoula, Tomé Albuquerque, Steffen Jaensch, Pushpak Pati, Michiel Van Dyck, Samantha J. Allen, Litao Zhang, Tommaso Mansi, Rui Liao
- **Venue:** **Nature Methods 23(11): 2181–2194** (2026; e-pub 29 Oct 2026)
- **DOI:** https://doi.org/10.1038/s41592-026-03270-z (PMID 42957788, PMC13736651) — *via PubMed*
- **What it does:** large-scale evaluation of SSL foundation models for image-based phenotypic profiling, covering **contrastive (DINO), masked generative (MAE, iTPN) and hybrid (DINOv2)**, all pretrained on **all unannotated chemical perturbations of JUMP-CP: 119,876 compounds, ~1.77M images, 7 laboratories.**
- **Numbers:** top SSL models beat CellProfiler on compound-replicate retrieval on held-out **JUMP-Target2 (302 annotated compounds), P ≤ 0.001**. DINO and DINOv2 generalised across perturbation types and cell types with **31–37% gains in site-averaged mean average precision for MoA retrieval on EU-OPENSCREEN Bioactives (2,464 compounds)**, and consistently beat masked-based models on all benchmarks. Paper states pretrained FMs are offered.
- *Takeaway for the team: DINO/DINOv2-style > MAE-style for MoA retrieval in this study, which partly contradicts Kraus et al.*

### 1.9 Kim et al. (Bayer) — DINO vs MAE vs SimCLR on JUMP
- **Title:** "Self-supervision advances morphological profiling by unlocking powerful image representations"
- **Authors:** Vladislav Kim, Nikolaos Adaloglou, Marc Osterland, Flavio M. Morelli, Marah Halawa, Tim König, David Gnutt, Paula A. Marin Zapata
- **Venue:** **Scientific Reports 15(1): 4876** (10 Feb 2025)
- **DOI:** https://doi.org/10.1038/s41598-025-88825-4 (PMID 39929956, PMC11811211) — *via PubMed*
- **What it does:** trained **DINO, MAE and SimCLR** on a subset of JUMP Cell Painting; assessed reproducibility, biological relevance, predictive power, transferability.
- **Findings:** **DINO was best** — surpassed CellProfiler on **drug-target and gene-family classification** with much lower compute cost; generalised **without fine-tuning** to an unseen genetic-perturbation dataset, beating CellProfiler; in bioactivity prediction reached performance comparable to models trained directly on Cell Painting images (small supervised/self-supervised gap). *No single headline % number in the abstract.*

### 1.10 Channel-adaptive architectures (important because Cell Painting has 5–6 channels and JUMP has 9)
- **CHAMMI benchmark** — "CHAMMI: A benchmark for channel-adaptive models in microscopy imaging", NeurIPS 2023 Datasets & Benchmarks. PDF: https://proceedings.neurips.cc/paper_files/paper/2023/file/3ecca655ac67685fdc2155da0eceda6b-Paper-Datasets_and_Benchmarks.pdf · poster https://neurips.cc/virtual/2023/poster/73620 · code https://github.com/chaudatascience/channel_adaptive_models. **[UNVERIFIED-DETAIL]** I did not open the PDF, so I have no author list or numbers beyond first author "Zitong S. [Chen]" as shown in the PDF title line.
- **ChanSFormer** — "ChanSFormer: A Channel Agnostic Vision Transformer for Multi-Channel Cell Painting Images", Jingwei Zhang, Srinivasan Sivanandan, Dimitris Samaras, 2026. https://arxiv.org/abs/2611.06015 · code **https://github.com/cvlab-stonybrook/ChanSFormer**. Disentangled spatial-channel attention + one CLS token per channel, replacing learned channel embeddings so unseen channels work. Datasets **CHAMMI, JUMP-CP, So2Sat**. Numbers: **+3.93%–4.27% JUMP-CP classification accuracy over SOTA**, up to **+2.72%** cross-dataset transfer under SSL, **+55%–313% throughput**.
- **DINO BoC** — "Scaling Channel-Adaptive Self-Supervised Learning", Alice V. De Lorenci, Seungeun Yi, Theo Moutakanni, Piotr Bojanowski, Camille Couprie, Juan C. Caicedo, Wolfgang M. Pernice. https://arxiv.org/abs/2611.18849. Journal ref on the page says **TMLR**; submission date 13 Nov 2026 — **[UNVERIFIED-DETAIL] the page's own year fields conflict (TMLR 2025 vs arXiv 2026); check before citing a year.** Finding: at large scale, **encoding each channel independently beats joint-encoding methods by a substantial margin**; authors say they release a **general-purpose feature extractor for fluorescent microscopy** plus code and weights, but no link was on the abstract page. No numbers on the page.

### 1.11 Other SSL variants worth a look
- **CWA-MSN** — "Efficient Cell Painting Image Representation Learning via Cross-Well Aligned Masked Siamese Network", Pin-Jui Huang, Yu-Hsuan Liao, SooHeon Kim, NoSeong Park, JongBae Park, DongMyung Shin, 2025. https://arxiv.org/abs/2509.19896. Aligns embeddings of cells under the *same perturbation across different wells* to beat batch effects. **Numbers: gene–gene relationship retrieval +29% over OpenPhenom and +9% over CellCLIP, with 22M params vs CellCLIP's 1.48B, trained on ~0.2M images vs OpenPhenom's 2.2M.** No code link on the page. *Very attractive compute/benefit ratio for a hackathon.*
- **CellPainTR** — "CellPainTR: Generalizable Representation Learning for Cross-Dataset Cell Painting Analysis", Cedric Caruzzo, Jong Chul Ye, 2025. https://arxiv.org/abs/2509.06986. Transformer with **source-specific context tokens**; beats **ComBat and Harmony** on JUMP and holds up out-of-distribution on the **Bray et al.** dataset. No numbers or code link on the page.
- **3D MAE** — "3D Masked Autoencoders are Robust Learners of Volumetric and Multimodal Cellular Representations for Microscopy", Amirhossein Kardoost, Lion Gleiter, Tingying Peng, Carsten Marr, 2026. https://arxiv.org/abs/2606.23964. 3D MAE + channel cross-attention + frequency-domain regularization + **ESM2 protein-language alignment**. Numbers: PPI prediction **ROC-AUC 0.86**; protein localization **AUC_micro 0.95, F1_micro 0.74**. No code link.
- **Batch-effect correction for foundation-model cell profiling with an image formation model** — bioRxiv 2026, https://www.biorxiv.org/content/10.64898/2026.11.30.770129v1 · code **https://github.com/nhanta/CellPaint-VFM**. **[UNVERIFIED-DETAIL]** identity from search result only; I did not fetch it. Likely directly useful for the batch-correction step.
- **scDINO** — "Self-supervised vision transformers accurately decode cellular state heterogeneity", Pfaendler, Hanimann et al., bioRxiv 2023, **DOI https://doi.org/10.1101/2023.01.16.524226**. This is multiplexed immunofluorescence of immune cells, **not Cell Painting** — relevant as method precedent only. A derived HF model exists: https://huggingface.co/CSEM-AI4LS/scdino-v2-base. **[UNVERIFIED-DETAIL]** I did not fetch either page; author list and the HF model's provenance are unconfirmed.

---

## 2. WEAKLY SUPERVISED / METRIC LEARNING (the CellProfiler-vs-CNN comparisons)

### 2.1 Caicedo et al. — the original weakly supervised embedding paper
- **Title:** "Weakly Supervised Learning of Single-Cell Feature Embeddings"
- **Authors:** Juan C. Caicedo, Claire McQuin, Allen Goodman, Shantanu Singh, Anne E. Carpenter
- **Venue:** **CVPR 2018, pp. 9309–9318** · https://openaccess.thecvf.com/content_cvpr_2018/html/Caicedo_Weakly_Supervised_Learning_CVPR_2018_paper.html
- **Method:** CNNs on single-cell crops with a weakly supervised objective — classify each treatment against all others, so no ground-truth phenotype labels are needed. On a chemical-screen benchmark the features matched ImageNet-pretrained features; on a harder **genetic benchmark introduced in the paper** they improved significantly. **No numbers are given on the abstract page.**

### 2.2 Moshkov et al. — DeepProfiler / "Cell Painting CNN" ⭐ the baseline to beat
- **Title:** "Learning representations for image-based profiling of perturbations"
- **Authors:** Nikita Moshkov, Michael Bornholdt, Santiago Benoit, Matthew Smith, Claire McQuin, Allen Goodman, Rebecca A. Senft, Yu Han, Mehrtash Babadi, Peter Horvath, Beth A. Cimini, Anne E. Carpenter, Juan C. Caicedo, Shantanu Singh — **[UNVERIFIED-DETAIL]** the Nature page I fetched had its author block stripped; treat the full list as unconfirmed and cite as "Moshkov et al.". First author and the Nature Communications venue are confirmed by the URL and search result title.
- **Venue / URL:** **Nature Communications**, 2024 · https://www.nature.com/articles/s41467-024-45999-1 · DOI **https://doi.org/10.1038/s41467-024-45999-1** · PMC https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10881515/ · preprint https://doi.org/10.1101/2022.08.12.503783
- **Method:** **EfficientNet-B0** trained with weak supervision to classify **128×128 single-cell crops** by treatment; **sphering batch correction** on well-level profiles using negative controls. Training set: **488 treatments + 2 control classes from five public sources, ~8.4 million single cells.** Produces **672-dimensional** features.
- **Datasets:** benchmarks **BBBC037** (gene overexpression), **BBBC022** and **BBBC036** (compounds), all U2OS; extra training from **BBBC043** (A549 overexpression) and **LINCS** (A549 compounds).
- **Numbers:** **mAP gain over CellProfiler: +7% (BBBC037), +8% (BBBC022), +23% (BBBC036)**; folds-of-enrichment gain **+6%, +7%, +30%**; **sphering improves downstream performance ~50% on average** over uncorrected features. *(The sphering number is arguably the most actionable finding in the whole dossier.)*
- **Tool page:** https://cytomining.github.io/tools/deepprofiler/

### 2.3 MOAProfiler — Wong et al.
- **Title:** "Deep representation learning determines drug mechanism of action from cell painting images"
- **Authors:** D. R. Wong, D. J. Logan, S. Hariharan, R. Stanton, D. Clevert, A. Kiruluta
- **Venue:** **Digital Discovery 2023, 2, 1354–1367 (issue 5)**; submitted 5 Apr 2023, published 16 Aug 2023
- **DOI:** https://doi.org/10.1039/D3DD00060E · landing https://pubs.rsc.org/en/content/articlelanding/2023/dd/d3dd00060e
- **What it does:** MOAProfiler, a deep encoder for phenotypic features from Cell Painting images, benchmarked against **CellProfiler and DeepProfiler**; produced more accurate clustering and classification of compounds across **hundreds of MoAs** on **two independent, biologically different datasets**. **The landing page gives no metric numbers and does not name the two datasets** — pull them from the full text/SI.

---

## 3. MULTIMODAL CHEMISTRY + IMAGE

### 3.1 CLOOME — the original CLIP-for-Cell-Painting
- **Title:** "CLOOME: contrastive learning unlocks bioimaging databases for queries with chemical structures"
- **Authors:** Ana Sanchez-Fernandez, Elisabeth Rumetshofer, Sepp Hochreiter, Günter Klambauer
- **Venue:** **Nature Communications 14(1): 7339**, 13 Nov 2023 · also NeurIPS 2022 workshop (https://neurips.cc/virtual/2022/57458)
- **DOI:** https://doi.org/10.1038/s41467-023-42328-w (PMID 37957207, PMC10643690) — *via PubMed* · preprint https://doi.org/10.1101/2022.11.17.516915
- **Method / numbers:** multimodal contrastive learning embedding **bioimages and chemical structures into one space** via separate image and molecule encoders, enabling retrieval of bioimages by chemical structure. **Identifies the correct bioimage for a given chemical structure from ~2,000 candidate images with top-1 accuracy >70× a random baseline.** The image encoder transfers to **activity prediction, molecule classification, and mechanism-of-action identification.**

### 3.2 MolPhenix — Valence Labs ⭐ biggest retrieval number in the field
- **Title:** "How Molecules Impact Cells: Unlocking Contrastive PhenoMolecular Retrieval"
- **Authors:** Philip Fradkin, Puria Azadi, Karush Suri, Frederik Wenkel, Ali Bashashati, Maciej Sypetkowski, Dominique Beaini
- **Year / venue:** 2024, **NeurIPS 2024** · https://arxiv.org/abs/2409.08302 · proceedings PDF https://proceedings.neurips.cc/paper_files/paper/2024/file/c793577b644268259b1416464a6cdb8c-Paper-Conference.pdf · poster https://neurips.cc/virtual/2024/106679
- **Three ingredients:** (1) a **uni-modal pre-trained phenomics model**, (2) a novel **inter-sample similarity-aware loss**, (3) **conditioning on a representation of molecular concentration**.
- **Numbers:** **77.33% top-1% accuracy** for zero-shot retrieval of active molecules — an **8.1× improvement** over prior SOTA. Gains hold across concentrations, scaffolds and activity thresholds. **No code link on the abstract page.**
- Context piece: https://valencelabs.substack.com/p/the-evolution-of-phenomics-from-supervised

### 3.3 CellCLIP — text-guided, **best-documented numbers table in this section** ⭐
- **Title:** "CellCLIP — Learning Perturbation Effects in Cell Painting via Text-Guided Contrastive Learning"
- **Authors:** Mingyu Lu, Ethan Weinberger, Chanwoo Kim, Su-In Lee
- **Venue:** **NeurIPS 2025** · https://arxiv.org/abs/2506.06290 (v3, 23 Sep 2025) · proceedings https://papers.nips.cc/paper_files/paper/2025/file/b4689a8e6ac04c0919f7162365f1248d-Paper-Conference.pdf · poster https://nips.cc/virtual/2025/loc/san-diego/poster/117626
- **Code:** **https://github.com/suinleelab/CellCLIP** (labelled "[NeurIPS 2025] CellCLIP")
- **Method:** pre-trained image encoders + a **new channel encoding scheme** modelling relationships between microscopy channels + **natural-language encoders for the perturbations** (so compounds, CRISPR and ORF all become text). Much lower compute than prior work.
- **Datasets (from the v1 HTML):** **Bray et al.** — 759,782 five-channel images, 30,404 small molecules, test set 2,115 unseen compounds (cross-modal retrieval); **CP-JUMP1** — 186,925 nine-channel images, 650 perturbations (replicate detection + sister-perturbation matching); **RxRx3-core** — 736 gene knockouts, 222,601 six-channel HUVEC images (zero-shot gene–gene relationships).
- **Numbers (v1 HTML, Table 1, Recall@1/5/10 %):**
  | Model | perturb→profile | profile→perturb |
  |---|---|---|
  | CellCLIP | 1.18 / 4.49 / 7.37 | 1.25 / 4.82 / 7.39 |
  | MolPhenix* (SigCLIP) | 0.56 / 2.78 / 4.30 | 0.66 / 2.55 / 4.34 |
  | CLOOME | 0.27 / 1.25 / 2.46 | 0.07 / 1.44 / 2.56 |
  - **Table 3 — replicate detection mAP: CellCLIP .663, CLOOME .575, MolPhenix* .531, OpenPhenom-S/16 .357.** Sister-perturbation matching mAP: **.413 within-class, .043 across-class**. Gene–gene relationship recall: **CORUM .714, HuMAP .778, Reactome .427, SIGNOR .388, StringDB .618**.
  - *Note the asterisk: MolPhenix* is CellCLIP's reimplementation, not the original authors' numbers — don't compare it to MolPhenix's own 77.33%.*

### 3.4 InfoAlign — "Learning Molecular Representation in a Cell"
- **Authors:** Gang Liu, Srijit Seal, John Arevalo, Zhenwen Liang, Anne E. Carpenter, Meng Jiang, Shantanu Singh
- **Venue:** **ICLR 2025** · https://iclr.cc/virtual/2025/poster/30563 · arXiv https://arxiv.org/abs/2406.12056 · OpenReview PDF https://openreview.net/pdf?id=bBgctzPkJr · PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC11213146/ · a hosted copy: https://carpenter-singh-lab.broadinstitute.org/files/anne/files/202_liu_iclr.pdf
- **Method:** learns molecular representations from cell-response data via the **information bottleneck**: a **minimality** objective drops redundant structural information, a **sufficiency** objective aligns the representation with features of neighbouring nodes in a **context graph** (molecules + cellular response data as nodes, edges weighted by chemical/biological/computational criteria). Claimed tighter bound than existing encoder-based contrastive methods.
- **Evaluation:** molecular property prediction on four datasets plus **zero-shot molecule–morphology matching**, compared against **up to 27 baselines**. **No numbers and no code link on the abstract page.**

### 3.5 MICON — chemical structures as *treatments* ⭐ peer-reviewed, strong cross-center claim
- **Title:** "Integrating chemical structures as treatments improves representations of microscopy images for morphological profiling"
- **Authors:** Yemin Yu, Emre Hayir, Neil Tenenholtz, Lester Mackey, Ying Wei, David Alvarez-Melis, Ava P. Amini, Alex X. Lu
- **Venue:** **PLoS Computational Biology 22(7): e1014483** (e-pub 29 Jul 2026) · preprint https://arxiv.org/abs/2504.09544 (v3, 14 May 2026)
- **DOI:** https://doi.org/10.1371/journal.pcbi.1014483 (PMID 42525712, PMC13446733) — *via PubMed*
- **Method:** **MICON (Molecular-Image Contrastive Learning)** models chemical compounds as **treatments that induce transformations of cell phenotypes** during SSL pretraining, rather than aligning images and compounds in one shared space.
- **Findings:** significantly outperforms **CellProfiler and existing deep representation-learning methods** in hard settings requiring **reproducible drug effects across independent replicates and across data-generating centers**. Incorporating compound information gives **small but consistent** gains; **treatment-modelling beats direct image–compound alignment** (i.e. beats the CLOOME/CellCLIP framing on this axis). **No numeric table in the abstract.**
- Project page: https://www.alexluresearch.com/publication/2025_04_micon/

### 3.6 InfoCORE — batch-confounder removal for multimodal representations
- **Title:** "Removing Biases from Molecular Representations via Information Maximization"
- **Authors:** Chenyu Wang, Sharut Gupta, Caroline Uhler, Tommi Jaakkola
- **Venue:** **ICLR 2024** · https://arxiv.org/abs/2312.00718 · proceedings PDF https://proceedings.iclr.cc/paper_files/paper/2024/file/6de2e84b8da47bb2eb5e2ac96c63d2b0-Paper-Conference.pdf
- **Code: https://github.com/uhlerlab/InfoCORE**
- **Method:** **InfoCORE** maximizes a variational lower bound on the **conditional mutual information of the latent representation given the batch identifier**, with adaptive sample reweighting to equalize the implied batch distribution. Applies to both **cell-imaging and gene-expression** drug-screen readouts, and extends to general distribution shift / data fairness. Tasks: molecular property prediction and **molecule–phenotype retrieval**. **No datasets named and no numbers on the abstract page.**

### 3.7 MorphoCLIP
- **Title:** "MorphoCLIP: Text-Supervised Contrastive Learning for Perturbation Matching in Cell Painting Images"
- **Authors:** Sukhrobbek Ilyosbekov, Shubham Gajjar, Rongfei Jin · 2026 · https://arxiv.org/abs/2608.22690
- Links Cell Painting images to text descriptions of compounds, CRISPR KOs and ORFs, bidirectional retrieval; **vision and language backbones frozen, only a compact cross-channel module and projection layers trained — fits on a single consumer GPU.** Evaluated on held-out **CPJUMP1**. Honest negative results: a replicate-alignment loss improves replicate consistency but **not reliable gene–compound matching**; gene-aware labels and plate correction gave **no consistent retrieval benefit**. Only qualitative numbers on the page ("correct match in top ten much more often than chance"). No code link.
- *This one is the closest template to a hackathon-scale build: frozen backbones + small trainable head.*

### 3.8 Cell Morphology-Guided Small Molecule Generation with GFlowNets (inverse direction)
- **Authors:** Stephen Zhewen Lu, Ziqing Lu, Ehsan Hajiramezanali, Tommaso Biancalani, Yoshua Bengio, Gabriele Scalia, Michał Koziarski · 2024 · https://arxiv.org/abs/2408.05196
- GFlowNet generates molecules whose reward is **latent similarity in an unsupervised multimodal joint embedding** of cell images and molecules — no phenotype labels needed; generates molecules predicted to produce a *target image's* phenotype. No datasets/numbers/code on the abstract page.

---

## 4. GENERATIVE MODELS

### 4.1 MorphoDiff ⭐
- **Title:** "MorphoDiff: Cellular Morphology Painting with Diffusion Models"
- **Authors:** Zeinab Navidi, Jun Ma, Esteban Miglietta, Le Liu, Anne Carpenter, Beth Cimini, Benjamin Haibe-Kains, Bo Wang
- **Venue:** **ICLR 2025, vol. 2025, pp. 11613–11637** · proceedings https://proceedings.iclr.cc/paper_files/paper/2025/hash/1ebccf36966b44873ca65f7644a34c33-Abstract-Conference.html · PDF https://proceedings.iclr.cc/paper_files/paper/2025/file/1ebccf36966b44873ca65f7644a34c33-Paper-Conference.pdf · OpenReview https://openreview.net/forum?id=PstM8YfhvI (bot-walled when fetched)
- **Preprint:** bioRxiv https://doi.org/10.1101/2024.12.19.629451 · PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC11702702/
- **Code: https://github.com/bowang-lab/MorphoDiff**
- **Method:** perturbation embeddings fed as guiding signals into a **2D latent diffusion model**; described as the first framework giving guided, high-resolution cell-morphology predictions across **both chemical and genetic** interventions. Validated computationally, biologically and visually on **three open-source Cell Painting datasets** (not named on the proceedings page). **No numbers on the proceedings page.**

### 4.2 IMPA — Palma, Theis & Lotfollahi ⭐ richest numbers
- **Title:** "Predicting cell morphological responses to perturbations using generative modeling"
- **Authors:** Alessandro Palma, Fabian J. Theis, Mohammad Lotfollahi
- **Venue:** **Nature Communications 16, article 505**, published 8 Jan 2025
- **DOI:** https://doi.org/10.1038/s41467-024-55707-8 (PMID 39779675, PMCID PMC11711326) · PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC11711326/ · preprint https://doi.org/10.1101/2023.07.17.549216
- **Code: https://github.com/theislab/IMPA**
- **Method:** conditional GAN built on **StarGANv2** — content encoder for the cell, style vector from a perturbation embedding + noise, **AdaIN** injection into the decoder, multi-task discriminator, style encoder, cycle-consistency and style-diversification losses. Drugs encoded with **Morgan fingerprints**, genetic perturbations with **Gene2Vec** and **HyenaDNA**. Trained on **unpaired** images.
- **Datasets:** **BBBC021** (MCF-7, 118,799 images total; 5-drug subset ~20k), **RxRx1** (U2OS siRNA, 170,942 images, batch-correction experiments), **JUMP-cpg0000** (U2OS drugs/CRISPR/ORF, 435,160 images).
- **Numbers:** **FID ~17% better than second-best**; coverage marginally behind StarGANv2; **MoA accuracy ~2% below StarGANv1**; on unseen compounds **Mol2Image averaged 84% lower score than IMPA**; **batch correction ~45% average improvement over Qian et al.**; on unseen batches **99% of corrected cells labelled as the target batch**.

### 4.3 CellFlux — flow matching
- **Title:** "CellFlux: Simulating Cellular Morphology Changes via Flow Matching"
- **Authors:** Yuhui Zhang, Yuchang Su, Chenyu Wang, Tianhong Li, Zoe Wefers, Jeffrey Nirschl, James Burgess, Daisy Ding, Alejandro Lozano, Emma Lundberg, Serena Yeung-Levy
- **Venue:** **ICML 2025** · https://arxiv.org/abs/2502.09775 (v3, 3 Jun 2025) · poster https://icml.cc/virtual/2025/poster/46535 · ACM DL https://dl.acm.org/doi/10.5555/3780338.3783391
- **Code: https://github.com/yuhui-zh15/CellFlux** · project page https://yuhui-zh15.github.io/CellFlux/
- **Method:** flow-matching image generator modelling the **distributional shift from unperturbed to perturbed cells** (rather than mapping perturbation→pixels), which helps separate real perturbation effects from batch artifacts; supports interpolation between cellular states.
- **Datasets:** **BBBC021** (chemical), **RxRx1** (genetic), **JUMP** (combined).
- **Numbers:** **35% FID improvement** and **+12% mode-of-action prediction accuracy** over prior methods.

### 4.4 MorphGen
- **Title:** "MorphGen: Controllable and Morphologically Plausible Generative Cell-Imaging"
- **Authors:** Berker Demirel, Marco Fumero, Theofanis Karaletsos, Francesco Locatello · 2025 · https://arxiv.org/abs/2510.01298
- **Code: https://github.com/czi-ai/MorphGen**
- Diffusion model generating **all fluorescent channels jointly** (no RGB compression), trained with an **alignment loss to OpenPhenom embeddings**; evaluates biological consistency with CellProfiler features. **Numbers: FID more than 35% lower than MorphoDiff.** Datasets not named on the page.

### 4.5 CellFluent — unified understanding + generation (newest)
- **Title:** "CellFluent: Unifying Cell Image Understanding and Generation"
- **Authors:** Mingyu Li, Dongxia Wu, Yuhui Zhang, Samantha Mutiti, Serena Yeung-Levy, Emma Lundberg, Emily B. Fox · https://arxiv.org/abs/2612.05394
- **[UNVERIFIED-DETAIL] year:** the page's submission date reads 2026-12-04 while the arXiv ID suggests Dec 2025 — verify.
- **Method:** unified **mixture-of-transformers** doing microscopy VQA, localization and perturbation-conditioned generation; two-stage training (understanding first, then generation); generation routed through a **text "phenotype"** describing expected morphological changes; for unseen perturbations, **retrieves descriptions from similar seen compounds** to improve generation without retraining.
- **Numbers:** localization **+11.3 GRIT** vs an understanding specialist; generation **FID −62% (seen), −30% (unseen)**; **unseen-MoA macro-F1 +8.7 points** over prior methods. No code link; datasets not named.

### 4.6 MONET — brightfield → virtual Cell Painting ⭐ well-documented MoA transfer numbers
- **Title:** "MONET — Virtual Cell Painting of Brightfield Images and Time Lapses Using Reference Consistent Diffusion" (technical report)
- **Authors:** Alexander Peysakhovich, William Berman, Joseph Rufo, Felix Wong, Maxwell Z. Wilson · dated 16 Dec 2025 · https://arxiv.org/abs/2512.11928 · HTML https://arxiv.org/html/2512.11928v1
- **Method:** pixel-space UNet diffusion with **flow matching + MSE loss**; **12 input channels** (6 target: brightfield + cell paint; 6 reference), reference zeroed in 10% of training examples; time-lapses generated by conditioning later frames on the first frame. **512×512, 50 inference steps, largest model 250M params** (scaling runs from 30M).
- **Datasets:** Cell Painting Gallery subsets **cpg0000, cpg0001, cpg0002, cpg0016, cpg0021-periscope, cpg0022 — >8 million images (>200 TB)**, mostly U2OS plus HeLa and A549; internal U2OS time-lapse (64 wells × 9 FOV, every 10 min for 24 h); internal human fibroblasts (~7,200 train / ~800 test). **Evaluation on ~10,000 JUMP-MOA well images: 90 compounds, 47 MoAs.**
- **Numbers:** FID improves monotonically with model size, no saturation. **MoA one-vs-all ROC AUC from a ConvNeXt classifier (~90M params): generated cell paint reaches ~90% of real cell paint AUC on average, and beats brightfield-only classifiers.** Table 1 examples at 250M: kinesin inhibitor **0.950** (real 0.972), MDM inhibitor **0.965** (0.993), TNF-production inhibitor **0.655** (0.649). ⚠️ Some Table 1 entries look like OCR/typo corruption (PARP inhibitor at 250M = 0.020; DNA inhibitor at 60M = 0.099) — **verify against the PDF before quoting.** No code repo; demo at https://www.thiscellpaintingdoesnotexist.com

### 4.7 Class-guided brightfield→Cell Painting diffusion
- **Title:** "Class-Guided Image-to-Image Diffusion: Cell Painting from Brightfield Images with Class Labels"
- **Authors:** Jan Oscar Cross-Zamirski, Praveen Anand, Guy Williams, Elizabeth Mouchet, Yinhai Wang, Carola-Bibiane Schönlieb · 2023 · https://arxiv.org/abs/2303.08863
- Combines image-to-image translation with **class-guided denoising diffusion**, trained with and without label metadata; class guidance improves meaningful reconstructed content and downstream-task performance. **Dataset not named, no metrics, no code link on the page.**

### 4.8 Earlier label-free baseline
- "Label-free prediction of cell painting from brightfield images" — bioRxiv **https://doi.org/10.1101/2021.11.05.467394** · PMC https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9200748/. **[UNVERIFIED-DETAIL]** identity from search results only; not fetched. Same Cross-Zamirski group, published in Scientific Reports per common knowledge — confirm before citing a venue.

### 4.9 Also surfaced (identity from search results only, **not fetched**)
- "Prediction of cellular morphology changes under perturbations with a transcriptome-guided diffusion model" — **Nature Communications**, https://www.nature.com/articles/s41467-025-63478-z · PMC12405515 · preprint https://www.biorxiv.org/content/10.1101/2025.07.16.665106v1 **[UNVERIFIED-DETAIL]**
- "Simplifying, Scaling, and Saturating Flow Matching for Cell Microscopy" — https://arxiv.org/pdf/2603.26790 **[UNVERIFIED-DETAIL]**
- "Conditional Neural Optimal Transport for Predicting Cellular Phenotypes from Molecular Structure" — https://arxiv.org/pdf/2608.14293 **[UNVERIFIED-DETAIL]**
- "PerturbCellRL: Aligning Distributions and Grounding Biology via Post-Training Perturbation Generators" — https://arxiv.org/pdf/2606.27752 **[UNVERIFIED-DETAIL]**
- "Compressing Biology: Evaluating the Stable Diffusion VAE for Phenotypic Drug Discovery" — Télio Cropsal, Rocío Mercado, 2025, https://arxiv.org/abs/2510.19887 *(fetched)*. Finds SD-VAE reconstructions of Cell Painting **keep phenotypic signals with little loss**, and that **general-purpose InceptionV3 matches or beats public bespoke microscopy models on retrieval** — a useful sanity-check/baseline argument. No datasets named, no numbers, no code.

---

## 5. TRANSFORMER MoA CLASSIFIERS

### 5.1 Cell-Vision Fusion ⭐ **the single closest paper to the hackathon task — read this first**
- **Title:** "Cell-vision fusion: A Swin transformer-based approach for predicting kinase inhibitor mechanism of action from Cell Painting data"
- **Authors:** William Dee, Ines Sequeira, Anna Lobley, Gregory Slabaugh
- **Venue:** **iScience 27(8): 110511**, 15 Jul 2024
- **DOI:** https://doi.org/10.1016/j.isci.2024.110511 (PMID 39175778, PMCID PMC11340608) · PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC11340608
- **Code: https://github.com/williamdee1/Cell-Vision-Fusion**
- **Data:** **JUMP cpg0016**; MoA labels from the **Drug Repurposing Hub and ChEMBL**. Kinase subset: **96 unique compounds, 635 well datapoints, 5,191 images, all U2OS**; most sources at 10 µM, source seven at 0.625 µM. Public via the Cell Painting Gallery on AWS Registry of Open Data.
- **Method:** **SwinV2** predicts MoA of 10 kinase-inhibitor classes directly from images, beating CellProfiler-profile approaches; the fusion model combines **images + image-based profiles + chemical structures**. Also presents **three techniques for reducing batch effects** in large Cell Painting datasets.
- **Numbers (Table 2, 5-fold CV, accuracy / macro-F1):**
  | Model | Acc | macro-F1 |
  |---|---|---|
  | **Cell-Vision Fusion** | **69.79%** | **70.56%** |
  | SwinV2 (images) | 66.67% | 69.59% |
  | XGBoost (profiles) | 65.59% | 63.99% |
  | MLP (profiles) | 65.59% | 65.07% |
  | EfficientNet (images) | 62.05% | 54.17% |
  | MLP (chemical structure) | 58.33% | 56.08% |
  | XGBoost (chemical structure) | 55.21% | 48.45% |
  - Fusion beats the best profile-based method by **+4.20% accuracy / +5.49% F1**.
  - *Note the headline: even the best model is at ~70% on 10 classes. This sets a realistic expectation bar for the hackathon.*

### 5.2 Related MoA-from-images work (identity from search results only, **not fetched**)
- "Deep learning extracts MoA-specific signatures from high-throughput images of chemically and genetically perturbed Corynebacteria" — **Science Advances**, DOI appears as `10.1126/sciadv.aeg6806` (https://www.science.org/doi/10.1126/sciadv.aeg6806); preprint https://www.biorxiv.org/content/10.64898/2026.02.23.707449v1.full. **[UNVERIFIED-DETAIL]** fetch failed; authors, year and numbers unknown.
- "Cell Painting-based bioactivity prediction boosts high-throughput screening hit-rates and compound diversity" — **Nature Communications**, https://www.nature.com/articles/s41467-024-47171-1 · PMC11043326. **[UNVERIFIED-DETAIL]** not fetched.
- "Combining molecular and cell painting image data for mechanism of action prediction" — **[UNVERIFIED-DETAIL]** only found via ResearchGate (https://www.researchgate.net/publication/368577756); no DOI confirmed.

---

## 6. AGENTIC / LLM

### 6.1 PhenoAIR ⭐ the only agentic MoA paper found, and squarely on-topic
- **Title:** "From Retrieval to Reasoning: Agentic Mechanism Prediction from Cell Painting Profiles"
- **Authors:** Jiayuan Chen, Botao Yu, Tianyu Liu, Thai-Hoang Pham, Meng Wu, Ping Zhang
- **Date:** submitted 29 Sep 2026 (arXiv:2609.36406v1, cs.AI) · https://arxiv.org/abs/2609.36406v1 · PDF https://arxiv.org/pdf/2609.36406
- **Framing (directly relevant to the hackathon):** Cell Painting MoA prediction normally just matches morphological features to nearby reference perturbations, but **neighbours can be noisy or misleading due to batch effects, cytotoxicity and other factors**. The paper reframes the task as **calibrated evidence reasoning**, where neighbours are evaluated, compared, and sometimes **rejected**.
- **Method:** **PhenoAIR**, a reliability-aware multi-agent framework with a **candidate-centric evidence memory** and a controller guiding refinement over **phenotype-side and mechanism-side evidence**, plus **offline reference-set calibration** weighting evidence by source reliability, phenotype stability, and mechanism-level confusion.
- **Benchmark:** built from **JUMP Cell Painting profiles and annotations**, with **controlled, realistic, and discovery-oriented open-world MoA settings** — the open-world setting is exactly the "unknown molecule" task.
- **Numbers:** the abstract page gives **no numeric results**, only that PhenoAIR outperforms representation-matching and LLM-based baselines in all settings. **No GitHub on the page.**

### 6.2 Also surfaced
- "Progressive Multi-Agent Reasoning for Biological Perturbation Prediction" — https://arxiv.org/pdf/2602.07408 **[UNVERIFIED-DETAIL]** search result only.

---

## 7. REVIEWS

| # | Citation | DOI / URL | Notes |
|---|---|---|---|
| 7.1 | **Seal, Trapotsi, Spjuth, Singh, Carreras-Puigvert, Greene, Bender, Carpenter** (author list truncated on the page), "Cell Painting: a decade of discovery and innovation in cellular imaging", **Nature Methods 22: 254–268**, online 5 Dec 2024, issue Feb 2025 | https://doi.org/10.1038/s41592-024-02528-8 | **Systematic review of 90 studies.** Covers protocol improvements, adaptations to different perturbations, feature extraction, QC, batch-effect correction, and applications: **MoA identification, toxicity profiling, imaging+omics integration.** Author Correction: https://doi.org/10.1038/s41592-024-02578-y (PMC12221059) · Zenodo copy https://zenodo.org/records/22938081 |
| 7.2 | **Serrano, Peters, Wagner, Graham, Chen, Feng, Miranda, Kalinin, Vulliard, Tomkinson, Mattson, Lippincott, Kang, Sitani, Bunten, Seal, Carragher, Carpenter, Singh, Marin Zapata, Caicedo, Way**, "Progress and new challenges in image-based profiling", 2025 (v2 Nov 2025) | https://arxiv.org/abs/2508.05800 · DOI https://doi.org/10.48550/arXiv.2508.05800 | Computational-side review: feature extraction, normalization, batch correction, how DL changed the field, single-cell analysis, similarity metrics, **optical pooled screening, temporal imaging, 3D organoid profiling**, public benchmarks and open-source software. Open challenges: temporal/3D methods, QC standards, interpreting processed features. **Note:** a **published version appears to exist** — search returned https://link.springer.com/content/pdf/10.1038/s44320-026-00197-7.pdf (Molecular Systems Biology family) and PMC12340881 / PMC13144522. **[UNVERIFIED-DETAIL]** I did not confirm which PMC/DOI is the journal version. |
| 7.3 | **Daniel Krentzel, Spencer L. Shorte, Christophe Zimmer**, "Deep learning in image-based phenotypic drug discovery", **Trends in Cell Biology**, 2023, issue 7, pp. 538–554 | https://doi.org/10.1016/j.tcb.2022.11.011 | Volume number not stated on the page I read (it is 33 in common citation practice — **[UNVERIFIED-DETAIL]**). |
| 7.4 | **Chandrasekaran, Ceulemans, et al.**, "Image-based profiling for drug discovery: due for a machine-learning upgrade?", **Nature Reviews Drug Discovery**, 2021 | https://doi.org/10.1038/s41573-020-00117-w · https://www.nature.com/articles/s41573-020-00117-w | DOI and PMID 33353986 were visible in a Google-Scholar-lookup URL within the search result; **[UNVERIFIED-DETAIL] I did not fetch the article page**, so the full author list and abstract are unconfirmed. |
| 7.5 | "Morphological profiling for drug discovery in the era of deep learning" | https://pmc.ncbi.nlm.nih.gov/articles/PMC11182685/ | **[UNVERIFIED-DETAIL]** search result only; appears to be a 2024 Briefings-in-Bioinformatics-style review. |
| 7.6 | "A Decade in a Systematic Review: The Evolution and Impact of Cell Painting" | https://arxiv.org/pdf/2405.02767 | **[UNVERIFIED-DETAIL]** search result only — this is the preprint companion/related to 7.1; appeared repeatedly across searches. |
| 7.7 | "Deep Learning for BioImaging: What Are We Really Learning?" | https://arxiv.org/abs/2603.13377 | **[UNVERIFIED-DETAIL]** search result only; sounds like a critical/interpretability piece worth a look. |

---

## 8. BENCHMARKS & EVALUATION — read before you pick a metric

### 8.1 MorphoHELM ⭐ **the most important caution in this dossier**
- **Title:** "MorphoHELM: A Comprehensive Benchmark for Evaluating Representations for Microscopy-Based Morphology Assays"
- **Authors:** Emre Hayir, Lorin Crawford, Alex X. Lu · 2026 (v2, 23 Nov 2026) · https://arxiv.org/abs/2605.15383
- **Code / data: https://github.com/microsoft/MorphoHELM**
- Consolidates and **corrects existing evaluation standards** for Cell Painting feature extraction, covering "the widest range of methods to date", and tests every task **at different levels of batch effect** to measure how each method's biological-signal detection degrades as technical noise grows.
- **Headline finding:** models strong on some biological signals are weak on others, and **"no existing model outperforms classic computer vision analytic strategies across all settings"** — i.e. **CellProfiler is still a serious baseline.** *Build the CellProfiler/pycytominer baseline first at the hackathon; a foundation-model embedding is not an automatic win.*

### 8.2 mAP framework + `copairs` ⭐ **use this as the evaluation metric**
- **Title:** "A versatile information retrieval framework for evaluating profile strength and similarity"
- **Authors:** Alexandr A. Kalinin, John Arevalo, Erik Serrano, Loan Vulliard, Hillary Tsang, Michael Bornholdt, Alán F. Muñoz, Suganya Sivagurunathan, Bartek Rajwa, Anne E. Carpenter, Gregory P. Way, Shantanu Singh
- **Venue:** **Nature Communications 16(1): 5181**, 4 Jun 2025
- **DOI:** https://doi.org/10.1038/s41467-025-60306-2 (PMID 40467541, PMC12137819) — *via PubMed* · preprint DOI https://doi.org/10.1101/2024.04.01.587631 (PMID 38617315, PMC11014546)
- **What it gives you:** a statistical framework using **mean average precision (mAP)** as a single data-driven metric for (a) a sample's **phenotypic activity** relative to controls and (b) **phenotypic consistency** of groups of perturbations. Validated by simulation and on real data across profile types (image, protein, mRNA), perturbation types (CRISPR, overexpression, small molecules) and resolutions (single-cell, bulk). Solves the "where do I draw the line between biological response and technical noise" problem.
- **Package: `copairs`** — https://github.com/cytomining/copairs · docs https://cytomining.github.io/tools/copairs/

### 8.3 CHAMMI — see §1.10.

---

## 9. DATASETS

- **JUMP Cell Painting (cpg0016)** — "JUMP Cell Painting dataset: morphological impact of 136,000 chemical and genetic perturbations", bioRxiv **https://doi.org/10.1101/2023.03.23.534023** (v3 PDF: https://www.biorxiv.org/content/10.1101/2023.03.23.534023v3.full.pdf). **[UNVERIFIED-DETAIL]** author list not fetched.
- **CPJUMP1 — "Three million images and morphological profiles of cells treated with matched chemical and genetic perturbations", Nature Methods 2024** — https://www.nature.com/articles/s41592-024-02241-6. Confirmed contents from the fetched full text: **~3 million images, profiles of >75 million single cells**, well-level aggregates; **160 genes and 303 compounds in human U2OS and A549**; compounds, **CRISPR knockouts and ORF overexpression profiled side by side at two time points each**; **five fluorescent channels + three brightfield planes**; **5,792 CellProfiler features per cell**; primary group 40 × 384-well plates, secondary group 11 physical plates imaged 67 times (blasticidin/puromycin selection, altered seeding density). **[UNVERIFIED-DETAIL]** the page's title/author/DOI block was stripped; cite via the URL or confirm the DOI separately.
- **Cell Painting Gallery** — "Cell Painting Gallery: an open resource for image-based profiling", **Erin Weisbart, Ankur Kumar, John Arevalo, Anne E. Carpenter, Beth A. Cimini, Shantanu Singh**, 2024. https://arxiv.org/abs/2402.02203 · **published DOI listed on the arXiv page: 10.1038/s41592-024-02399-z** (Nature Methods correspondence). **656 TB** of images and numerical data as of Jan 2024, hosted on **AWS Registry of Open Data**; includes JUMP (largest public Cell Painting dataset by perturbation count), canonical datasets, and derivatives such as **LipocyteProfiler** and **Pooled Cell Painting**.
- **Morphological map of under- and overexpression of genes in human cells** — Nature Methods, https://www.nature.com/articles/s41592-025-02753-9 **[UNVERIFIED-DETAIL]** search result only.
- **Classic benchmarks referenced repeatedly:** BBBC021 (MCF-7 compounds, the canonical MoA benchmark), BBBC022, BBBC036, BBBC037, BBBC043, LINCS, RxRx1, RxRx3 / RxRx3-core, Bray et al., JUMP-Target2, JUMP-MOA, EU-OPENSCREEN Bioactives.

---

## 10. READY-TO-USE OPEN WEIGHTS & PACKAGES (practical shortlist)

| Resource | Link | Install / usage line actually seen | Notes |
|---|---|---|---|
| **OpenPhenom-S/16** (CA-MAE, 384-d) | https://huggingface.co/recursionpharma/OpenPhenom | `pip install -e .` (from repo clone, Python ≥3.10.4); `pipeline("feature-extraction", model="recursionpharma/OpenPhenom", trust_remote_code=True)` or `AutoModel.from_pretrained(..., trust_remote_code=True, device_map="auto")` | **Best first stop.** Non-commercial license. Apply PCA-CenterScale or TVN afterwards. |
| **SubCellPortable** | https://github.com/CellProfiling/SubCellPortable | — (no install line seen) | Portable SubCell inference; strong zero-shot JUMP Cell Painting MoA retrieval. |
| **Cell-DINO weights/code** | https://github.com/facebookresearch/dinov2 (`docs/README_CELL_DINO.md`); https://github.com/CaicedoLab/cell-painting-devbench | — | Weights stated open-sourced; processed data at BioImage Archive **S-BIAD2443**. |
| **DINO4Cells** | https://github.com/broadinstitute/DINO4Cells_code | — | Training + feature extraction. |
| **ChanSFormer** | https://github.com/cvlab-stonybrook/ChanSFormer | — | Channel-agnostic; handles 5- vs 9-channel mismatch. |
| **CellCLIP** | https://github.com/suinleelab/CellCLIP | — | NeurIPS 2025; text-guided; strongest documented retrieval table. |
| **copairs** (mAP evaluation) | https://github.com/cytomining/copairs · https://cytomining.github.io/tools/copairs/ | — | **Use for scoring.** |
| **pycytominer / DeepProfiler / CellProfiler** | https://cytomining.github.io/tools/deepprofiler/ · https://carpenter-singh-lab.broadinstitute.org/software_and_code | — | Baseline pipeline. CPJUMP1 used **CellProfiler v4.0.6** + cytominer/pycytominer. |
| **MorphoHELM** | https://github.com/microsoft/MorphoHELM | — | Datasets, code and evaluation tools for the corrected benchmark. |
| **MorphoDiff** | https://github.com/bowang-lab/MorphoDiff | — | Generative baseline. |
| **IMPA** | https://github.com/theislab/IMPA | — | Generative + batch correction. |
| **CellFlux** | https://github.com/yuhui-zh15/CellFlux | — | Flow matching. |
| **MorphGen** | https://github.com/czi-ai/MorphGen | — | Diffusion aligned to OpenPhenom. |
| **InfoCORE** | https://github.com/uhlerlab/InfoCORE | — | Batch-confounder removal. |
| **Cell-Vision Fusion** | https://github.com/williamdee1/Cell-Vision-Fusion | — | **Closest to the hackathon task.** |
| **CellPaint-VFM** | https://github.com/nhanta/CellPaint-VFM | — | **[UNVERIFIED]** batch correction for FM profiling. |

I did **not** see any install lines (`pip install ...`) other than OpenPhenom's `pip install -e .`. Treat every other repo as "clone and read the README".

---

## 11. SYNTHESIS — what this literature says for the hackathon task

1. **Three claims in tension about which SSL family wins.** Kraus et al. (CVPR 2024) say **MAEs beat weakly supervised** (+11.5%, and +28% in the 2023 version). Abdelmoula et al. (Nat Methods 2026, the largest and most controlled comparison, 1.77M JUMP images, 7 labs) say **DINO/DINOv2 consistently beat masked-based models on all benchmarks**, with +31–37% mAP on EU-OPENSCREEN MoA retrieval. Kim et al. (Sci Rep 2025) independently found **DINO > MAE > SimCLR**. **On current evidence, a DINO/DINOv2-family embedding is the better bet than an MAE** — but OpenPhenom (an MAE) is the one with easiest open weights.
2. **MorphoHELM is the sobering counterweight: no existing model beats classic computer-vision analysis across all settings.** Build the CellProfiler/pycytominer + sphering + mAP baseline **first**; it may win, and it is the baseline every reviewer will ask about.
3. **Batch correction is worth more than model choice.** Moshkov et al.: sphering gives **~50% average downstream improvement**. OpenPhenom's own card mandates PCA-CenterScale or TVN. Dee et al. devote a section to three batch-effect techniques. MorphoHELM evaluates every task *as a function of batch-effect level*. Budget real time for this.
4. **Realistic accuracy expectation:** the best fusion model on a 10-class kinase-inhibitor MoA task reaches **~70% accuracy / ~70% macro-F1** (Dee et al.). Cross-modal retrieval Recall@1 is **~1%** on 2,115 unseen compounds (CellCLIP). Don't promise more.
5. **For "predict the MoA of an unknown molecule" specifically**, three architectures map onto the task: (a) supervised/fusion classifier over a fixed MoA vocabulary — Cell-Vision Fusion; (b) retrieval against annotated reference perturbations — CellCLIP / MolPhenix / CLOOME, scored with `copairs` mAP; (c) **reliability-aware agentic reasoning over retrieved neighbours, explicitly including an open-world setting — PhenoAIR**, which is the only approach that addresses the "the nearest neighbour is misleading" failure mode head-on.
6. **Multimodal chemistry+image gives small but consistent gains, and *how* you fuse matters:** MICON's finding that **modelling compounds as treatments beats aligning images and compounds in one shared space** is a concrete, testable architectural choice. Dee et al. corroborate from the other side: chemical structure alone is the *weakest* single modality (55–58% accuracy) but fusing it still adds ~4–5 points.
7. **Compute-efficient route:** CWA-MSN gets **+29% over OpenPhenom on gene–gene retrieval with 22M params and 0.2M training images**; MorphoCLIP trains only a cross-channel module and projection heads on frozen backbones, on a single consumer GPU. Both are feasible to reimplement in hackathon time, unlike a 1.8B-parameter Phenom.

## 12. Gaps and caveats
- **"Phenom-1" and "Phenom-2" could not be verified as named models/papers** — only "Phenom-Beta" and the general "Phenom series" appear on Recursion's page. Do not cite them.
- **Four pages refused to load** (client errors or rate limits, from the fetch service rather than the sites): nature.com for Moshkov s41467-024-45999-1's masthead, s41598-025-88825-4, s41592-026-03270-z and s41467-025-60306-2 (all four recovered via PubMed or PMC instead), and science.org for sciadv.aeg6806 (**not** recovered).
- **MoA-specific numbers are missing for MOAProfiler, MorphoDiff, InfoAlign, InfoCORE, MICON, CellPainTR and PhenoAIR** because the landing pages do not state them. These need the full PDFs/SI — a worthwhile next step for whoever writes the results table.
- **MONET's Table 1 contains apparent OCR corruption**; verify numbers against the PDF.
- I did not write any files; everything is in this report.
