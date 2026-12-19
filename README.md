# Winter Omics Hackathon: Cell Painting phenotypic profiling (Enamine)

Warm-up and main problem for the 4T1 plate (52 wells, 238 features, 13 conditions x 4 replicate wells).
Task text: `docs/enamine_task.pdf`. Detailed plan and decisions: `docs/PLAN.md`.

## Run

```bash
pip install -r requirements.txt
python scripts/run_warmup.py      # warm-up steps 1-6 -> results/warmup_*.csv, z_*.csv
python scripts/run_main.py        # main problem -> results/profiles_main.csv, main_*.csv, figures/
pytest -q                         # regression tests
```
Notebooks (`notebooks/01_warmup`, `02_main`) call the same code. `03_gpu_check` only reports CUDA: the 52-well
task needs no training; GPU is meant for models on the public reference sets (install a CUDA build of torch).

## Layout
- `src/cellpaint/data.py` loading, row -> condition table, cross-check against the plate map colours
- `features.py` the three column filters, z-scores (task definition + sensitivity variants)
- `profiles.py` steps 1, 4, 5, 6; `pipeline.py` warm-up with a sanity check after each step
- `inference.py`, `analysis.py` exact permutation tests, Mahalanobis distance, dose-response, discrimination
- `plots.py` static PNG and interactive plotly HTML

## Main deliverable
`results/profiles_main.csv`: one row per condition, metrics first, then the median z-profile (`z|<feature>`).
Warm-up table: `results/warmup_conditions.csv`. Selected features: `results/warmup_feature_selection.csv`.

## Methodological notes (details in docs/PLAN.md)
- z-score = (x - mean_DMSO) / sd_DMSO (ddof=1), exactly as the task says. With 4 control wells, 36 features have a
  DMSO CV below 2 % and give |z| up to 169, so a few features dominate RMS. Sensitivity: sd floor, median/MAD,
  plate-wide scale (`results/main_sensitivity_*.csv`).
- Redundancy filter: repeatedly take the most correlated pair (|r| > 0.95) and drop the member with the larger mean |r|
  to the rest (pycytominer rule, order independent): 106 features. First-come-first-kept would give 108.
- Each condition occupies one plate row and DMSO sits only in row B, so treatment is confounded with row position.
  Replicate-level accuracy cannot separate biology from position; leave-one-dose-out holds a whole row out.
- The DMSO row of the warm-up table is in-sample (reproducibility about -1/3 by construction): a reference, not a result.

## Note on row letters
The files have no row K and label Cmpd 2 EC20 as row O. Per the team, group "O" is physically row K (I = EC90, J = EC50, K = EC20).
It cannot be verified from the files and changes no numbers; tables keep the CSV letter, `PHYSICAL_ROW` in `src/cellpaint/data.py` records the correction.

## Warm-up per-feature effect
`python scripts/run_warmup_effect.py` writes `results/warmup_effect_per_feature_{median_z,mean_z,abs}.csv` (features x row letters) and
`results/warmup_effect_by_letter.csv`. Slide notebook: `notebooks/01_warmup.ipynb`; figures in `results/figures/warmup/`.

## Bonus (compound X, MDA-MB-231)
Notebook: `notebooks/04_bonus.ipynb` (run order 01 -> 02 -> 04; `03_gpu_check` is optional, only checks CUDA).
Scripts, in this order: `python scripts/run_bonus.py` (profile, tests, density control, figures),
`python scripts/run_bonus_reference.py` (downloads 58 MB of public LINCS consensus profiles to `data/external/lincs/`, needs internet, folder is git-ignored),
`python scripts/run_bonus_classifier.py` (sensitivity check on LINCS), then `python scripts/build_bonus_notebook.py` to rebuild the notebook.
Outputs: `results/bonus_*.csv|json`, `results/figures/bonus/`. Conclusion and caveats: `docs/report.md`.
No model training is needed for the task (52 wells x 106 features); the only model is the small LINCS classifier above, CPU only.
