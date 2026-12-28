# Which quantum-like constraints survive disorder averaging?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22948241.svg)](https://doi.org/10.5281/zenodo.22948241)

Code, derived data, numerical witnesses, and figure-generation scripts for:

> R. J. Brunner, *Which quantum-like constraints survive disorder averaging? Reciprocity and representability in question-order models* (manuscript dated October 21, 2026; revised December 2026 for *Physica A*).

**Current manuscript:** October 21, 2026 (main text and Supplemental Material). **Cited archive:** release v1.3.2. The instructions immediately below refer to this manuscript. Earlier release notes, including references to superseded analyses, are retained under **Historical release notes**.

**Revised manuscript (December 2026, *Physica A*):** cites release v1.3.3, which adds one script, `code/v2/lab_n_sensitivity.py`, and its output `data/region_test_v2/lab_n_sensitivity.csv`. No other code, data, or numerical result changed. The revised manuscript numbers its sections in arabic: Secs. III, IV, V, and VI below are Secs. 3, 4, 5, and 6 there.

## October 21 reproduction workflow (release v1.3.2)

Run commands from the repository root unless a `cd` command changes directories. Install dependencies first:

```sh
python -m pip install -r requirements.txt
```

### Fast checks: saved witnesses and principal numerical results

```sh
cd code/v2
python verify_witnesses.py
python disk_check.py
python implied_covariances.py
cd ../..
python simulation/smoke_test.py
```

`verify_witnesses.py` independently checks all **73** saved feasible-mixture witnesses without calling the fitting code. The principal empirical analysis retains **72** datasets. The additional witness is **dataset 73, the Rose–Jackson Gallup pair**, excluded because its published moments and QQ statistic are inconsistent; its witness is retained to document that its projective likelihood also equals the QQ-constrained likelihood. **Dataset 72** is the abortion pair, evaluated from the published Schuman, Presser, and Ludwig table rather than the exchanged moments. See manuscript Sec. V and Supplemental Secs. S2–S3.

The archived witness check reports 73 witnesses, zero failures, and largest bound `2(l_QQ - l_cand) = 4.55e-13`, below `1e-9`. The disk check reports largest survey radius approximately 0.872 and counterexample radius approximately 2.43. The implied-covariance check supports the reported medians and the count of 62 of 72 datasets. These are checks against the archived evidence; they are not independent reconstruction of the original published survey moments.

**Optional, slower numerical check:**

```sh
cd code/v2
python jordan_check.py
cd ../..
```

`jordan_check.py` tests the higher-dimensional projective construction numerically (manuscript Theorem 4). It can take several minutes; it is **not** included in a claimed under-two-minute workflow.

### Recompute the empirical likelihood results (manuscript Sec. V)

```sh
cd code/v2
python make_witnesses.py
python run_exact.py
python schuman_fit.py
python check_coding.py
python implied_covariances.py
python order_weight_check.py
cd ../..
```

These commands rebuild the witness archive and likelihood results, examine the published-table versus exchanged-moment reading of the abortion pair, check coding plausibility, compute implied covariances, and test the 144 extreme relative-order-weight fits. The fitting oracle uses a grid and local refinement; it does **not** provide a global optimization error bound. For the zero results, the independent feasible-mixture checker supplies the decisive bound `0 <= Lambda <= 2(l_QQ - l_cand)` (Supplemental Sec. S2). Nonzero Lambda values are numerical estimates.

The scripts normally use the archived reconstructed tables. To reconstruct the source moments and inferred sample sizes anew, obtain Supplementary Information S1 of Dzhafarov, Zhang, and Kujala (2016) separately; that source PDF is not redistributed:

```sh
cd code
python parse_s1.py path/to/S1.pdf
python recover_n.py
cd ..
```

`parse_s1.py` requires `pdftotext` from Poppler. The reconstruction is optional for executing the stored-data likelihood workflow. The recovered sample sizes are approximate pseudo-count inputs, except for the abortion pair taken from the published table; see manuscript Sec. V.A.

### Finite-sample power (manuscript Sec. IV)

```sh
python code/power_validation.py
python code/check_detectability.py
```

These scripts check the sampling-variance and power calculations in **Eqs. (20)–(23)**, including the Monte Carlo validation of the power boundary in Eq. (23). The full Monte Carlo runs may take longer than the fast checks. Stored outputs are included in the archive.

### Dynamics and threshold statistic (manuscript Sec. VI; Supplemental Sec. S1)

```sh
python simulation/smoke_test.py
python simulation/start_check.py
python simulation/aggregate.py
python simulation/seed_block_bootstrap.py
```

`simulation/smoke_test.py` reruns selected dynamical calculations; `start_check.py` checks sensitivity to the finite start; `aggregate.py` rebuilds summary tables from the stored simulation outputs; and `seed_block_bootstrap.py` computes the **current** threshold confidence intervals by resampling the same population seeds jointly across dispersions and detectors. The archived stochastic trajectories live under `simulation/outputs/` and `simulation/s3/`, with figure-ready summaries in `data/cs_simulation/`. Rebuilding summaries is not the same as rerunning all underlying population simulations.

**Do not use** the within-dispersion bootstrap output printed by `simulation/aggregate.py` or `code/v2/fit_definedness.py` as the October 21 confidence intervals. Those intervals were superseded by the seed-block bootstrap. The latter is the method described in Supplemental Sec. S1.

### Regenerate the current figures

```sh
python code/make_fig_hull.py
python code/make_figs.py
```

| Current figure | Content | Primary reproduction path |
|---|---|---|
| Fig. 1 | Representability disk and survey moments | `code/make_fig_hull.py`; `code/v2/disk_check.py` |
| Fig. 2 | Detectability and power boundaries | `code/make_figs.py`; `code/power_validation.py` |
| Fig. 3 | Pooled reciprocity against disorder and readout field | `code/make_figs.py`; `data/cs_simulation/` |
| Fig. 4 | Undershoot and convolution smoothing | `code/make_figs.py`; `data/cs_simulation/` |
| Supplemental Fig. S1 | Threshold-definedness fractions and Wilson intervals | `code/make_figs.py`; `data/cs_simulation/`; `simulation/seed_block_bootstrap.py` for confidence intervals on fitted thresholds |
| Supplemental Fig. S2 | Projective-versus-QQ likelihood ratios | `code/make_figs.py`; `data/region_test_v2/`; `code/v2/verify_witnesses.py` |

Figure scripts primarily render **archived derived data**. Successful figure regeneration does not by itself rerun the full underlying Monte Carlo experiments.

### Claim-to-code map for the October 21 manuscript

| Claim or check | Manuscript / supplement | Files |
|---|---|---|
| QQ versus projective likelihood: 72 retained datasets, plus excluded Rose–Jackson | Sec. V; Supplemental Secs. S2–S3, Fig. S2 | `data/region_test_v2/witnesses/`; `code/v2/verify_witnesses.py`; `code/v2/make_witnesses.py`; `code/v2/run_exact.py` |
| Abortion pair, published table and exchanged-moment alternative | Sec. V | `code/v2/schuman_fit.py`; `data/region_test_v2/` |
| Coding robustness and implied order effects | Sec. V | `code/v2/check_coding.py`; `data/region_test_v2/` |
| Implied covariances and 62/72 detectable comparisons | Sec. V | `code/v2/implied_covariances.py`; `data/region_test_v2/` |
| Laboratory sample-size sensitivity: 61/72 detectable, QQ statistics, and Lambda with the two laboratory sizes halved (revised manuscript) | Sec. V.A, V.C | `code/v2/lab_n_sensitivity.py`; `data/region_test_v2/lab_n_sensitivity.csv` |
| Projective disk, counterexample, and survey radii | Sec. III, Eq. (19), Fig. 1 | `code/v2/disk_check.py`; `code/make_fig_hull.py` |
| Higher-dimensional projective numerical check | Sec. III, Theorem 4 | `code/v2/jordan_check.py` |
| Relative order-size robustness: 144 fits | Sec. V.A | `code/v2/order_weight_check.py`; `data/region_test_v2/` |
| Power boundary and Monte Carlo checks | Sec. IV, Eqs. (20)–(23), Fig. 2 | `code/power_validation.py`; `code/check_detectability.py`; `data/power_validation.csv` |
| Reciprocity under offset disorder | Sec. VI.B, Fig. 3 | `simulation/`; `data/cs_simulation/`; `code/make_figs.py` |
| Transient smoothing and undershoot | Sec. VI.C, Fig. 4 | `simulation/`; `data/cs_simulation/`; `code/make_figs.py` |
| Threshold fractions, 50% points, and seed-block intervals | Sec. VI.C; Supplemental Sec. S1, Fig. S1 | `simulation/aggregate.py`; `simulation/seed_block_bootstrap.py`; `data/cs_simulation/` |

### Proof-file format

`data/region_test_v2/witnesses/` contains one JSON file per dataset. Each records the adopted counts and source, at most six qubit respondent types `(q, r, c)` and their weights, implied cell probabilities, the closed-form QQ log-likelihood, the mixture log-likelihood, and the resulting upper bound on Lambda. `code/v2/verify_witnesses.py` validates these quantities independently of the fitting routine. See Supplemental Sec. S2 for the witness construction and the limits of the numerical oracle.

## Repository contents

| Path | Description |
|---|---|
| `code/v2/region_exact.py` | Grid-plus-refinement linear oracle and likelihood calculations |
| `code/v2/boundary_fit.py` | Direct mixture fits for boundary cases |
| `code/v2/common.py` | Table reconstruction and Schuman counts |
| `code/v2/verify_witnesses.py` | Standalone verification of 73 saved mixture witnesses |
| `code/v2/run_exact.py`, `make_witnesses.py` | Likelihood fits and witness generation |
| `code/v2/schuman_fit.py`, `check_coding.py` | Published-table correction and coding robustness |
| `code/v2/order_weight_check.py`, `implied_covariances.py` | Relative-order-weight robustness and implied covariances |
| `code/v2/lab_n_sensitivity.py` | Sensitivity of Sec. V results to the sample size of the two laboratory datasets |
| `code/v2/disk_check.py`, `jordan_check.py` | Representability and higher-dimensional numerical checks |
| `code/power_validation.py`, `check_detectability.py` | Power calculations and Monte Carlo checks |
| `code/make_fig_hull.py`, `make_figs.py` | Current manuscript and supplement figures |
| `data/region_test_v2/` | Reconstructed tables, empirical outputs, and witnesses |
| `data/cs_simulation/` | Derived dynamical tables used by figure scripts |
| `simulation/` | Simulation code, archived outputs, aggregation, and smoke tests |
| `docs/` | Analysis plans and historical test decisions |

## Historical release notes (not current reproduction instructions)

The following notes preserve the development record. Earlier references to figures, Supplemental Sections S2–S4, endpoint arguments, calibration, comparator losses, and rival-offset analyses refer to **earlier manuscript revisions**, not the October 21 paper. Do not use these historical references to locate results in the current supplement, which contains only **S1 (threshold statistic), S2 (projective likelihood and witnesses), and S3 (empirical likelihood-ratio results)**.

### v1.3.3

Adds `code/v2/lab_n_sensitivity.py` and `data/region_test_v2/lab_n_sensitivity.csv` for the revised manuscript (December 2026). The per-order size recovered for the two laboratory datasets (70 and 71) is about 112; their published totals imply about 58. With those two sizes halved, both datasets remain at Lambda = 0, their QQ likelihood-ratio statistics halve (1.49 to 0.74 and 0.70 to 0.35), and the count of individually detectable datasets changes from 62 to 61 of 72 (dataset 71 falls below the critical value 2.638; dataset 70 is below it at either size). Run with `cd code/v2 && python lab_n_sensitivity.py`. No existing code, data, or numerical result changed.

### v1.3.2

Documentation only; no code, data, or numerical results changed. README rewritten for the October 21 manuscript, with `simulation/OUTPUT_MAP.md` attribution corrections and release metadata updated. A full rerun on October 21, 2026 (Python 3.13, numpy 2.5, scipy 1.18) of the order-weight fits, the 256-draw and 64-draw stochastic experiments, and the power validation reproduced every manuscript value derived from them; continuous outputs differed from the archives by at most 5×10⁻¹², and all discrete outcomes matched draw for draw.

### v1.3.1

Relative to v1.3 (commit `d039657`), this release corrected the `CITATION.cff` schema field (`cff-version: 1.2.0`; software `version: 1.3.1`) and labeled superseded bootstrap output printed by `simulation/aggregate.py`. No code logic, data, or numerical results changed.

### v1.3 — revision 5

- Introduced `simulation/seed_block_bootstrap.py`, replacing within-dispersion threshold intervals with joint resampling of shared population seeds across dispersions and detectors. **This remains the current method.**
- Added finite-start checks in `simulation/start_check.py`.
- Updated `code/power_validation.py` to use quadrature-based population moments for the analytic benchmark.
- Made `code/v2/verify_witnesses.py` fail if any of the 73 witnesses is missing or invalid.
- Corrected documentation concerning the 216-cell sweep, sweep range, 12-agent state-update check, solver docstrings, and `diag_g2_readout.py` defaults.
- **Historical analyses removed from the current paper:** `simulation/calibration_decomposition.py` and `simulation/comparator_scores.py` reproduce a calibration decomposition and five losses from a former Table S1 using `simulation/calibration_records/`. The October 21 supplement has **no Table S1**. These scripts and `verification/rev5_checks.log` remain as development records; they are not required for current reproduction.

### v1.2 — revision 3 (September 25, 2026)

This release added per-dataset feasible-mixture proof files and numerical checks. The saved-witness method remains the basis for the current zero-likelihood-ratio claims. Its older quick-check instructions included `code/v2/endpoint_check.py` and described an endpoint argument in then-Supplement S2. **That endpoint argument is not in the October 21 paper**; `endpoint_check.py` and the old endpoint reference values (−0.0890, −0.1978, −0.3595, and two equal values −0.286239) are retained for historical verification only.

The old workflow also used `code/v2/fit_definedness.py` for threshold bootstrap intervals and referred to Supplemental S4. That bootstrap is **superseded**; use `simulation/seed_block_bootstrap.py` and current Supplemental S1. Earlier calibration and rival-offset checks likewise no longer map to the current supplement.

### v1.1 — earlier submitted-manuscript revision

This release replaced the v1.0 sampled-oracle region test with a grid-plus-local-refinement oracle, adopted the published Schuman abortion table for dataset 72, and added a coding-robustness check. It found Lambda = 0 for the 72 retained datasets and the excluded Rose–Jackson pair. The original scripts and results remain in `code/` and `data/region_test/` as historical records.

**Important correction introduced in v1.2:** v1.1 descriptions of an “exact” oracle and globally “certified” fits overstated the numerical guarantee. The oracle is a grid with local refinement and no global error bound. The current zero results rely instead on explicit feasible-mixture witnesses checked independently by `code/v2/verify_witnesses.py`; nonzero values remain numerical estimates.

## Licenses

Code: MIT (`LICENSE`). Derived data and figures: CC BY 4.0. The survey moments are published by Dzhafarov, Zhang, and Kujala (2016) from data assembled by Wang, Solloway, Shiffrin, and Busemeyer, *PNAS* **111**, 9431 (2014). Abortion-pair counts are from Schuman, Presser, and Ludwig, *Public Opinion Quarterly* **45**, 216 (1981). Cite the underlying publications when using the derived data.

## Citation

See `CITATION.cff` and the versioned Zenodo archive
(https://doi.org/10.5281/zenodo.22948241).
The October 21, 2026 manuscript uses release v1.3.2. The December 2026 revision uses release v1.3.3.
