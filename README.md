# Social and digital engagement in recovery from frailty or cognitive impairment

Analysis code for *Age and Ageing*. This repository contains the statistical routines, figure source files and survey definitions for double-anonymised review. Cohort custodians control access to participant records. The repository contains no individual data, completed imputations or fitted models.

The study includes 56,617 intervals from 40,427 people in HRS, SHARE, CHARLS, ELSA and MHAS. The two outcomes are survival in robust health and survival with fewer impaired domains. The five-state analyses use the four cohorts with linked mortality data.

## Start here

Use Python 3.12 with NumPy, pandas and SciPy. Artwork also requires PyMuPDF, Pillow with Little CMS, Arial and R with Cairo and JPEG support. The earlier plots use pypdf. See the [survey definitions](docs/Public_Codebook_Variable_Mapping.md) and [machine-readable crosswalk](docs/Public_Codebook_Variable_Mapping.csv) for the wave calendar, scoring rules and variable names.

Run commands from the repository root. Check the release before adding data.

~~~sh
python -B scripts/check_files.py
~~~

The manifest lists every distributed script and documentation file. Git uses LF line endings for the distributed text files.

## Study inputs

For each cohort, place two separately authorised files in `data_raw`, replacing `COHORT` with the cohort abbreviation in capitals.

- `COHORT_cov_extract.csv` contains demographic, social, behavioural and clinical covariates.
- `COHORT_cf4_death.zip` contains `extract.csv` at its root, with living states, interview status and available mortality information.

These are prepared study extracts. Adapt local survey downloads to the stated field definitions and encodings before harmonisation. The cleaning script records SHA-256 digests in results/stage1_input_hashes.csv and checks them on later runs. Keep all study inputs, results, caches, logs and figures outside version control.

## Reproducibility settings

The statistical environment used Python 3.12.10, NumPy 2.3.2, pandas 3.0.5, SciPy 1.16.1 and R 4.5.1. R packages included lmtp 1.5.4, ife 0.2.5, SuperLearner 2.0-43, gam 1.22-8, ranger 0.18.0, mice 3.20.0, metafor 5.2-1, nnls 1.6, msm 1.9, future 1.83.0, progressr 1.2.0, data.table 1.17.8, withr 3.0.2 and jsonlite 2.0.0. The lmtp version matters because the estimators use internal functions.

Use C collation for factor ordering. Before starting R, set TMPDIR, TEMP and TMP to the same existing writable directory. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 and STAGE1_WORKERS to an integer from 1 to 8. Set ANALYSIS_PYTHON to the Python executable if needed. MSM_PYTHON can override it for the multi-state analysis.

The ten interval imputations use the integer base 0x0135296A plus offsets 0 to 9. The four multi-state simulations use the same base plus offsets 0 to 3 in the order HRS, SHARE, CHARLS and MHAS. The chronological sensitivity analysis uses the consecutive seeds 12345–12354, with wave-specific offsets for conditional draws. Splitting by person keeps repeated assessments together during cross-validation.

## Full workflow

Start in a fresh working copy. The estimation steps write intermediate model fits and may take substantial time and space. Keep the caches until the final checks are complete.

~~~sh
python -B scripts/01_clean_harmonize_5state.py
python -B scripts/aa_audit_checks.py
Rscript --vanilla scripts/02_run_lmtp_full.R
python -B scripts/prepare_reference_order.py --write
Rscript --vanilla scripts/nature_benchmarks.R
Rscript --vanilla scripts/verify_stage1_predictions.R
Rscript --vanilla scripts/route2_domain_reduction.R
python -B scripts/route2_missingness.py
Rscript --vanilla scripts/route2_temporal_and_channels.R
Rscript --vanilla scripts/03_run_multistate_life_expectancy.R
python -B scripts/route2_restricted_lifetable.py
Rscript --vanilla scripts/route2_final10_stats.R
python -B scripts/route2_rev2_checks.py
Rscript --vanilla scripts/route2_rev2_stats.R
Rscript --vanilla scripts/aa_person_wave_mi.R
python -B scripts/verify_analysis_outputs.py
Rscript --vanilla scripts/aa_figures.R
~~~

## Reading the outputs

- The baseline benchmark uses the first completed dataset. Its ordered outcome includes a transition from cognitive impairment alone to physical frailty alone. The domain-count endpoint excludes that transition because one domain remains impaired.
- In results_route2/route2_lmtp_meta.csv select primary, dual_step, rd and REML. The endpoint names are alive_robust and alive_domain_reduced. Multiply differences and confidence limits by 100 to obtain percentage points. Death counts as failure for both outcomes. The survivor sensitivity analysis censors deaths.
- In results_route2/route2_rev2_meta.csv, SA_age65_refit repeats the estimation among older people. SA6 in route2_final10_meta.csv retargets full-sample predictions. The hk_ fields use the modified Hartung–Knapp procedure.
- The restricted life tables start at age 65. Gains compare paired draws with neither channel. Time free of cognitive frailty includes robust health and single-domain impairment. Different measures can receive different meta-analytic weights.
- In results_age_and_ageing, aa_pw_mi_meta.csv compares chronological, interval-level and fold-isolated imputation. The consistency audit counts shared boundaries before and after chronological completion. The remaining audits cover contributor eligibility, SHARE follow-up selection and MHAS age changes.
- The artwork script saves six PDF and JPEG pairs in submission_age_and_ageing/figures. The layout measurements are separate from the artwork.

## Script manifest

| File under `scripts` | Purpose |
|---|---|
| `01_prepare_pilot_episodes.py` | Define cohort-specific wave, covariate and engagement rules. |
| `01_clean_harmonize_5state.py` | Check input hashes, harmonise records and build observed panels. |
| `02_run_lmtp_full.R` | Run the primary imputation, estimation and pooling stages. |
| `03_run_multistate_life_expectancy.R` | Fit four five-state models and pool hazards and life tables. |
| `stage1_impute.R` | Generate ten completed datasets and the baseline and panel files. |
| `stage1_tables.py` | Summarise observed baseline characteristics and missingness. |
| `stage1_tmle.R` | Fit person-disjoint cross-validated policy models. |
| `stage1_joint.R` | Estimate joint regime probabilities and paired contrasts. |
| `stage1_pool.R` | Pool repeated imputations and estimate between-cohort variation. |
| `stage1_estimates.R` | Standardise estimates and collect diagnostics and covariances. |
| `prepare_reference_order.py` | Reconstruct the input order for the logistic benchmark. |
| `nature_benchmarks.R` | Fit baseline logistic models and check calibration. |
| `msm_lifetable.py` | Integrate occupancy and simulate uncertainty using fitted parameters. |
| `route2_domain_reduction.R` | Estimate recovery by counting impaired domains. |
| `route2_missingness.py` | Count unavailable measurements in three populations. |
| `route2_temporal_and_channels.R` | Evaluate channel-specific policies and observed histories. |
| `route2_restricted_lifetable.py` | Integrate years lived in each state over finite horizons. |
| `route2_final10_stats.R` | Evaluate age restrictions, joint engagement and weight diagnostics. |
| `route2_rev2_checks.py` | Audit interview status, history, income and alternative data definitions. |
| `route2_rev2_stats.R` | Refit age-restricted, income, visit, missing outcome and imputation analyses. |
| `aa_person_wave_mi.R` | Complete each person’s history in time order and compare shared boundaries. |
| `aa_audit_checks.py` | Reconstruct contributor counts, SHARE visits and recorded MHAS ages. |
| `aa_figures.R` | Generate Figures 1–3 and S1–S3 as PDF and JPEG pairs. |
| `aa_clean_media.py` | Validate the JPEG profile and clean vector PDFs. |
| `route2_alz_figures.R` | Recreate the earlier sensitivity plots for comparison. |
| `route2_pdf_profile.py` | Apply the colour profile to those earlier plots. |
| `check_files.py` | Validate sizes and SHA-256 checksums against the manifest. |
| `verify_stage1_predictions.R` | Check held-out predictions against the fitted model caches. |
| `verify_route2_archive.py` | Check domain counts, paired effects and restricted life tables. |
| `verify_alz_estimates.py` | Check temporal, channel-specific and decomposition estimates. |
| `verify_rev2_stats.py` | Recompute sensitivity contrasts and uncertainty. |
| `verify_aa_stats.py` | Check chronological imputation, audits and the variable crosswalk. |
| `verify_analysis_outputs.py` | Run the full numerical audit on saved results. |
