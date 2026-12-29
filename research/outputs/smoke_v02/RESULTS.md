# Simulation results

Stage: smoke. Completed 40 / 40 replicates.

Pilot/smoke runs describe implementation behaviour, not confirmatory evidence. Wald coverage is naive after selection. All comparisons are scenario-specific; no pooled winner is declared.

Total replicate CPU wall durations: 3.5 seconds. Mean per replicate: 0.09 seconds.

Logged fit errors: 0. See fit_errors.csv and availability columns.

## Primary rule versus CV

| scenario | n_paired | risk_diff | lower | upper | beta_mse_diff |
| --- | --- | --- | --- | --- | --- |
| B01_ind | 2 | 0 | 0 | 0 | 0 |
| B02_latent_ex | 2 | 0 | 0 | 0 | 0 |
| B03_latent_ar1_null | 2 | 0 | 0 | 0 | 0 |
| B04_latent_ctar1 | 2 | -7.4317e-05 | -0.00021998 | 7.1344e-05 | 0.0025131 |
| G01_ind | 2 | 0 | 0 | 0 | 0 |
| G02_ex | 2 | 0.010283 | -0.0098714 | 0.030437 | 0.0044907 |
| G03_ar1 | 2 | 0 | 0 | 0 | 0 |
| G04_ex_weak | 2 | -0.00044563 | -0.0013191 | 0.0004278 | -0.0003399 |
| G05_ex_strong | 2 | -0.0031752 | -0.009597 | 0.0032466 | 0.0032707 |
| G06_small_null | 2 | 0 | 0 | 0 | 0 |
| G07_large | 2 | -0.0030454 | -0.0090143 | 0.0029235 | 0.0077888 |
| G08_long_ar1 | 2 | 0.0010569 | -0.0010146 | 0.0031283 | 0.0024234 |
| G09_irregular_ar1 | 2 | -0.0004338 | -0.0012841 | 0.00041645 | -0.0022037 |
| G10_irregular_ctar1 | 2 | -0.0010443 | -0.0030911 | 0.0010025 | -0.0040603 |
| G11_unbalanced_ctar1 | 2 | 0.0035214 | -0.0084507 | 0.015494 | -0.0046055 |
| G12_outside | 2 | -0.00036496 | -0.0010803 | 0.00035036 | -0.0035528 |
| G13_omit_nonlinear | 2 | 0.0012036 | -0.0036963 | 0.0061035 | 5.3496e-05 |
| G14_omit_time | 2 | 0.0010521 | -0.00101 | 0.0031141 | 0.0025346 |
| G15_heteroscedastic | 2 | 0 | 0 | 0 | 0 |
| G16_large_null | 2 | -0.00078557 | -0.0023253 | 0.00075415 | -0.00014662 |

## Coverage and prediction by primary methods

| scenario | method | successful | coverage | coverage_md | risk |
| --- | --- | --- | --- | --- | --- |
| B01_ind | CIC | 2 | 1 | 1 | 0.21628 |
| B01_ind | CV | 2 | 1 | 1 | 0.21628 |
| B01_ind | DT_1SE_CIC | 2 | 1 | 1 | 0.21628 |
| B02_latent_ex | CIC | 2 | 1 | 1 | 0.22131 |
| B02_latent_ex | CV | 2 | 1 | 1 | 0.22131 |
| B02_latent_ex | DT_1SE_CIC | 2 | 1 | 1 | 0.22131 |
| B03_latent_ar1_null | CIC | 2 | 1 | 1 | 0.21293 |
| B03_latent_ar1_null | CV | 2 | 1 | 1 | 0.21308 |
| B03_latent_ar1_null | DT_1SE_CIC | 2 | 1 | 1 | 0.21308 |
| B04_latent_ctar1 | CIC | 2 | 1 | 1 | 0.21867 |
| B04_latent_ctar1 | CV | 2 | 1 | 1 | 0.21874 |
| B04_latent_ctar1 | DT_1SE_CIC | 2 | 1 | 1 | 0.21867 |
| G01_ind | CIC | 2 | 1 | 1 | 1.0135 |
| G01_ind | CV | 2 | 1 | 1 | 1.0135 |
| G01_ind | DT_1SE_CIC | 2 | 1 | 1 | 1.0135 |
| G02_ex | CIC | 2 | 1 | 1 | 1.0674 |
| G02_ex | CV | 2 | 1 | 1 | 1.0571 |
| G02_ex | DT_1SE_CIC | 2 | 1 | 1 | 1.0674 |
| G03_ar1 | CIC | 2 | 1 | 1 | 1.0248 |
| G03_ar1 | CV | 2 | 1 | 1 | 1.0248 |
| G03_ar1 | DT_1SE_CIC | 2 | 1 | 1 | 1.0248 |
| G04_ex_weak | CIC | 2 | 1 | 1 | 1.0452 |
| G04_ex_weak | CV | 2 | 1 | 1 | 1.0456 |
| G04_ex_weak | DT_1SE_CIC | 2 | 1 | 1 | 1.0452 |
| G05_ex_strong | CIC | 2 | 1 | 1 | 1.0339 |
| G05_ex_strong | CV | 2 | 1 | 1 | 1.0371 |
| G05_ex_strong | DT_1SE_CIC | 2 | 1 | 1 | 1.0339 |
| G06_small_null | CIC | 2 | 1 | 1 | 1.0141 |
| G06_small_null | CV | 2 | 1 | 1 | 1.0141 |
| G06_small_null | DT_1SE_CIC | 2 | 1 | 1 | 1.0141 |
| G07_large | CIC | 2 | 0.5 | 0.5 | 1.023 |
| G07_large | CV | 2 | 0.5 | 0.5 | 1.026 |
| G07_large | DT_1SE_CIC | 2 | 0.5 | 0.5 | 1.023 |
| G08_long_ar1 | CIC | 2 | 1 | 1 | 1.0159 |
| G08_long_ar1 | CV | 2 | 1 | 1 | 1.0148 |
| G08_long_ar1 | DT_1SE_CIC | 2 | 1 | 1 | 1.0159 |
| G09_irregular_ar1 | CIC | 2 | 1 | 1 | 1.0292 |
| G09_irregular_ar1 | CV | 2 | 1 | 1 | 1.0296 |
| G09_irregular_ar1 | DT_1SE_CIC | 2 | 1 | 1 | 1.0292 |
| G10_irregular_ctar1 | CIC | 2 | 1 | 1 | 1.0095 |
| G10_irregular_ctar1 | CV | 2 | 1 | 1 | 1.0106 |
| G10_irregular_ctar1 | DT_1SE_CIC | 2 | 1 | 1 | 1.0095 |
| G11_unbalanced_ctar1 | CIC | 2 | 1 | 1 | 1.0359 |
| G11_unbalanced_ctar1 | CV | 2 | 1 | 1 | 1.0324 |
| G11_unbalanced_ctar1 | DT_1SE_CIC | 2 | 1 | 1 | 1.0359 |
| G12_outside | CIC | 2 | 1 | 1 | 1.0334 |
| G12_outside | CV | 2 | 1 | 1 | 1.0337 |
| G12_outside | DT_1SE_CIC | 2 | 1 | 1 | 1.0334 |
| G13_omit_nonlinear | CIC | 2 | 1 | 1 | 1.8993 |
| G13_omit_nonlinear | CV | 2 | 1 | 1 | 1.8981 |
| G13_omit_nonlinear | DT_1SE_CIC | 2 | 1 | 1 | 1.8993 |
| G14_omit_time | CIC | 2 | 1 | 1 | 1.0187 |
| G14_omit_time | CV | 2 | 1 | 1 | 1.019 |
| G14_omit_time | DT_1SE_CIC | 2 | 1 | 1 | 1.02 |
| G15_heteroscedastic | CIC | 2 | 0.5 | 0.5 | 1.2174 |
| G15_heteroscedastic | CV | 2 | 0.5 | 0.5 | 1.2174 |
| G15_heteroscedastic | DT_1SE_CIC | 2 | 0.5 | 0.5 | 1.2174 |
| G16_large_null | CIC | 2 | 1 | 1 | 1.0128 |
| G16_large_null | CV | 2 | 1 | 1 | 1.0136 |
| G16_large_null | DT_1SE_CIC | 2 | 1 | 1 | 1.0128 |

## Interpretation limits

The approximate paired-SE rule is not a noninferiority test. Correctly specified binary marginal means are generated with latent Gaussian dependence; observed correlation recovery is not scored. Finite-test oracle regret is relative to successfully fitted candidates and is not a population oracle guarantee.