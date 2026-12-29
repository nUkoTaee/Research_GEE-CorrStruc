# Simulation results

Stage: pilot. Completed 600 / 600 replicates.

Pilot/smoke runs describe implementation behaviour, not confirmatory evidence. Wald coverage is naive after selection. All comparisons are scenario-specific; no pooled winner is declared.

Total replicate CPU wall durations: 131.1 seconds. Mean per replicate: 0.22 seconds.

Logged fit errors: 0. See fit_errors.csv and availability columns.

## Primary rule versus CV

| scenario | n_paired | risk_diff | lower | upper | beta_mse_diff |
| --- | --- | --- | --- | --- | --- |
| B01_ind | 30 | 7.3178e-05 | -2.706e-05 | 0.00017342 | 0.00028204 |
| B02_latent_ex | 30 | 4.3326e-05 | -0.00018475 | 0.0002714 | -0.015474 |
| B03_latent_ar1_null | 30 | 3.7822e-05 | -8.8206e-05 | 0.00016385 | -0.0045204 |
| B04_latent_ctar1 | 30 | -4.3038e-07 | -0.00023107 | 0.00023021 | 0.0057542 |
| G01_ind | 30 | 2.2386e-05 | -0.00027943 | 0.0003242 | -7.3343e-05 |
| G02_ex | 30 | -0.00072951 | -0.0023865 | 0.00092747 | 0.0014234 |
| G03_ar1 | 30 | 6.0931e-05 | -0.00045292 | 0.00057478 | 0.00082689 |
| G04_ex_weak | 30 | -0.00016844 | -0.00036373 | 2.6854e-05 | -0.00013819 |
| G05_ex_strong | 30 | -0.0053129 | -0.010014 | -0.0006114 | -0.00080818 |
| G06_small_null | 30 | -0.002578 | -0.005031 | -0.00012507 | 0.0003122 |
| G07_large | 30 | -0.00059354 | -0.0012665 | 7.9432e-05 | 0.00069725 |
| G08_long_ar1 | 30 | -0.00092367 | -0.0019373 | 8.9946e-05 | -0.00042024 |
| G09_irregular_ar1 | 30 | -0.00072308 | -0.0018968 | 0.00045065 | -0.00038069 |
| G10_irregular_ctar1 | 30 | -0.00049566 | -0.0021033 | 0.001112 | -0.0011704 |
| G11_unbalanced_ctar1 | 30 | -0.0009631 | -0.003561 | 0.0016348 | 0.00086751 |
| G12_outside | 30 | 6.2997e-05 | -0.0012766 | 0.0014026 | 0.0015318 |
| G13_omit_nonlinear | 30 | -0.0021125 | -0.0047881 | 0.00056305 | -0.0010539 |
| G14_omit_time | 30 | -0.0010623 | -0.0024177 | 0.00029312 | -0.00079872 |
| G15_heteroscedastic | 30 | -0.001925 | -0.0034745 | -0.00037539 | -0.0017785 |
| G16_large_null | 30 | -0.0010613 | -0.0026982 | 0.00057566 | 0.00065629 |

## Coverage and prediction by primary methods

| scenario | method | successful | coverage | coverage_md | risk |
| --- | --- | --- | --- | --- | --- |
| B01_ind | CIC | 30 | 0.93333 | 0.93333 | 0.21999 |
| B01_ind | CV | 30 | 0.93333 | 0.93333 | 0.21992 |
| B01_ind | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 0.21999 |
| B02_latent_ex | CIC | 30 | 0.96667 | 0.96667 | 0.22196 |
| B02_latent_ex | CV | 30 | 0.93333 | 0.96667 | 0.22192 |
| B02_latent_ex | DT_1SE_CIC | 30 | 0.93333 | 0.96667 | 0.22197 |
| B03_latent_ar1_null | CIC | 30 | 1 | 1 | 0.21449 |
| B03_latent_ar1_null | CV | 30 | 1 | 1 | 0.21447 |
| B03_latent_ar1_null | DT_1SE_CIC | 30 | 1 | 1 | 0.21451 |
| B04_latent_ctar1 | CIC | 30 | 1 | 1 | 0.21956 |
| B04_latent_ctar1 | CV | 30 | 1 | 1 | 0.21958 |
| B04_latent_ctar1 | DT_1SE_CIC | 30 | 1 | 1 | 0.21958 |
| G01_ind | CIC | 30 | 0.86667 | 0.9 | 1.0186 |
| G01_ind | CV | 30 | 0.86667 | 0.9 | 1.0186 |
| G01_ind | DT_1SE_CIC | 30 | 0.86667 | 0.9 | 1.0186 |
| G02_ex | CIC | 30 | 0.96667 | 0.96667 | 1.0271 |
| G02_ex | CV | 30 | 0.96667 | 0.96667 | 1.0278 |
| G02_ex | DT_1SE_CIC | 30 | 0.96667 | 0.96667 | 1.0271 |
| G03_ar1 | CIC | 30 | 0.93333 | 1 | 1.0254 |
| G03_ar1 | CV | 30 | 0.93333 | 1 | 1.0253 |
| G03_ar1 | DT_1SE_CIC | 30 | 0.93333 | 1 | 1.0254 |
| G04_ex_weak | CIC | 30 | 0.96667 | 0.96667 | 1.0175 |
| G04_ex_weak | CV | 30 | 0.96667 | 0.96667 | 1.0177 |
| G04_ex_weak | DT_1SE_CIC | 30 | 0.96667 | 0.96667 | 1.0175 |
| G05_ex_strong | CIC | 30 | 0.96667 | 0.96667 | 1.0349 |
| G05_ex_strong | CV | 30 | 0.96667 | 0.96667 | 1.0405 |
| G05_ex_strong | DT_1SE_CIC | 30 | 0.96667 | 0.96667 | 1.0352 |
| G06_small_null | CIC | 30 | 0.93333 | 0.93333 | 1.0532 |
| G06_small_null | CV | 30 | 0.93333 | 0.93333 | 1.0558 |
| G06_small_null | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 1.0532 |
| G07_large | CIC | 30 | 0.9 | 0.9 | 1.009 |
| G07_large | CV | 30 | 0.9 | 0.9 | 1.0096 |
| G07_large | DT_1SE_CIC | 30 | 0.9 | 0.9 | 1.009 |
| G08_long_ar1 | CIC | 30 | 1 | 1 | 1.0155 |
| G08_long_ar1 | CV | 30 | 1 | 1 | 1.0164 |
| G08_long_ar1 | DT_1SE_CIC | 30 | 1 | 1 | 1.0155 |
| G09_irregular_ar1 | CIC | 30 | 0.86667 | 0.86667 | 1.0369 |
| G09_irregular_ar1 | CV | 30 | 0.86667 | 0.86667 | 1.0376 |
| G09_irregular_ar1 | DT_1SE_CIC | 30 | 0.86667 | 0.86667 | 1.0369 |
| G10_irregular_ctar1 | CIC | 30 | 0.96667 | 0.96667 | 1.0197 |
| G10_irregular_ctar1 | CV | 30 | 0.96667 | 0.96667 | 1.0203 |
| G10_irregular_ctar1 | DT_1SE_CIC | 30 | 0.96667 | 0.96667 | 1.0198 |
| G11_unbalanced_ctar1 | CIC | 30 | 1 | 1 | 1.0258 |
| G11_unbalanced_ctar1 | CV | 30 | 1 | 1 | 1.0269 |
| G11_unbalanced_ctar1 | DT_1SE_CIC | 30 | 1 | 1 | 1.026 |
| G12_outside | CIC | 30 | 0.93333 | 0.93333 | 1.0287 |
| G12_outside | CV | 30 | 0.93333 | 0.93333 | 1.0286 |
| G12_outside | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 1.0287 |
| G13_omit_nonlinear | CIC | 30 | 0.93333 | 0.96667 | 1.7997 |
| G13_omit_nonlinear | CV | 30 | 0.9 | 0.96667 | 1.8018 |
| G13_omit_nonlinear | DT_1SE_CIC | 30 | 0.93333 | 0.96667 | 1.7997 |
| G14_omit_time | CIC | 30 | 1 | 1 | 1.0291 |
| G14_omit_time | CV | 30 | 1 | 1 | 1.0302 |
| G14_omit_time | DT_1SE_CIC | 30 | 1 | 1 | 1.0291 |
| G15_heteroscedastic | CIC | 30 | 0.93333 | 0.93333 | 1.2236 |
| G15_heteroscedastic | CV | 30 | 0.9 | 0.93333 | 1.2255 |
| G15_heteroscedastic | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 1.2236 |
| G16_large_null | CIC | 30 | 0.96667 | 1 | 1.0144 |
| G16_large_null | CV | 30 | 0.96667 | 1 | 1.0155 |
| G16_large_null | DT_1SE_CIC | 30 | 0.96667 | 1 | 1.0144 |

## Interpretation limits

The approximate paired-SE rule is not a noninferiority test. Correctly specified binary marginal means are generated with latent Gaussian dependence; observed correlation recovery is not scored. Finite-test oracle regret is relative to successfully fitted candidates and is not a population oracle guarantee.