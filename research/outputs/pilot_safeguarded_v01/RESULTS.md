# Simulation results

Stage: pilot. Completed 600 / 600 replicates.

Pilot/smoke runs describe implementation behaviour, not confirmatory evidence. Wald coverage is naive after selection. All comparisons are scenario-specific; no pooled winner is declared.

Total replicate CPU wall durations: 197.6 seconds. Mean per replicate: 0.33 seconds.

Logged fit errors: 18. See fit_errors.csv and availability columns.

## Primary rule versus CV

| scenario | n_paired | risk_diff | lower | upper | beta_mse_diff |
| --- | --- | --- | --- | --- | --- |
| B01_ind | 30 | 7.7537e-05 | -3.0764e-05 | 0.00018584 | 0.00025611 |
| B02_latent_ex | 30 | 9.0178e-07 | -0.0001991 | 0.00020091 | -0.016475 |
| B03_latent_ar1_null | 30 | 4.0395e-05 | -9.376e-05 | 0.00017455 | -0.004409 |
| B04_latent_ctar1 | 30 | 5.3843e-06 | -0.00023537 | 0.00024614 | 0.0060134 |
| G01_ind | 30 | 2.2194e-05 | -0.00029238 | 0.00033677 | -7.3818e-05 |
| G02_ex | 30 | -0.00071444 | -0.0023924 | 0.00096349 | 0.0014328 |
| G03_ar1 | 30 | 6.1874e-05 | -0.00046023 | 0.00058398 | 0.00084032 |
| G04_ex_weak | 30 | -0.0001745 | -0.00037551 | 2.6504e-05 | -0.0001402 |
| G05_ex_strong | 30 | -0.0053353 | -0.010083 | -0.00058738 | -0.00078814 |
| G06_small_null | 30 | -0.0026351 | -0.0051501 | -0.00012011 | 0.00031307 |
| G07_large | 30 | -0.00059571 | -0.0012717 | 8.0264e-05 | 0.00070513 |
| G08_long_ar1 | 30 | -0.000934 | -0.0019594 | 9.1365e-05 | -0.00043086 |
| G09_irregular_ar1 | 30 | -0.00070922 | -0.0018911 | 0.00047261 | -0.00037703 |
| G10_irregular_ctar1 | 30 | -0.00049025 | -0.0021385 | 0.0011581 | -0.001168 |
| G11_unbalanced_ctar1 | 30 | -0.00082912 | -0.0034309 | 0.0017727 | 0.00085311 |
| G12_outside | 30 | -1.6614e-05 | -0.0013415 | 0.0013082 | 0.0016165 |
| G13_omit_nonlinear | 30 | -0.0020877 | -0.0048245 | 0.00064908 | -0.00096168 |
| G14_omit_time | 30 | -0.0010715 | -0.0024563 | 0.00031325 | -0.00081598 |
| G15_heteroscedastic | 30 | -0.0019765 | -0.0035798 | -0.00037315 | -0.0018253 |
| G16_large_null | 30 | -0.0010464 | -0.0027 | 0.00060725 | 0.00080759 |

## Coverage and prediction by primary methods

| scenario | method | successful | coverage | coverage_md | risk |
| --- | --- | --- | --- | --- | --- |
| B01_ind | CIC | 30 | 0.93333 | 0.93333 | 0.22 |
| B01_ind | CV | 30 | 0.93333 | 0.93333 | 0.21992 |
| B01_ind | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 0.22 |
| B02_latent_ex | CIC | 30 | 0.96667 | 0.96667 | 0.22196 |
| B02_latent_ex | CV | 30 | 0.93333 | 0.96667 | 0.22197 |
| B02_latent_ex | DT_1SE_CIC | 30 | 0.93333 | 0.96667 | 0.22197 |
| B03_latent_ar1_null | CIC | 30 | 1 | 1 | 0.2145 |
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
| G06_small_null | CIC | 30 | 0.93333 | 0.93333 | 1.0531 |
| G06_small_null | CV | 30 | 0.93333 | 0.93333 | 1.0557 |
| G06_small_null | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 1.0531 |
| G07_large | CIC | 30 | 0.9 | 0.9 | 1.009 |
| G07_large | CV | 30 | 0.9 | 0.9 | 1.0096 |
| G07_large | DT_1SE_CIC | 30 | 0.9 | 0.9 | 1.009 |
| G08_long_ar1 | CIC | 30 | 1 | 1 | 1.0155 |
| G08_long_ar1 | CV | 30 | 1 | 1 | 1.0164 |
| G08_long_ar1 | DT_1SE_CIC | 30 | 1 | 1 | 1.0155 |
| G09_irregular_ar1 | CIC | 30 | 0.86667 | 0.86667 | 1.0369 |
| G09_irregular_ar1 | CV | 30 | 0.86667 | 0.86667 | 1.0377 |
| G09_irregular_ar1 | DT_1SE_CIC | 30 | 0.86667 | 0.86667 | 1.0369 |
| G10_irregular_ctar1 | CIC | 30 | 0.96667 | 0.96667 | 1.0197 |
| G10_irregular_ctar1 | CV | 30 | 0.96667 | 0.96667 | 1.0203 |
| G10_irregular_ctar1 | DT_1SE_CIC | 30 | 0.96667 | 0.96667 | 1.0198 |
| G11_unbalanced_ctar1 | CIC | 30 | 1 | 1 | 1.026 |
| G11_unbalanced_ctar1 | CV | 30 | 1 | 1 | 1.0269 |
| G11_unbalanced_ctar1 | DT_1SE_CIC | 30 | 1 | 1 | 1.0261 |
| G12_outside | CIC | 30 | 0.93333 | 0.93333 | 1.0287 |
| G12_outside | CV | 30 | 0.93333 | 0.93333 | 1.0286 |
| G12_outside | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 1.0286 |
| G13_omit_nonlinear | CIC | 30 | 0.93333 | 0.96667 | 1.7998 |
| G13_omit_nonlinear | CV | 30 | 0.9 | 0.96667 | 1.8018 |
| G13_omit_nonlinear | DT_1SE_CIC | 30 | 0.93333 | 0.96667 | 1.7998 |
| G14_omit_time | CIC | 30 | 1 | 1 | 1.0291 |
| G14_omit_time | CV | 30 | 1 | 1 | 1.0302 |
| G14_omit_time | DT_1SE_CIC | 30 | 1 | 1 | 1.0291 |
| G15_heteroscedastic | CIC | 30 | 0.93333 | 0.93333 | 1.2235 |
| G15_heteroscedastic | CV | 30 | 0.9 | 0.93333 | 1.2255 |
| G15_heteroscedastic | DT_1SE_CIC | 30 | 0.93333 | 0.93333 | 1.2235 |
| G16_large_null | CIC | 30 | 0.96667 | 1 | 1.0144 |
| G16_large_null | CV | 30 | 0.96667 | 1 | 1.0154 |
| G16_large_null | DT_1SE_CIC | 30 | 0.96667 | 1 | 1.0144 |

## Interpretation limits

The approximate paired-SE rule is not a noninferiority test. Correctly specified binary marginal means are generated with latent Gaussian dependence; observed correlation recovery is not scored. Finite-test oracle regret is relative to successfully fitted candidates and is not a population oracle guarantee.