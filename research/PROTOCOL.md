# Tolerance based working correlation selection in GEE

Version 0.2, 2026-10-07. Initial design recorded on 2026-09-14; solver amendment below was chosen after pilot diagnosis, before the formal simulation. No claim of a new method's superiority or novelty is made before validation. Original project files are retained as historical evidence.

## Research question

Can selecting the smallest CIC among structures with acceptably small cross-validated prediction loss improve regression estimation without materially worsening new-subject prediction? Evaluate the entire selection procedure, including its reported confidence intervals, against fixed structures and established selectors.

Primary target: the population coefficient of a randomized, subject-level binary exposure. Primary prediction target: the marginal mean for an independent new subject, with covariates available. Neither subject-specific prediction conditional on earlier outcomes nor causal interpretation of observational FEV1 coefficients is assumed.

## Decisions fixed before new results

- Core candidates: IND, EX, discrete AR1, continuous-time AR1 (CTAR1). On an equally spaced unit grid AR1 and CTAR1 are the same family, so CTAR1 is removed there. UN is an explicit supplementary candidate, indexed by planned visit slot, not rounded calendar time.
- Core selectors: QIC, CIC, CIC_MD (Mancl–DeRouen covariance substitution), published covariance-weighted PRESS/GPC, repeated subject-fold CV, genuine cluster-bootstrap OOB loss. PRESS/GPC is not ordinary unweighted prediction MSE.
- New rule, primary: DT_1SE_CIC. Retain candidates within one approximate paired cluster-loss SE of the CV winner, then minimize CIC. This is a heuristic tolerance rule, NOT a noninferiority confidence guarantee. Different training folds overlap; the cluster-loss SE is approximate.
- Prespecified sensitivities: 0.5 and 2 paired SE; CIC_MD as the secondary objective; a conventional unpaired one-SE rule; fixed relative tolerance of 1%; and a stricter upper-bound rule using a simultaneous Bonferroni normal approximation and a 1% relative margin. The last also remains exploratory because CV dependence and winner selection are not resolved by a normal approximation.
- Keep all tolerance results. Do not choose the tolerance using the independent simulation test set or application outer folds.
- Candidate tie order: IND, EX, AR1, CTAR1, UN. Deterministic exact/numerical ties only; correlation complexity and scientific appropriateness still matter.
- Shared resampling indices/folds across every candidate. Each cluster has equal loss weight, irrespective of its number of observations. Repeated CV losses are first averaged within subject, not treated as independent repeated observations.
- Prediction evaluation in simulations: independently generated test clusters; exact conditional mean squared error plus irreducible variance avoids unnecessary response-noise variation. A finite-test oracle is labelled as such. Its risk minimum has selection optimism.
- Application: outer subject-fold CV evaluates the entire selector; inner folds select correlations. Full-data coefficients are descriptive, post-selection intervals are naive intervals, not adjusted guarantees.

## Main scenarios

20 explicitly specified scenarios: Gaussian correct-mean IND/EX/AR1; weak and strong dependence; small and larger sample; longer follow-up; irregular discrete AR1 versus CTAR1; unbalanced observation counts; a nonstationary covariance outside the core candidate set; omitted nonlinear or time mean terms; heteroscedasticity; and four binary marginal-logistic Gaussian-copula scenarios. Include both null and nonzero exposure effects for type-I error versus power.

Binary Gaussian-copula correlation is LATENT correlation, not generally the observed Pearson correlation. Correct latent AR1/EX cannot be scored as exact observed working-correlation recovery. The marginal logistic mean is preserved by inverse-normal probability thresholds. Gaussian random-intercept and logistic random-intercept models do not share the same marginal-mean properties.

Omitted nonlinear/time terms are independent of randomized exposure, but may interact with covariance weighting. We still assess exposure error against its structural contrast; no claim that all omitted-model coefficients have a common pseudo-true target. Legacy lagged DGMs are not classified automatically as generic marginal-mean misspecification.

Missingness is limited to outcome-independent observation schedules in this version. MAR outcome-dependent dropout requires an explicit weighted-GEE analysis and is not silently treated as covered by ordinary GEE robustness.

## Simulation sizes and gates

- Smoke: tiny deterministic runs to test the pipeline.
- Pilot: 30 replicates per scenario, 5 subject folds, 2 repetitions, 20 bootstrap samples, 1000 independent test subjects. Pilot percentages are NOT publication estimates.
- Confirmatory: 1000 replicates per scenario, 5 subject folds, 5 repetitions, 100 bootstrap samples, 5000 test subjects. Stable seeds independent of worker count; per-replicate checkpoints; freeze source and configuration hashes. Full runs only follow correctness and timing checks.
- At a true 5% rejection rate, 1000 replicates give MCSE about 0.0069, not exact size determination. Increase repetitions if required by the prespecified precision objective.

Metrics: bias, empirical SD, RMSE, average robust/MD/model SE, SE-to-empirical-SD ratio, naive 95% coverage, null rejection or power, held-out subject risk, conditional-mean risk, risk differences relative to CV, finite-test oracle regret, selection frequencies, numerical boundary rate, and fit/selection failure rates. Failed selections stay in denominators; conditional performance and availability are both reported. Paired method differences use the same successful replicate intersection.

## Solver amendment after pilot diagnosis

The three paired pilots each completed 20 scenarios x 30 replicates: 1,950 full-data candidate fits, 19,500 CV fits, and 39,000 OOB fits. Legacy joint GEE had 19 OOB failures; safeguarded joint GEE had 18; uniform two-stage GEE had none. Full-data and CV fitting had no failures in these pilots, and all 13 selectors were available in all 600 replicates. These are numerical-validation results, not evidence of statistical superiority. Detailed evidence is in `outputs/solver_diagnosis_v01/SOLVER_REPORT.md`.

Primary formal analysis uses `--solver safeguarded`, explicitly overriding the runner's backward-compatible `legacy` default. It retains the original estimating targets and uses this fixed order for correlated structures:

1. Ordinary joint updates, up to 100 iterations. CTAR1 minimizes the same residual-product least-squares target after removing its constant term, using a log-correlation multi-interval search with zero explicitly included. This numerical search is not a proof of a global optimum.
2. On failure, restart at the independence estimate with quarter-step damping, up to 300 iterations.
3. On failure, profile correlation and scale, minimize the squared coefficient-step residual from the independence estimate with `max_nfev=200` (excluding extra numerical-Jacobian evaluations), then recheck with up to 30 joint iterations.
4. For these safeguarded correlated fits, accept only if the final `max(abs(B^{-1}U)) <= 2e-7`. Independence and explicit fixed-correlation branches, including two-stage fits, retain the internal final ceiling of `1e-5`, with iteration tolerance `2e-7`. Optimizer termination alone is not convergence of the estimating equations.

All three pilots' full-data fits had final coefficient-step residual below 3.04e-8. Successful CV/OOB residuals and their fallback-method counts are not individually saved in this version; the full-data maximum does not establish a bound for every resampling fit. Their fitting routines still enforce the applicable acceptance check. This is a logging limitation to disclose, not permission to treat optimizer success as an equation root.

Do not add new starts, change correlation bounds, or replace failed datasets after examining formal estimates, test-set risks or significance. One failed binary EX case did converge from a zero start in a separate diagnostic, while the chosen independence-start sequence did not. Remaining failures mean the prespecified algorithm did not obtain an acceptable root, not that no root exists.

Use two-stage GEE as a separate, paired, full-pipeline sensitivity analysis (`--solver two_stage`): estimate correlation from the independence fit, then fix it while fitting the mean, for all full-data, CV and OOB fits. Never use it only to replace joint-GEE failures. In misspecified-mean scenarios, nuisance-estimation effects on the variance and the estimand remain an interpretation limitation.

Within each strategy, OOB scores use only bootstrap draws successful for all candidate structures; require at least 80% of nonempty-OOB draws (and at least two). Record both fit failures and common-draw retention. The minimum retention was 17/20 for legacy and safeguarded pilots and 20/20 for two-stage. Common draws make candidate comparisons matched within a strategy, but condition on joint fitting success; they are not an unbiased-risk guarantee and need not match across strategies. CV candidates with any missing held-out prediction are unavailable to CV-based selectors.

Formal main and sensitivity runs share base seed `20261007`, distinct from pilot seed `20260914`; local smoke uses `20261008`. Freeze source, dependencies and configuration. Use distinct output directories and preserve failed-fit records. The formal simulation was not started during this diagnostic phase; it will be run locally from the supplied package.

## Real application

Local `dat/FEV1.txt` identifies the Six Cities Study Topeka sample of 300 girls. `legacy/Code/fev1.csv` contains ID, height, age, baseline height/age, and log FEV1. Audit and hash these files before analysis. This is distinct from the LHS-inspired synthetic smoking dataset.

Prespecified descriptive model: log FEV1 as a function of centered baseline age, elapsed age, elapsed-age squared, baseline height, and height change. Height is scaled per 0.1 m. Primary reported coefficient is height change, conditional on the other variables. The model separates within-subject growth from baseline differences. Available covariates do not support a smoking-effect analysis. No imputation or data-dependent formula selection. Publication-use permissions/source citation remain to be documented.

## Formula and literature anchors

CIC is attributed to Hin and Wang, not Carey and Wang. QIC uses a common independence-fit dispersion and information reference across candidates, documented explicitly because implementations differ.

Gosho et al. (2011), equations 7 and 11: substitute the Mancl–DeRouen sandwich covariance in the CIC trace. https://doi.org/10.5691/jjb.32.1

Inan, Latif and Preisser, PRESS/GPC equation 2: use cluster residuals adjusted by inverse (I-H), weighted by fitted inverse working covariance. https://arxiv.org/abs/1803.06383 ; published https://doi.org/10.1080/02664763.2018.1508560

Westgate and Burchett: correlation-parameter estimation can inflate variance and motivates explicit penalties; MD correction alone is not the Westgate inflation correction. https://pmc.ncbi.nlm.nih.gov/articles/PMC6433418/

Pan and Connett (2002): https://www3.stat.sinica.edu.tw/statistica/j12n2/j12n26/j12n26.htm

## Publication limitations to resolve

Independent replication against established software; parameter-boundary sensitivity; approximate SE and selection effects; formal novelty review; practical meaning of tolerance; real-data reuse provenance; and confirmatory Monte Carlo precision. No statement that dual reporting alone establishes novelty or guarantees journal acceptance.
