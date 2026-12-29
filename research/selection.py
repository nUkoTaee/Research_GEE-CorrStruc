"""Paired cluster validation and prespecified tolerance selectors."""
import numpy as np
from scipy.stats import norm
from gee_engine import fit_gee, criteria, cluster_losses, FitError

ORDER = ["IND", "EX", "AR1", "CTAR1", "UN"]
FAILURES = (FitError, np.linalg.LinAlgError, FloatingPointError, ValueError)


def make_folds(n, k, repeats, seed):
    if not 2 <= k < n:
        raise ValueError("fold count must be between 2 and n-1")
    rng = np.random.default_rng(seed)
    return np.stack([rng.permutation(np.arange(n) % k) for _ in range(repeats)])


def bootstrap_indices(n, b, seed):
    return np.random.default_rng(seed).integers(0,n,(b,n))


def validation(data, structures, folds, samples, solver="legacy"):
    cv = np.full((len(folds),data.n,len(structures)),np.nan)
    oob = np.full((len(samples),len(structures)),np.nan)
    logs = []
    for rep, allocation in enumerate(folds):
        for fold in np.unique(allocation):
            train = data.subset(np.flatnonzero(allocation != fold))
            idx = np.flatnonzero(allocation == fold)
            test = data.subset(idx)
            for j,s in enumerate(structures):
                try:
                    fit = fit_gee(train,s,diagnostics=False,solver=solver)
                    cv[rep,idx,j] = cluster_losses(test,fit.beta)
                except FAILURES as e:
                    logs.append(dict(stage="cv",rep=rep,fold=int(fold),structure=s,error=str(e)))
    usable_boot = []
    for b, indices in enumerate(samples):
        held = np.setdiff1d(np.arange(data.n), np.unique(indices))
        if not len(held):
            continue
        usable_boot.append(b)
        train, test = data.subset(indices), data.subset(held)
        for j,s in enumerate(structures):
            try:
                fit = fit_gee(train,s,diagnostics=False,solver=solver)
                oob[b,j] = cluster_losses(test,fit.beta).mean()
            except FAILURES as e:
                logs.append(dict(stage="oob",rep=b,structure=s,error=str(e)))
    # A candidate with any missing CV predictions is unavailable to CV selectors.
    cv_cluster = cv.mean(axis=0)
    # Use common successful bootstrap resamples across all candidates for fairness.
    common = np.isfinite(oob).all(axis=1)
    minimum = max(2, int(np.ceil(.8*len(usable_boot))))
    oob_mean = oob[common].mean(axis=0) if common.sum() >= minimum else np.full(len(structures),np.nan)
    return cv_cluster, oob_mean, logs, dict(oob_common=int(common.sum()),oob_usable=len(usable_boot),
                                            cv_missing=int(np.isnan(cv).sum()))


def choose(values, structures, valid=None):
    values = np.array(values,float)
    ok = np.isfinite(values)
    if valid is not None:
        ok &= valid
    if not ok.any():
        return None
    best = np.min(values[ok])
    tied = np.flatnonzero(ok & np.isclose(values,best,rtol=1e-10,atol=1e-12))
    return min(tied,key=lambda j:ORDER.index(structures[j]))


def tolerance_select(cv_losses, cic, structures, multiplier=1., mode="paired", relative=.01):
    n, k = cv_losses.shape
    risk = cv_losses.mean(axis=0)
    valid = np.isfinite(cv_losses).all(axis=0) & np.isfinite(cic)
    j = choose(risk, structures, valid)
    if j is None:
        return None, dict(eligible=[],reference=None)
    diffs = cv_losses-cv_losses[:,j,None]
    gap = diffs.mean(axis=0)
    se = diffs.std(axis=0,ddof=1)/np.sqrt(n)
    if mode == "paired":
        eligible = gap <= multiplier*se + 1e-12
    elif mode == "classic":
        eligible = gap <= multiplier*cv_losses[:,j].std(ddof=1)/np.sqrt(n)+1e-12
    elif mode == "relative":
        eligible = gap <= relative*risk[j]+1e-12
    elif mode == "upper":
        z = norm.ppf(1-.05/max(k-1,1))
        eligible = gap+z*se <= relative*risk[j]+1e-12
    else:
        raise ValueError(mode)
    eligible &= valid
    eligible[j] = True
    win = choose(cic,structures,eligible)
    return win, dict(eligible=[structures[i] for i in np.flatnonzero(eligible)],reference=structures[j],
                     gaps=gap.tolist(),paired_se=se.tolist())


def analyse(data, structures, config, seed):
    fits, criterion, errors = {}, {}, []
    solver=config.get("solver","legacy")
    try:
        reference = fit_gee(data,"IND",solver=solver)
    except FAILURES as e:
        return dict(fits={},criteria={},selections={},errors=[dict(stage="reference",error=str(e))],
                    cv_cluster=None,validation={})
    for s in structures:
        try:
            f = reference if s == "IND" else fit_gee(data,s,solver=solver)
            fits[s] = f
            criterion[s] = criteria(data,f,reference)
        except FAILURES as e:
            errors.append(dict(stage="full",structure=s,error=str(e)))
    folds = make_folds(data.n,config["folds"],config["cv_repeats"],seed+1)
    samples = bootstrap_indices(data.n,config["bootstrap"],seed+2)
    cv, oob, failures, validation_info = validation(data,structures,folds,samples,solver)
    errors.extend(failures)
    selections = {}
    for method in ("QIC","CIC","CIC_MD","PRESS","CV","OOB"):
        vals = (cv.mean(axis=0) if method == "CV" else oob if method == "OOB" else
                np.array([criterion.get(s,{}).get(method,np.nan) for s in structures]))
        win = choose(vals,structures,np.array([s in fits for s in structures]))
        selections[method] = dict(structure=None if win is None else structures[win])
    cic = np.array([criterion.get(s,{}).get("CIC",np.nan) for s in structures])
    for name,mult,mode,criterion_name in [
        ("DT_0.5SE_CIC",.5,"paired","CIC"), ("DT_1SE_CIC",1.,"paired","CIC"),
        ("DT_2SE_CIC",2.,"paired","CIC"), ("DT_1SE_CIC_MD",1.,"paired","CIC_MD"),
        ("DT_classic1SE_CIC",1.,"classic","CIC"),
        ("DT_rel1pct_CIC",1.,"relative","CIC"), ("DT_upper1pct_CIC",1.,"upper","CIC")]:
        sec = np.array([criterion.get(s,{}).get(criterion_name,np.nan) for s in structures])
        win, info = tolerance_select(cv,sec,structures,mult,mode)
        selections[name] = dict(structure=None if win is None else structures[win],**info)
    for j,s in enumerate(structures):
        if s in criterion:
            criterion[s]["CV"] = float(cv[:,j].mean())
            criterion[s]["OOB"] = float(oob[j])
    return dict(fits=fits,criteria=criterion,selections=selections,errors=errors,
                cv_cluster=cv,validation=validation_info)
