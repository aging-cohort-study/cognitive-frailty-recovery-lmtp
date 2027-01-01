"""Age-standardized life tables from fitted cohort-specific msm intensities.

Projection has unit-year steps with the generator held fixed over each year.
Integrate state occupancy within each step by scaling and squaring the
exponential and its time integral. The state-vector convention is a row.
"""
from pathlib import Path
import os
for option in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[option] = "1"
import numpy as np
import pandas as pd
from scipy.linalg import expm
from itertools import product

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
MODELS = RESULTS / "msm_models"
COHORTS = ("HRS", "SHARE", "CHARLS", "MHAS")
AGES = (50, 60, 65, 70, 80)
STARTS = ("population", "impaired", "CF")
REGIMES = ("neither", "social_only", "digital_only", "both")
MEASURES = ("TLE", "CFFLE", "RHLE", "CFFLE_pct")
B = 500
SEED = 0x0135296A
PROFILES = tuple(product(range(2), range(3)))
NAMES = ["log_rate", "age10", "female", "education", *REGIMES[1:]]


def step(T):
    """Return exp(T) and the integral of exp(sT), 0<=s<=1 for 4 living states.

    T is the transient block of Q. The fifth column of exp(Q) is the
    complement to one of the corresponding exp(T) row sums. Neither inverse
    matrices nor instantaneous death hazards are substituted for probabilities.
    """
    norm = np.max(np.abs(T).sum(axis=-1), axis=-1)
    scale = np.maximum(0, np.ceil(np.log2(2 * norm))).astype(int)
    assert scale.max() < 40
    h = np.ldexp(np.ones_like(norm), -scale)
    Z = T * h[..., None, None]
    eye = np.eye(4)
    # Horner series for integral_0^1 exp(Z*t) dt. The scaled matrix norm
    # is <= 1/2, so the tail after power 15 is below machine precision.
    A = eye
    for j in range(16, 1, -1):
        A = eye + (Z @ A) / j
    P = eye + Z @ A
    A *= h[..., None, None]
    for j in range(scale.max()):
        ix = scale > j
        x, a = P[ix], A[ix]
        A[ix] = a + x @ a
        P[ix] = x @ x
    return P, A


def mix(d):
    """Empirical joint state, sex and educational distribution at the target age."""
    weights = np.zeros((len(AGES), len(STARTS), len(PROFILES), 4))
    records = []
    for i, age in enumerate(AGES):
        for j, start in enumerate(STARTS):
            w = d[d.age.between(max(50, age-2), age+2)]
            if start == "impaired":
                w = w[w.state_start > 0]
            # For the hypothetical CF start, place the age-matched population
            # in CF while retaining its sex/education distribution. HRS has
            # no observed CF at baseline below 65, so conditioning would fail.
            n_cf = int(w.state_start.eq(3).sum())
            st0 = np.full(len(w),3,dtype=int) if start=="CF" else w.state_start.to_numpy()
            assert len(w)
            np.add.at(weights[i,j], (3 * w.sex.to_numpy() + w.edu.to_numpy() - 1,
                                      st0), 1.)
            weights[i,j] /= len(w)
            for k, (female, edu) in enumerate(PROFILES):
                for st in range(4):
                    records.append(dict(cohort=d.cohort.iloc[0], age=age, start=start,
                                        n=len(w), observed_cf=n_cf, female=female, education=edu+1, state=st+1,
                                        weight=weights[i,j,k,st]))
    np.testing.assert_allclose(weights.sum(axis=(2,3)), 1)
    return weights, records


def coefficients(cohort, seed):
    read = lambda stem: pd.read_csv(MODELS / f"{cohort}_{stem}.csv", float_precision="round_trip")
    pars = read("pars")
    V = read("V").to_numpy(float)
    ix = read("idx")
    codes = ix[NAMES].to_numpy(int)-1
    center = np.r_[0., read("center")[NAMES[1:]].to_numpy().ravel()]
    point = pars.estimate.to_numpy(float)
    np.testing.assert_allclose(np.diag(V), pars.se.to_numpy()**2, rtol=1e-8)
    np.testing.assert_allclose(V, V.T, atol=1e-9)
    draws = np.random.default_rng(seed).standard_normal((B, len(point))) @ np.linalg.cholesky(V).T
    beta = np.vstack([point, point + draws])
    design = np.array([[1., 0., f, e, int(r==1), int(r==2), int(r==3)]
                       for r in range(4) for f,e in PROFILES]) - center
    offsets = np.einsum("bec,zc->bze", beta[:, codes], design, optimize=True)
    age_slopes = beta[:, codes[:,1]]
    return ix.from_state.to_numpy()-1, ix.to_state.to_numpy()-1, offsets, age_slopes, beta


def fitted_likelihood(cohort, panel, seed):
    """Rebuild the observed transition likelihood from the exported model.

    Death dates use the same year convention as the R fit. For such events
    integrate over the unknown last living state just before the death.
    """
    d = panel.sort_values(["person_uid","time_years"])
    f, t = d[d.duplicated("person_uid",keep="last")], d[d.duplicated("person_uid")]
    assert np.array_equal(f.person_uid.to_numpy(), t.person_uid.to_numpy())
    st, en = f.state.to_numpy()-1, t.state.to_numpy()-1
    time = f.time_years.to_numpy()
    observed = (t.radyear-t.year_base+.5).to_numpy()
    exact = (en==4) & (observed>time)
    dt = np.where(exact,observed,t.time_years.to_numpy())-time
    assert dt.min()>0
    rows = np.arange(len(f))
    cls = (f.dual_regime_base.to_numpy()*6+f.sex_num.to_numpy()*3+f.edu_num.to_numpy()-1)
    origin, dest, off, slope, _ = coefficients(cohort,seed)
    age = ((f.age_base.to_numpy()+time-65)/10)[:,None]
    rates = np.exp(off[0,cls]+slope[0,:]*age)
    Q = np.zeros((len(f),4,5))
    Q[:,origin,dest] = rates
    Q[:,np.arange(4),np.arange(4)] = -Q.sum(-1)
    P, _ = step(Q[:,:,:4]*dt[:,None,None])
    tr = P[rows,st,:]
    probs = np.where(en==4,1-tr.sum(-1),tr[rows,np.minimum(en,3)])
    probs[exact] = np.sum(tr[exact]*Q[exact,:,4],-1)
    assert probs.min()>0
    independent = -2*np.log(probs).sum()
    diag = pd.read_csv(MODELS/f"{cohort}_diagnostics.csv").iloc[0]
    assert exact.sum()==diag.exact_likelihood and len(f)==diag.intervals
    discrepancy = abs(independent-diag.minus2loglik)
    assert discrepancy < 1e-6
    return dict(cohort=cohort,intervals=len(f),year_density=int(exact.sum()),
                msm_minus2loglik=diag.minus2loglik,independent_minus2loglik=independent,
                abs_error=discrepancy)


def life_table(cohort, base, seed):
    w, records = mix(base)
    origin, dest, offsets, slopes, params = coefficients(cohort, seed)
    shape = (1+B,len(REGIMES)*len(PROFILES),4,4)
    V = np.zeros(shape)
    survival = np.ones(shape[:-1])
    level = np.zeros((1+B,len(AGES),len(STARTS),len(REGIMES),len(MEASURES)))
    tail = np.zeros(level.shape[:-1])
    check = []
    point_Q = []
    diagonal = np.arange(4)
    for age in range(104,49,-1):
        rates = np.exp(offsets + ((age-65)/10) * slopes[:,None,:])
        Q = np.zeros(shape[:-2]+(5,5))
        Q[...,origin,dest] = rates
        Q[...,diagonal,diagonal] = -Q[...,:4,:].sum(axis=-1)
        if not np.isfinite(Q).all():
            raise ValueError(f"Invalid generator for {cohort} at {age}")
        P, A = step(Q[...,:4,:4])
        # Independent matrix-exponential audit with a Van Loan block matrix.
        point_Q.append(Q[0])
        err = 0.
        for b,z in [(0,0), (0,23), (1,9), (500,17)]:
            aug = np.zeros((8,8))
            aug[:4,:4] = Q[b,z,:4,:4]
            aug[:4,4:] = np.eye(4)
            ref = expm(aug)
            err = max(err,float(abs(ref[:4,:4]-P[b,z]).max()),
                      float(abs(ref[:4,4:]-A[b,z]).max()))
        check.append(dict(cohort=cohort,age=age,max_step_error=err,min_probability=P.min(),
                          max_alive_probability=P.sum(-1).max(),max_rate=rates.max()))
        assert err < 1e-9 and P.min() >= -1e-11 and P.sum(-1).max() <= 1+1e-9
        # Backwards recursion for total cumulative occupancy through exact age 105.
        V = A + P @ V
        survival = (P @ survival[...,None])[...,0]
        if age not in AGES:
            continue
        i = AGES.index(age)
        years = np.einsum("sfi,brfij->bsrj",w[i],V.reshape(B+1,4,6,4,4), optimize=True)
        tail[:,i] = np.einsum("sfi,brfi->bsr",w[i],survival.reshape(B+1,4,6,4), optimize=True)
        tle, cf_free, robust = years.sum(-1), years[...,:3].sum(-1), years[...,0]
        assert (tle <= 105-age+1e-9).all() and (tle>=cf_free).all() and (cf_free>=robust).all()
        level[:,i] = np.stack([tle, cf_free, robust, 100*cf_free/tle],axis=-1)
    assert np.isfinite(level).all()
    np.savez_compressed(MODELS / f"{cohort}_draws.npz",level=level,seed=f"0x{seed:08x}",beta=params,
                        point_Q=np.stack(point_Q[::-1]).reshape(55,4,6,5,5),weights=w,
                        alive_at_105=tail,ages=AGES,starts=STARTS,regimes=REGIMES,measures=MEASURES)
    result = []
    for i,j,r,m in np.ndindex(level.shape[1:]):
        for contrast in ("level","gain") if r else ("level",):
            a = level[:,i,j,r,m]
            if contrast=="gain":
                a = a-level[:,i,j,0,m]
            lo, hi = np.quantile(a[1:], [.025,.975])
            result.append(dict(cohort=cohort, age=AGES[i], start=STARTS[j], regime=REGIMES[r],
                               contrast=contrast, measure=MEASURES[m], estimate=a[0],
                               se=np.std(a[1:],ddof=1), lower=lo, upper=hi, B=B))
    tail_records = [dict(cohort=cohort,age=AGES[i],start=STARTS[j],regime=REGIMES[r],
                         probability=tail[0,i,j,r]) for i,j,r in np.ndindex(tail.shape[1:])]
    return result,records,check,tail_records


if __name__ == "__main__":
    base = pd.read_csv(ROOT / "data_clean/ALL5_baseline_completed.csv")
    panel = pd.read_csv(ROOT / "data_clean/ALL4_msm_panel_5state.csv")
    likelihood = []
    outputs = [[],[],[],[]]
    for i,cohort in enumerate(COHORTS):
        print("Integrating",cohort,flush=True)
        likelihood.append(fitted_likelihood(cohort,panel[panel.cohort==cohort],SEED+i))
        for dest, rows in zip(outputs,life_table(cohort,base[base.cohort==cohort],SEED+i),strict=True):
            dest.extend(rows)
    for rows,name in zip(outputs,("life_expectancy","initial_mix","integration_checks","survival_105"),strict=True):
        pd.DataFrame(rows).to_csv(RESULTS/f"msm_{name}.csv",index=False)
    pd.DataFrame(likelihood).to_csv(RESULTS/"msm_likelihood_checks.csv",index=False)
