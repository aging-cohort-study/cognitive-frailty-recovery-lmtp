"""Age-65 restricted mean occupancy for four living states and absorbing death.

Run after msm_lifetable.py. The fitted coefficients, uncertainty draws and
joint standardization weights are read from the saved model files. Calculations
retain the dependence of the four regimes and all horizons within a draw.
"""
from pathlib import Path
import os
for option in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[option] = "1"
from msm_lifetable import step, AGES, STARTS, COHORTS, REGIMES, B, NAMES, PROFILES
import numpy as np
import pandas as pd
from scipy.stats import norm, t, chi2
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
MODELS = RESULTS / "msm_models"
OUT = ROOT / "results_route2"
AGE = 65
ENDS = (70, 75, 85, 105)
MEASURES = ("TLE", "CFFLE", "RHLE", "CFFLE_pct", "SINGLE", "CF_YEARS")
KEY = ["age", "horizon", "upper_age", "start", "regime", "contrast", "measure"]


def integrate(cohort):
    """Propagate occupancy backwards, maintaining a separate upper age per table."""
    read = lambda stem: pd.read_csv(MODELS / f"{cohort}_{stem}.csv", float_precision="round_trip")
    ix = read("idx")
    src, dst = ix.from_state.to_numpy()-1, ix.to_state.to_numpy()-1
    codes = ix[NAMES].to_numpy(int)-1
    center = np.r_[0., read("center")[NAMES[1:]].to_numpy().ravel()]
    design = np.array([[1., 0., f, e, int(r==1), int(r==2), int(r==3)]
                       for r in range(4) for f,e in PROFILES]) - center
    i = AGES.index(AGE)
    with np.load(MODELS / f"{cohort}_draws.npz", allow_pickle=False) as cache:
        for key, values in (("ages",AGES), ("regimes",REGIMES), ("starts",STARTS)):
            np.testing.assert_array_equal(cache[key], values)
        beta, w, ref = cache["beta"], cache["weights"][i], cache["level"][:,i]
    assert len(beta)==B+1==501
    np.testing.assert_allclose(w.sum((1,2)), 1)
    offsets = np.einsum("bec,zc->bze", beta[:, codes], design, optimize=True)
    slopes = beta[:, codes[:,1]]
    diagonal = np.arange(4)
    V = {}
    for age in range(max(ENDS)-1, AGE-1, -1):
        rates = np.exp(offsets + ((age-65)/10)*slopes[:,None,:])
        Q = np.zeros((*rates.shape[:2],5,5))
        Q[...,src,dst] = rates
        Q[...,diagonal,diagonal] = -Q[...,:4,:].sum(axis=-1)
        P, A = step(Q[...,:4,:4])
        assert P.min()>=-1e-11 and P.sum(-1).max()<=1+1e-9
        for end in ENDS:
            if age<end:
                V[end] = A + P @ V[end] if end in V else A
    previous = 0
    for end in ENDS:
        years = np.einsum("sfi,brfij->bsrj", w, V[end].reshape(B+1,4,6,4,4), optimize=True)
        assert (years>=previous-1e-12).all()
        previous = years
        total, free, robust = years.sum(-1), years[...,:3].sum(-1), years[...,0]
        level = np.stack([total,free,robust,100*free/total,free-robust,total-free], axis=-1)
        assert (total<=end-AGE+1e-10).all() and (level>=0).all()
        np.testing.assert_allclose(level[...,4],years[...,1:3].sum(-1),atol=1e-12,rtol=0)
        np.testing.assert_allclose(level[...,5],years[...,3],atol=1e-12,rtol=0)
        if end==105:
            assert np.max(abs(level[...,:4]-ref))<1e-12
        for j,r,m in np.ndindex(level.shape[1:]):
            for contrast in ("level","gain") if r else ("level",):
                x = level[:,j,r,m]
                if contrast=="gain":
                    x = x-level[:,j,0,m]
                lo,hi = np.quantile(x[1:], [.025,.975])
                yield dict(cohort=cohort, age=AGE, horizon=end-AGE, upper_age=end,
                           start=STARTS[j], regime=REGIMES[r], contrast=contrast,
                           measure=MEASURES[m], estimate=x[0], se=x[1:].std(ddof=1),
                           lower=lo, upper=hi, B=B)


def reml_variance(y, v):
    """Profile REML with a boundary check and a search over all local minima."""
    scale = np.median(v)
    y, v = (y-y.mean())/np.sqrt(scale), v/scale
    def score(a):
        w = 1/(v[:,None]+a)
        s = w.sum(0)
        mu = (w*y[:,None]).sum(0)/s
        return s-(w*w).sum(0)/s-((w*(y[:,None]-mu))**2).sum(0)
    def dev(a):
        w = 1/(v+a)
        return np.log(w.sum())-np.log(w).sum()+w@((y-(w@y)/w.sum())**2)
    grid = np.r_[0., np.geomspace(v.min()*np.exp(-30), 2*max(y@y,v.max()), 800)]
    s = score(grid)
    roots = [brentq(lambda x: score(x).item(), grid[i],grid[i+1],xtol=1e-17)
             for i in np.flatnonzero((s[:-1]<0)&(s[1:]>=0))]
    return scale*min([0.,*roots],key=dev)


def pool(frame):
    """Wald inference and modified Hartung-Knapp with variance factor >=1."""
    for key, part in frame.groupby(KEY, sort=False):
        y = part.estimate.to_numpy()
        v = part.se.to_numpy()**2
        k = len(y)
        assert k==part.cohort.nunique() and k in (3,4) and min(v)>0
        df = k-1
        f = 1/v
        q = f@((y-np.average(y,weights=f))**2)
        typical = df*f.sum()/(f.sum()**2-f@f)
        for method,tau2 in (("REML",reml_variance(y,v)), ("FE",0.)):
            w = 1/(v+tau2)
            m = np.average(y,weights=w)
            se = np.sqrt(1/w.sum())
            h2 = 1+tau2/typical if method=="REML" else q/df
            i2 = 100*(1-1/h2) if h2>1 else 0.
            scale = max(1.,w@((y-m)**2)/df)
            hs = se*np.sqrt(scale)
            d,hd = norm.ppf(.975)*se,t.ppf(.975,df)*hs
            yield dict(zip(KEY,key), method=method,k=k,estimate=m,se=se,
                       lower=m-d,upper=m+d,p_value=2*norm.sf(abs(m/se)),
                       tau2=tau2,i2=i2,h2=h2,q=q,q_p=chi2.sf(q,df),
                       hksj_df=df,hksj_scale=scale,hksj_se=hs,hksj_lower=m-hd,
                       hksj_upper=m+hd,hksj_p_value=2*t.sf(abs(m/hs),df),B=B)


def check_lifetime(rows, suffix="", by="cohort"):
    original = pd.read_csv(RESULTS/f"msm_life_expectancy{suffix}.csv",float_precision="round_trip")
    cols = ["estimate","se","lower","upper"]
    idx = [by,"age","start","regime","contrast","measure"]
    ref = original[original.age==AGE].set_index(idx)[cols]
    actual = rows[rows.upper_age==105].set_index(idx).loc[ref.index,cols]
    error = abs(actual-ref).to_numpy().max()
    print(f"Age 105{suffix}: maximum absolute error {error:.3g}",flush=True)
    assert error<1e-12


if __name__=="__main__":
    OUT.mkdir(exist_ok=True,parents=True)
    records = []
    for cohort in COHORTS:
        print("Integrating",cohort,flush=True)
        records.extend(integrate(cohort))
    data = pd.DataFrame(records)
    check_lifetime(data)
    full = pd.DataFrame(pool(data))
    check_lifetime(full,"_pooled","method")
    omit = pd.concat([pd.DataFrame(pool(data[data.cohort!=c])).assign(omitted=c)
                      for c in COHORTS],ignore_index=True)
    check_lifetime(omit[omit.omitted=="CHARLS"],"_without_charls","method")
    assert (len(data),len(full),len(omit))==(2016,1008,4032)
    for label, frame in (("cohort",data),("pooled",full),("omission",omit)):
        assert not frame.isna().any().any()
        frame.to_csv(OUT/f"route2_restricted_life_expectancy_{label}.csv",index=False)
