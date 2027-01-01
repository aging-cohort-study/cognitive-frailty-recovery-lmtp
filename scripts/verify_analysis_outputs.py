"""Independent checks using only the CSVs and stored model summaries."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm,t,chi2
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT/"results"
COHORTS = ("HRS","SHARE","CHARLS","ELSA","MHAS")


def check(condition, message):
    if not condition:
        raise ValueError(message)


CLEAN = ROOT / "data_clean"
WAVES = {"HRS": {11:2012,12:2014,13:2016,14:2018,15:2020},
         "SHARE": {6:2015,8:2019,9:2022}, "CHARLS": {2:2013,3:2015,4:2018},
         "ELSA": {7:2014,8:2016,9:2018,10:2021}, "MHAS": {4:2015,5:2018,6:2021}}
SHARE = (11,12,13,15,16,17,18,19,20,23,25,28,29,31,34,35,47)
LINKED = set(COHORTS) - {"ELSA"}
PRIMARY = ["soc_ipsi","dig_ipsi","dual_step"]
ODDS = [f"{a}_odds{delta}" for a, delta in product(["soc","dig"], [125,150,200,300])]
JOINT = ["joint10","joint01","joint11"]
ENDPOINTS = ["alive_improved","alive_robust"]
GROUPS = ["state1","state2","state3","age50_64","age65_74","age75plus","male","female"]
SA = {"SA1":ENDPOINTS[0],"SA2":ENDPOINTS[1],"SA3":"survivor_improved",
      "SA4":ENDPOINTS[0],"SA5":ENDPOINTS[0]}
KEYS = ["analysis","endpoint","site","contrast","metric"]
IDS = {"person_id":str,"person_uid":str}
SUMMARY = ["ever_alive_improved","ever_reverted_robust","first_alive_improved","died_followup"]
PANEL = ("person_uid cohort time_years state age_base sex_num edu_num soc_base dig_base "
         "dual_score_base dual_regime_base").split()


def close(x, y, label, rtol=1e-8, atol=1e-11):
    np.testing.assert_allclose(np.asarray(x,float), np.asarray(y,float), equal_nan=True,
                               rtol=rtol, atol=atol, err_msg=str(label))


def read(filename, folder=RESULTS, keys=None):
    d = pd.read_csv(folder / filename, dtype=IDS, float_precision="round_trip")
    check(len(d)>0, f"Empty {filename}")
    if keys:
        check(not d.duplicated(keys).any() and not d[keys].isna().any().any(),
              f"Invalid keys {keys} in {filename}")
    return d


def finite(d, fields, label):
    check(np.isfinite(d[fields].to_numpy(float)).all(), f"Nonfinite {label}")


def verify_descriptive():
    b = read("ALL5_baseline_observed.csv",CLEAN)
    episodes = pd.concat([read(f"{c}_impaired_episodes.csv",CLEAN) for c in COHORTS],ignore_index=True)
    for frame in (b,episodes):
        frame["age_band"] = np.searchsorted([65,75],frame.age,side="right")+1
    populations = {"full_baseline":b,"impaired_baseline":b[b.state_start>0],"impaired_episodes":episodes}
    miss = read("table_s_missingness.csv",keys=["population","cohort","episode_k","variable"])
    close(miss.total,miss.missing+miss.observed+miss.structurally_unavailable,"Missingness balance")
    close(miss.missing_pct,100*miss.missing/miss.total,"Missing pct")
    close(miss.unavailable_pct,100*(miss.missing+miss.structurally_unavailable)/miss.total,"Unavailable pct")
    counts = {}
    for (pop,co,k), rows in miss.groupby(["population","cohort","episode_k"]):
        d = populations[pop]
        if co!="Overall":
            d = d[d.cohort==co]
        if k!="all":
            d = d[d.episode_k==int(k)]
        check(rows.total.eq(len(d)).all() and rows.persons.eq(d.person_uid.nunique()).all(), f"Missingness denominator {pop} {co} {k}")
        close(rows.missing,d[rows.variable].isna().sum(),f"Missingness {pop} {co} {k}")
        close(rows.structurally_unavailable,rows.variable.eq("died_followup")*d.cohort.eq("ELSA").sum(),"Death status")
    for pop, filename in [("impaired_baseline","table1_baseline_impaired.csv"),
                          ("full_baseline","table_s_baseline_full102k.csv")]:
        g = read(filename,keys=["cohort","stratum","stratum_level","variable","level"])
        check(set(g.cohort)==set(COHORTS)|{"Overall"}, filename)
        close(g.observed_n+g.missing_n,g.denominator,"Table denominators")
        cat = g[g.statistic=="n_percent"]
        close(cat.pct_all,100*cat.n/cat.denominator,filename)
        groups = cat.groupby(["cohort","stratum","stratum_level","variable"])
        close(groups.n.sum(),groups.denominator.first(),filename)
        for co, rows in g[g.stratum=="all"].groupby("cohort"):
            d = populations[pop]
            if co!="Overall":
                d = d[d.cohort==co]
            check(rows.denominator.eq(len(d)).all(), "Table baseline denominator")
            age = rows[rows.variable=="age"].iloc[0]
            close([age["mean"],age.sd],[d.age.mean(),d.age.std()],"Age summary")
            for v, sub in rows[rows.variable!="age"].groupby("variable"):
                expected = d[v].value_counts(dropna=False).reindex(sub.level_code,fill_value=0)
                close(sub.n,expected,(co,v))
        counts[pop] = len(g)
    counts["missingness"] = len(miss)
    return counts


def reml_optimum(y, v):
    """Minimize independent intercept-only negative twice restricted log likelihood."""
    def score(tau):
        w = 1/(v + tau)
        r = y - np.dot(y,w)/w.sum()
        return w.sum() - np.dot(w,w)/w.sum() - np.dot(w*r,w*r)
    def loss(tau):
        w = 1/(v+tau)
        r = y - np.dot(y,w)/w.sum()
        return np.log(w.sum()) - np.log(w).sum() + np.dot(w*r,r)
    grid = np.r_[0.,np.geomspace(min(v)*1e-12,max(v.max(),np.var(y))*100,256)]
    wt = 1/(v[None,:] + grid[:,None])
    sw = wt.sum(axis=1)
    residual = y[None,:] - ((wt @ y)/sw)[:,None]
    scores = sw - np.sum(wt**2,axis=1)/sw - np.sum((wt*residual)**2,axis=1)
    rising = np.flatnonzero((scores[:-1]<0)&(scores[1:]>=0))
    candidates = [0.] + [brentq(score,grid[i],grid[i+1],xtol=1e-24) for i in rising]
    return min(candidates,key=loss)


def pool_stats(y, v, method):
    y, v = np.asarray(y,float), np.asarray(v,float)
    check(method in {"REML","FE"} and len(y)>1 and np.isfinite(y).all() and
          np.isfinite(v).all() and np.all(v>0),"Invalid pooling input")
    tau = reml_optimum(y,v) if method=="REML" else 0.
    w = 1/(v+tau)
    mu = np.average(y,weights=w)
    se = 1/np.sqrt(w.sum())
    fixed = 1/v
    q = np.sum(fixed*(y-np.average(y,weights=fixed))**2)
    df = len(y)-1
    typical = df/(fixed.sum() - (fixed@fixed)/fixed.sum())
    h2 = 1 + tau/typical if method=="REML" else q/df
    i2 = 100*max(0.,1-1/h2) if h2>0 else 0.
    return dict(estimate=mu,se=se,lower=mu-norm.ppf(.975)*se,upper=mu+norm.ppf(.975)*se,
                p_value=2*norm.sf(abs(mu/se)),k=len(y),tau2=tau,i2=i2,h2=h2,q=q,q_p=chi2.sf(q,df))


def verify_meta(est, meta, keys, yname="estimate", varname="total", hazard=False):
    stats = {}
    for name, d in est.groupby(keys,sort=False):
        for method in sorted(meta.method.unique()):
            measures = pool_stats(d[yname],d[varname],method)
            stats[(*name,method)] = measures
    expected = pd.DataFrame.from_dict(stats,orient="index").sort_index()
    actual = meta.set_index(keys+["method"]).sort_index()
    check(actual.index.is_unique and set(actual.index)==set(expected.index),"Pool grid")
    if hazard:
        actual = actual.rename(columns={"log_hr":"estimate"})
        for key,col in [("hr","estimate"),("lower","lower"),("upper","upper")]:
            close(actual[key],np.exp(expected[col]),"Hazard ratio or interval",3e-7,1e-9)
        expected = expected.drop(columns=["lower","upper"])
    compare = [x for x in expected if x in actual]
    check({"k","estimate","se","tau2"} <= set(compare), "Meta columns")
    for key in compare:
        close(actual[key],expected[key],f"Pool {key}",rtol=1e-6,atol=2e-7 if key=="i2" else 2e-10)
    return dict(rows=len(actual), max_abs_tau2_error=float(np.max(np.abs(actual.tau2.to_numpy()-expected.tau2.to_numpy()))))


def verify_rubin(d, pooled):
    """Compare ten imputation-specific paired estimates and variances on the fitted scale."""
    check(d.imputation.isin(range(1,11)).all(), "MI identifiers")
    groups = d.assign(variance=d.se**2).groupby(KEYS,sort=True)
    counts = groups.imputation.nunique()
    check(counts.eq(10).all(), "Incomplete imputation coverage")
    mu = groups.estimate.mean()
    between = groups.estimate.var(ddof=1)
    within = groups.variance.mean()
    total = within+1.1*between
    se = np.sqrt(total)
    df = 9*(total/(1.1*between))**2
    half_width = t.ppf(.975,df)*se
    expected = pd.DataFrame(dict(m=counts,estimate=mu,within=within,between=between,total=total,se=se,
        lower=mu-half_width,upper=mu+half_width,p_value=2*t.sf(abs(mu/se),df)))
    actual = pooled.set_index(KEYS).sort_index()
    check(actual.index.equals(expected.index),"MI pooled keys")
    for key in expected:
        close(actual[key],expected[key],f"Rubin {key}",rtol=1e-7,atol=1e-11)
    regular = (between>1e-24) & (df<1e15)
    close(actual.df[regular],df[regular],"Rubin df",rtol=1e-6)
    return dict(rows=len(actual),max_abs_total_error=float((actual.total-total).abs().max()))


def outcome_counts():
    eps = pd.concat([read(f"{c}_impaired_episodes.csv", CLEAN) for c in COHORTS],ignore_index=True)
    mask = {"primary":eps.age.ge(50), "country":eps.age.ge(50),
            "SA1":eps.episode_k.eq(1), "SA2":eps.age.ge(50), "SA3":eps.age.ge(50),
            "SA4":eps.age.ge(50), "SA5":eps.age.ge(60),
            "age50_64":eps.age.lt(65), "age65_74":eps.age.ge(65)&eps.age.lt(75),
            "age75plus":eps.age.ge(75),"male":eps.sex.eq(0),"female":eps.sex.eq(1)}
    mask.update({f"state{i}":eps.state_start.eq(i) for i in [1,2,3]})
    result, expected_keys = {}, []
    for analysis, ok in mask.items():
        sites = "country" if analysis=="country" else "cohort"
        contrasts = PRIMARY + (ODDS+JOINT if analysis=="primary" else [])
        endpoints = [SA[analysis]] if analysis in SA else ENDPOINTS
        for site, d in eps.loc[ok].groupby(sites):
            for endpoint in endpoints:
                result[(analysis,endpoint,site)] = [len(d),d.person_uid.nunique(),
                                                  d[endpoint].count(),d[endpoint].sum()]
                expected_keys.extend((analysis,endpoint,site,contrast,metric)
                    for contrast,metric in product(contrasts,["theta_shift","theta_ref","rd","log_rr"]))
                if analysis=="primary":
                    expected_keys.extend((analysis,endpoint,site,"interaction",metric)
                                         for metric in ["reri","excess_rd"])
    return result,set(expected_keys)


def verify_pairs(d):
    ids = KEYS[:-1]+["imputation"]
    pairs = d[d.contrast!="interaction"].pivot(index=ids,columns="metric",values=["estimate","se"])
    est, var = pairs.estimate, pairs.se**2
    a,b = est.theta_shift,est.theta_ref
    check(a.between(0,1,inclusive="neither").all() and b.between(0,1,inclusive="neither").all(),
          "Risk outside (0,1)")
    close(est.rd,a-b,"RD")
    close(est.log_rr,np.log(a/b),"log RR")
    cov2 = var.theta_shift+var.theta_ref-var.rd
    check((abs(cov2)<=2*np.sqrt(var.theta_shift*var.theta_ref)+1e-10).all(),"Invalid covariance")
    close(var.log_rr,var.theta_shift/a**2 + var.theta_ref/b**2 - cov2/(a*b),
          "Paired log-RR variances",rtol=1e-7,atol=1e-10)
    joint = d[d.contrast.isin(JOINT+["interaction"])].pivot(index=KEYS[:3]+["imputation"],
        columns=["contrast","metric"],values="estimate")
    ref = joint["joint11","theta_ref"]
    for contrast in JOINT:
        close(joint[contrast,"theta_ref"],ref,"Shared joint reference")
    excess = joint["joint11","rd"]-joint["joint10","rd"]-joint["joint01","rd"]
    close(joint["interaction","excess_rd"],excess,"Paired additive excess")
    close(joint["interaction","reri"],excess/ref,"Paired RERI")
    return len(pairs)


def evalue(rr):
    r = np.maximum(rr,1/rr)
    return r + np.sqrt(r*(r-1))


def verify_joint(folder,d,prefix="stage1",expected_n=100):
    ids = ["site","endpoint","imputation"]
    table = read(prefix+"_joint_covariance.csv",folder,ids).set_index(ids).sort_index()
    sub = d[d.contrast.isin(JOINT+["interaction"])].pivot(index=ids,columns=["contrast","metric"],
                                                       values=["estimate","se"]).sort_index()
    check(len(table)==expected_n and table.index.equals(sub.index), "Joint matrices")
    codes = ["00","10","01","11"]
    mu = table[["mu"+c for c in codes]].to_numpy(float)
    cov = table[[f"cov{a}_{b}" for a,b in product(codes,repeat=2)]].to_numpy(float).reshape(-1,4,4)
    close(cov,cov.transpose(0,2,1),"Joint symmetry")
    check(np.linalg.eigvalsh(cov).min()>=-1e-10, "Joint covariance PSD")
    def compare(key,gradient):
        variance=np.einsum("bi,bij,bj->b",gradient,cov,gradient)
        close(sub.se[key]**2,variance,"Paired joint variance "+str(key),rtol=1e-7,atol=1e-11)
    basis=np.eye(4)
    for k,contrast in enumerate(JOINT,1):
        close(sub.estimate[contrast,"theta_ref"],mu[:,0],"Joint reference")
        close(sub.estimate[contrast,"theta_shift"],mu[:,k],"Joint arm")
        compare((contrast,"theta_ref"),np.broadcast_to(basis[0],mu.shape))
        compare((contrast,"theta_shift"),np.broadcast_to(basis[k],mu.shape))
        compare((contrast,"rd"),np.broadcast_to(basis[k]-basis[0],mu.shape))
        compare((contrast,"log_rr"),basis[k]/mu[:,k,None] - basis[0]/mu[:,0,None])
    grad = np.broadcast_to(np.array([1.,-1.,-1.,1.]),mu.shape)
    compare(("interaction","excess_rd"),grad)
    compare(("interaction","reri"),grad/mu[:,0,None] -
            basis[0]*np.sum(grad*mu,axis=1,keepdims=True)/mu[:,0,None]**2)
    return len(table)


def verify_lmtp(folder=RESULTS):
    d = read("stage1_lmtp_imputations.csv",folder,KEYS+["imputation"])
    pooled = read("stage1_lmtp_cohort.csv",folder,KEYS)
    keys = [k for k in KEYS if k!="site"]
    meta = read("stage1_lmtp_meta.csv",folder,keys+["method"])
    totals, expected = outcome_counts()
    check(set(d.set_index(KEYS).index)==expected, "Stage 1 model grid")
    check(d.folds.eq(5).all() and d.split_persons.eq(0).all(),"Non-disjoint five-fold split")
    countcols = ["n","persons","observed","events"]
    finite(d,["estimate","se",*countcols],"MI")
    finite(pooled,["estimate","se","within","between","total","df","lower","upper","p_value"],"Rubin")
    finite(meta,["estimate","se","lower","upper","p_value","tau2","i2","display_estimate",
                 "display_lower","display_upper"],"Meta")
    check(d.se.ge(0).all() and pooled.se.gt(0).all(),"Negative or degenerate uncertainty")
    for tab in (d,pooled):
        idx = tab.set_index(KEYS[:3]).index
        counts = pd.DataFrame.from_dict(totals,orient="index").reindex(idx)
        close(tab[countcols],counts,"Analytic denominator")
    pairs = verify_pairs(d)
    covariances = verify_joint(folder,d)
    sa_cols = ["site","contrast","metric","imputation"]
    sa2 = d[d.analysis=="SA2"].set_index(sa_cols).sort_index()
    full = d[(d.analysis=="primary") & (d.endpoint=="alive_robust") &
             d.contrast.isin(PRIMARY)].set_index(sa_cols).sort_index()
    close(sa2[["estimate","se"]],full[["estimate","se"]],"SA2 and co-primary")
    rubin = verify_rubin(d,pooled)
    check(set(meta.method)=={"REML","FE"},"Meta methods")
    stats = verify_meta(pooled[pooled.metric.isin(["rd","log_rr","excess_rd","reri"])],meta,keys)
    for name in ["estimate","lower","upper"]:
        for tab in (pooled,meta):
            close(tab["display_"+name],np.where(tab.metric=="log_rr",np.exp(tab[name]),tab[name]),
                  "Displayed effect scale")
    rr = meta[meta.metric=="log_rr"]
    finite(rr,["e_value","e_ci"],"E-values")
    close(rr.e_value,evalue(rr.display_estimate),"E-value")
    closest = np.maximum(rr.display_lower,np.minimum(1.,rr.display_upper))
    close(rr.e_ci,evalue(closest),"E-value interval")
    for tag, index in {"subgroup":meta.analysis.isin(GROUPS), "sensitivity":meta.analysis.isin(SA),
        "country":meta.analysis.eq("country"),"reri":meta.contrast.eq("interaction"),
        "odds":meta.contrast.isin(ODDS)}.items():
        sub = read(f"stage1_{tag}.csv",folder,keys+["method"])
        compare = keys+["method","k","estimate","se","lower","upper"]
        pd.testing.assert_frame_equal(sub[compare].sort_values(keys+["method"]).reset_index(drop=True),
            meta[index][compare].sort_values(keys+["method"]).reset_index(drop=True),
            check_dtype=False,check_exact=False)
    result = dict(imp_rows=len(d),pairs=pairs,covariances=covariances,rubin=rubin,meta=stats,
                  sites=int(d.loc[d.analysis=="country","site"].nunique()))
    print("LMTP",result)
    return result


def verify_imputation_summary(folder=RESULTS):
    pairs = read("stage1_exposure_overlap.csv",folder,["cohort","episode"])
    trace = read("stage1_mi_trace.csv",folder,["cohort","imputation","variable","iteration"])
    trace = trace.assign(seed=trace.seed.map(lambda v: int(str(v), 0)))
    finite(trace,["mean_level_index","n_missing","iteration","imputation","seed"],"Imputation trace")
    check(set(trace.cohort)==set(pairs.cohort)==set(COHORTS) and
          trace.seed.eq(0x0135296A+(trace.imputation-1)).all() and trace.imputation.between(1,10).all()
          and trace.iteration.between(1,5).all(),"Seed and iteration coverage")
    both = ["soc","dig","soc_prev","dig_prev"]
    variables = both + ["state_prev","age","sex","edu","marital","income_q","emp","smoke",
                        "drink","pa","bmi_cat","ncd","lonely"]
    for co in COHORTS:
        d = read(f"{co}_impaired_episodes.csv",CLEAN)
        levels = trace[trace.cohort.eq(co)]
        missing = d[variables].isna().sum()
        check(set(levels.variable)==set(missing[missing.gt(0)].index),f"{co} imputed fields")
        for name,tbl in levels.groupby("variable"):
            codes = sorted(d[name].dropna().unique())
            check(len(tbl)==50 and tbl.n_missing.eq(missing[name]).all() and
                  tbl.mean_level_index.between(1,len(codes)).all() and
                  list(map(float,tbl.ordered_levels.iat[0].split()))==codes,f"{co} {name} trace")
        x = pairs[pairs.cohort.eq(co)].set_index("episode")
        check(len(x)==d.episode_k.nunique()+1,f"{co} overlap table size")
        for k,r in x.iterrows():
            a = d if k=="all" else d[d.episode_k.eq(int(k))]
            counts = [len(a)] + [len(a[fields].dropna()) for fields in
                      (both[::2],both[1::2],both,both[:2],both[2:])]
            close(r[["n","social_pair","digital_pair","both_pairs","observed_both_current",
                     "observed_both_previous"]],counts,"Observed exposure pair support")
    return dict(trace_rows=len(trace), overlap_rows=len(pairs))


def verify_omissions(folder=RESULTS):
    keys = ["endpoint","contrast","metric"]
    estimates = read("stage1_lmtp_cohort.csv",folder,KEYS)
    estimates = estimates[(estimates.analysis=="primary") &
                          estimates.metric.isin(["rd","log_rr","excess_rd","reri"])]
    om = read("stage1_primary_omission.csv",folder,keys=keys+["omitted","method"])
    check(set(om.omitted)==set(COHORTS) and set(om.method)=={"FE","REML"} and om.k.eq(4).all(),
          "Omission models")
    for name in ["estimate","lower","upper"]:
        close(om["display_"+name],np.where(om.metric=="log_rr",np.exp(om[name]),om[name]),
              "Omission display scale")
    rr = om[om.metric=="log_rr"]
    close(rr.e_value,evalue(rr.display_estimate),"Omission E-value")
    close(rr.e_ci,evalue(np.maximum(rr.display_lower,np.minimum(1.,rr.display_upper))),"Omission E-value interval")
    return {co:verify_meta(estimates[estimates.site!=co],d,keys) for co,d in om.groupby("omitted")}


AGES = [50,60,65,70,80]
REGIMES = ["neither","social_only","digital_only","both"]
STARTS = ["population","impaired","CF"]
MEASURES = ["TLE","CFFLE","RHLE","CFFLE_pct"]
LIFE_KEYS = ["age","start","regime","contrast","measure"]


def verify_transitions():
    summary = {}
    for k in [4,5]:
        panel = read(f"ALL{9-k}_msm_panel_{k}state.csv",CLEAN)
        panel = panel.sort_values(["person_uid","time_years"])
        panel["from_state"] = panel.groupby("person_uid").state.shift()
        counts = panel.groupby(["cohort","from_state","state"]).size()
        keys = ["cohort","from_state","to_state"]
        out = read(f"msm_transitions_{k}state.csv",keys=keys).set_index(keys)
        check(set(out.index)==set(product(panel.cohort.unique(),range(1,5),range(1,k+1))),
              "Transition count grid")
        close(out.n,counts.reindex(out.index,fill_value=0),f"Transition counts {k}")
        close(out.fraction,out.n/out.n.groupby(level=[0,1]).transform("sum"),"Transition fractions")
        summary[f"transitions_{k}"] = int(out.n.sum())
    return summary


def life_integral(q,w):
    # Independent forward projection with the full 5-state generator and
    # 10x10 block exponential. Death occupies the fifth state until age 105.
    block = np.zeros((*q.shape[:-2],10,10))
    block[...,:5,:5] = q
    block[...,:5,5:] = np.eye(5)
    e = expm(block)
    P, integrals = e[...,:5,:5],e[...,:5,5:]
    close(P.sum(axis=-1),np.ones_like(P[...,0]),"Transition probabilities")
    check(P.min()>=-1e-11,"Negative transition probability")
    level = np.zeros((len(AGES),len(STARTS),len(REGIMES),len(MEASURES)))
    tail = np.zeros(level.shape[:-1])
    for i,a in enumerate(AGES):
        p = np.zeros((len(REGIMES),6,len(STARTS),5))
        p[...,:4] = w[i].transpose(1,0,2)[None,...]
        years = np.zeros_like(p)
        for j in range(a-50,55):
            years += p @ integrals[j]
            p = p @ P[j]
        year_state = years.sum(axis=1).transpose(1,0,2)
        close(year_state.sum(axis=2),np.full((3,4),105-a),"Years through age 105")
        tle = year_state[:,:,:4].sum(axis=2)
        cf = year_state[:,:,:3].sum(axis=2)
        level[i] = np.stack([tle,cf,year_state[:,:,0],100*cf/tle],axis=-1)
        tail[i] = p[:,:,:,:4].sum(axis=(1,3)).T
    return level,tail


def verify_life(cohort, base, life, edge):
    folder = RESULTS/"msm_models"
    files = lambda tag: read(f"{cohort}_{tag}.csv",folder)
    ix, center, pars = files("idx"), files("center"), files("pars")
    model_v = files("V").to_numpy(float)
    close(model_v,model_v.T,"Parameter covariance symmetry")
    close(pars.se**2,np.diag(model_v),"Parameter SE")
    check(np.linalg.eigvalsh(model_v).min()>0,"Parameter covariance not positive definite")
    fields = ["age10","female","education",*REGIMES[1:]]
    beta_idx = ix[["log_rate",*fields]].to_numpy(int)-1
    for regime in REGIMES[1:]:
        coeff = pars.iloc[ix[regime].to_numpy(int)-1]
        rows = edge[edge.regime==regime].set_index(["from_state","to_state"])
        index = pd.MultiIndex.from_frame(ix[["from_state","to_state"]])
        close(rows.loc[index,["log_hr","se"]],coeff[["estimate","se"]],"Transition coefficients")
    with np.load(folder/f"{cohort}_draws.npz",allow_pickle=False) as saved:
        level = saved["level"]
        check(level.shape==(501,5,3,4,4) and np.isfinite(level).all(),"Simulated life table")
        for key,labels in [("ages",AGES),("regimes",REGIMES),("starts",STARTS),("measures",MEASURES)]:
            check(saved[key].tolist()==labels,f"{cohort} {key} indexing")
        T,C,R,pct = np.moveaxis(level,-1,0)
        cap = (105-np.asarray(AGES))[None,:,None,None]
        check(((T<=cap+1e-8)&(T>=C-1e-10)&(C>=R-1e-10)&(R>=0)).all(),"Life table ordering")
        close(pct,100*C/T,"CFFLE percent")
        w = saved["weights"]
        mix_keys = ["cohort","age","start","female","education","state"]
        mix = read("msm_initial_mix.csv",keys=mix_keys).set_index(mix_keys).sort_index()
        check(len(mix)==1440,"Starting weights grid")
        for i, age in enumerate(AGES):
            for j, start in enumerate(STARTS):
                d = base[(base.age-age).abs()<=2]
                if start=="impaired":
                    d = d[d.state_start>0]
                # The hypothetical CF start standardizes age-matched participants
                # to state 4 regardless of actual baseline CF status.
                state = 3 if start=="CF" else d.state_start
                expected = np.bincount((12*d.sex+4*(d.edu-1)+state).astype(int),minlength=24)
                close(w[i,j].ravel(),expected/len(d),f"{cohort} empirical starting mix")
                published = mix.loc[(cohort,age,start)]
                close(published.weight,w[i,j].ravel(),"Published initial weights")
                check(published.n.eq(len(d)).all() and published.observed_cf.eq(d.state_start.eq(3).sum()).all(),
                      "Initial mix support")
        beta = saved["beta"]
        close(beta[0],pars.estimate,"Life model parameters")
        Z = np.random.default_rng(int(str(saved["seed"].item()), 0)).standard_normal(beta[1:].shape)
        close(beta[1:],beta[0]+Z @ np.linalg.cholesky(model_v).T,"Covariance simulation")
        Q=saved["point_Q"]
        check(Q.shape==(55,4,6,5,5) and np.all(Q[...,4,:]==0), "Absorbing death")
        close(Q.sum(axis=-1),np.zeros_like(Q[...,0]),"Generator row sums",atol=1e-8)
        # Regenerate every fitted rate from the model's coefficient map.
        grid = [(a,f,e,int(r==1),int(r==2),int(r==3)) for a in (np.arange(50,105)-65)/10
                for r in range(4) for f,e in product(range(2),range(3))]
        x = np.array(grid)-center[fields].to_numpy()
        rates = np.exp(np.c_[np.ones(len(x)),x] @ beta[0,beta_idx].T)
        from_ix, to_ix = ix.from_state.to_numpy(int)-1,ix.to_state.to_numpy(int)-1
        close(Q[...,from_ix,to_ix].reshape(rates.shape),rates,"Rate model at annual ages")
        years,tail = life_integral(Q,w)
        close(years,level[0],"Forward life projection",atol=1e-9)
        close(tail,saved["alive_at_105"][0],"Survival at 105")
        keys = ["cohort","age","start","regime"]
        published = read("msm_survival_105.csv",keys=keys).set_index(keys)
        close(published.loc[list(product([cohort],AGES,STARTS,REGIMES)),"probability"],
              tail.ravel(),"Reported survival at 105")
        for gain, values in [("level",level),("gain",level[:,:,:,1:,:]-level[:,:,:,:1,:])]:
            items = REGIMES if gain=="level" else REGIMES[1:]
            keys = list(product(AGES,STARTS,items,[gain],MEASURES))
            sim=values[1:]
            expected=np.stack((values[0],sim.std(axis=0,ddof=1),*np.quantile(sim,[.025,.975],axis=0)),axis=-1)
            close(life.loc[keys,["estimate","se","lower","upper"]],expected.reshape(-1,4),
                  f"{cohort} simulated confidence intervals")
        return float(np.max(np.abs(years-level[0])))


def verify_likelihood(c, fit):
    path=RESULTS/"msm_models"
    p=read("ALL4_msm_panel_5state.csv",CLEAN)
    d=p[p.cohort==c].sort_values(["person_uid","time_years"]).copy()
    dead=d.state.eq(5)
    when=d.radyear-d.year_base+.5
    prev=d.groupby("person_uid").time_years.shift()
    exact=dead & when.gt(prev)
    close([d.person_uid.nunique(),len(d),dead.sum(),exact.sum(),dead.sum()-exact.sum()],
          [fit.persons,fit.observations,fit.deaths,fit.exact_likelihood,fit.panel_deaths], "Death timing")
    d["dt"]=d.time_years.where(~exact,when)-prev
    d["exact"]=exact.astype(int)
    d["from_state"]=d.groupby("person_uid").state.shift()
    d["age"]=d.age_base+prev
    grouped=d.groupby(["age","sex_num","edu_num","dual_regime_base","dt","from_state","state","exact"])
    z=grouped.size().reset_index(name="n")
    edges=read(f"{c}_idx.csv",path)
    params=read(f"{c}_pars.csv",path)
    fields=["age10","female","education",*REGIMES[1:]]
    center=read(f"{c}_center.csv",path)[fields].to_numpy()
    ix=edges[["log_rate",*fields]].to_numpy(int)-1
    pars=params.estimate.to_numpy()[ix]
    design=np.c_[(z.age-65)/10,z.sex_num,z.edu_num-1,z.dual_regime_base==1,
                 z.dual_regime_base==2,z.dual_regime_base==3]-center
    rates=np.exp(np.c_[np.ones(len(z)),design] @ pars.T)
    q=np.zeros((len(z),5,5))
    a,b=edges.from_state.to_numpy(int)-1,edges.to_state.to_numpy(int)-1
    q[:,a,b]=rates
    diag=np.arange(5)
    q[:,diag,diag]=-q.sum(axis=-1)
    mat=expm(q*z.dt.to_numpy()[:,None,None])
    row=np.arange(len(z))
    start=z.from_state.to_numpy(int)-1
    finish=z.state.to_numpy(int)-1
    panel=mat[row,start,finish]
    exact_like=(mat[row,start,:4]*q[:,:4,4]).sum(axis=1)
    ll=np.where(z.exact==1,exact_like,panel)
    check((ll>0).all() and len(d)-d.person_uid.nunique()==z.n.sum(),"Transition likelihood")
    value=-2*np.dot(z.n,np.log(ll))
    close(value,fit.minus2loglik,f"{c} independently fitted panel likelihood",rtol=1e-10)
    return float(abs(value-fit.minus2loglik))


def verify_msm():
    report = verify_transitions()
    diag = read("msm_diagnostics.csv",keys=["cohort"])
    attempts = read("msm_fit_attempts.csv",keys=["cohort","attempt"])
    check(set(diag.cohort)==LINKED and diag.convergence.eq(0).all() and diag.foundse.all()
          and diag.min_hessian_eigenvalue.gt(0).all(), "MSM convergence")
    check(attempts.groupby("cohort").accepted.sum().eq(1).all(),"Model acceptance")
    finite(diag,["minus2loglik","max_scaled_score","min_hessian_eigenvalue","max_log_se"],"MSM fitting")
    close(diag.deaths,diag.exact_likelihood+diag.panel_deaths,"Death dates")
    close(diag.known_death_year,diag.exact_likelihood+diag.year_conflict,"Year reconciliation")
    lh = read("msm_likelihood_checks.csv",keys=["cohort"]).set_index("cohort").loc[diag.cohort]
    close(lh.independent_minus2loglik,diag.minus2loglik,"MSM likelihood report",rtol=1e-10)
    support = read("msm_regime_support.csv",keys=["cohort","regime"]).set_index(["cohort","regime"])
    p = read("ALL4_msm_panel_5state.csv",CLEAN).sort_values(["person_uid","time_years"])
    p["regime"] = np.asarray(REGIMES)[p.dual_regime_base.to_numpy(int)]
    for key,d in p.groupby(["cohort","regime"]):
        n = d.person_uid.nunique()
        alive = d[d.person_uid.duplicated(keep="last")]
        close(support.loc[key,["persons","intervals","deaths","known_year","n_cf_start","n_single_start"]],
              [n,len(d)-n,d.state.eq(5).sum(),d[d.state.eq(5)].radyear.count(),
               alive.state.eq(4).sum(),alive.state.isin([2,3]).sum()],"Hazard support")
    diagnostics = read("msm_integration_checks.csv",keys=["cohort","age"])
    check(len(diagnostics)==220 and diagnostics.max_step_error.lt(1e-8).all() and
          diagnostics.min_probability.ge(-1e-10).all() and diagnostics.max_alive_probability.le(1+1e-8).all(),
          "MSM integration diagnostics")
    hazard_keys = ["transition_class","regime"]
    hr = read("msm_hazards.csv",keys=["cohort",*hazard_keys])
    hpool = read("msm_hazards_pooled.csv",keys=[*hazard_keys,"method"])
    edge = read("msm_transition_hazards.csv",keys=["cohort","from_state","to_state","regime"])
    classes = ["mortality","deterioration","cf_reversion","single_to_robust"]
    check(set(hr.set_index(["cohort",*hazard_keys]).index)==set(product(LINKED,classes,REGIMES[1:])),
          "MSM hazard grid")
    for tab in [hr,edge]:
        finite(tab,["log_hr","se","hr","lower","upper","p_value"],"MSM hazards")
        close(tab.hr,np.exp(tab.log_hr),"Hazard ratio")
        close(tab.lower,np.exp(tab.log_hr-norm.ppf(.975)*tab.se),"Hazard lower")
        close(tab.upper,np.exp(tab.log_hr+norm.ppf(.975)*tab.se),"Hazard upper")
        close(tab.p_value,2*norm.sf(abs(tab.log_hr/tab.se)),"Hazard P")
    reported = edge[edge.transition_class.isin(classes)].drop_duplicates(["cohort",*hazard_keys])
    idx = ["cohort",*hazard_keys]
    close(reported.set_index(idx).sort_index()[["log_hr","se"]],hr.set_index(idx).sort_index()[["log_hr","se"]],
          "Edge-to-class hazard contrasts")
    le = read("msm_life_expectancy.csv",keys=["cohort",*LIFE_KEYS])
    lpool = read("msm_life_expectancy_pooled.csv",keys=[*LIFE_KEYS,"method"])
    for tab in [le,lpool]:
        check(tab.B.eq(500).all(),"Life table draws")
        finite(tab,["estimate","se","lower","upper"],"Life expectancy")
    check(len(le)==1680 and len(lpool)==840 and len(hpool)==24 and
          set(hpool.method)==set(lpool.method)=={"FE","REML"},"MSM pooling dimensions")
    base = read("ALL5_baseline_completed.csv",CLEAN)
    errors, likelihood_errors = [], []
    for co in sorted(LINKED):
        fit = diag[diag.cohort==co].iloc[0]
        likelihood_errors.append(verify_likelihood(co,fit))
        errors.append(verify_life(co,base[base.cohort==co],le[le.cohort==co].set_index(LIFE_KEYS),
                                  edge[edge.cohort==co]))
    report["hazards"] = verify_meta(hr.assign(total=hr.se**2),hpool,hazard_keys,"log_hr",hazard=True)
    distinct = diag.loc[~diag.shared_recovery,"cohort"]
    recovery = hr[hr.cohort.isin(distinct)&hr.transition_class.isin(["cf_reversion","single_to_robust"])]
    unshared = read("msm_unshared_recovery_pooled.csv",keys=[*hazard_keys,"method"])
    report["unshared"] = verify_meta(recovery.assign(total=recovery.se**2),unshared,hazard_keys,
                                     "log_hr",hazard=True)
    report["life"] = verify_meta(le.assign(total=le.se**2),lpool,LIFE_KEYS)
    for tag,data,keys in [("hazards",hr,hazard_keys),("life_expectancy",le,LIFE_KEYS)]:
        aux = read(f"msm_{tag}_without_charls.csv",keys=[*keys,"method"])
        check(set(aux.method)=={"REML","FE"} and aux.k.eq(3).all(),"CHARLS omission")
        retained=data[data.cohort.ne("CHARLS")]
        report[tag+"_without_charls"] = verify_meta(
            retained.assign(total=retained.se**2), aux, keys,
            yname="log_hr" if tag=="hazards" else "estimate", hazard=tag=="hazards")
    report["max_abs_forward_error"] = max(errors)
    report["max_abs_minus2ll_error"] = max(likelihood_errors)
    report["cohort_life_rows"] = len(le)
    print("MSM",report)
    return report


def verify_final10():
    from itertools import product
    from pathlib import Path

    import numpy as np
    import pandas as pd
    from scipy.stats import t
    from verify_alz_estimates import check, close, pool

    root = Path(__file__).resolve().parents[1]
    folder = root / "results_route2"
    sites = ["HRS", "SHARE", "CHARLS", "ELSA", "MHAS"]
    arms = ["soc_ipsi", "dig_ipsi", "dual_step"]
    endpoints = ["alive_robust", "alive_domain_reduced"]
    metrics = ["theta_shift", "theta_ref", "rd", "log_rr"]
    draws = range(1, 11)
    fields = ["n0", "n1", "n2"]
    totals = ["n", "persons", "observed", "events"]

    def read(stem):
        return pd.read_csv(folder / ("route2_" + stem + ".csv"), float_precision="round_trip")

    def load(stem):
        return read("final10_" + stem)

    def csv(stem):
        return pd.read_csv(root / (stem + ".csv"), float_precision="round_trip", low_memory=False)

    def compare(row, expected, label):
        close(row[list(expected)], list(expected.values()), label)

    def grid(frame, keys, factors):
        idx = frame.set_index(keys).index
        check(idx.is_unique and set(idx) == set(product(*factors)), "Grid: " + str(keys))

    baseline = csv("data_clean/ALL5_baseline_observed")
    comp = csv("data_clean/ALL5_baseline_completed")
    intervals = pd.concat([csv("data_clean/" + co + "_impaired_episodes") for co in sites],
                          ignore_index=True)
    raw_path = root / "data_raw" / "CHARLS_cov_extract.csv"
    if raw_path.is_file():
        household = pd.read_csv(raw_path, usecols=["HH2ITOT", "HH3ITOT"])
        check(len(household) == 25586, "CHARLS raw denominator")
        for wave, n_neg, n_missing in [(2, 73, 15969), (3, 121, 17796)]:
            value = household[f"HH{wave}ITOT"]
            check(value.lt(0).sum() == n_neg and value.isna().sum() == n_missing, "Raw CHARLS income")
            rank = pd.qcut(value.mask(value.lt(0)), 4, labels=False) + 1
            z = intervals[intervals.cohort.eq("CHARLS") & intervals.wave_start.eq(wave)]
            index = z.person_uid.str.slice(1).astype(int) - 1
            close(z.income_q, rank.iloc[index], "Recomputed income quartiles")
    check(baseline.person_uid.is_unique and comp.person_uid.is_unique and
          set(baseline.person_uid) == set(comp.person_uid), "Baseline linkage")
    for source in (baseline, comp, intervals):
        close(source.dual_score, source.soc + source.dig, "Count of channels")
    age = load("age").set_index(["site", "age_band"])
    check(age.index.is_unique and len(age) == 10, "Age grid")
    expected_counts = {}
    for site in sites:
        for label, sel in [("50_64", intervals.age.between(50, 64)), ("65plus", intervals.age.ge(65))]:
            z = intervals[sel & intervals.cohort.eq(site)]
            outcome = z.state_next
            compare(age.loc[site, label], dict(n=len(z), known=outcome.count(),
                    living=outcome.isin(range(4)).sum(), deaths=outcome.eq(4).sum(),
                    pct_known=100 * outcome.notna().mean()), "Ascertainment by age")
            if label == "65plus":
                for ep in endpoints:
                    event = outcome.eq(0)
                    if ep == "alive_domain_reduced":
                        event |= z.state_start.eq(3) & outcome.isin([1, 2])
                    expected_counts[site, ep] = [len(z), z.person_uid.nunique(), outcome.count(), event.sum()]
    close(age.n.sum(), len(intervals), "All age bands")
    close(age.xs("65plus", level="age_band").n.sum(), 43790, "Age restriction")

    populations = dict(baseline=baseline, baseline_impaired=baseline[baseline.state_start.ge(1)],
                       intervals=intervals, state3=intervals[intervals.state_start.eq(3)])
    distribution = load("channels")
    grid(distribution, ["population", "site"], [populations, sites + ["All"]])
    channel_imp = load("channel_imputations")
    grid(channel_imp, ["population", "site", "imputation"], [["intervals", "state3"], sites, draws])
    check(channel_imp[fields].ge(0).all().all() and channel_imp[fields].sum(axis=1).eq(channel_imp.n).all(),
          "Imputed counts")

    def counts(data):
        return np.array([data.dual_score.eq(j).sum() for j in range(3)])

    def with_shift(a):
        return np.r_[a, a[:2].sum()]

    for _, row in distribution.iterrows():
        pop, site = row.population, row.site
        data = populations[pop]
        sel = channel_imp[channel_imp.population.eq(pop)]
        if site != "All":
            data = data[data.cohort.eq(site)]
            sel = sel[sel.site.eq(site)]
        raw = with_shift(counts(data))
        close(row[["n", "observed"]], [len(data), data.dual_score.count()], "Channel denominators")
        close(row[fields + ["shifted"]], raw, "Observed count")
        close(row[["pct0", "pct1", "pct2", "pct_shifted"]], 100 * raw / row.observed, "Observed share")
        if pop.startswith("baseline"):
            completed = with_shift(counts(comp[comp.person_uid.isin(data.person_uid)]))
        else:
            all_draws = sel.groupby("imputation")[fields].sum()
            check(all_draws.sum(axis=1).eq(len(data)).all(), "Completion count")
            check(all_draws.ge(raw[:3]).all().all(), "Observed cell preserved")
            completed = with_shift(all_draws.loc[1].values)
            close(row[["mi_pct0", "mi_pct1", "mi_pct2", "mi_pct_shifted"]],
                  100 * with_shift(all_draws.mean().values) / row.n, "Ten-completion share")
        close(row[["c0", "c1", "c2", "c_shifted"]], completed, "Completed channels")
        close(row[["c_pct0", "c_pct1", "c_pct2", "c_pct_shifted"]],
              100 * completed / len(data), "Completed shares")

    imp = load("imputations")
    cohort = load("cohort")
    keys = ["site", "endpoint", "contrast", "metric"]
    factors = [sites, endpoints, arms, metrics]
    grid(imp, keys + ["imputation"], factors + [draws])
    grid(cohort, keys, factors)
    check(imp.folds.eq(5).all() and imp.split_persons.eq(0).all() and imp.se.gt(0).all() and
          imp.analysis.eq("SA6").all() and cohort.analysis.eq("SA6").all(), "SA6 fold and variance checks")
    risks = imp.pivot(index=keys[:-1] + ["imputation"], columns="metric", values="estimate")
    close(risks.rd, risks.theta_shift - risks.theta_ref, "Paired risk difference")
    close(risks.log_rr, np.log(risks.theta_shift / risks.theta_ref), "Paired log ratio")
    site_rows = cohort.set_index(keys)
    for key, g in imp.groupby(keys):
        r = site_rows.loc[key]
        expected = expected_counts[key[:2]]
        close(g[totals], np.tile(expected, (10, 1)), "SA6 counts in each completion")
        close(r[totals], expected, "SA6 cohort counts")
        a = g.estimate.mean()
        u, b = (g.se ** 2).mean(), g.estimate.var()
        v = u + 1.1 * b
        se = np.sqrt(v)
        df = 9 * (v / (1.1 * b)) ** 2 if b else 1e30
        width = t.ppf(.975, df) * se
        compare(r, dict(estimate=a, m=10, within=u, between=b, total=v, se=se, df=df,
                        lower=a - width, upper=a + width, p_value=2 * t.sf(abs(a / se), df)),
                "SA6 Rubin pooling")

    old = read("lmtp_cohort")
    lag = read("temporal_cohort")
    hazards = csv("results/msm_hazards")
    meta = load("meta")
    meta_keys = ["analysis", "omitted", "endpoint", "contrast"]
    expected_rows = {(group, "ELSA" if group in ("SA7", "SA6_SA7") else "All", ep, arm)
                     for group, ep, arm in product(["primary", "SA6", "SA7", "SA6_SA7", "HRS_full",
                                                    "HRS_age65"], endpoints, arms)}
    expected_rows.update(product(["state3"], ["All"] + sites, endpoints, ["dual_step"]))
    expected_rows.update(product(["M3"], ["All"], endpoints, ["dual_step"]))
    expected_rows.update(product(["msm"], ["All", "CHARLS"], hazards.transition_class.unique(), ["both"]))
    idx = meta.set_index(meta_keys).index
    check(idx.is_unique and set(idx) == expected_rows and len(idx) == 58, "Exact sensitivity grid")
    for _, row in meta.iterrows():
        label = " ".join(row[meta_keys])
        name, omit, ep, arm = row[meta_keys]
        if name == "msm":
            z = hazards[(hazards.regime == arm) & (hazards.transition_class == ep) & (hazards.cohort != omit)]
            y, v = z.log_hr.values, z.se.values ** 2
            original = csv("results/msm_hazards_" + ("pooled" if omit == "All" else "without_charls"))
            ref = original[(original.transition_class == ep) & (original.regime == arm) &
                           (original.method == "REML")].iloc[0]
            close(row[["estimate", "lower", "upper", "p_value"]], ref[["hr", "lower", "upper", "p_value"]],
                  label + " original model")
        else:
            if name == "M3":
                z = lag[lag.analysis == "M3"]
            elif name in ("SA6", "SA6_SA7", "HRS_age65"):
                z = cohort
            else:
                z = old[old.analysis == ("state3" if name == "state3" else "primary")]
            z = z[(z.endpoint == ep) & (z.contrast == arm) & (z.metric == "rd") & (z.site != omit)]
            if name.startswith("HRS_"):
                z = z[z.site == "HRS"]
                check(row.k == 1 and row.method == "Rubin" and pd.isna(row.hk_p), label)
                fields0 = ["n", "observed", "estimate", "se", "lower", "upper", "p_value", "df"]
                close(row[fields0], z.iloc[0][fields0], label)
                continue
            close(row[["n", "observed"]], z[["n", "observed"]].sum(), label)
            y, v = z.estimate.values, z.total.values
        check(row.method == "REML" and row.metric == ("hr" if name == "msm" else "rd"), label)
        est = pool(y, v, "REML")
        df = len(y) - 1
        mu = est["estimate"]
        q = np.sum((y - mu) ** 2 / (v + est["tau2"]))
        factor = max(1., q / df)
        hk = est["se"] * np.sqrt(factor)
        width = t.ppf(.975, df) * hk
        est.update(df=df, q_re=q, hk_multiplier=factor, hk_se=hk, hk_lower=mu - width,
                   hk_upper=mu + width, hk_p=2 * t.sf(abs(mu / hk), df))
        if name == "msm":
            for f in ["estimate", "lower", "upper", "hk_lower", "hk_upper"]:
                est[f] = np.exp(est[f])
        compare(row, est, label + " REML and modified HKSJ")
    omitted = meta[(meta.analysis == "state3") & (meta.omitted != "All")]
    for ep in endpoints:
        check((omitted[omitted.endpoint == ep].hk_lower < 0).sum() == 4, "Omission uncertainty " + ep)

    ratios = load("ratios")
    ratio_keys = ["site", "arm", "imputation"]
    grid(ratios, ratio_keys, [sites, arms + ["natural", "dual_natural"], draws])
    saved = csv("results/stage1_lmtp_diagnostics")
    saved = saved[saved["mode"].eq("primary")]
    check(saved.groupby(ratio_keys).size().eq(20).all(), "Frozen density diagnostic rows")
    saved = saved[ratio_keys + ["observed", "max_ratio", "effective_n"]].drop_duplicates()
    linked = ratios.merge(saved, on=ratio_keys, suffixes=("", "_ref"), validate="one_to_one")
    check(len(linked) == 250 and linked.max_abs_error.lt(1e-8).all(), "All replayed densities")
    close(linked[["max_trim", "ess_trim", "observed"]],
          linked[["max_ratio", "effective_n", "observed_ref"]], "Saved weights")
    for r in ratios.itertuples():
        tail = np.fromstring(r.upper_tail, sep=" ")
        q = .999 * (r.n - 1)
        check(r.n == intervals.cohort.eq(r.site).sum() and len(tail) == r.n - int(q) and
              np.all(np.diff(tail) >= 0), "Order statistics")
        cap = tail[0] + (q - int(q)) * (tail[1] - tail[0])
        capped = np.minimum(tail, cap)

        def ess(weights):
            return (r.other_sum + weights.sum()) ** 2 / (r.other_squares + (weights ** 2).sum())

        close([r.max_raw, r.max_trim, r.ess_raw, r.ess_trim, r.n_capped],
              [tail.max(), cap, ess(tail), ess(capped), (tail > cap).sum()], "Density ratio diagnostics")
    return dict(fits=len(imp), pooled=len(meta), channel_cells=len(distribution), density_runs=len(ratios))


def verify_missingness():
    from route2_missingness import source_patterns
    expected=source_patterns().reset_index(drop=True)
    archived=pd.read_csv(ROOT/"results_route2"/"route2_missingness.csv")
    pd.testing.assert_frame_equal(archived,expected,check_dtype=False,check_exact=True)
    return {"population_cohort_rows":len(archived),"missing_prior":int(archived.loc[archived["sample"]=="impaired","prior_unknown"].sum())}


if __name__=="__main__":
    check(__debug__, "Use Python without optimisation")
    from verify_aa_stats import verify_aa_stats
    from verify_route2_archive import verify_route2
    from verify_alz_estimates import verify_new
    from verify_rev2_stats import verify_rev2
    for function in (verify_descriptive,verify_imputation_summary,verify_lmtp,verify_omissions,verify_msm,verify_route2,verify_missingness,verify_new,verify_final10,verify_rev2,verify_aa_stats):
        print(function.__name__,function(),flush=True)
    print("Numerical checks passed.")
