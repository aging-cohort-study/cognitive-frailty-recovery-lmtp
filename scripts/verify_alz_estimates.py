"""Recalculate history eligibility, contrasts, weight summaries, pooling and pathway checks."""
from pathlib import Path
from hashlib import md5
from itertools import product
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm, t, chi2


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data_clean"
FOLDER = ROOT / "results_route2"
SITES = ("HRS", "SHARE", "CHARLS", "ELSA", "MHAS")
OUTCOMES = ("alive_robust", "alive_domain_reduced")
CHANNELS = ("social_first_step", "digital_first_step", "social_minus_digital")
METRICS = ("theta_shift", "theta_ref", "rd", "log_rr")
KEY = ["analysis", "endpoint", "contrast", "metric", "site"]
COUNTS = ["n", "persons", "observed", "events"]


def check(test, label):
    if not test:
        raise AssertionError(label)


def close(actual, expected, label, atol=1e-10):
    np.testing.assert_allclose(np.asarray(actual, float), np.asarray(expected, float),
                               rtol=1e-7, atol=atol, err_msg=label, equal_nan=True)


def load(stem):
    return pd.read_csv(FOLDER / ("route2_" + stem + ".csv"), float_precision="round_trip")


def verify_history():
    selected = load("share_wave7_eligibility")
    path = DATA / "SHARE_impaired_episodes.csv"
    check(len(selected)==1976 and selected.episode_row.is_unique and
          selected.source_md5.eq(md5(path.read_bytes()).hexdigest()).all(), "SHARE selection source")
    report = load("temporal_retention").set_index("site")
    check(set(report.index)==set(SITES) | {"All"} and report.index.is_unique, "Retention grid")
    expected = {}
    for co in SITES:
        d = pd.read_csv(DATA / (co + "_impaired_episodes.csv"), dtype={"person_id":str})
        eligible = d[["state_prev", "soc_prev", "dig_prev"]].notna().all(axis=1)
        direct = eligible.copy()
        if co=="SHARE":
            sel = d.index.isin(selected.episode_row - 1)
            check(np.all(eligible[sel] & d.wave_start[sel].eq(8)) and sel.sum()==1976,
                  "Direct SHARE wave 7 history")
            raw = ROOT / "data_raw"
            if (raw / "SHARE_cov_extract.csv").is_file() and (raw / "SHARE_cf4_death.zip").is_file():
                soc = pd.read_csv(raw / "SHARE_cov_extract.csv",
                                  usecols=["merge_id","r7socyr","it004_w7"]).set_index("merge_id")
                with ZipFile(raw / "SHARE_cf4_death.zip") as z:
                    state = pd.read_csv(z.open("extract.csv"),
                                        usecols=["merge_id","Cognitive_frailty_four_w7"]).set_index("merge_id")
                rows = soc.join(state).reindex(d.person_id).reset_index(drop=True)
                tests = d.wave_start.eq(8) & rows.r7socyr.isin([0,1]) & rows.it004_w7.isin([1,5])
                tests &= rows.Cognitive_frailty_four_w7.isin(range(4))
                close(sel, tests, "SHARE selection from wave 7")
                close(d.soc_prev[sel],rows.r7socyr[sel],"Prior social")
                close(d.dig_prev[sel],rows.it004_w7[sel].eq(1),"Prior digital")
                close(d.state_prev[sel],rows.Cognitive_frailty_four_w7[sel],"Prior state")
            direct &= d.wave_start.eq(6) | sel
        x = d[direct & (co!="HRS")]
        incident = x.state_prev.eq(0)
        improved = x.state_prev.eq(3) & x.state_start.isin([1,2])
        years = dict(HRS={11:2012,12:2014,13:2016,14:2018,15:2020},
                     SHARE={6:2015,7:2017,8:2019,9:2022},CHARLS={2:2013,3:2015,4:2018},
                     ELSA={7:2014,8:2016,9:2018,10:2021},MHAS={4:2015,5:2018,6:2021})[co]
        gap = x.wave_next.map(years)-x.wave_start.map(years)
        close(gap.notna(),x.state_next.notna(),"Wave spacing")
        values = dict(total=len(d),social_pair=len(d.dropna(subset=["soc","soc_prev"])),
                      history=eligible.sum(),direct=direct.sum(),supported=int(co!="HRS"),
                      n=len(x),persons=x.person_uid.nunique(),observed=x.state_next.count(),
                      incident=incident.sum(),persistent=(~(incident | improved)).sum(),
                      improving=improved.sum(),gap2=gap.eq(2).sum(),gap3=gap.eq(3).sum(),
                      gap4=gap.eq(4).sum(),current_both=len(x.dropna(subset=["soc","dig"])),
                      current_social=x.soc.count(),lag2=len(x)*(co!="MHAS"),lag3=len(x)*(co=="MHAS"))
        close(report.loc[co,list(values)],list(values.values()),"History "+co)
        for model in ("channels","M0","M1","M2","M3"):
            if co=="HRS" and model not in ("M0","channels"):
                continue
            u = d if model in ("channels","M0") else x
            a = u.state_next.eq(0)
            b = a | (u.state_next.isin([1,2]) & u.state_start.eq(3))
            for ep, ev in zip(OUTCOMES,(a,b)):
                for arm in CHANNELS if model=="channels" else ("dual_step",):
                    for metric in METRICS:
                        expected[model,ep,arm,metric,co] = (len(u),u.person_uid.nunique(),
                                                            u.state_next.count(),ev.sum())
    close(report.loc["All"], report.loc[list(SITES)].sum(), "Retention totals")
    close(report.loc["All",["total","history","direct","n","persons","observed"]],
          [56617,29950,25279,20524,15800,15423],"History selection")
    return pd.DataFrame.from_dict(expected,orient="index",columns=COUNTS)


def pool(y,v,method):
    """Fit the REML variance from orthogonal error contrasts, with a zero boundary."""
    y, v = np.asarray(y,float), np.asarray(v,float)
    k = len(y)
    df = k-1
    tau = 0.
    if method=="REML":
        z = np.linalg.qr(np.ones((k,1)),mode="complete")[0][:,1:]
        eig, basis = np.linalg.eigh(z.T @ (v[:,None]*z))
        resid2 = (basis.T @ z.T @ y)**2
        def score(u):
            vv = eig + np.asarray(u)[...,None]
            return np.sum((vv-resid2)/vv**2,axis=-1)
        def loss(u):
            return np.sum(np.log(eig+u)+resid2/(eig+u))
        grid = np.r_[0.,np.geomspace(eig.min()*1e-12,2*max(eig.max(),resid2.max()),300)]
        val = score(grid)
        rises = np.where((val[:-1]<0) & (val[1:]>=0))[0]
        roots = [brentq(score,grid[i],grid[i+1],xtol=1e-23) for i in rises]
        tau = min([0.,*roots],key=loss)
    w = 1/(v+tau)
    mu = np.average(y,weights=w)
    se = w.sum()**(-.5)
    q = np.sum((y-np.average(y,weights=1/v))**2/v)
    typical = df / ((1/v).sum() - (1/v**2).sum()/(1/v).sum())
    h2 = 1 + tau/typical if method=="REML" else q/df
    i2 = max(0.,100*(1-1/h2)) if h2>0 else 0.
    return dict(k=k,estimate=mu,se=se,lower=mu-norm.ppf(.975)*se,upper=mu+norm.ppf(.975)*se,
                p_value=2*norm.sf(abs(mu/se)),tau2=tau,i2=i2,h2=h2,q=q,q_p=chi2.sf(q,df))


def verify_fits(expected):
    imp = load("temporal_imputations")
    site = load("temporal_cohort")
    meta = load("temporal_meta")
    check((len(imp),len(site),len(meta))==(2272,256,52),"Analysis grid sizes")
    for d,keys in [(imp,KEY+["imputation"]),(site,KEY)]:
        check(not d.duplicated(keys).any() and d.se.gt(0).all(),"Unique positive SEs")
        idx = d.set_index(KEY).index
        check(set(idx)==set(expected.index),"Analysis keys")
        close(d[COUNTS],expected.reindex(idx),"Analysis counts")
    check(imp.folds.eq(5).all() and imp.split_persons.eq(0).all(),"Disjoint folds")
    a = imp.pivot(index=[c for c in KEY if c!="metric"]+["imputation"],columns="metric",values="estimate")
    check(a.theta_shift.between(0,1).all() and a.theta_ref.between(0,1).all(),"Marginal risks")
    close(a.rd,a.theta_shift-a.theta_ref,"Paired RD")
    close(a.log_rr,np.log(a.theta_shift/a.theta_ref),"Paired log ratio")
    s,d,p = [a.xs(arm,level="contrast") for arm in CHANNELS]
    close(s.theta_ref,d.theta_ref,"Common natural course")
    close(p.theta_shift,s.theta_shift,"Social-first comparison")
    close(p.theta_ref,d.theta_shift,"Digital-first comparison")
    close(p.rd,s.rd-d.rd,"Paired first-step difference")
    original = load("lmtp_imputations")
    original = original[(original.analysis=="primary") & (original.contrast=="dual_step") &
                        original.endpoint.isin(OUTCOMES)].assign(analysis="M0")
    idx = KEY+["imputation"]
    old = original.set_index(idx)
    close(imp.set_index(idx).loc[old.index,["estimate","se"]],old[["estimate","se"]],"M0")
    table = site.set_index(KEY)
    for key,g in imp.groupby(KEY,sort=False):
        m = 1 if key[0]=="M3" else 10
        check(sorted(g.imputation)==list(range(1,m+1)),"Draw coverage")
        b = g.estimate.mean()
        within = (g.se**2).mean()
        between = g.estimate.var() if m>1 else 0.
        total = within + (1+1/m)*between
        se = total**.5
        df = ((m-1)*(total/((1+1/m)*between))**2 if between else (1e30 if m>1 else np.nan))
        dist = norm if m==1 else t(df)
        limit = dist.ppf(.975)*se
        stats = dict(m=m,estimate=b,within=within,between=between,total=total,se=se,
                     lower=b-limit,upper=b+limit,p_value=2*dist.sf(abs(b/se)))
        if np.isnan(df) or df<1e15:
            stats["df"] = df
        close(table.loc[key,list(stats)], list(stats.values()), "Draw combination "+str(key))
    group = ["analysis","endpoint","contrast"]
    pooled = meta.set_index(group+["omitted","method"])
    check(pooled.index.is_unique and meta.metric.eq("rd").all(),"Pooling grid")
    for key,g in site[site.metric.eq("rd")].groupby(group):
        drops = ["none","CHARLS","MHAS"] if key[0]=="channels" else ["none"]
        for omit,method in product(drops,["REML","FE"]):
            u = g[g.site.ne(omit)]
            row = pooled.loc[(*key,omit,method)]
            close(row[COUNTS],u[COUNTS].sum(),"Meta totals")
            stats = pool(u.estimate,u.total,method)
            close(row[list(stats)],list(stats.values()),"Independent pooling "+str(key),atol=2e-9)
    return dict(draws=len(imp),by_cohort=len(site),meta=len(meta))


def verify_support():
    raw = load("temporal_diagnostics")
    keys = ["analysis","site","contrast"]
    tab = load("temporal_support").set_index(keys)
    retain = load("temporal_retention").set_index("site")
    check(len(raw)==184 and len(tab)==22 and tab.index.is_unique and
          not raw.duplicated(keys+["imputation"]).any(), "Support keys")
    close(raw.effective_n,raw.sum_weight**2/raw.sum_squares,"Policy ESS")
    close(raw.ref_ess,raw.ref_sum_weight**2/raw.ref_sum_squares,"Natural ESS")
    check((raw.effective_n<=raw.nonzero+1e-9).all() and raw.effective_n.ge(1).all(),
          "Nonzero weight count")
    check((raw.max_weight**2<=raw.sum_squares+1e-8).all() and
          (raw.sum_squares<=raw.max_weight*raw.sum_weight+1e-8).all(),"Extreme weights")
    for key,g in raw.groupby(keys):
        model,co,arm = key
        n = retain.loc[co,"total" if model=="channels" else "n"]
        check(sorted(g.imputation)==list(range(1,2 if model=="M3" else 11)), "Support draws")
        close(g.mean_weight,g.sum_weight/n,"Mean weight")
        fields = dict(m=len(g),min_ess=g.effective_n.min(),mean_ess=g.effective_n.mean(),
            max_weight=g.max_weight.max(),max_floor_g=g.floor_g.max(),max_floor_obs=g.floor_obs.max(),
            min_ref_ess=g.ref_ess.min(),max_ref_weight=g.ref_max_weight.max())
        close(tab.loc[key,list(fields)],list(fields.values()),"Weight diagnostics")
    return len(raw)


def verify_decomposition():
    tab = load("cf_decomposition").set_index("site")
    shared = load("cf_shared_weights")
    check(tab.index.is_unique and set(tab.index)==set(SITES)|{"Common","Separate"} and
          len(shared)==50 and set(zip(shared.site,shared.imputation))==set(product(SITES,range(1,11))),
          "Pathway grid")
    close(shared.alive_robust + shared.cf_partial,shared.alive_domain_reduced,"Shared weight identity")
    close(shared.cf_partial,shared.cf_to_pf_only+shared.cf_to_ci_only,"Partial identity")
    source = load("lmtp_cohort")
    x = source[(source.analysis=="state3") & (source.contrast=="dual_step") & (source.metric=="rd")]
    check(x.groupby("endpoint").n.sum().eq(4953).all(),"State 3 population")
    m = x.groupby("endpoint").events.sum()
    close(m[["alive_robust","cf_partial","cf_to_pf_only","cf_to_ci_only","alive_domain_reduced"]],
          [217,919,802,117,1136],"State 3 events")
    for ep,col,wcol,ipw in [("alive_domain_reduced","any_rd","weight","ipw_any"),
                             ("alive_robust","full","full_weight","ipw_full"),
                             ("cf_partial","partial","partial_weight","ipw_partial")]:
        g = x[x.endpoint.eq(ep)].set_index("site").loc[list(SITES)]
        fitted = pool(g.estimate,g.total,"REML")
        w = 1/(g.total+fitted["tau2"])
        w = w/w.sum()
        if ep=="alive_domain_reduced":
            common = w
        close(tab.loc[list(SITES),wcol],w,"Inverse-variance weights")
        close(tab.loc[list(SITES),col],g.estimate,"Site-specific contrasts")
        close(tab.loc["Separate",col],fitted["estimate"],"Separate weights")
        close(tab.loc["Common",col],g.estimate@common,"Shared weights")
        avg = shared.groupby("site")[ep].mean().loc[list(SITES)]
        close(tab.loc[list(SITES),ipw],avg,"Weighted events")
        close(tab.loc["Common",ipw],avg@common,"Shared weighted events")
    close(tab.sum_rd,tab.full+tab.partial,"Sum of estimates")
    close(tab.gap,tab.any_rd-tab.sum_rd,"Discrepancy")
    close(tab.loc["Common","gap"],tab.loc[list(SITES),"gap"]@common,"Within-cohort residual")
    return len(shared)


def verify_new():
    output = verify_fits(verify_history())
    output["weight_checks"] = verify_support()
    output["shared_pathway_checks"] = verify_decomposition()
    return output


if __name__=="__main__":
    print(verify_new())
