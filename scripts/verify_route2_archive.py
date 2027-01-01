"""Numerical checks for the domain-count endpoint and restricted life tables.

Use from the extracted analysis root via scripts/verify_analysis_outputs.py. No
imputation chains, fitted R objects or individual predictions are required.
"""
from itertools import product

import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.stats import t

from verify_analysis_outputs import (
    ROOT, RESULTS, CLEAN, COHORTS, LINKED, KEYS, PRIMARY, ODDS, JOINT,
    GROUPS, REGIMES, STARTS, AGES, LIFE_KEYS, read, check, close, finite,
    verify_meta, verify_rubin, verify_pairs, verify_joint, evalue,
)

FOLDER = ROOT / "results_route2"
ALL = ("alive_robust", "alive_domain_reduced", "alive_improved")
PATHS = ("cf_partial", "cf_to_pf_only", "cf_to_ci_only")
TOTALS = ["n", "persons", "observed", "events"]
POOLED_METRICS = ["rd", "log_rr", "excess_rd", "reri"]


def load(tag, keys):
    return read("route2_" + tag + ".csv", FOLDER, keys)


def verify_counts():
    base = read("ALL5_baseline_observed.csv", CLEAN, ["person_uid"])
    d = pd.concat([read(f"{co}_impaired_episodes.csv", CLEAN,
                        ["person_uid", "episode_k"]) for co in COHORTS], ignore_index=True)
    a, b = d.state_start, d.state_next
    check(a.isin([1, 2, 3]).all() and b.dropna().isin(range(5)).all(), "State support")
    close(d.alive_improved, b.lt(a).astype(float).where(b.notna()), "Ordered endpoint")
    close(d.alive_robust, b.eq(0).astype(float).where(b.notna()), "Robust endpoint")
    # Enumerate successful transitions explicitly, independently of state coding.
    reduced = b.eq(0) | (a.eq(3) & b.isin([1, 2]))
    d["alive_domain_reduced"] = reduced.astype(float).where(b.notna())
    for ep in ALL:
        d[ep.replace("alive_", "survivor_")] = d[ep].where(b.lt(4))
    for ep, states in zip(PATHS, ([1, 2], [1], [2])):
        d[ep] = b.isin(states).astype(float).where(a.eq(3) & b.notna())
    switch = d.alive_improved - d.alive_domain_reduced
    close(switch.fillna(0), a.eq(2) & b.eq(1), "Lateral-switch difference")
    close([len(d), b.count(), b.isna().sum(), b.eq(4).sum(), switch.sum(),
           (a.eq(1) & b.eq(2)).sum(), *d[list(ALL + PATHS)].sum()],
          [56617, 41306, 15311, 7090, 388, 350, 8197, 9116, 9504, 919, 802, 117],
          "Interval endpoints")
    counts = load("denominator_audit", ["cohort"]).set_index("cohort")
    trans = load("episode_transitions", ["cohort", "state_start"]).set_index(["cohort", "state_start"])
    check(set(counts.index) == set(COHORTS) | {"All"} and
          set(trans.index) == set(product(counts.index, [1, 2, 3])), "Flow grid")
    for co in counts.index:
        x = d if co == "All" else d[d.cohort.eq(co)]
        y = base if co == "All" else base[base.cohort.eq(co)]
        ids = set(x.person_uid)
        initial = y[y.state_start.gt(0)]
        check(set(initial.person_uid) == set(x[x.episode_k.eq(1)].person_uid), "Baseline episodes")
        follow = initial.ever_reverted_robust.notna()
        close(follow, initial.ever_alive_improved.notna(), "Benchmark outcome completeness")
        eligible = y.person_uid.isin(ids)
        expected = dict(baseline=len(y), baseline_impaired=len(initial), benchmark=follow.sum(),
                        without_follow_up=(~follow).sum(), contributors=len(ids),
                        baseline_eligible=eligible.sum(), initially_robust=(eligible & y.state_start.eq(0)).sum(),
                        delayed=len(ids - set(y.person_uid)), intervals=len(x), known=x.state_next.count(),
                        unknown=x.state_next.isna().sum(), deaths=x.state_next.eq(4).sum(),
                        robust=x.alive_robust.sum(), reduced=x.alive_domain_reduced.sum(),
                        ordered=x.alive_improved.sum())
        close(counts.loc[co, list(expected)], list(expected.values()), "Denominators " + co)
        for state, g in x.groupby("state_start"):
            targets = g.state_next
            values = {f"to_{s}": targets.eq(s).sum() for s in range(5)}
            values.update(unknown=targets.isna().sum(), known=targets.count(), n=len(targets))
            close(trans.loc[(co, state), list(values)], list(values.values()), f"Flow {co} {state}")
    return d


def estimation_grid(d):
    masks = {
        "primary": d.age.ge(50), "country": d.age.ge(50), "SA1": d.episode_k.eq(1),
        "SA2": d.age.ge(50), "SA3": d.age.ge(50), "SA4": d.age.ge(50), "SA5": d.age.ge(60),
        "age50_64": d.age.lt(65), "age65_74": d.age.ge(65) & d.age.lt(75),
        "age75plus": d.age.ge(75), "male": d.sex.eq(0), "female": d.sex.eq(1),
        **{f"state{i}": d.state_start.eq(i) for i in range(1, 4)}
    }
    check(set(GROUPS) <= set(masks), "Subgroup grid")
    expected = {}
    for analysis, mask in masks.items():
        endpoints = ALL
        if analysis == "SA2":
            endpoints = ("alive_robust",)
        if analysis == "SA3":
            endpoints = tuple(x.replace("alive_", "survivor_") for x in ALL)
        if analysis == "state3":
            endpoints = ALL + PATHS
        contrasts = PRIMARY + (ODDS + JOINT if analysis == "primary" else [])
        cells = list(product(contrasts, ("theta_shift", "theta_ref", "rd", "log_rr")))
        if analysis == "primary":
            cells += [("interaction", "reri"), ("interaction", "excess_rd")]
        sites = d.loc[mask].groupby("country" if analysis == "country" else "cohort")
        check(sites.ngroups == (21 if analysis == "country" else 5), "Site grid")
        for site, x in sites:
            for ep in endpoints:
                n = [len(x), x.person_uid.nunique(), x[ep].count(), x[ep].sum()]
                expected.update({(analysis, ep, site, contrast, metric): n for contrast, metric in cells})
    return pd.DataFrame.from_dict(expected, orient="index", columns=TOTALS)


def verify_display(tab):
    rr = tab.metric.eq("log_rr")
    for field in ("estimate", "lower", "upper"):
        close(tab["display_" + field], np.where(rr, np.exp(tab[field]), tab[field]),
              "Displayed " + field)
    if "e_value" in tab:
        x = tab[rr]
        close(x.e_value, evalue(x.display_estimate), "E-value")
        bound = np.maximum(x.display_lower, np.minimum(1., x.display_upper))
        close(x.e_ci, evalue(bound), "E-value nearest limit")


def verify_estimates(d):
    keys = [k for k in KEYS if k != "site"]
    omkeys = [k for k in keys if k != "analysis"]
    imps = load("lmtp_imputations", KEYS + ["imputation"])
    cohort = load("lmtp_cohort", KEYS)
    meta = load("lmtp_meta", keys + ["method"])
    omit = load("primary_omission", omkeys + ["method", "omitted"])
    pathways = load("cf_pathways", keys + ["method"])
    expected = estimation_grid(d)
    for tab in (imps, cohort):
        finite(tab, ["estimate", "se", *TOTALS], "Model values")
        ix = tab.set_index(KEYS).index
        check(set(ix) == set(expected.index), "Complete estimation grid")
        close(tab[TOTALS], expected.reindex(ix), "Endpoint denominators")
    check(imps.folds.eq(5).all() and imps.split_persons.eq(0).all(), "Fold integrity")
    check(imps.se.ge(0).all() and cohort.se.gt(0).all(), "Uncertainty")
    # Every pre-existing comparison remains available at the original precision.
    ref = read("stage1_lmtp_imputations.csv", keys=KEYS + ["imputation"])
    ix = KEYS + ["imputation"]
    old = ref.set_index(ix)
    close(imps.set_index(ix).loc[old.index, ["estimate", "se"]], old[["estimate", "se"]],
          "Preserved estimates", rtol=1e-11, atol=1e-13)
    pairs = verify_pairs(imps)
    covariance = verify_joint(FOLDER, imps, "route2", 150)
    rubin = verify_rubin(imps, cohort)
    for tab in (cohort, meta, omit, pathways):
        verify_display(tab)
    check(set(meta.method) == set(omit.method) == {"FE", "REML"}, "Pooling methods")
    effects = cohort[cohort.metric.isin(POOLED_METRICS)]
    stats = verify_meta(effects, meta, keys)
    check(set(omit.omitted) == set(COHORTS) and omit.k.eq(4).all(), "Cohort omissions")
    full = effects[effects.analysis.eq("primary")]
    for co, subset in omit.groupby("omitted"):
        verify_meta(full[full.site.ne(co)], subset, omkeys)
    idx = keys + ["method"]
    state3 = meta.loc[meta.analysis.eq("state3")].set_index(idx).sort_index()
    actual = pathways.set_index(idx).sort_index()
    check(actual.index.equals(state3.index), "Pathway contrast keys")
    for key in state3.select_dtypes(include="number"):
        close(actual[key], state3[key], "Cognitive frailty pathways " + key)
    return dict(imputations=len(imps), pairs=pairs, joint_covariances=covariance,
                rubin=rubin, pools=stats, omissions=len(omit), pathways=len(pathways))


def forward_occupancy(co):
    """Reintegrate all 500 draws forwards and check the fitted point with SciPy."""
    from msm_lifetable import step
    folder = RESULTS / "msm_models"
    ix = read(f"{co}_idx.csv", folder)
    fields = ["age10", "female", "education", *REGIMES[1:]]
    center = read(f"{co}_center.csv", folder)[fields].to_numpy()
    index = ix[["log_rate", *fields]].to_numpy(int) - 1
    src = ix.from_state.to_numpy(int) - 1
    dst = ix.to_state.to_numpy(int) - 1
    with np.load(folder / f"{co}_draws.npz", allow_pickle=False) as z:
        pars = z["beta"][:, index]
        initial = z["weights"][AGES.index(65)].transpose(1, 0, 2)
        point_q = z["point_Q"]
    p = np.broadcast_to(initial, (501, 4, 6, 3, 4)).copy()
    years = np.zeros_like(p)
    diag = np.arange(4)
    for age in range(65, 105):
        design = np.array([[(age-65)/10, sex, edu, reg == 1, reg == 2, reg == 3]
                           for reg, sex, edu in product(range(4), range(2), range(3))]) - center
        x = np.c_[np.ones(24), design]
        rates = np.exp(x @ pars.swapaxes(1, 2)).reshape(501, 4, 6, -1)
        q = np.zeros((501, 4, 6, 5, 5))
        q[..., src, dst] = rates
        q[..., diag, diag] = -q[..., :4, :].sum(axis=-1)
        close(q[0], point_q[age-50], "Age-specific intensity", atol=1e-10)
        prob, area = step(q[..., :4, :4])
        block = np.zeros((4, 6, 10, 10))
        block[..., :5, :5] = q[0]
        block[..., :5, 5:] = np.eye(5)
        direct = expm(block)
        close(prob[0], direct[..., :4, :4], "Forward transition probabilities")
        close(area[0], direct[..., :4, 5:9], "Forward occupancy integral")
        years += p @ area
        p = p @ prob
        end = age + 1
        if end not in (70, 75, 85, 105):
            continue
        result = years.sum(axis=2).transpose(0, 2, 1, 3)
        total = result.sum(axis=-1)
        free = result[..., :3].sum(axis=-1)
        check((result >= 0).all() and (total <= end-65+1e-9).all(), "Occupancy bounds")
        for name, values in {"TLE": total, "CFFLE": free, "RHLE": result[..., 0],
                             "SINGLE": result[..., 1:3].sum(axis=-1), "CF_YEARS": result[..., 3],
                             "CFFLE_pct": 100 * free/total}.items():
            for i, start in enumerate(STARTS):
                for r, regime in enumerate(REGIMES):
                    for typ in (["level", "gain"] if r else ["level"]):
                        a = values[:, i, r]
                        if typ == "gain":
                            a = a - values[:, i, 0]
                        key = co, 65, end-65, end, start, regime, typ, name
                        yield key, [a[0], a[1:].std(ddof=1), *np.quantile(a[1:], [.025, .975])]


def verify_life_pools(estimates, pooled, keys):
    check(set(pooled.method) == {"FE", "REML"}, "Life-table pooling methods")
    stats = verify_meta(estimates.assign(total=estimates.se**2), pooled, keys)
    match = estimates.merge(pooled, on=keys, suffixes=("_site", ""))
    match["resid"] = (match.estimate_site - match.estimate)**2 / (match.se_site**2 + match.tau2)
    df = pooled.k.to_numpy() - 1
    idx = keys + ["method"]
    residuals = match.groupby(idx).resid.sum().reindex(pooled.set_index(idx).index).to_numpy()
    scale = np.maximum(1., residuals / df)
    se = pooled.se * np.sqrt(scale)
    margin = t.ppf(.975, df) * se
    close(pooled.hksj_df, df, "Hartung-Knapp degrees of freedom")
    close(pooled.hksj_scale, scale, "Modified variance factor")
    close(pooled.hksj_se, se, "Modified standard error")
    close(pooled.hksj_lower, pooled.estimate - margin, "Modified lower limit")
    close(pooled.hksj_upper, pooled.estimate + margin, "Modified upper limit")
    close(pooled.hksj_p_value, 2*t.sf(abs(pooled.estimate/se), df), "Modified P value")
    return stats


def verify_horizons():
    keys = ["age", "horizon", "upper_age", "start", "regime", "contrast", "measure"]
    name = "restricted_life_expectancy_"
    cohort = load(name + "cohort", ["cohort"] + keys)
    full = load(name + "pooled", keys + ["method"])
    omit = load(name + "omission", keys + ["method", "omitted"])
    check((len(cohort), len(full), len(omit)) == (2016, 1008, 4032), "Life-table dimensions")
    check(all(d.B.eq(500).all() for d in (cohort, full, omit)), "Draw count")
    check(set(omit.omitted) == LINKED, "Omitted mortality cohorts")
    cols = ["estimate", "se", "lower", "upper"]
    ix = ["cohort", *LIFE_KEYS]
    legacy = read("msm_life_expectancy.csv", keys=ix).query("age==65").set_index(ix)
    last = cohort[cohort.upper_age.eq(105)].set_index(ix)
    err = abs(last.loc[legacy.index, cols] - legacy[cols]).to_numpy().max()
    check(err < 1e-12, "Horizon 105 mismatch")
    expected = pd.DataFrame.from_dict(
        {k: a for co in sorted(LINKED) for k, a in forward_occupancy(co)},
        orient="index", columns=cols)
    actual = cohort.set_index(["cohort", *keys])
    check(set(actual.index) == set(expected.index), "Life-table keys")
    close(actual[cols], expected.reindex(actual.index), "Forward life tables", rtol=1e-8, atol=2e-10)
    stats = verify_life_pools(cohort, full, keys)
    for co, subset in omit.groupby("omitted"):
        verify_life_pools(cohort[cohort.cohort.ne(co)], subset, keys)
    return dict(cohort=len(cohort), pooled=stats, omitted=len(omit), max_age105_error=float(err))


def verify_route2():
    d = verify_counts()
    return dict(intervals=len(d), policies=verify_estimates(d), life=verify_horizons())


if __name__ == "__main__":
    print(verify_route2())
