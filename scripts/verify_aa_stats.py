"""Recalculate person-level variances, imputation pooling and cohort synthesis."""

from itertools import product
from math import fsum, sqrt
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.optimize import brentq
from scipy.stats import chi2, norm, t



ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results_age_and_ageing"
SITES = ("HRS", "SHARE", "CHARLS", "ELSA", "MHAS")
ENDPOINTS = ("alive_robust", "alive_domain_reduced")
DRAWS = range(1, 11)
TOL = 1e-10


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(name, keys, axes):
    data = read(OUT / ("aa_pw_mi_" + name + ".csv"))
    idx = data.set_index(keys).index
    check(idx.is_unique and set(idx) == set(product(*axes)), f"{name} coverage")
    check(not data.isna().any().any(), f"{name} missing cells")
    return data


def compare(row, expected, label):
    discrepancies = {}
    for field, ref in expected.items():
        error = abs(float(row[field]) - float(ref))
        check(error < TOL, f"{label} {field} difference {error:.12g}")
        discrepancies[field] = error
    return max(discrepancies.values())


def rubin(draws):
    """Combine paired differences, including between-draw uncertainty."""
    m = len(draws)
    effect = draws.estimate.to_numpy()
    mean = fsum(effect) / m
    within = fsum(draws.se.to_numpy() ** 2) / m
    between = fsum((effect - mean) ** 2) / (m - 1)
    extra = (1 + 1 / m) * between
    total = within + extra
    se = sqrt(total)
    df = (m - 1) * (total / extra) ** 2 if extra else 1e30
    half = t.ppf(.975, df) * se
    return dict(m=m, estimate=mean, within=within, between=between, total=total,
                se=se, df=df, lower=mean-half, upper=mean+half,
                p_value=2*t.sf(abs(mean/se), df))


def restricted_variance(y, v):
    """Diagonalize the covariance matrix of orthogonal Helmert contrasts."""
    contrasts = helmert(len(v))
    eigen, basis = np.linalg.eigh((contrasts * v) @ contrasts.T)
    squares = (basis.T @ contrasts @ y) ** 2

    def deviance(u):
        return np.sum(np.log(eigen + u) + squares / (eigen + u))

    def derivative(u):
        vv = eigen + np.asarray(u)[..., None]
        return np.sum((vv - squares) / vv**2, axis=-1)

    # Above the largest squared contrast all terms in the derivative are positive.
    grid = np.r_[0., np.geomspace(eigen.min()*1e-14, 2*max(eigen.max(), squares.max()), 1024)]
    score = derivative(grid)
    idx = np.flatnonzero((score[:-1] < 0) & (score[1:] >= 0))
    minima = [brentq(derivative, grid[i], grid[i+1], xtol=1e-25) for i in idx]
    return min([0., *minima], key=deviance)


def pool(y, v):
    y, v = np.array(y, float), np.array(v, float)
    df = len(y) - 1
    check(df > 0 and np.all(v > 0), "Cohort variances")
    tau2 = restricted_variance(y, v)
    w = 1 / (v + tau2)
    mu = np.average(y, weights=w)
    se = 1 / sqrt(w.sum())
    margin = norm.ppf(.975) * se
    fixed = 1 / v
    q = fixed @ (y - np.average(y, weights=fixed))**2
    h2 = 1 + tau2 * (fixed.sum() - fixed @ fixed / fixed.sum()) / df
    q_re = w @ (y - mu)**2
    multiplier = max(1., q_re / df)
    hk_se = se * sqrt(multiplier)
    half = t.ppf(.975, df) * hk_se
    return dict(k=len(y), df=df, estimate=mu, se=se, lower=mu-margin, upper=mu+margin,
                p_value=2*norm.sf(abs(mu/se)), tau2=tau2, q=q, q_p=chi2.sf(q, df),
                i2=100*(1 - 1/h2), h2=h2, q_re=q_re, hk_multiplier=multiplier,
                hk_se=hk_se, hk_lower=mu-half, hk_upper=mu+half, hk_p=2*t.sf(abs(mu/hk_se), df))


def check_consistency():
    audit = table("consistency_audit", ["site", "imputation"], [SITES, DRAWS])
    check(audit.seed.eq(12344 + audit.imputation).all(), "Audit seeds")
    metrics = ["soc", "dig", "state", "any", "sex", "edu"]
    for prefix in ("pre_", "post_"):
        counts = audit[[prefix + field for field in metrics]].to_numpy()
        check(np.all(counts >= 0) and np.all(counts == np.floor(counts)), "Conflict counts")
        if prefix == "post_":
            check(not np.any(counts), "Longitudinal conflicts after completion")
    eligible = {}
    for site in SITES:
        panel = pd.read_csv(ROOT / "data_clean" / f"{site}_impaired_episodes.csv",
                            dtype={"person_id": str}).sort_values(["person_id", "episode_k"])
        check(panel.cohort.eq(site).all() and panel.person_id.notna().all() and
              not panel.duplicated(["person_id", "episode_k"]).any(), f"{site} panel keys")
        grouped = panel.groupby("person_id", sort=False)
        adjacent = grouped.episode_k.diff().eq(1)
        repeated = panel.duplicated("person_id")
        rows = audit[audit.site.eq(site)]
        check(rows.adjacent_pairs.eq(adjacent.sum()).all() and
              rows.repeated_intervals.eq(repeated.sum()).all(), f"{site} pair counts")
        for field in ("sex", "edu"):
            check(grouped[field].nunique().le(1).all(), f"{site} observed {field}")
            missing = (repeated & (panel[field].isna() | grouped[field].shift().isna())).sum()
            check(rows["pre_" + field].le(missing).all(), f"{site} fixed attributes")
        for name, field in (("soc", "soc"), ("dig", "dig"), ("state", "state_start")):
            prior, lag = grouped[field].shift(), panel[name + "_prev"]
            use = adjacent & lag.isna() if site == "SHARE" else adjacent
            if site == "SHARE":
                check(prior[use].isna().all(), f"{site} fallback availability")
            else:
                check(not (use & prior.notna() & lag.notna() & prior.ne(lag)).any(),
                      f"{site} observed {field} mismatch")
            check(rows[name + "_pairs"].eq(use.sum()).all(), f"{site} {field} comparisons")
            possible = (use & (prior.isna() | lag.isna())).sum()
            check(rows["pre_" + name].le(possible).all(), f"{site} {field} conflict bounds")
        prior = rows[["pre_soc", "pre_dig", "pre_state"]]
        check(rows.pre_any.between(prior.max(axis=1), prior.sum(axis=1)).all() and
              rows.pre_any.le(adjacent.sum()).all(), f"{site} joint conflicts")
        robust = panel.state_next.eq(0)
        reduction = robust | (panel.state_start.eq(3) & panel.state_next.isin([1, 2]))
        for ep, event in zip(ENDPOINTS, (robust, reduction)):
            eligible[site, ep] = dict(n=len(panel), persons=grouped.ngroups,
                                      observed=panel.state_next.count(), events=event.sum())
    common = audit[~audit.site.eq("SHARE")]
    check(common.groupby("imputation").adjacent_pairs.sum().eq(12275).all(), "Shared waves")
    check(audit.groupby("imputation").repeated_intervals.sum().eq(16190).all(), "Repeat rows")
    check(common.pre_any.gt(0).any(), "Episodic comparison")
    print(audit.groupby("site")[["adjacent_pairs", "soc_pairs", "dig_pairs", "state_pairs",
          "pre_soc", "pre_dig", "pre_state", "pre_any", "post_any"]].sum().to_string())
    fallback = audit[audit.site.eq("SHARE")]
    check((common.adjacent_pairs.sum(), common.pre_any.sum()) == (122750, 19815),
          "Shared-wave comparison totals")
    check((fallback.soc_pairs.sum(), fallback.pre_any.sum()) == (270, 67),
          "SHARE fallback comparison totals")
    check(common.adjacent_pairs.sum() + fallback.soc_pairs.sum() == 123020
          and audit.post_any.sum() == 0, "Chronological boundary checks")
    return eligible


def comparators():
    base = ROOT / "results_route2"
    refs = {}
    for key, name, analysis in (("episodic_rd", "lmtp", "primary"),
                                ("fold_isolated_rd", "rev2", "SA_fold_mi")):
        data = read(base / ("route2_" + name + "_cohort.csv"))
        data = data[data.analysis.eq(analysis) & data.metric.eq("rd") &
                    data.contrast.eq("dual_step") & data.endpoint.isin(ENDPOINTS)]
        idx = data.set_index(["site", "endpoint"]).index
        check(idx.is_unique and set(idx) == set(product(SITES, ENDPOINTS)), key)
        for ep, omit in product(ENDPOINTS, ("All", "ELSA")):
            g = data[data.endpoint.eq(ep) & data.site.ne(omit)]
            refs.setdefault((ep, omit), {})[key] = pool(g.estimate, g.total)["estimate"]
    return refs


def check_estimates(eligible):
    keys = ["site", "endpoint"]
    draws = table("imputations", keys + ["imputation"], [SITES, ENDPOINTS, DRAWS])
    cohort = table("cohort", keys, [SITES, ENDPOINTS]).set_index(keys)
    meta = table("meta", ["endpoint", "omitted"], [ENDPOINTS, ("All", "ELSA")])
    for data in (draws, cohort, meta):
        check(data.analysis.eq("SA_person_wave_mi").all() & data.contrast.eq("dual_step").all()
              & data.metric.eq("rd").all(), "Target contrast")
    check(draws.seed.eq(12344 + draws.imputation).all(), "Imputation seeds")
    check(draws.folds.eq(5).all() & draws.split_persons.eq(0).all(), "Person-disjoint folds")
    check(draws.mi_events.ge(0).all() and draws.score_max_error.ge(0).all() and
          draws.score_max_error.lt(TOL).all(), "Validation score reconstruction")
    risk = draws[["shift", "reference"]]
    check(((risk > 0) & (risk < 1)).all().all(), "Risk bounds")
    check((draws.estimate - (draws["shift"] - draws.reference)).abs().lt(TOL).all(),
          "Paired risk difference")
    check(draws.sum_ss.gt(0).all() and draws.sum_rr.gt(0).all() and
          draws.sum_sr.pow(2).le(draws.sum_ss * draws.sum_rr).all(), "Covariance bounds")
    variance = (draws.sum_ss + draws.sum_rr - 2*draws.sum_sr) * draws.persons / (
        (draws.persons-1) * draws.n**2)
    check(draws.se.gt(0).all() and (draws.se - np.sqrt(variance)).abs().lt(TOL).all(),
          "Person-clustered standard errors")
    calculated = {}
    errors = []
    for key, g in draws.groupby(keys):
        counts = eligible[key]
        check(all(g[k].eq(v).all() for k, v in counts.items()), f"{key} event counts")
        calculated[key] = rubin(g)
        errors.append(compare(cohort.loc[key], {**counts, **calculated[key]}, f"{key} Rubin"))
    refs = comparators()
    for _, row in meta.iterrows():
        ep, omit = row.endpoint, row.omitted
        check(row.method == "REML" and row.profile_refit in (0, 1), "Meta-analysis method")
        selected = [(site, ep) for site in SITES if site != omit]
        y = [calculated[key]["estimate"] for key in selected]
        v = [calculated[key]["total"] for key in selected]
        result = pool(y, v)
        result.update({k: sum(eligible[key][k] for key in selected) for k in ("n", "observed")})
        result.update(refs[ep, omit])
        errors.append(compare(row, result, f"{ep} {omit} REML and modified HKSJ"))
    print(f"{len(draws)} paired estimates, {len(cohort)} Rubin summaries, {len(meta)} pooled rows")
    print(f"Maximum absolute discrepancy {max(errors):.12g}")


def check_audits():
    totals = load(OUT / "aa_contributor_breakdown.json")["totals"]
    compare(totals, dict(baseline_eligible=102032, baseline_impaired=25436,
            baseline_robust_later_impaired=8477, baseline_eligible_contributors=33913,
            delayed_entrants=6514, unique_contributors=40427, intervals=56617), "Contributors")
    visit = load(OUT / "aa_share_visit_scope_audit.json")
    compare(visit["interval_selected"], dict(robust=5231, lower_code=5988), "Visit selection")
    compare(visit["extra_wave7"], dict(robust=5390, lower_code=6165), "Visit expansion")
    compare(visit["share_interval1"], dict(unknown_without_wave8_interview=3868,
            r7iwstat_1_without_state_among_those=2396), "Interview scope")
    ages = load(OUT / "aa_mhas_age_audit.json")
    compare(ages, dict(recorded_pairs=3961,
            decreases=18, increases_ge10=14, min_change=-8, max_change=32,
            flagged_crossing_65=6, all_crossing_65=378), "Recorded ages")
    freq = read(OUT / "aa_mhas_age_audit.csv")
    crossed = freq.below65_to_ge65 + freq.ge65_to_below65
    down, up = freq.change_years.lt(0), freq.change_years.ge(10)
    check(freq.change_years.is_unique and (crossed + freq.same_side).eq(freq.persons).all(),
          "Age movement partition")
    compare(ages, dict(recorded_pairs=freq.persons.sum(), decreases=freq.persons[down].sum(),
            increases_ge10=freq.persons[up].sum(), min_change=freq.change_years.min(),
            max_change=freq.change_years.max(), all_crossing_65=crossed.sum(),
            flagged_crossing_65=crossed[down | up].sum(), decreases_crossing_65=crossed[down].sum(),
            increases_ge10_crossing_65=crossed[up].sum()), "Age table and summary")


def check_mapping():
    stem = "Public_Codebook_Variable_Mapping"
    mapping = read(ROOT / "docs" / (stem + ".csv"))
    notes = (ROOT / "docs" / (stem + ".md")).read_text(encoding="utf-8-sig")
    check(not mapping.isna().any().any() and
          not mapping.duplicated(["cohort", "wave", "item"]).any(), "Complete survey key")
    fields = {field for group in mapping.public_variables for field in group.split()} - {"—"}
    check(fields and all(f"`{x}`" in notes for x in fields), "Public variable names")
    check(set(mapping.cohort) == set(SITES), "Survey coverage")
    waves = {"HRS": range(10, 16), "SHARE": range(5, 10), "CHARLS": range(1, 5),
             "ELSA": range(6, 11), "MHAS": range(3, 7)}
    years = {"HRS": (2010, 2012, 2014, 2016, 2018, 2020), "SHARE": (2013, 2015, 2017, 2019, 2022),
             "CHARLS": (2011, 2013, 2015, 2018), "ELSA": (2012, 2014, 2016, 2018, 2021),
             "MHAS": (2012, 2015, 2018, 2021)}
    covariates = ("age", "sex", "edu", "marital", "income_q", "emp", "smoke", "drink",
                  "pa", "bmi_cat", "ncd", "lonely")
    for site, schedule in waves.items():
        subset = mapping[mapping.cohort.eq(site)]
        check(set(subset.wave) == set(schedule), f"{site} wave coverage")
        for wave, year in zip(schedule, years[site]):
            block = subset[subset.wave.eq(wave)]
            check(block.nominal_year.eq(year).all(), f"{site} wave {wave} calendar")
            sections = {"Frailty index": [f"FI{i:02d}" for i in range(1, 30)],
                        "Cognition": ["C1", "C2", "C3"]}
            if wave not in (schedule[0], schedule[-1]) and (site, wave) != ("SHARE", 7):
                sections["Covariates"] = covariates
            if wave < schedule[-1]:
                sections["Engagement"] = ["soc", "dig"]
            if wave > schedule[0]:
                sections["Mortality"] = ["status", "year"]
            check(block.section.eq("Diagnostic exclusion").any(),
                  f"{site} wave {wave} exclusions")
            for section, items in sections.items():
                rows = block[block.section.eq(section)]
                check(rows.item.is_unique and set(rows.item) == set(items),
                      f"{site} wave {wave} {section} fields")
    print(f"{len(mapping)} codebook rows and {len(fields)} distinct field names")


def verify_aa_stats():
    check(__debug__, "Run with assertion checking enabled")
    check_estimates(check_consistency())
    check_audits()
    check_mapping()
    return "Person-wave, contributor, visit, age and codebook checks passed."


if __name__ == "__main__":
    print(verify_aa_stats())
