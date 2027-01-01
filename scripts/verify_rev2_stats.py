"""Recalculate interval audits, paired variances, imputation and cohort pooling."""
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import norm, t

from verify_alz_estimates import check, pool


ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "results_route2"
WAVES = {"HRS": [11, 12, 13, 14, 15], "SHARE": [6, 8, 9], "CHARLS": [2, 3, 4],
         "ELSA": [7, 8, 9, 10], "MHAS": [4, 5, 6]}
SITES = tuple(WAVES)
ENDPOINTS = ("alive_robust", "alive_domain_reduced")
AGE = "SA_age65_refit"
FAIL = "SA_unassigned_fail"
ALL_FAIL = "SA_unassigned_all_fail"
WINDOW = "SA_share_w8_window"
NET = "SA_neg_income"
FOLD = "SA_fold_mi"
REFITS = {AGE: SITES, FAIL: SITES, ALL_FAIL: ("HRS",), WINDOW: ("SHARE",),
          NET: ("CHARLS", "MHAS", "ELSA"), FOLD: SITES}
COUNTS = ["n", "persons", "observed", "events"]
CHANGES = ["n", "changed_nonmissing", "missing_to_q1", "changed"]
CHANNELS = ("All", "0", "1", "2", "missing")
Z = norm.ppf(.975)


def read(stem, keys=None):
    df = pd.read_csv(FOLDER / ("route2_" + stem + ".csv"), float_precision="round_trip")
    if keys:
        df = df.set_index(keys)
        check(df.index.is_unique, stem + " duplicate keys")
    return df


def equal(actual, expected, label):
    np.testing.assert_allclose(np.asarray(actual, float), np.asarray(expected, float),
                               rtol=2e-8, atol=2e-12, equal_nan=False, err_msg=label)


def compare(row, expected, label):
    equal(row[list(expected)], list(expected.values()), label)


def raw_frame(site, fields):
    """Check all numeric input fields independently of the ranking algorithm."""
    key = "hrs_person_id" if site == "HRS" else "merge_id"
    base = ROOT / "data_raw"
    x = pd.read_csv(base / (site + "_cov_extract.csv"), dtype={key: str}, low_memory=False)
    x.columns = x.columns.str.lower()
    cols = x.select_dtypes(include="number").columns
    check(set(fields.index) == set(cols), site + " numeric variables")
    equal(fields.loc[cols, "n_raw"], len(x), site + " unrestricted extract")
    equal(fields.loc[cols, "nonmissing"], x[cols].count(), site + " reported amounts")
    equal(fields.loc[cols, "n_negative"], x[cols].lt(0).sum(), site + " negative fields")
    for column in cols:
        inc = "itot" in column
        row = fields.loc[column]
        check(row.income == int(inc), site + " income field")
        if not inc and row.n_negative:
            v, k = np.unique(x[column][x[column].lt(0)], return_counts=True)
            check(np.isin(v, np.arange(-18, 0)).all(), site + " non-income codes")
            check(row.missing_codes == " ".join(f"{int(a)}={b}" for a, b in zip(v, k)),
                  site + " response codes")
    with ZipFile(base / (site + "_cf4_death.zip")) as archive:
        with archive.open("extract.csv") as src:
            y = pd.read_csv(src, dtype={key: str})
    y.columns = y.columns.str.lower()
    for frame in (x, y):
        frame[key] = frame[key].str.strip().str.replace(r"\.0$", "", regex=True)
    if site == "MHAS":
        x = x[x.merge_scope.eq("person")].groupby(key, sort=False, as_index=False).first()
    return x.merge(y, how="left", on=key, validate="one_to_one", sort=False).set_index(key)


def income_ranks(series, person_ids, row, label):
    """Reproduce right-closed bins by binary search without using qcut."""
    values = series.dropna().to_numpy()
    nonnegative = values[values >= 0]
    compare(row, dict(n_full=len(series), full_nonnegative=len(nonnegative),
                      full_negative=len(values) - len(nonnegative)), label)
    a, b = [np.quantile(v, [.25, .50, .75], method="linear") for v in (nonnegative, values)]
    for i, pct in enumerate((25, 50, 75)):
        equal(row[[f"masked_p{pct}", f"retained_p{pct}", f"delta_p{pct}"]],
              [a[i], b[i], b[i] - a[i]], label)
    x = series.reindex(person_ids).to_numpy()
    q0 = np.where(x >= 0, np.searchsorted(a, x) + 1, 0)
    q1 = np.where(np.isfinite(x), np.searchsorted(b, x) + 1, 0)
    check(np.array_equal((q0 == 0) & (q1 == 1), x < 0), label)
    return q0, q1


def check_hrs(z, age, present, table, label):
    estimated = age.isna()
    under = age.fillna(z.age + 2).lt(65)
    unknown = z.cens.eq(0)
    for group, keep in (("50_64", under), ("65plus", ~under)):
        alive = keep & z.state_next.lt(4)
        compare(table.loc[group], dict(n=keep.sum(), age_approximated=(keep & estimated).sum(),
                known=(keep & ~unknown).sum(), deaths=(keep & z.state_next.eq(4)).sum(),
                living=alive.sum(), interviewed=(keep & present).sum(),
                living_interviewed=(alive & present).sum(),
                interviewed_unknown=(keep & present & unknown).sum(),
                not_interviewed_unknown=(keep & ~present & unknown).sum(),
                interviewed_unknown_age_approximated=(keep & estimated & present & unknown).sum()), label)
    return under


def check_window(z, row, label):
    wave7 = z.wave_next.eq(7) & z.state_next.lt(4)
    wave8 = z.wave_next.eq(8) & z.state_next.lt(4)
    death = z.state_next.eq(4)
    check((wave7 | wave8 | death).eq(z.cens).all(), label)
    compare(row, dict(n=len(z), w7_fallback=wave7.sum(), w8_living=wave8.sum(),
                      deaths=death.sum(), original_known=z.cens.sum(), fixed_known=(wave8 | death).sum()), label)


def check_audits():
    key = ["cohort", "wave_start"]
    tax = read("rev2_unknown_audit", key)
    net = read("rev2_negative_income_audit", key)
    changes = read("rev2_income_channels", key + ["channel"])
    totals = read("rev2_income_totals", "channel")
    fields = read("rev2_negative_fields", ["cohort", "variable"])
    hrs = read("rev2_hrs_waves", ["wave_end", "followup_age"])
    share = read("rev2_share_window", "population")
    idx = {(site, w) for site in SITES for w in WAVES[site][:-1]}
    check(set(tax.index) == set(net.index) == idx, "Complete audit waves")
    check(set(changes.index) == {(*k, c) for k in idx for c in CHANNELS}, "Channel grid")
    check(set(totals.index) == set(CHANNELS), "Channel margins")
    check(set(hrs.index) == set(product(range(12, 16), ("50_64", "65plus"))), "HRS grid")
    check(set(share.index) == {"eligible", "impaired"}, "SHARE grid")
    check(set(fields.index.get_level_values(0)) == set(SITES), "Source columns")
    parts = ["noninterview", "hrs_under65", "interviewed_unassigned"]
    equal(tax[parts].sum(axis=1), tax.unknown, "Unknown outcome partition")
    equal(tax[parts].sum(), [9540, 892, 4879], "Unobserved categories")
    equal(tax.groupby(level=0).interviewed_unassigned.sum().loc[list(SITES)],
          [1083, 1055, 1700, 294, 747], "Interviewed by cohort")
    equal(tax[["n", "known", "unknown"]].sum(), [56617, 41306, 15311], "All intervals")
    equal(net.n_negative, net.missing_to_q1, "Recovery of net losses")
    equal(net.negative_any_start, net.n_negative + net.negative_wrong_start, "Time alignment")
    equal(net.pct_negative, 100 * net.n_negative / net.n, "Negative percentages")
    equal(net.groupby(level=0).n_negative.sum().loc[list(SITES)], [0, 0, 34, 0, 39], "Same-wave income")
    equal(net[CHANGES].sum(), [56617, 132, 73, 205], "Movement totals")
    equal(changes.changed, changes.changed_nonmissing + changes.missing_to_q1, "Movement identity")
    check(changes[CHANGES].ge(0).all().all() and changes.changed.le(changes.n).all(), "Change bounds")
    equal(changes.groupby(level=2)[CHANGES].sum().sort_index(), totals[CHANGES].sort_index(), "Marginal sums")
    equal(hrs.living + hrs.deaths, hrs.known, "HRS deaths")
    equal(hrs.known + hrs.interviewed_unknown + hrs.not_interviewed_unknown, hrs.n, "HRS partition")
    expected = {}
    files = [ROOT / "data_raw" / (site + ext) for site in SITES
             for ext in ("_cov_extract.csv", "_cf4_death.zip")]
    raw = all(p.is_file() for p in files)
    check(raw or not any(p.is_file() for p in files), "Incomplete input directory")
    baseline = pd.read_csv(ROOT / "data_clean" / "ALL5_baseline_observed.csv",
                           usecols=["cohort", "wave_next", "state_next", "cens"])
    check_window(baseline[baseline.cohort.eq("SHARE")], share.loc["eligible"], "SHARE initial sample")
    for site in SITES:
        d = pd.read_csv(ROOT / "data_clean" / (site + "_impaired_episodes.csv"), dtype={"person_id": str})
        check(d.cohort.eq(site).all() and d.cens.eq(d.state_next.notna()).all(), site + " eligibility")
        check(not d.duplicated(["person_id", "wave_start"]).any(), site + " distinct episodes")
        waves = WAVES[site]
        if site == "SHARE":
            check_window(d[d.wave_start.eq(6)], share.loc["impaired"], "SHARE impaired")
        if raw:
            x = raw_frame(site, fields.loc[site])
            check(d.person_id.isin(x.index).all(), site + " respondent match")
            aligned = x.reindex(d.person_id).set_axis(d.index, axis=0)
        for start, end in zip(waves, waves[1:]):
            label = f"{site} W{start}"
            z = d[d.wave_start.eq(start)]
            u, q = tax.loc[site, start], net.loc[site, start]
            compare(u, dict(n=len(z), known=z.cens.sum(), unknown=z.state_next.isna().sum(), wave_end=end), label)
            equal(q.n, len(z), label)
            if site == "HRS":
                by_age = hrs.loc[end]
                equal(by_age[["n", "known", "not_interviewed_unknown"]].sum(),
                      u[["n", "known", "noninterview"]], label)
                equal(by_age.loc[["50_64", "65plus"], "interviewed_unknown"],
                      u[["hrs_under65", "interviewed_unassigned"]], label)
            else:
                equal(u.hrs_under65, 0, label)
            if raw:
                follow = aligned.loc[z.index]
                present = follow[f"inw{end}"].eq(1) | follow[f"r{end}iwstat"].eq(1)
                skip = pd.Series(False, index=z.index)
                if site == "HRS":
                    age = follow.get(f"r{end}agey_e", pd.Series(np.nan, index=z.index))
                    skip = check_hrs(z, age, present, hrs.loc[end], label)
                miss = z.state_next.isna()
                equal(u[parts], [(miss & ~present).sum(), (miss & present & skip).sum(),
                                 (miss & present & ~skip).sum()], label + " classification")
                col = {"SHARE": f"hh{start}itothhinc", "CHARLS": f"hh{start}itot"}.get(site, f"h{start}itot")
                check(col == q.variable, label + " income source")
                equal(q.negative_any_start, aligned[col].lt(0).sum(), label + " all-wave join")
                old, new = income_ranks(x[col], z.person_id, q, label)
                equal(old, z.income_q.fillna(0), label + " original quartiles")
            rows = changes.loc[(site, start, slice(None)), :]
            equal(rows.iloc[rows.index.get_level_values(2) != "All"][CHANGES].sum(), q[CHANGES], label)
            equal(changes.loc[site, start, "All"][CHANGES], q[CHANGES], label)
            for c in CHANNELS:
                mask = (z.person_id.notna() if c == "All" else z.dual_score.isna()
                        if c == "missing" else z.dual_score.eq(int(c)))
                cell = changes.loc[site, start, c]
                equal(cell.n, mask.sum(), label + " count " + c)
                if raw:
                    moved = mask.to_numpy() & (old != new)
                    equal(cell[CHANGES], [mask.sum(), (moved & (old > 0)).sum(),
                          (moved & (old == 0)).sum(), moved.sum()], label + " reranked " + c)
        for a in REFITS:
            frame = d[d.age.ge(65)] if a == AGE else d
            if a == WINDOW and site == "SHARE":
                remove = frame.wave_start.eq(6) & frame.wave_next.eq(7) & frame.state_next.lt(4)
                outcome = frame.state_next.mask(remove)
            else:
                outcome = frame.state_next
            known = outcome.count()
            if a in (FAIL, ALL_FAIL):
                known += tax.loc[site].interviewed_unassigned.sum()
                if a == ALL_FAIL:
                    known += tax.loc[site].hrs_under65.sum()
            full = outcome.eq(0)
            partial = frame.state_start.eq(3) & outcome.isin([1, 2])
            for ep, events in zip(ENDPOINTS, (full, full | partial)):
                expected[a, site, ep] = dict(n=len(frame), persons=frame.person_id.nunique(),
                                             observed=known, events=events.sum(), min_age=frame.age.min())
    return expected, raw


def verify_rev2():
    expected, raw = check_audits()
    keys = ["analysis", "site", "endpoint"]
    imp = read("rev2_imputations")
    cohort = read("rev2_cohort", keys)
    meta = read("rev2_meta", ["analysis", "endpoint"])
    for df in (imp, cohort, meta):
        check(df.contrast.eq("dual_step").all() and df.metric.eq("rd").all(), "Paired policy contrast")
    grid = {(a, site, ep, j) for a, sites in REFITS.items()
            for site, ep, j in product(sites, ENDPOINTS, range(1, 11))}
    index = imp.set_index(keys + ["imputation"]).index
    check(index.is_unique and set(index) == grid, "Refit coverage")
    check(set(cohort.index) == set(expected), "Within-cohort grid")
    labels = [*REFITS, "SA_age65_no_elsa", "HRS_age65_refit"]
    check(set(meta.index) == set(product(labels, ENDPOINTS)), "Pooled grid")
    check(imp.folds.eq(5).all() and imp.split_persons.eq(0).all(), "Person-disjoint folds")
    equal(imp.mi_groups, np.where(imp.analysis.eq(FOLD), 5, 1), "Imputation partitions")
    check(imp.mi_events.ge(0).all() and imp.se.gt(0).all(), "Event and variance bounds")
    check((imp[["shift", "reference"]].gt(0) & imp[["shift", "reference"]].lt(1)).all().all(),
          "Marginal risks")
    equal(imp.estimate, imp["shift"] - imp.reference, "Within-draw paired difference")
    check(imp.sum_ss.gt(0).all() and imp.sum_rr.gt(0).all() and
          imp.sum_sr.pow(2).le(imp.sum_ss * imp.sum_rr).all(), "Valid cluster cross-products")
    variance = (imp.sum_ss + imp.sum_rr - 2 * imp.sum_sr) * imp.persons / ((imp.persons - 1) * imp.n ** 2)
    equal(imp.se, np.sqrt(variance), "Centered person-sum variance of the paired contrast")
    primary = read("lmtp_imputations")
    primary = primary[primary.analysis.eq("primary") & primary.contrast.eq("dual_step") &
                      primary.metric.eq("rd") & primary.endpoint.isin(ENDPOINTS)]
    draws = pd.concat([imp, primary], ignore_index=True).groupby(keys)
    calculated = {}
    for (a, site, ep), target in expected.items():
        source = a if site in REFITS[a] else FAIL if a == ALL_FAIL else "primary"
        row = cohort.loc[a, site, ep]
        label = f"{a} {site} {ep}"
        check(row.source_analysis == source, label + " source")
        g = draws.get_group((source, site, ep))
        check(sorted(g.imputation) == list(range(1, 11)), label + " ten imputations")
        for k, v in target.items():
            if k != "min_age" or source != "primary":
                equal(g[k], v, label + " " + k)
        compare(row, {k: target[k] for k in COUNTS}, label)
        mu = g.estimate.mean()
        within, between = g.se.pow(2).mean(), g.estimate.var(ddof=1)
        v = within + 1.1 * between
        df = 9 * (v / (1.1 * between)) ** 2 if between else 1e30
        se = np.sqrt(v)
        width = t.ppf(.975, df) * se
        result = dict(m=10, estimate=mu, within=within, between=between, total=v, df=df, se=se,
                      lower=mu - width, upper=mu + width, p_value=2 * t.sf(abs(mu / se), df),
                      wald_lower=mu - Z * se, wald_upper=mu + Z * se)
        compare(row, result, label + " Rubin variance and limits")
        calculated[a, site, ep] = result
    for (a, ep), row in meta.iterrows():
        label = f"{a} {ep}"
        omitted = "ELSA" if a == "SA_age65_no_elsa" else "All"
        check(row.omitted == omitted, label + " exclusion")
        base = a if a in REFITS else AGE
        sites = ["HRS"] if a == "HRS_age65_refit" else [s for s in SITES if s != omitted]
        for k in ("n", "observed"):
            equal(row[k], sum(expected[base, s, ep][k] for s in sites), label + " " + k)
        group = [calculated[base, site, ep] for site in sites]
        if len(group) == 1:
            check(row.method == "Rubin" and row.k == 1 and
                  row[["hk_se", "hk_lower", "hk_upper", "hk_p"]].isna().all(), label + " single site")
            compare(row, {k: group[0][k] for k in ("estimate", "se", "lower", "upper", "p_value",
                                                   "df", "wald_lower", "wald_upper")}, label)
            continue
        check(row.method == "REML", label + " REML")
        y = np.array([r["estimate"] for r in group])
        v = np.array([r["total"] for r in group])
        fit = pool(y, v, "REML")
        mu, df = fit["estimate"], len(sites) - 1
        q = np.sum((y - mu) ** 2 / (v + fit["tau2"]))
        floor = max(1., q / df)
        se = fit["se"] * np.sqrt(floor)
        margin = t.ppf(.975, df) * se
        fit.update(df=df, q_re=q, hk_multiplier=floor, hk_se=se, hk_lower=mu - margin,
                   hk_upper=mu + margin, hk_p=2 * t.sf(abs(mu / se), df),
                   wald_lower=fit["lower"], wald_upper=fit["upper"])
        compare(row, fit, label + " normal and modified HKSJ")
    return dict(raw_extracts_checked=raw, wave_pairs=sum(len(w) - 1 for w in WAVES.values()),
                paired_draws=len(imp), cohort_rows=len(cohort), meta_rows=len(meta),
                negative_at_start=73, reranked=205, unknown=15311)


if __name__ == "__main__":
    print(verify_rev2())
