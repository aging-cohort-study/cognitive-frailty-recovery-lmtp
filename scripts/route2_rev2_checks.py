"""Audit linked intervals and prepare alternative analyses from local extracts."""
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW, CLEAN = ROOT / "data_raw", ROOT / "data_clean"
OUT = ROOT / "results_route2"
WORK = OUT / "rev2_work"
WAVES = {"HRS": (11, 12, 13, 14, 15), "SHARE": (6, 8, 9),
         "CHARLS": (2, 3, 4), "ELSA": (7, 8, 9, 10), "MHAS": (4, 5, 6)}
IDENTIFIERS = {"person_id": str, "person_uid": str}


def read_inputs(cohort, negatives):
    key = "hrs_person_id" if cohort == "HRS" else "merge_id"
    x = pd.read_csv(RAW / f"{cohort}_cov_extract.csv", dtype={key: str}, low_memory=False)
    with ZipFile(RAW / f"{cohort}_cf4_death.zip") as archive:
        with archive.open("extract.csv") as src:
            y = pd.read_csv(src, dtype={key: str}, low_memory=False)
    for z in (x, y):
        z.columns = z.columns.str.lower()
        z[key] = z[key].str.strip().str.replace(r"\.0$", "", regex=True)
    # Enumerate every numeric field before person-scope selection or recoding.
    for col in x.select_dtypes(include="number"):
        v = x[col]
        neg = v[v.lt(0)]
        inc = "itot" in col
        if not inc and len(neg):
            assert cohort in ("ELSA", "SHARE") and neg.isin(range(-18, 0)).all()
        codes = "" if inc else " ".join(f"{int(k)}={n}" for k, n in neg.value_counts().sort_index().items())
        negatives.append(dict(cohort=cohort, variable=col, income=int(inc), n_raw=len(x),
                              nonmissing=v.count(), n_negative=len(neg), missing_codes=codes,
                              treatment="retain net amount" if inc else "mask negative codes"))
    if cohort == "MHAS":
        x = x.loc[x.merge_scope.eq("person")].copy()
        assert x[key].notna().all()
        x = x.groupby(key, sort=False, as_index=False).first()
    assert x[key].notna().all() and y[key].notna().all()
    assert x[key].is_unique and y[key].is_unique and y[key].isin(x[key]).all()
    unknown = x.loc[~x[key].isin(y[key])]
    if not unknown.empty:
        assert cohort == "HRS"
        assert unknown.drop(columns=[key, "raeducl"]).isna().all().all()
    full = x.merge(y, on=key, how="inner", validate="one_to_one", sort=False).set_index(key)
    assert len(full) == len(y)
    d = pd.read_csv(CLEAN / f"{cohort}_impaired_episodes.csv", dtype=IDENTIFIERS)
    assert d.person_id.isin(full.index).all() and d.cohort.eq(cohort).all()
    assert not d.duplicated(["person_id", "episode_k"]).any()
    assert d.state_next.notna().eq(d.cens).all()
    # Keep the complete covariate frame for income ranks, including any
    # records that have no corresponding state archive entry.
    return d, full, x.set_index(key)


def audit_income(cohort, wave, full, z, cutpoints, changes, all_ids):
    col = {"SHARE": f"hh{wave}itothhinc", "CHARLS": f"hh{wave}itot"}.get(cohort, f"h{wave}itot")
    x = full[col]
    old, masked = pd.qcut(x.mask(x.lt(0)), 4, labels=False, retbins=True)
    new, retained = pd.qcut(x, 4, labels=False, retbins=True)
    q0, q1 = z.person_id.map(old + 1), z.person_id.map(new + 1)
    assert np.array_equal(q0, z.income_q, equal_nan=True)
    loss = z.person_id.map(x).lt(0)
    recovered = q0.isna() & q1.eq(1)
    assert loss.eq(recovered).all() and q1.isna().eq(z.person_id.map(x).isna()).all()
    moved = q0.notna() & q1.ne(q0)
    # An all-wave join repeats each person's entire income history on each
    # interval. Only values at the actual interval start contribute.
    all_waves = all_ids.map(x).lt(0).sum()
    assert loss.sum() == z.person_id.isin(x.index[x.lt(0)]).sum()
    row = dict(cohort=cohort, wave_start=wave, variable=col, n_full=len(full),
               full_nonnegative=x.ge(0).sum(), full_negative=x.lt(0).sum(),
               n=len(z), n_negative=loss.sum(), pct_negative=100 * loss.mean(),
               negative_any_start=all_waves, negative_wrong_start=all_waves-loss.sum(),
               changed_nonmissing=moved.sum(), missing_to_q1=recovered.sum(),
               changed=(recovered | moved).sum())
    for k, pct in enumerate((25, 50, 75), 1):
        row.update({f"masked_p{pct}": masked[k], f"retained_p{pct}": retained[k],
                    f"delta_p{pct}": retained[k] - masked[k]})
    cutpoints.append(row)
    groups = {"All": z.person_id.notna(), **{str(k): z.dual_score.eq(k) for k in range(3)},
              "missing": z.dual_score.isna()}
    for channel, sel in groups.items():
        changes.append(dict(cohort=cohort, wave_start=wave, channel=channel, n=sel.sum(),
                            changed_nonmissing=(sel & moved).sum(), missing_to_q1=(sel & recovered).sum(),
                            changed=(sel & (recovered | moved)).sum()))
    return q1


def ascertain(cohort, start, end, z, full, unknown, hrs):
    def values(col):
        return z.person_id.map(full[col])

    status = values(f"r{end}iwstat")
    present = values(f"inw{end}").eq(1) | status.eq(1)
    unobserved = z.cens.eq(0)
    interview = present & unobserved
    assert values(f"cognitive_frailty_four_w{start}").eq(z.state_start).all()
    assert not status[unobserved].isin([5, 6]).any()
    assert values(f"cognitive_frailty_four_w{end}")[unobserved].isna().all()
    skip = pd.Series(False, index=z.index)
    if cohort == "HRS":
        # W15 age is absent. Also use two elapsed years when an earlier
        # follow-up age is missing. No W12–14 interviewed unknown requires it.
        agecol = f"r{end}agey_e"
        raw_age = values(agecol) if agecol in full else pd.Series(np.nan, index=z.index)
        if end < 15:
            assert raw_age[interview].notna().all()
        age = raw_age.fillna(z.age + 2)
        assert age.ge(50).all()
        skip = interview & age.lt(65)
        for label, sel in (("50_64", age.lt(65)), ("65plus", age.ge(65))):
            living = sel & z.state_next.lt(4)
            hrs.append(dict(wave_end=end, followup_age=label, n=sel.sum(),
                            age_approximated=(sel & raw_age.isna()).sum(),
                            known=(sel & ~unobserved).sum(), deaths=(sel & z.state_next.eq(4)).sum(),
                            living=living.sum(), interviewed=(sel & present).sum(),
                            living_interviewed=(living & present).sum(),
                            interviewed_unknown=(sel & interview).sum(),
                            not_interviewed_unknown=(sel & unobserved & ~present).sum(),
                            interviewed_unknown_age_approximated=(sel & interview & raw_age.isna()).sum()))
    other = interview & ~skip
    unknown.append(dict(cohort=cohort, wave_start=start, wave_end=end, n=len(z), known=z.cens.sum(),
                        unknown=unobserved.sum(), noninterview=(unobserved & ~present).sum(),
                        hrs_under65=skip.sum(), interviewed_unassigned=other.sum()))
    return other, interview


def fixed_window(d, full):
    bl = pd.read_csv(CLEAN / "ALL5_baseline_observed.csv", dtype=IDENTIFIERS)
    bl = bl.loc[bl.cohort.eq("SHARE")]
    rows = []
    for name, z in (("eligible", bl), ("impaired", d.loc[d.wave_start.eq(6)])):
        w7 = z.state_next.lt(4) & z.wave_next.eq(7)
        w8 = z.state_next.lt(4) & z.wave_next.eq(8)
        assert z.loc[w7, "person_id"].map(full.cognitive_frailty_four_w8).isna().all()
        assert z.loc[w7, "person_id"].map(full.cognitive_frailty_four_w7).eq(z.state_next[w7]).all()
        assert z.loc[w8, "person_id"].map(full.cognitive_frailty_four_w8).eq(z.state_next[w8]).all()
        deaths = z.state_next.eq(4)
        assert (w7 | w8 | deaths).eq(z.cens).all()
        rows.append(dict(population=name, n=len(z), w7_fallback=w7.sum(), w8_living=w8.sum(),
                         deaths=deaths.sum(), original_known=z.cens.sum(), fixed_known=(w8 | deaths).sum()))
    assert len(bl) == 60322 and rows[0]["w7_fallback"] == 4002
    assert (w7.sum(), w8.sum(), deaths.sum()) == (862, 4411, 2475)
    out = d.copy()
    idx = z.index[w7]
    out.loc[idx, ["wave_next", "state_next", "alive_improved", "alive_robust", "survivor_improved"]] = np.nan
    out.loc[idx, ["cens", "cens_surv"]] = 0
    assert out.state_next.notna().eq(out.cens).all()
    assert d.state_next.eq(4).eq(out.state_next.eq(4)).all()
    assert d.cens.sum() - out.cens.sum() == 862
    return out, rows


def audits():
    negatives, cutpoints, changes, unknown, hrs, panels = [], [], [], [], [], {}
    for cohort, waves in WAVES.items():
        d, full, covariates = read_inputs(cohort, negatives)
        alt = d.copy()
        fail = pd.Series(False, index=d.index)
        all_fail = fail.copy()
        for start, end in zip(waves[:-1], waves[1:]):
            z = d.loc[d.wave_start.eq(start)]
            alt.loc[z.index, "income_q"] = audit_income(cohort, start, covariates, z, cutpoints,
                                                       changes, d.person_id)
            fail.loc[z.index], all_fail.loc[z.index] = ascertain(cohort, start, end, z, full, unknown, hrs)
        if cohort in ("CHARLS", "ELSA", "MHAS"):
            panels[f"SA_neg_income_{cohort}"] = alt
        else:
            assert np.array_equal(alt.income_q, d.income_q, equal_nan=True)
        if cohort == "SHARE":
            panels["SA_share_w8_window_SHARE"], share = fixed_window(d, full)
        for label, select in (("SA_unassigned_fail", fail), ("SA_unassigned_all_fail", all_fail)):
            # Only the two binary endpoints are assigned. Keep state_next
            # missing, since the underlying health state is not known.
            x = d.copy()
            partial = x.state_start.eq(3) & x.state_next.isin([1, 2])
            x["alive_domain_reduced"] = x.alive_robust + partial.astype(int)
            x.loc[select, "cens"] = 1
            x.loc[select, ["alive_robust", "alive_domain_reduced"]] = 0
            assert x.alive_robust.notna().eq(x.cens).all() and x.alive_domain_reduced.notna().eq(x.cens).all()
            assert x.state_next.equals(d.state_next)
            panels[f"{label}_{cohort}"] = x
    u, q, channels = map(pd.DataFrame, (unknown, cutpoints, changes))
    assert (u.n == u.known + u.unknown).all() and (u.unknown == u.noninterview + u.hrs_under65 + u.interviewed_unassigned).all()
    assert tuple(u[["n", "unknown", "noninterview", "hrs_under65", "interviewed_unassigned"]].sum()) == (56617, 15311, 9540, 892, 4879)
    assert tuple(u.groupby("cohort", sort=False).interviewed_unassigned.sum()) == (1083, 1055, 1700, 294, 747)
    assert tuple(q.n_negative) == (0, 0, 0, 0, 0, 0, 18, 16, 0, 0, 0, 18, 21)
    assert q.n.sum() == 56617 and q.n_negative.sum() == 73
    assert q.changed_nonmissing.sum() == 132 and q.changed.sum() == 205
    assert (q.negative_any_start == q.n_negative + q.negative_wrong_start).all()
    fields = ["n", "changed_nonmissing", "missing_to_q1", "changed"]
    sub = channels.loc[channels.channel.ne("All")]
    assert np.array_equal(sub.groupby(["cohort", "wave_start"], sort=False)[fields].sum(), q[fields])
    totals = channels.groupby("channel", sort=False)[fields].sum().reset_index()
    return panels, dict(unknown_audit=u, hrs_waves=pd.DataFrame(hrs), share_window=pd.DataFrame(share),
                        negative_income_audit=q, negative_fields=pd.DataFrame(negatives),
                        income_channels=channels, income_totals=totals)


if __name__ == "__main__":
    WORK.mkdir(parents=True, exist_ok=True)
    panels, tables = audits()
    for stem, table in panels.items():
        table.to_csv(WORK / f"{stem}.csv", index=False, float_format="%.15g", na_rep="")
    for stem, table in tables.items():
        table.to_csv(OUT / f"route2_rev2_{stem}.csv", index=False, float_format="%.17g", na_rep="")
        if stem not in ("negative_fields", "income_channels"):
            print(stem, table.to_string(index=False), sep="\n")
