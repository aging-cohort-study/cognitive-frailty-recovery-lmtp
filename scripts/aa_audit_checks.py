"""Reconstruct cohort membership, follow-up opportunities and recorded ages."""

import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW, CLEAN = ROOT / "data_raw", ROOT / "data_clean"
OUT = ROOT / "results_age_and_ageing"
SCHEDULE = {
    "HRS": {11: 2012, 12: 2014, 13: 2016, 14: 2018, 15: 2020},
    "SHARE": {6: 2015, 8: 2019, 9: 2022},
    "CHARLS": {2: 2013, 3: 2015, 4: 2018},
    "ELSA": {7: 2014, 8: 2016, 9: 2018, 10: 2021},
    "MHAS": {4: 2015, 5: 2018, 6: 2021},
}


def read_source(co, starts):
    key = "hrs_person_id" if co == "HRS" else "merge_id"
    suffix = "agey_e" if co == "HRS" else "agey"
    fields = {key, *(f"r{w}{suffix}" for w in starts)}
    if co == "MHAS":
        fields.add("merge_scope")
    if co == "SHARE":
        fields.update(("country", "inw7", "inw8", "r6socyr", "r7socyr", "it004_w6", "it004_w7"))
    cov = pd.read_csv(RAW / f"{co}_cov_extract.csv", dtype={key: str},
                      usecols=lambda col: col.lower() in fields)
    with ZipFile(RAW / f"{co}_cf4_death.zip") as archive:
        with archive.open("extract.csv") as source:
            states = pd.read_csv(source, dtype={key: str}, low_memory=False)
    if co == "MHAS":
        cov = cov.loc[cov.merge_scope.eq("person")].drop(columns="merge_scope")
    for frame in (cov, states):
        frame.columns = frame.columns.str.lower()
        frame[key] = frame[key].str.strip().str.replace(r"\.0$", "", regex=True)
        assert frame[key].notna().all() and frame[key].ne("").all()
        frame.set_index(key, inplace=True)
        frame[frame < 0] = float("nan")
    if co == "MHAS":
        # Multiple source rows per person must agree wherever both report age.
        groups = cov.groupby(level=0, sort=False)
        assert groups.nunique().le(1).all().all()
        cov = groups.first()
    assert cov.index.is_unique and states.index.is_unique and states.index.isin(cov.index).all()
    states.rename(columns={c: "state" + c.split("_four_w")[1]
                           for c in states if "_four_w" in c}, inplace=True)
    cov.rename(columns={f"r{w}{suffix}": f"age{w}" for w in starts}, inplace=True)
    return states.join(cov, validate="one_to_one")


def same_values(x, y):
    assert x.index.equals(y.index)
    assert (x.eq(y) | (x.isna() & y.isna())).all()


def reconstruct(co, years, baseline, intervals):
    starts = list(years)[:-1]
    base = starts[0]
    src = read_source(co, starts)
    in_scope = pd.Series(True, index=src.index)
    eligible = src[f"age{base}"].ge(50) & src[f"state{base}"].notna()
    if co == "SHARE":
        support = src.loc[eligible].groupby("country").agg(
            n=("state6", "size"), n8=("state8", "count"), n9=("state9", "count"))
        keep = support.n.ge(100) & support.n8.gt(0) & support.n9.gt(0)
        assert keep.sum() == 17
        in_scope = src.country.isin(support.index[keep])
    assert set(src.index[eligible & in_scope]) == set(baseline.index)
    same_values(src.loc[baseline.index, f"state{base}"], baseline.state_start)
    dead = pd.Series(False, index=src.index)
    follow_up = {}
    for k, (start, end) in enumerate(zip(starts, list(years)[1:], strict=True), 1):
        age = src[f"age{start}"].fillna(src[f"age{base}"] + years[start] - years[base])
        active = in_scope & age.ge(50) & src[f"state{start}"].gt(0) & ~dead
        visit = intervals.loc[intervals.episode_k.eq(k)].set_index("person_id")
        assert set(visit.index) == set(src.index[active]) and visit.wave_start.eq(start).all()
        same_values(visit.age, age.loc[visit.index])
        same_values(visit.state_start, src.loc[visit.index, f"state{start}"])
        living = src[f"state{end}"]
        death = pd.Series(False, index=src.index)
        if co != "ELSA":
            death |= src[f"r{end}iwstat"].isin([5, 6])
            if co == "SHARE" and end == 8:
                death |= src.r7iwstat.isin([5, 6])
                living = living.fillna(src.state7)
            death |= living.isna() & src.radyear.le(years[end])
        outcome = living.mask(death, 4).mask(dead)
        dead |= death
        same_values(visit.state_next, outcome.loc[visit.index])
        follow_up[end] = outcome.loc[baseline.index]
    post = pd.DataFrame(follow_up)
    same_values(post.iloc[:, 0], baseline.state_next)
    known = post.notna().any(axis=1)
    robust = post.eq(0).any(axis=1)
    lower = post.lt(baseline.state_start, axis=0).any(axis=1)
    same_values(robust.astype(float).where(known), baseline.ever_reverted_robust)
    same_values(lower.astype(float).where(known), baseline.ever_alive_improved)
    indicators = pd.DataFrame(dict(known=known, robust=robust, lower_code=lower))
    return src, indicators.loc[baseline.state_start.gt(0)]


def contributor_counts(baseline, intervals):
    impaired = set(baseline.index[baseline.state_start.gt(0)])
    robust = set(baseline.index[baseline.state_start.eq(0)])
    people = set(intervals.person_id)
    assert impaired == set(intervals.loc[intervals.episode_k.eq(1), "person_id"])
    assert len(impaired) + len(robust) == len(baseline)
    later = robust & people
    delayed = people - set(baseline.index)
    assert (impaired | later | delayed) == people
    return dict(baseline_eligible=len(baseline), baseline_impaired=len(impaired),
                baseline_robust_later_impaired=len(later),
                baseline_eligible_contributors=len(impaired | later),
                delayed_entrants=len(delayed), unique_contributors=len(people),
                intervals=len(intervals))


def share_counts(src, baseline, selected):
    x = src.loc[selected.index]
    first = baseline.loc[selected.index]
    no_interview = ~(x.r8iwstat.eq(1) | x.inw8.eq(1))
    unknown = first.state_next.isna() & no_interview
    assert x.loc[unknown, ["state7", "state8"]].isna().all().all()
    r7_missing = unknown & x.r7iwstat.eq(1) & x.state7.isna()
    fallback = first.wave_next.eq(7) & first.state_next.lt(4)
    assert x.state8[fallback].isna().all()
    same_values(first.state_next[fallback], x.state7[fallback])
    assert (unknown.sum(), r7_missing.sum(), fallback.sum()) == (3868, 2396, 862)
    assert not (x.state7.notna() & x.r7iwstat.isin([5, 6])).any()
    # The expanded count gives each person at most one event of each type.
    extra = selected.copy()
    extra["known"] |= x.state7.notna()
    extra["robust"] |= x.state7.eq(0)
    extra["lower_code"] |= x.state7.lt(first.state_start)
    audit = dict(impaired_starters=len(x), wave7_living_fallback=int(fallback.sum()),
                 without_wave8_interview=int(no_interview.sum()),
                 unknown_without_wave8_interview=int(unknown.sum()),
                 r7iwstat_1_without_state_among_those=int(r7_missing.sum()),
                 of_these_inw7_1=int((r7_missing & x.inw7.eq(1)).sum()),
                 of_these_inw7_0=int((r7_missing & x.inw7.eq(0)).sum()))
    return audit, extra


def share_history(src, intervals):
    """Trace the prior value for each field independently of visit selection."""
    first = intervals.loc[intervals.episode_k.eq(1)].set_index("person_id")
    second = intervals.loc[intervals.episode_k.eq(2)].set_index("person_id")
    shared = second.index.intersection(first.index)
    assert len(shared) == 3250
    report = {"paired_intervals": len(shared)}
    fields = {
        "social": ("soc", "soc_prev", src.r6socyr, src.r7socyr),
        "digital": ("dig", "dig_prev", src.it004_w6.map({1: 1, 5: 0}),
                    src.it004_w7.map({1: 1, 5: 0})),
        "state": ("state_start", "state_prev", src.state6, src.state7),
    }
    for key, (start, lag, wave6, wave7) in fields.items():
        same_values(first[start], wave6.loc[first.index])
        same_values(second[lag], wave7.fillna(wave6).loc[second.index])
        missing = (wave6.isna() & wave7.isna()).loc[shared]
        same_values(second.loc[shared, lag].isna(), missing)
        available = wave7.loc[shared].notna()
        report[key] = dict(wave7_observed=int(available.sum()),
                           wave6_observed_fallback=int((~available & ~missing).sum()),
                           both_missing=int(missing.sum()))
        assert sum(report[key].values()) == len(shared)
    assert [report[k]["both_missing"] for k in fields] == [27, 0, 0]
    return report


def mhas_counts(src, intervals):
    ids = intervals.loc[intervals.wave_start.eq(5), "person_id"]
    age = src.loc[ids, ["age4", "age5"]].dropna()
    assert age.mod(1).eq(0).all().all()
    delta = (age.age5 - age.age4).astype(int)
    down = age.age4.ge(65) & age.age5.lt(65)
    up = age.age4.lt(65) & age.age5.ge(65)
    flagged = delta.lt(0) | delta.ge(10)
    assert (len(delta), delta.lt(0).sum(), delta.ge(10).sum(), delta.min(), delta.max()) == (
        3961, 18, 14, -8, 32)
    assert (down.sum(), up.sum(), (down & flagged).sum(), (up & flagged).sum()) == (2, 376, 2, 4)
    summary = dict(wave5_impaired_starters=len(ids), recorded_pairs=len(delta),
                   missing_either_age=len(ids) - len(delta),
                   change_definition="Recorded age at Wave 5 minus recorded age at Wave 4 in years",
                   decreases=int(delta.lt(0).sum()), increases_ge10=int(delta.ge(10).sum()),
                   min_change=int(delta.min()), max_change=int(delta.max()),
                   below65_to_ge65=int(up.sum()), ge65_to_below65=int(down.sum()),
                   all_crossing_65=int((up | down).sum()),
                   decreases_crossing_65=int((down & flagged).sum()),
                   increases_ge10_crossing_65=int((up & flagged).sum()),
                   flagged_crossing_65=int(((down | up) & flagged).sum()))
    groups = pd.DataFrame(dict(change_years=delta, persons=1, below65_to_ge65=up,
                               ge65_to_below65=down, same_side=~(up | down)))
    table = groups.groupby("change_years", as_index=False).sum()
    assert table.persons.eq(table.iloc[:, 2:].sum(axis=1)).all()
    return summary, table


def save_json(stem, counts):
    (OUT / f"aa_{stem}.json").write_text(
        json.dumps(counts, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    all_base = pd.read_csv(CLEAN / "ALL5_baseline_observed.csv", dtype={"person_id": str})
    assert all_base.person_uid.is_unique and set(all_base.cohort) == set(SCHEDULE)
    per_cohort, selected, expanded = {}, [], []
    for co, years in SCHEDULE.items():
        base = all_base.loc[all_base.cohort.eq(co)].set_index("person_id")
        assert base.index.is_unique and base.index.notna().all()
        visits = pd.read_csv(CLEAN / f"{co}_impaired_episodes.csv", dtype={"person_id": str})
        assert visits.cohort.eq(co).all() and not visits.duplicated(["person_id", "episode_k"]).any()
        assert set(visits.episode_k) == set(range(1, len(years)))
        src, events = reconstruct(co, years, base, visits)
        per_cohort[co] = contributor_counts(base, visits)
        selected.append(events)
        if co == "SHARE":
            share, extra = share_counts(src, base, events)
            history = share_history(src, visits)
            expanded.append(extra)
        else:
            expanded.append(events)
        if co == "MHAS":
            ages, changes = mhas_counts(src, visits)
    totals = pd.DataFrame(per_cohort).sum(axis=1).to_dict()
    assert totals == dict(baseline_eligible=102032, baseline_impaired=25436,
                          baseline_robust_later_impaired=8477, baseline_eligible_contributors=33913,
                          delayed_entrants=6514, unique_contributors=40427, intervals=56617)
    original, alternative = (pd.concat(blocks, ignore_index=True).sum().to_dict()
                             for blocks in (selected, expanded))
    assert original == dict(known=21388, robust=5231, lower_code=5988)
    assert alternative == dict(known=21388, robust=5390, lower_code=6165)
    save_json("contributor_breakdown", dict(totals=totals, by_cohort=per_cohort))
    save_json("share_visit_scope_audit", dict(
        population="Baseline-impaired people across five cohorts",
        known_definition="At least one selected follow-up living state or death",
        lower_code_definition="Any living state with a lower numeric code than at baseline",
        extra_wave7_definition="Count a recorded SHARE Wave 7 living state even if Wave 8 was selected",
        wave8_interview_definition="Wave 8 interview status equals 1 or inw8 equals 1",
        interval_selected=original, extra_wave7=alternative, share_interval1=share,
        share_interval2_history_among_repeat_contributors=history))
    save_json("mhas_age_audit", ages)
    changes.to_csv(OUT / "aa_mhas_age_audit.csv", index=False)
    print(totals, original, alternative, share, ages, sep="\n")


if __name__ == "__main__":
    main()
