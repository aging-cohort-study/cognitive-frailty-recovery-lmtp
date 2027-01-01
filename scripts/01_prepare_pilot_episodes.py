"""Build prevalent cognitive-frailty intervals directly from read-only extracts."""
from pathlib import Path
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data_raw"
CLEAN, RESULTS = ROOT / "data_clean", ROOT / "results"
# Validated 17-country SHARE frame. Country eligibility never uses recovery rates.
SHARE_FRAME = (11, 12, 13, 15, 16, 17, 18, 19, 20, 23, 25, 28, 29, 31, 34, 35, 47)
# Each row gives (previous, start, preferred next, years since first start).
WAVES = {
    "HRS": [(10, 11, 12, 0), (11, 12, 13, 2), (12, 13, 14, 4), (13, 14, 15, 6)],
    "SHARE": [(5, 6, 8, 0), (6, 8, 9, 4)],
    "CHARLS": [(1, 2, 3, 0), (2, 3, 4, 2)],
    "ELSA": [(6, 7, 8, 0), (7, 8, 9, 2), (8, 9, 10, 4)],
    "MHAS": [(3, 4, 5, 0), (4, 5, 6, 3)],
}
# Employment groups are nonworking, working and retired, respectively.
JOBS = {
    "HRS": ("", [3, 6, 7], [1, 2], [4, 5]),
    "SHARE": ("_s", [3, 4, 6, 7, 8], [1, 2], [5]),
    "CHARLS": ("_c", [5, 6, 8], [1, 2, 3, 4], [7]),
    "ELSA": ("_e", [3, 6, 7], [1, 2], [4, 5]),
    "MHAS": ("_m", [2, 4, 5], [1], [3]),
}


def read_extract(cohort):
    key = "hrs_person_id" if cohort == "HRS" else "merge_id"
    path = INPUT / f"{cohort}_cov_extract.csv"
    with path.open("rb") as source:
        df = pd.read_csv(source, dtype={key: str}, low_memory=False)
    df.columns = df.columns.str.lower()
    for col in df.select_dtypes(include="number"):
        df[col] = df[col].mask(df[col].lt(0))
    if cohort == "MHAS":
        df = df.loc[df.merge_scope.eq("person")]
        assert df[key].notna().all()
        df = df.groupby(key, sort=False, as_index=False).first()
    assert df[key].is_unique and df[key].notna().all()
    return df.rename(columns={key: "person_id"})


def exposure(df, cohort, w):
    suffix = "" if w == WAVES[cohort][0][0] else f"_w{w}"
    if cohort == "SHARE":
        return df[f"r{w}socyr"], df["it004" + suffix].map({1: 1, 5: 0})
    if cohort == "MHAS":
        return df[f"r{w}socwk"], df[f"d34i1_{12 + 3 * (w - 3)}"].map({1: 1, 2: 0})
    soc = df[f"social_engagement_active_w{w}"]
    if cohort == "CHARLS":
        dig = pd.Series(0., index=df.index).where(soc.notna()).mask(df["da056s10" + suffix].eq(10), 1)
    elif cohort == "ELSA":
        dig = df["scint" + suffix].map({1: 1, 2: 1, 3: 1, 4: 0, 5: 0, 6: 0})
    else:
        dig = df[f"r{w}email"]
    return soc, dig


def covariates(df, cohort, w):
    def r(s):
        return df[f"r{w}{s}"]

    z = pd.DataFrame(index=df.index)
    z["sex"] = df["rasex" if cohort == "HRS" else "ragender"] - 1
    z["edu"] = df.raeducl.where(df.raeducl.isin([1, 2, 3]))
    z["marital"] = r("mstat").map({1: 1, 2: 1, 3: 1, 4: 0, 5: 0, 7: 0, 8: 0})
    inc = {"SHARE": f"hh{w}itothhinc", "CHARLS": f"hh{w}itot"}.get(cohort, f"h{w}itot")
    # Quartiles are defined in the entire cohort-wave before the CF/age filter.
    z["income_q"] = pd.qcut(df[inc], 4, labels=False) + 1
    suf, *groups = JOBS[cohort]
    z["emp"] = r("lbrf" + suf).map({v: j for j, codes in enumerate(groups, 1) for v in codes})
    ever, now = r("smokev"), r("smoken")
    z["smoke"] = np.select([now.eq(1), ever.eq(1) & now.eq(0), ever.eq(0)], [3, 2, 1], np.nan)
    z["drink"] = r({"SHARE": "drinkxw", "CHARLS": "drinkl"}.get(cohort, "drink"))
    if cohort == "MHAS":
        z["pa"] = r("vigact")
    else:
        suf = {"ELSA": "x_e", "CHARLS": "_c"}.get(cohort, "x")
        v, m = r("vgact" + suf), r("mdact" + suf)
        active, inactive = ([1], 0) if cohort == "CHARLS" else ([1, 2, 3, 4], 5)
        z["pa"] = np.select([v.isin(active) | m.isin(active), v.eq(inactive) | m.eq(inactive)],
                            [1, 0], np.nan)
    if cohort == "ELSA":
        bmi = df["r6mbmi" if w == 7 else "r8mbmi"]
    elif cohort == "CHARLS":
        bmi = r("mbmi").where(r("mbmi").between(10, 80))
        if w == 3:
            bmi = bmi.fillna(df.r2mbmi)
    else:
        bmi = r("bmi")
    z["bmi_cat"] = pd.cut(bmi.where(bmi.between(10, 80)), [10, 25, 30, np.inf],
                          right=False, labels=False) + 1
    if cohort in ("HRS", "SHARE"):
        count = r("conde") if cohort == "HRS" else df[f"chronicw{w}"]
        z["ncd"] = count.clip(upper=1)
    else:
        pair = ["respe", "hrtatte"] if cohort == "MHAS" else ["lunge", "hearte"]
        diseases = df[[f"r{w}{s}" for s in ["hibpe", "diabe", "cancre", *pair, "stroke", "arthre"]]]
        z["ncd"] = np.select([diseases.eq(1).any(axis=1), diseases.eq(0).sum(axis=1).ge(4)],
                             [1, 0], np.nan)
    if cohort == "SHARE":
        z["lonely"] = df["mh037" if w == 6 else "mh037_w8"].map({1: 1, 2: 1, 3: 0})
        z["country"] = df.country
    elif cohort == "CHARLS":
        z["lonely"] = r("flonel").map({1: 0, 2: 0, 3: 0, 4: 1})
    elif cohort == "MHAS":
        z["lonely"] = r("flone")
    else:
        x = r("lblonely3" if cohort == "HRS" else "lonely")
        z["lonely"] = x.gt(1).astype(float).where(x.ge(1))
    return z


def country_support(z):
    """Apply the 20-episode threshold to the prespecified 17 SHARE countries."""
    assert z.country.notna().all()
    support = z.groupby(["country", "wave_start"]).reverted.agg(["size", "count"]).unstack(fill_value=0)
    support.columns = [f"{'episodes' if measure == 'size' else 'observed'}_w{w}" for measure, w in support]
    support["episodes"] = support.episodes_w6 + support.episodes_w8
    support["in_17_country_frame"] = support.index.isin(SHARE_FRAME)
    support["included"] = support.in_17_country_frame & support.episodes.ge(20)
    support.to_csv(RESULTS / "pilot_share_country_support.csv", float_format="%.12g")
    return z.loc[z.country.isin(support.index[support.included])].copy()


def prepare(cohort):
    df = read_extract(cohort)
    age_suffix = "agey_e" if cohort == "HRS" else "agey"
    base_age = df[f"r{WAVES[cohort][0][1]}{age_suffix}"]

    def cf(w):
        x = df[f"cognitive_frailty_binary_w{w}"]
        assert x.dropna().isin([0, 1]).all()
        return x

    episodes = []
    for k, (prev, start, end, gap) in enumerate(WAVES[cohort], 1):
        age = df[f"r{start}{age_suffix}"].fillna(base_age + gap)
        keep = age.ge(50) & cf(start).eq(1)
        z = pd.DataFrame(dict(cohort=cohort, person_id=df.person_id, episode_k=k, wave_start=start,
                              baseline_only=int(k == 1), age=age, CF_start=cf(start)))
        z["soc"], z["dig"] = exposure(df, cohort, start)
        z["dual_score"] = z.soc + z.dig
        z["soc_prev"], z["dig_prev"] = exposure(df, cohort, prev)
        if cohort == "SHARE" and k == 2:
            s7, d7 = exposure(df, cohort, 7)
            z["soc_prev"] = s7.fillna(z.soc_prev)
            z["dig_prev"] = d7.fillna(z.dig_prev)
        z = z.join(covariates(df, cohort, start))
        y = cf(end)
        wave = pd.Series(end, index=df.index)
        if cohort == "SHARE" and k == 1:
            wave = wave.mask(y.isna(), 7)
            y = y.fillna(cf(7))
        z["wave_next"] = wave.where(y.notna())
        z["CF_next"] = y
        z["cens"] = y.notna().astype(int)
        z["reverted"] = 1 - y
        episodes.append(z.loc[keep].copy())
    z = pd.concat(episodes, ignore_index=True)
    if cohort == "SHARE":
        z = country_support(z)
    assert not z.duplicated(["person_id", "episode_k"]).any()
    assert z.CF_start.eq(1).all() and z.age.ge(50).all()
    assert z.cens.eq(z.reverted.notna().astype(int)).all()
    assert z.dual_score.equals(z.soc + z.dig)
    for v in "sex marital drink pa ncd lonely soc dig soc_prev dig_prev cens reverted".split():
        assert z[v].dropna().isin([0, 1]).all(), (cohort, v)
    for v in "edu income_q emp smoke bmi_cat".split():
        assert z[v].dropna().isin(range(1, 5 if v == "income_q" else 4)).all(), (cohort, v)
    return z


def counts(cohort, z):
    def row(x, analysis, stratum, level):
        n = int(x.cens.sum())
        rev = int(x.reverted.sum())
        return dict(analysis=analysis, cohort=cohort, stratum=stratum, level=level, total_episodes=len(x),
                    unique_persons=x.person_id.nunique(), observed_followups=n, reversions=rev,
                    censored=len(x) - n, raw_reversion_pct=100 * rev / n if n else np.nan)

    for name, subset in (("all", z), ("baseline", z.loc[z.baseline_only.eq(1)])):
        yield row(subset, name, "all", "overall")
        for v in ("soc", "dig", "dual_score"):
            for level in range(3 if v == "dual_score" else 2):
                yield row(subset.loc[subset[v].eq(level)], name, v, str(level))
            if subset[v].isna().any():
                yield row(subset.loc[subset[v].isna()], name, v, "missing")


if __name__ == "__main__":
    for directory in (CLEAN, RESULTS):
        directory.mkdir(exist_ok=True)
    summary = []
    for cohort in WAVES:
        z = prepare(cohort)
        z.to_csv(CLEAN / f"{cohort}_episodes.csv", index=False, float_format="%.15g")
        summary.extend(counts(cohort, z))
        print(cohort, len(z), z.person_id.nunique(), z.cens.sum(), int(z.reverted.sum()), flush=True)
    pd.DataFrame(summary).to_csv(RESULTS / "pilot_sample_counts.csv", index=False, float_format="%.15g")
