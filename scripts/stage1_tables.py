"""Observed-data descriptive tables. No person identifiers are exported."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CLEAN, RESULTS = ROOT / "data_clean", ROOT / "results"
COHORTS = ("HRS", "SHARE", "CHARLS", "ELSA", "MHAS")

STATES = {0:"Robust", 1:"Physical frailty only", 2:"Cognitive impairment only", 3:"Cognitive frailty"}
BINARY = {0:"No", 1:"Yes"}
VARIABLES = {
    "state_start": STATES,
    "age": None,
    "age_band": {1:"50-64 years", 2:"65-74 years", 3:"75 years or older"},
    "sex": {0:"Male", 1:"Female"},
    "edu": {1:"Below upper secondary", 2:"Upper secondary", 3:"Tertiary"},
    "marital": {0:"Unpartnered", 1:"Partnered"},
    "income_q": {i:f"Q{i}" for i in range(1,5)},
    "emp": {1:"Not working", 2:"Working", 3:"Retired"},
    "smoke": {1:"Never", 2:"Former", 3:"Current"},
    "drink": BINARY, "pa": BINARY,
    "bmi_cat": {1:"Underweight or normal weight", 2:"Overweight", 3:"Obese"},
    "ncd": BINARY, "lonely": BINARY,
    "soc": BINARY, "dig": BINARY,
    "dual_score": {0:"Neither",1:"One channel",2:"Both channels"},
    "dual_regime": {0:"Neither",1:"Social only",2:"Digital only",3:"Both channels"},
    "soc_prev": BINARY, "dig_prev": BINARY, "state_prev": STATES,
}
BASE_END = ["first_alive_improved","ever_alive_improved","ever_reverted_robust","died_followup"]
INTERVAL_END = ["state_next","cens","cens_surv","alive_improved","alive_robust","survivor_improved"]


def read(name):
    df = pd.read_csv(CLEAN/name, dtype={"person_id":str,"person_uid":str}, low_memory=False)
    df["age_band"] = pd.cut(df.age, [50,65,75,np.inf], labels=False, right=False)+1
    assert df.age.ge(50).all() and df.age_band.notna().all()
    assert df.state_start.isin(STATES).all()
    for v, codes in VARIABLES.items():
        if codes:
            assert df[v].dropna().isin(codes).all(), (name,v)
    return df


def groups(df):
    yield "Overall",df
    for c in COHORTS:
        part = df.loc[df.cohort.eq(c)]
        assert len(part) > 0
        yield c,part


def strata(group, impaired):
    yield "all","All",group
    if impaired:
        for var in ("soc","dig","dual_regime","state_start"):
            total = 0
            for level, part in group.groupby(var, dropna=False, sort=True):
                label = VARIABLES[var][level] if pd.notna(level) else "Missing"
                total += len(part)
                yield var,label,part
            assert total == len(group)


def describe(frame, population):
    impaired = population=="impaired_baseline"
    for cohort,group in groups(frame):
        for stratum,label,g in strata(group,impaired):
            denominator = len(g)
            assert denominator == g.person_uid.nunique()
            fields = dict(population=population, cohort=cohort, stratum=stratum, stratum_level=label,
                          denominator=denominator)
            for v, codes in VARIABLES.items():
                obs = g[v].count()
                common = dict(**fields, variable=v, observed_n=obs, missing_n=denominator-obs)
                if v=="age":
                    yield dict(**common, level="Years", statistic="mean_sd", n=obs,
                               mean=g[v].mean(), sd=g[v].std(ddof=1))
                    continue
                counts = g[v].value_counts()
                rows = [(k,text,counts.get(k,0)) for k,text in codes.items()
                        if not (impaired and v=="state_start" and k==0)]
                rows.append((None,"Missing",denominator-obs))
                assert sum(n for _,_,n in rows)==denominator
                for k,text,n in rows:
                    yield dict(**common, level_code=k, level=text, statistic="n_percent", n=n,
                               pct_all=100*n/denominator, pct_observed=100*n/obs if obs and k is not None else None)


def missingness(frame, population):
    is_ep = population=="impaired_episodes"
    fields = list(VARIABLES) + INTERVAL_END + ([] if is_ep else BASE_END)
    for c,group in groups(frame):
        parts = [("all",group)]
        if is_ep:
            parts.extend((str(k),g) for k,g in group.groupby("episode_k"))
        for k,g in parts:
            n, persons = len(g),g.person_uid.nunique()
            for v in fields:
                # ELSA has no ascertainable postbaseline death indicator. Count
                # structural unavailability separately from blanks in the file.
                structural = int(g.cohort.eq("ELSA").sum()) if v=="died_followup" else 0
                missing = int(g[v].isna().sum())
                observed = n - missing - structural
                assert observed >= 0
                yield dict(population=population, cohort=c, episode_k=k,
                           unit="episodes" if is_ep else "persons", persons=persons,
                           variable=v, total=n, observed=observed, missing=missing,
                           missing_pct=100*missing/n, structurally_unavailable=structural,
                           unavailable_pct=100*(missing+structural)/n)


def main():
    baseline = read("ALL5_baseline_observed.csv")
    impaired = baseline[baseline.state_start.gt(0)]
    episodes = pd.concat([read(f"{c}_impaired_episodes.csv") for c in COHORTS],ignore_index=True)
    assert not episodes.duplicated(["person_uid","episode_k"]).any()
    assert set(impaired.person_uid)==set(episodes.loc[episodes.episode_k.eq(1),"person_uid"])
    all_missing = []
    for frame,pop,name in [(impaired,"impaired_baseline","table1_baseline_impaired"),
                           (baseline,"full_baseline","table_s_baseline_full102k")]:
        table = pd.DataFrame(describe(frame,pop))
        table = table[["population","cohort","stratum","stratum_level","denominator","variable",
                       "level_code","level","statistic","observed_n","missing_n","n","pct_all",
                       "pct_observed","mean","sd"]]
        assert not table.duplicated(["cohort","stratum","stratum_level","variable","level"]).any()
        table.to_csv(RESULTS/f"{name}.csv",index=False,float_format="%.15g")
        all_missing.extend(missingness(frame,pop))
        print(name, len(frame), len(table))
    all_missing.extend(missingness(episodes,"impaired_episodes"))
    m = pd.DataFrame(all_missing)
    assert (m.total == m.observed + m.missing + m.structurally_unavailable).all()
    m.to_csv(RESULTS/"table_s_missingness.csv",index=False,float_format="%.15g")
    print("table_s_missingness",len(episodes),len(m))


if __name__=="__main__":
    main()
