"""Optional harmonisation of the ten locally supplied files."""
from pathlib import Path
import hashlib
import importlib
from zipfile import ZipFile
import numpy as np
import pandas as pd

pilot = importlib.import_module("01_prepare_pilot_episodes")
ROOT = Path(__file__).resolve().parents[1]
CLEAN, RAW, RESULTS = ROOT/"data_clean", ROOT/"data_raw", ROOT/"results"
YEARS = {"HRS": dict(zip(range(11,16), range(2012,2021,2))),
         "SHARE": {6:2015, 7:2017, 8:2019, 9:2022}, "CHARLS": {2:2013,3:2015,4:2018},
         "ELSA": {7:2014,8:2016,9:2018,10:2021}, "MHAS": {4:2015,5:2018,6:2021}}
COUNTRY = {"HRS":"United States", "CHARLS":"China", "ELSA":"England", "MHAS":"Mexico"}
SHARE = dict(zip(pilot.SHARE_FRAME, ("Austria","Germany","Sweden","Spain","Italy","France",
    "Denmark","Greece","Switzerland","Belgium","Israel","Czechia","Poland","Luxembourg",
    "Slovenia","Estonia","Croatia"), strict=True))
def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs():
    manifest=RESULTS/"stage1_input_hashes.csv"
    hashes=pd.read_csv(manifest).set_index("filename") if manifest.exists() else None
    rows=[]
    for cohort in YEARS:
        for suffix in ("cov_extract.csv","cf4_death.zip"):
            path=RAW/f"{cohort}_{suffix}"
            digest=sha(path)
            if hashes is not None and digest!=hashes.loc[path.name,"sha256"]:
                raise ValueError(f"Input checksum mismatch for {path.name}")
            rows.append(dict(cohort=cohort,filename=path.name,sha256=digest,bytes=path.stat().st_size))
    if hashes is None:
        pd.DataFrame(rows).to_csv(manifest,index=False)


def load(c, flow, audit):
    key = "hrs_person_id" if c=="HRS" else "merge_id"
    a = pd.read_csv(RAW/f"{c}_cov_extract.csv",dtype={key:str},low_memory=False)
    with ZipFile(RAW/f"{c}_cf4_death.zip") as archive:
        with archive.open("extract.csv") as f:
            b = pd.read_csv(f,dtype={key:str},low_memory=False)
    flow("raw", len(a), "rows")
    if c=="MHAS":
        a = a.loc[a.merge_scope.eq("person")].copy()
        flow("person_scope",len(a),"rows")
    for z in (a,b):
        z.columns = z.columns.str.lower()
        z[key] = z[key].str.strip().str.replace(r"\.0$", "", regex=True)
        assert z[key].notna().all() and z[key].ne("").all()
        for column in z.select_dtypes(include="number"):
            z[column] = z[column].mask(z[column].lt(0))
    if c=="MHAS":
        a = a.groupby(key, sort=False, as_index=False).first()
    assert a[key].is_unique and b[key].is_unique
    flow("unique_persons",len(a))
    missing = ~a[key].isin(b[key])
    archive_only = ~b[key].isin(a[key])
    assert not archive_only.any()
    # The HRS covariate extract contains education-only records with no
    # corresponding state archive record and no wave information.
    if missing.any():
        assert c=="HRS" and 0<missing.sum()<5
        assert a.loc[missing].drop(columns=[key,"raeducl"]).isna().all().all()
    a_valid = a.loc[~missing].copy()
    assert len(a_valid)==len(b) and set(a_valid[key])==set(b[key])
    t = a_valid.merge(b,on=key,how="inner",validate="one_to_one",sort=False)
    assert len(t)==len(b)
    flow("matched",len(t))
    audit.append(dict(cohort=c, cov_persons=len(a),archive_persons=len(b),matched=len(t),
                      cov_only=int(missing.sum()),archive_only=int(archive_only.sum()),
                      matched_archive_pct=100*len(t)/len(b), matched_cov_pct=100*len(t)/len(a),
                      note="Education-only records lack all wave information" if missing.any() else ""))
    t = t.rename(columns={key:"person_id"})
    t["person_uid"] = [f"{c[0]}{i:06}" for i in range(1,len(t)+1)]
    if c=="ELSA":
        assert "radyear" not in t.columns
        t["radyear"] = np.nan
    return t


def harmonize(c, flows, links, deaths, statuses):
    previous, prev_unit = None, None
    def flow(step, n, unit="persons"):
        nonlocal previous, prev_unit
        flows.append(dict(cohort=c,step=step,unit=unit,remaining=int(n),
                          excluded=previous-int(n) if prev_unit==unit else None))
        previous, prev_unit = int(n),unit
    t = load(c,flow,links)
    waves, years = pilot.WAVES[c], YEARS[c]
    base = waves[0][1]
    age_suffix = "agey_e" if c=="HRS" else "agey"
    age_base = t[f"r{base}{age_suffix}"]
    def cf(w):
        x = t[f"cognitive_frailty_four_w{w}"]
        assert x.dropna().isin([0,1,2,3]).all()
        return x
    def dead(w):
        return t[f"r{w}iwstat"].isin([5,6])
    eligible = t[f"inw{base}"].eq(1) | age_base.notna()
    flow("baseline_present",eligible.sum())
    eligible &= age_base.ge(50)
    flow("age_ge_50",eligible.sum())
    eligible &= cf(base).notna()
    flow("baseline_state_observed",eligible.sum())
    in_scope = pd.Series(True,index=t.index)
    if c=="SHARE":
        support = t.loc[eligible].groupby("country").agg(
            n=("country","size"), w8_observed=("cognitive_frailty_four_w8","count"),
            w9_observed=("cognitive_frailty_four_w9","count"))
        support["included"] = support.n.ge(100)&support.w8_observed.gt(0)&support.w9_observed.gt(0)
        assert set(support.index[support.included]) == set(SHARE)
        support.to_csv(RESULTS/"stage1_share_support.csv",float_format="%.15g")
        in_scope = t.country.isin(SHARE)
        country = t.country.map(SHARE)
    else:
        country = pd.Series(COUNTRY[c],index=t.index)
    eligible &= in_scope
    flow("country_support",eligible.sum())
    flow("eligible",eligible.sum())
    flow("impaired",(eligible & cf(base).gt(0)).sum())
    for w in years:
        for code,count in t.loc[eligible,f"r{w}iwstat"].value_counts(dropna=False).items():
            statuses.append(dict(cohort=c,wave=w,iwstat=code,n=count))
        if c=="ELSA":
            assert not dead(w)[eligible].any()

    episodes, panels, outcomes = [], [], []
    previous_death = pd.Series(False,index=t.index)
    for k,(prev,start,end,gap) in enumerate(waves,1):
        age = t[f"r{start}{age_suffix}"].fillna(age_base+gap)
        active = in_scope & age.ge(50) & cf(start).gt(0) & ~previous_death
        z = t[["person_id","person_uid"]].copy()
        z["cohort"], z["episode_k"], z["wave_start"], z["age"] = c,k,start,age
        z = z.join(pilot.covariates(t,c,start))
        z["country"] = country
        z["state_prev"], z["state_start"] = cf(prev),cf(start)
        z["soc"],z["dig"] = pilot.exposure(t,c,start)
        z["soc_prev"],z["dig_prev"] = pilot.exposure(t,c,prev)
        if c=="SHARE" and k==2:
            s7,d7 = pilot.exposure(t,c,7)
            z["soc_prev"], z["dig_prev"] = s7.fillna(z.soc_prev), d7.fillna(z.dig_prev)
            z["state_prev"] = cf(7).fillna(cf(6))
        z["dual_score"] = z.soc + z.dig
        z["dual_regime"] = z.soc + 2*z.dig
        y = cf(end)
        wnext = pd.Series(end,index=t.index)
        by_status = dead(end) & (c!="ELSA")
        if c=="SHARE" and k==1:
            by_status |= dead(7)
            wnext = wnext.mask(dead(7) | (~by_status & y.isna() & cf(7).notna()), 7)
            y = y.fillna(cf(7))
        by_year = t.radyear.le(years[end]) & y.isna()
        death = by_status | by_year
        y = y.mask(death,4).mask(previous_death)
        z["wave_next"] = wnext.where(y.notna())
        z["state_next"] = y
        z["cens"] = y.notna().astype(int)
        z["cens_surv"] = y.lt(4).astype(int)
        z["alive_improved"] = y.lt(cf(start)).astype(float).where(y.notna()&cf(start).notna())
        z["alive_robust"] = y.eq(0).astype(float).where(y.notna())
        z["survivor_improved"] = z.alive_improved.where(z.cens_surv.eq(1))
        if k==1:
            bl = z.loc[eligible].copy()
            assert set(bl.loc[bl.state_start.gt(0),"person_id"])==set(z.loc[active,"person_id"])
            panels.append(pd.DataFrame(dict(person_uid=bl.person_uid,cohort=c,time_years=0,
                state=bl.state_start+1,age_base=bl.age,sex_num=bl.sex,edu_num=bl.edu,
                soc_base=bl.soc,dig_base=bl.dig,dual_score_base=bl.dual_score,
                dual_regime_base=bl.dual_regime,year_base=years[base],radyear=t.radyear[eligible],
                death_year_known=0)))
        yb = y[eligible]
        outcomes.append(yb)
        p = panels[0].loc[yb.notna()].copy()
        p["time_years"] = wnext.loc[p.index].map(years)-years[base]
        p["state"] = yb.loc[p.index]+1
        p["death_year_known"] = (p.state.eq(5) & p.radyear.notna()).astype(int)
        panels.append(p)
        episode = z[active].copy()
        episodes.append(episode)
        deaths.append(dict(cohort=c, episode_k=k,wave_start=start,wave_end=end,
            baseline_observed_alive=yb.lt(4).sum(),baseline_new_deaths=yb.eq(4).sum(),
            baseline_death_status=(eligible & ~previous_death & by_status).sum(),
            baseline_death_year_only=(eligible & ~previous_death & by_year & ~by_status).sum(),
            baseline_death_known_year=(yb.eq(4) & t.radyear[eligible].notna()).sum(),
            baseline_postdeath_assessments=(eligible & previous_death & cf(end).notna()).sum(),
            impaired_episodes=len(episode), observed=episode.cens.sum(), deaths=episode.state_next.eq(4).sum(),
            improved=int(episode.alive_improved.sum()), robust=int(episode.alive_robust.sum()),
            censored=episode.cens.eq(0).sum(), share_w7_alive_fallback=(yb.lt(4)&wnext[eligible].eq(7)).sum()
                if c=="SHARE" and k==1 else 0))
        previous_death |= death

    post = pd.concat(outcomes,axis=1)
    known = post.notna().any(axis=1)
    bl["ever_alive_improved"] = post.lt(bl.state_start,axis=0).any(axis=1).astype(float).where(known)
    bl["ever_reverted_robust"] = post.eq(0).any(axis=1).astype(float).where(known)
    bl["first_alive_improved"] = bl.alive_improved
    bl["died_followup"] = post.eq(4).any(axis=1).astype(int)
    e = pd.concat(episodes,ignore_index=True)
    assert not e.duplicated(["person_id","episode_k"]).any()
    assert e.state_start.isin([1,2,3]).all() and e.age.ge(50).all()
    assert (e.alive_improved.notna()==e.cens).all() and (e.survivor_improved.notna()==e.cens_surv).all()
    assert e.loc[e.state_next.eq(4),["alive_improved","alive_robust"]].eq(0).all().all()
    assert e.country.notna().all() and bl.country.notna().all()
    e.to_csv(CLEAN/f"{c}_impaired_episodes.csv",index=False,float_format="%.15g")
    print(c,"eligible",len(bl),"impaired",bl.state_start.gt(0).sum(),"episodes",len(e),flush=True)
    return bl,pd.concat(panels,ignore_index=True)


def main():
    for folder in (CLEAN,RESULTS):
        folder.mkdir(parents=True,exist_ok=True)
    inputs()
    flows,links,deaths,statuses = [],[],[],[]
    chunks = [harmonize(c,flows,links,deaths,statuses) for c in YEARS]
    for name, rows in (("strobe_5state_flow",flows),("stage1_id_linkage",links),
                  ("stage1_death_diagnostics",deaths),("stage1_iwstat_counts",statuses)):
        pd.DataFrame(rows).to_csv(RESULTS/f"{name}.csv",index=False,float_format="%.15g")
    bl = pd.concat([v[0] for v in chunks],ignore_index=True)
    assert bl.person_uid.is_unique and bl.country.nunique()==21
    bl.to_csv(CLEAN/"ALL5_baseline_observed.csv",index=False,float_format="%.15g")
    p = pd.concat([v[1] for v in chunks],ignore_index=True)
    p = p.sort_values(["person_uid","time_years"])
    assert not p.duplicated(["person_uid","time_years"]).any()
    assert p.groupby("person_uid").time_years.min().eq(0).all()
    assert p.loc[p.state.eq(5),"person_uid"].is_unique
    assert p.loc[p.state.eq(5)].index.isin(p.groupby("person_uid").tail(1).index).all()
    summary=[]
    for n,x in ((4,p[p.state.lt(5)]),(5,p[p.cohort.ne("ELSA")])):
        z = x[x.groupby("person_uid").state.transform("size").ge(2)]
        z.to_csv(CLEAN/f"ALL{9-n}_msm_panel_{n}state_observed.csv",index=False,float_format="%.15g")
        for c,g in z.groupby("cohort"):
            summary.append(dict(cohort=c,states=n,persons=g.person_uid.nunique(),rows=len(g),
                                deaths=g.state.eq(5).sum(),deaths_known_year=g.death_year_known.sum()))
    pd.DataFrame(summary).to_csv(RESULTS/"stage1_panel_counts.csv",index=False)
    print("Baseline",len(bl),"Impaired",bl.state_start.gt(0).sum(),flush=True)


if __name__=="__main__":
    main()
