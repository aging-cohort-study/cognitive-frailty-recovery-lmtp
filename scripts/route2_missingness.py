"""Aggregate prior-wave and item availability without assigning unobserved reasons."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results_route2"
SITES = ("HRS", "SHARE", "CHARLS", "ELSA", "MHAS")
FIELDS = ["cohort", "state_prev", "soc_prev", "dig_prev", "state_start",
          "country", "soc", "dig", "lonely", "wave_start"]


def audit(sample, group):
    site = group.cohort.iloc[0]
    missing = group.state_prev.isna()
    neither = group.soc_prev.isna() & group.dig_prev.isna()
    social = group.soc.isna()
    outside = group.country.isin(["Croatia", "Greece", "Poland"]) & group.wave_start.eq(6)
    if site == "SHARE":
        assert (missing & neither)[outside].all()
    return dict(sample=sample, cohort=site, n=len(group),
                prior_unknown=missing.sum(), all_three_blank=(missing & neither).sum(),
                some_channel=(missing & ~neither).sum(), no_wave5_coverage=outside.sum(),
                prior_state_only=(~missing & neither).sum(), current_social_blank=social.sum(),
                also_loneliness_blank=(social & group.lonely.isna()).sum(),
                loneliness_present=(social & group.lonely.notna()).sum(),
                digital_blank=group.dig.isna().sum(),
                both_social_observed=(group.soc.notna() & group.soc_prev.notna()).sum())


def source_patterns():
    clean = ROOT / "data_clean"
    baseline = pd.read_csv(clean / "ALL5_baseline_observed.csv", usecols=FIELDS)
    intervals = pd.concat([pd.read_csv(clean / f"{c}_impaired_episodes.csv", usecols=FIELDS)
                           for c in SITES], ignore_index=True)
    populations = {"baseline": baseline, "impaired": baseline[baseline.state_start.gt(0)],
                   "intervals": intervals}
    out = pd.DataFrame([audit(name, frame[frame.cohort.eq(c)])
                        for name, frame in populations.items() for c in SITES])
    assert (out.prior_unknown == out.all_three_blank + out.some_channel).all()
    assert (out.current_social_blank == out.also_loneliness_blank + out.loneliness_present).all()
    assert out.groupby("sample",sort=False).n.sum().tolist() == [102032,25436,56617]
    assert out.groupby("sample",sort=False).prior_unknown.sum().tolist()[:2] == [52733,11963]
    return out


if __name__ == "__main__":
    OUTPUT.mkdir(parents=True, exist_ok=True)
    source_patterns().to_csv(OUTPUT / "route2_missingness.csv", index=False)
