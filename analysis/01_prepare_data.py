"""
01_prepare_data.py -- build the analysis datasets from the curated trial files.

Input
  data/trials/P??_Exp2_all_blocks.csv   one file per participant (31 files)
  data/session_order.csv                participant, first_app (FFR/DFR),
                                        taken from the recorded session start
                                        times (the logged appOrder field is
                                        unreliable for 11 participants)
Output
  derived/trials_main_all.csv           all main (non-practice) trials, 31 IDs
  derived/trial_level_analyzed.csv      complete cases only (27 IDs) -> used by
                                        02_paired_analysis.py, 03_glmm_equivalence.R
                                        and 05_make_figures.py
  derived/verified_order.csv            participant, first_app for the 27 IDs

A participant is a complete case if every one of the 20 application x condition
blocks (2 apps x [Native + 9 profiles]) has exactly 15 main trials.

Usage:  python analysis/01_prepare_data.py          (run from the repository root)
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
APPS = ["FFR", "DFR"]
CONDITIONS = ["Native"] + [f"{s}-{l}" for s in "sml" for l in "LMH"]


def main():
    files = sorted((ROOT / "data" / "trials").glob("P*_Exp2_all_blocks.csv"))
    raw = pd.concat([pd.read_csv(f, low_memory=False) for f in files], ignore_index=True)
    order = pd.read_csv(ROOT / "data" / "session_order.csv")

    m = raw[raw["practice"].eq(0)].copy()
    m["event"] = m["eventKind"].notna()          # event trial vs catch trial
    m["is_fr"] = m["condition"].ne("Native")     # foveated vs native block
    m = m.merge(order, on="participant", how="left", validate="many_to_one")
    if m["first_app"].isna().any():
        raise SystemExit("session_order.csv is missing participants: "
                         + ", ".join(sorted(m.loc[m.first_app.isna(), "participant"].unique())))
    # timestamp-verified session position (1 = first application, 2 = second)
    m["session_position_verified"] = (m["app"] != m["first_app"]).astype(int) + 1

    counts = m.groupby(["participant", "app", "condition"]).size()
    complete = [p for p in sorted(m.participant.unique())
                if all(counts.get((p, a, c), 0) == 15 for a in APPS for c in CONDITIONS)]

    out = ROOT / "derived"
    out.mkdir(exist_ok=True)
    m.to_csv(out / "trials_main_all.csv", index=False)
    cc = m[m.participant.isin(complete)]
    cc.to_csv(out / "trial_level_analyzed.csv", index=False)
    order[order.participant.isin(complete)].to_csv(out / "verified_order.csv", index=False)

    excluded = sorted(set(m.participant) - set(complete))
    print(f"participants: {m.participant.nunique()}  complete: {len(complete)}  "
          f"excluded: {', '.join(excluded)}")
    print(f"main trials, complete cases: {len(cc)} "
          f"(foveated {cc.is_fr.sum()}, native {(~cc.is_fr).sum()})")
    for p in excluded:
        miss = [f"{a} {c} ({counts.get((p, a, c), 0)}/15)" for a in APPS for c in CONDITIONS
                if counts.get((p, a, c), 0) != 15]
        print(f"  {p}: " + "; ".join(miss))


if __name__ == "__main__":
    main()
