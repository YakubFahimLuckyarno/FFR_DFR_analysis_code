"""
02_paired_analysis.py -- participant-level paired analyses reported in the paper.

Reproduces (n = 27 complete cases unless stated):
  Table 3   dataset accounting and telemetry audit
  Table 4   Panel A (foveated profiles), Panel B (native controls),
            Panel C (difference-in-differences)
  Sect. 5.2 pooled trial totals, equivalence bound (90% CI, TOST), sensitivity
            power, within-application FR - Native contrasts
  Sect. 5.3 session-order (period) effects, sequence-stratified differences,
            anomaly-class table (Table 5), profile and indicator breakdowns
            (Figs. 7-8)
  Sect. 4.2 logged onset and dwell timing
  Sect. 6.4 sensitivity analyses: all 31 identifiers; excluding the one DFR
            trial logged as frMode = custom

Input   derived/trial_level_analyzed.csv, derived/trials_main_all.csv
Output  results/*.csv and results/paired_results.txt (human-readable report)

Usage:  python analysis/02_paired_analysis.py      (after 01_prepare_data.py)
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.special import ndtri

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RES.mkdir(exist_ok=True)
REPORT = []


def say(s=""):
    print(s)
    REPORT.append(s)


# ----------------------------------------------------------------------------- metrics
def measures(x):
    """The seven participant-level metrics of Section 4.3 for one set of trials."""
    ev, cat = x[x.event], x[~x.event]
    n1, n0 = len(ev), len(cat)
    h, f = ev.responded.eq(1).sum(), cat.responded.eq(1).sum()
    return pd.Series(dict(
        C=x.correct.mean() * 100,                              # overall correctness
        H=h / n1 * 100,                                        # event hit rate
        F=f / n0 * 100,                                        # false-alarm rate
        C_card=ev.correct.mean() * 100,                        # correct card ID
        dprime=ndtri((h + .5) / (n1 + 1)) - ndtri((f + .5) / (n0 + 1)),  # Hautus
        T_sel=ev.loc[ev.correct.eq(1), "selectionMs"].median(),  # correct selection latency
        T_fg=ev["firstGazeOnTargetMs"].median(),               # first target gaze
    ))


METRICS = ["C", "H", "F", "C_card", "dprime", "T_sel", "T_fg"]
LABELS = {"C": "Overall correctness C (%)", "H": "Event hit rate H (%)",
          "F": "False-alarm rate F (%)", "C_card": "Correct event-card identification C_card (%)",
          "dprime": "Sensitivity d'", "T_sel": "Correct selection latency T_sel (ms)",
          "T_fg": "First target gaze T_fg (ms)"}


def per_participant(trials, by=("participant", "app")):
    return trials.groupby(list(by)).apply(measures, include_groups=False).reset_index()


def paired_t(diff):
    diff = pd.Series(diff).dropna()
    n = len(diff)
    t, p = stats.ttest_1samp(diff, 0)
    lo, hi = stats.t.interval(.95, n - 1, loc=diff.mean(), scale=stats.sem(diff))
    return dict(n=n, mean=diff.mean(), sd=diff.std(ddof=1), lo=lo, hi=hi, t=t, p=p)


def dfr_minus_ffr(tab, metric):
    w = tab.pivot(index="participant", columns="app", values=metric)
    return w["DFR"] - w["FFR"], w


def fmt(r, d=2):
    return (f"{r['mean']:+.{d}f} [{r['lo']:+.{d}f}, {r['hi']:+.{d}f}], "
            f"t({r['n'] - 1})={r['t']:+.3f}, p={r['p']:.4g}")


# ----------------------------------------------------------------------------- TOST / power
def tost(diff, bound):
    diff = np.asarray(diff)
    n, m, se = len(diff), diff.mean(), stats.sem(diff)
    p_lower = 1 - stats.t.cdf((m + bound) / se, n - 1)
    p_upper = stats.t.cdf((m - bound) / se, n - 1)
    return max(p_lower, p_upper)


def mde_paired(sd, n, alpha=.05, power=.80):
    """Smallest true mean difference detectable by a two-sided paired t-test."""
    df, tc = n - 1, stats.t.ppf(1 - alpha / 2, n - 1)

    def pw(delta):
        nc = delta / (sd / np.sqrt(n))
        return 1 - stats.nct.cdf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)
    return optimize.brentq(lambda d: pw(d) - power, 1e-6, 2 * sd)


# ----------------------------------------------------------------------------- main
def main():
    d = pd.read_csv(ROOT / "derived" / "trial_level_analyzed.csv", low_memory=False)
    alld = pd.read_csv(ROOT / "derived" / "trials_main_all.csv", low_memory=False)
    fr, na = d[d.is_fr], d[~d.is_fr]
    n_p = d.participant.nunique()

    # ---------------------------------------------------------------- Table 3: audit
    say("=== Table 3: dataset accounting and telemetry audit ===")
    say(f"participants: {n_p} complete of {alld.participant.nunique()} enrolled; main trials {len(d)}")
    audit = []
    for app in ["FFR", "DFR"]:
        a, f_ = d[d.app == app], fr[fr.app == app]
        row = dict(app=app, main_trials=len(a),
                   fr_trials=len(f_), fr_event=int(f_.event.sum()), fr_catch=int((~f_.event).sum()),
                   native_trials=int((~a.is_fr).sum()),
                   native_event=int(a[~a.is_fr].event.sum()), native_catch=int((~a[~a.is_fr].event).sum()),
                   frMode_gaze_custom=int(f_.frMode.eq("gaze-custom").sum()),
                   frMode_custom=int(f_.frMode.eq("custom").sum()),
                   fr_event_with_first_gaze=int(f_[f_.event].firstGazeOnTargetMs.notna().sum()),
                   gazeLossPct_gt0=int((a.gazeLossPct > 0).sum()),
                   first_session=int(d[d.app == app].drop_duplicates("participant").first_app.eq(app).sum()))
        audit.append(row)
        say(str(row))
    pd.DataFrame(audit).to_csv(RES / "table3_audit.csv", index=False)
    say(f"gazeSource == 'eye' on all trials: {d.gazeSource.eq('eye').all()}")
    say(f"saccadeLatencyMs empty: {d.saccadeLatencyMs.isna().all()}; "
        f"fixationWaitMs empty: {d.fixationWaitMs.isna().all()}")
    logged_first = d.drop_duplicates("participant").set_index("participant")["appOrder"].str.split("-").str[0]
    verified_first = d.drop_duplicates("participant").set_index("participant")["first_app"]
    say(f"logged appOrder disagrees with verified order: {(logged_first != verified_first).sum()} of {n_p} participants")

    # ---------------------------------------------------------------- Sect. 4.2 timing
    ev_resp = d[d.event & d.responded.eq(1)]
    say("\n=== Sect. 4.2: logged trial timing ===")
    say(f"eventMs median: {d.eventMs.median():.0f} ms")
    say(f"selectionMs - firstGazeOnTargetMs median (responded event trials): "
        f"{(ev_resp.selectionMs - ev_resp.firstGazeOnTargetMs).median():.0f} ms")
    say(f"responseSource values among responses: {d.loc[d.responded.eq(1), 'responseSource'].value_counts().to_dict()}")

    # ---------------------------------------------------------------- Table 4
    A, B = per_participant(fr), per_participant(na)
    A.to_csv(RES / "participant_metrics_foveated.csv", index=False)
    B.to_csv(RES / "participant_metrics_native.csv", index=False)
    rows = []
    for panel, tab in [("A_foveated", A), ("B_native", B)]:
        say(f"\n=== Table 4 Panel {panel} (DFR - FFR [95% CI]) ===")
        for k in METRICS:
            diff, w = dfr_minus_ffr(tab, k)
            r = paired_t(diff)
            rows.append(dict(panel=panel, metric=k, FFR_mean=w.FFR.mean(), FFR_sd=w.FFR.std(ddof=1),
                             DFR_mean=w.DFR.mean(), DFR_sd=w.DFR.std(ddof=1), **r))
            say(f"{LABELS[k]:48s} FFR {w.FFR.mean():8.2f} ({w.FFR.std(ddof=1):.2f})  "
                f"DFR {w.DFR.mean():8.2f} ({w.DFR.std(ddof=1):.2f})  {fmt(r)}")
    say("\n=== Table 4 Panel C: difference-in-differences (FR - Native within each app) ===")
    for k in ["C", "T_fg"]:
        off = A.set_index(["participant", "app"])[k] - B.set_index(["participant", "app"])[k]
        off = off.unstack("app")
        r = paired_t(off.DFR - off.FFR)
        rows.append(dict(panel="C_DiD", metric=k, FFR_mean=off.FFR.mean(), DFR_mean=off.DFR.mean(), **r))
        say(f"{LABELS[k]:48s} FFR {off.FFR.mean():+.2f}  DFR {off.DFR.mean():+.2f}  {fmt(r)}")
    pd.DataFrame(rows).to_csv(RES / "table4_paired_outcomes.csv", index=False)

    # ---------------------------------------------------------------- Sect. 5.2 pooled totals
    say("\n=== Sect. 5.2: pooled foveated trial totals ===")
    for app in ["FFR", "DFR"]:
        x = fr[fr.app == app]
        ev, cat = x[x.event], x[~x.event]
        say(f"{app}: correct {x.correct.sum()}/{len(x)} ({x.correct.mean()*100:.2f}%), "
            f"hits {ev.responded.eq(1).sum()}/{len(ev)} ({ev.responded.eq(1).mean()*100:.2f}%), "
            f"false alarms {cat.responded.eq(1).sum()}/{len(cat)} ({cat.responded.eq(1).mean()*100:.2f}%), "
            f"correct card {ev.correct.sum()}/{len(ev)} ({ev.correct.mean()*100:.2f}%), "
            f"first gaze logged {ev.firstGazeOnTargetMs.notna().sum()}/{len(ev)} "
            f"({ev.firstGazeOnTargetMs.notna().mean()*100:.1f}%)")

    # ---------------------------------------------------------------- equivalence / power
    diffC, _ = dfr_minus_ffr(A, "C")
    n = len(diffC)
    lo90, hi90 = stats.t.interval(.90, n - 1, loc=diffC.mean(), scale=stats.sem(diffC))
    min_bound = max(abs(lo90), abs(hi90))
    eq = dict(mean=diffC.mean(), ci90_lo=lo90, ci90_hi=hi90,
              tost_p_5pp=tost(diffC, 5), tost_p_6pp=tost(diffC, 6),
              smallest_equivalence_bound=min_bound, sd_diff=diffC.std(ddof=1),
              mde_80pct=mde_paired(diffC.std(ddof=1), n))
    pd.DataFrame([eq]).to_csv(RES / "equivalence_power.csv", index=False)
    say("\n=== Sect. 5.2: equivalence bound and sensitivity power (primary outcome C) ===")
    say(f"90% CI [{lo90:+.2f}, {hi90:+.2f}] pp; TOST p (+/-5 pp) = {eq['tost_p_5pp']:.3f}; "
        f"TOST p (+/-6 pp) = {eq['tost_p_6pp']:.3f}; smallest bound = {min_bound:.2f} pp")
    say(f"SD of paired difference = {eq['sd_diff']:.2f} pp; MDE (80% power, two-sided alpha .05) = {eq['mde_80pct']:.2f} pp")

    say("\n=== Sect. 5.2: within-application FR - Native (overall correctness) ===")
    for app in ["FFR", "DFR"]:
        x = A[A.app == app].set_index("participant").C - B[B.app == app].set_index("participant").C
        say(f"{app}: FR {A[A.app == app].C.mean():.2f}% vs Native {B[B.app == app].C.mean():.2f}%  {fmt(paired_t(x), 3)}")

    # ---------------------------------------------------------------- Sect. 5.3.1 order
    say("\n=== Sect. 5.3.1: session period (second application - first application) ===")
    Ap = per_participant(fr, by=("participant", "session_position_verified"))
    for k in ["C", "dprime", "T_sel", "T_fg"]:
        w = Ap.pivot(index="participant", columns="session_position_verified", values=k)
        say(f"{k:7s} second {w[2].mean():.2f} vs first {w[1].mean():.2f}  {fmt(paired_t(w[2] - w[1]), 3)}")
    seq = d.drop_duplicates("participant").set_index("participant").first_app
    for k in ["C", "T_fg"]:
        diff, _ = dfr_minus_ffr(A, k)
        for fa in ["DFR", "FFR"]:
            x = diff[seq[diff.index] == fa]
            say(f"DFR - FFR {k}, {fa}-first (n={len(x)}): {x.mean():+.2f} +/- {x.std(ddof=1):.2f}")

    # ---------------------------------------------------------------- Table 5, Figs 7-8
    evfr = fr[fr.event]
    cls = evfr.groupby(["eventKind", "app"]).correct.agg(n="size", pct=lambda s: s.mean() * 100).unstack("app")
    cls.to_csv(RES / "table5_anomaly_class.csv")
    say("\n=== Table 5: correct card identification by anomaly class ===\n" + cls.round(2).to_string())
    prof = fr.groupby(["condition", "app"]).correct.agg(n="size", pct=lambda s: s.mean() * 100).unstack("app")
    prof = prof.reindex([f"{s}-{l}" for s in "sml" for l in "LMH"])
    prof["diff_pp"] = prof[("pct", "DFR")] - prof[("pct", "FFR")]
    prof.to_csv(RES / "fig7_profile_correctness.csv")
    say("\n=== Fig. 7: overall correctness by profile ===\n" + prof.round(2).to_string())
    ind = evfr.groupby(["cardName", "app"]).correct.agg(n="size", pct=lambda s: s.mean() * 100).unstack("app")
    ind["diff_pp"] = ind[("pct", "DFR")] - ind[("pct", "FFR")]
    ind.to_csv(RES / "fig8_indicator_identification.csv")
    say("\n=== Fig. 8: correct card identification by indicator ===\n" + ind.round(2).to_string())

    # ---------------------------------------------------------------- Sect. 6.4 sensitivity
    say("\n=== Sensitivity analyses ===")
    fr_all = alld[alld.is_fr]
    Aall = per_participant(fr_all)
    diff_all, _ = dfr_minus_ffr(Aall, "C")
    say(f"all identifiers with foveated trials in both apps (n={diff_all.notna().sum()}, "
        f"{len(fr_all)} foveated trials): C {fmt(paired_t(diff_all))}")
    nocustom = fr[~(fr.app.eq("DFR") & fr.frMode.eq("custom"))]
    diff_nc, _ = dfr_minus_ffr(per_participant(nocustom), "C")
    say(f"excluding the DFR trial logged as frMode=custom "
        f"({len(fr) - len(nocustom)} trial): C {fmt(paired_t(diff_nc))}")

    (RES / "paired_results.txt").write_text("\n".join(REPORT) + "\n")
    print(f"\nWritten: {RES}")


if __name__ == "__main__":
    main()
