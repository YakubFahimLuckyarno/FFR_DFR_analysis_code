"""
05_make_figures.py -- regenerates the five data figures of the paper (Figs. 4-8)
at their final printed size for the Springer Nature (sn-jnl) template:

  * text width of sn-jnl = 372 pt (5.17 in); body font = Computer Modern 10 pt
  * figures are produced at their FINAL printed size and included without
    scaling (\\includegraphics{file}), so 8 pt in the figure is 8 pt on paper
  * all text is typeset by LaTeX (Computer Modern), same as the body text
  * one colour pair for every plot: FFR = navy, DFR = amber (matches the
    TikZ diagrams' frNavy / frAmber colours)

Requires a LaTeX installation (text.usetex) with the cm-super fonts.

Usage:  python analysis/05_make_figures.py      (after 01_prepare_data.py)
        python analysis/05_make_figures.py derived/trial_level_analyzed.csv figures

  Fig. 4  mode_comparison.pdf            Fig. 7  profile_accuracy_by_profile.pdf
  Fig. 5  paired_accuracy_contrasts.pdf  Fig. 8  indicator_identification.pdf
  Fig. 6  paired_selection_latency.pdf
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "derived" / "trial_level_analyzed.csv"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "figures"
out.mkdir(parents=True, exist_ok=True)

TW = 372 / 72.27            # sn-jnl \textwidth in inches (5.147 in)
FFR_C, DFR_C, GREY = "#2C495C", "#D28F43", "0.45"
plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "text.latex.preamble": r"\usepackage{amsmath}",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "savefig.pad_inches": 0.02,
})

# ---------------------------------------------------------------- data
d = pd.read_csv(src, low_memory=False)
d = d[d["practice"] == 0].copy()
d["event"] = d["eventKind"].notna() & (d["eventKind"].astype(str).str.strip() != "")
d["is_fr"] = d["condition"] != "Native"
fr = d[d.is_fr]
assert d.participant.nunique() == 27 and len(d) == 8100, (d.participant.nunique(), len(d))

def per_participant(x):
    ev, cat = x[x.event], x[~x.event]
    return pd.Series(dict(
        correct=x.correct.mean(), hit=ev.responded.eq(1).mean(),
        false_alarm=cat.responded.eq(1).mean(), card=ev.correct.mean(),
        selection=ev.loc[ev.correct.eq(1), "selectionMs"].median(),
        first_gaze=ev.firstGazeOnTargetMs.median()))

pp = fr.groupby(["participant", "app"]).apply(per_participant, include_groups=False).reset_index()

def tci(v):
    v = np.asarray(v, float); v = v[~np.isnan(v)]
    m = v.mean(); h = stats.t.ppf(.975, len(v) - 1) * stats.sem(v)
    return m, h

def paired_diff(metric):
    w = pp.pivot(index="participant", columns="app", values=metric)
    return (w["DFR"] - w["FFR"]).dropna()

def sg(v, nd=2):
    """signed number typeset in math mode (true minus sign)"""
    return f"${v:+.{nd}f}$"

def save(fig, name):
    fig.savefig(out / f"{name}.pdf")
    plt.close(fig)
    print("wrote", out / f"{name}.pdf")

# ---------------------------------------------------- 1. mode_comparison
metrics = [("correct", "Overall\ncorrectness"), ("hit", "Event hit rate"),
           ("false_alarm", "Catch-trial\nfalse alarms"), ("card", "Correct\nevent-card ID")]
fig, ax = plt.subplots(figsize=(TW, 2.25))
x = np.arange(len(metrics)); w = 0.36
for j, (app, col) in enumerate([("FFR", FFR_C), ("DFR", DFR_C)]):
    vals = [tci(100 * pp.loc[pp.app == app, k]) for k, _ in metrics]
    m = [v[0] for v in vals]; e = [v[1] for v in vals]
    bars = ax.bar(x + (j - .5) * w, m, w, yerr=e, color=col, label=app,
                  error_kw=dict(elinewidth=.7, capsize=2.2, capthick=.7, ecolor="0.15"))
    for b, mv, ev in zip(bars, m, e):
        ax.text(b.get_x() + b.get_width() / 2, mv + ev + 1.5, f"{mv:.1f}",
                ha="center", va="bottom", fontsize=6.5)
ax.set_xticks(x, [l for _, l in metrics])
ax.set_ylabel(r"Participant mean (\%)")
ax.set_ylim(0, 100); ax.set_yticks(range(0, 101, 20))
ax.grid(axis="y", color="0.9", lw=.5); ax.set_axisbelow(True)
ax.legend(frameon=False, ncols=2, loc="upper right")
fig.tight_layout(pad=0.3)
save(fig, "mode_comparison")

# ------------------------------------------ 2. paired_accuracy_contrasts
keys = [("correct", "Overall correctness"), ("hit", "Event hit rate"),
        ("false_alarm", "Catch-trial false alarms"), ("card", "Correct event-card ID")]
fig, ax = plt.subplots(figsize=(0.72 * TW, 1.75))
ys = np.arange(len(keys))
for y, (k, lab) in zip(ys, keys):
    m, h = tci(100 * paired_diff(k))
    ax.errorbar(m, y, xerr=h, fmt="o", ms=3.5, color=FFR_C, elinewidth=.9, capsize=2.5, capthick=.8)
    ax.text(m + h + 0.6, y, f"{sg(m)} [{sg(m-h)}, {sg(m+h)}]", va="center", fontsize=6.5)
ax.axvline(0, color=GREY, lw=.7)
ax.set_yticks(ys, [l for _, l in keys]); ax.invert_yaxis()
ax.set_xlabel(r"DFR $-$ FFR (percentage points)")
ax.set_xlim(-9, 30); ax.set_xticks(range(-5, 21, 5)); ax.grid(axis="x", color="0.9", lw=.5); ax.set_axisbelow(True)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
fig.tight_layout(pad=0.3)
save(fig, "paired_accuracy_contrasts")

# ------------------------------------------- 3. paired_selection_latency
fig, axes = plt.subplots(1, 2, figsize=(TW, 2.0), sharey=False)
for ax, (k, title) in zip(axes, [("selection", "(a) Median correct selection latency"),
                                 ("first_gaze", "(b) Median first target gaze")]):
    dv = paired_diff(k).sort_index()
    xs = np.arange(1, len(dv) + 1)
    ax.axhline(0, color=GREY, lw=.7)
    ax.scatter(xs, dv.values, s=11, color=FFR_C, edgecolors="white", linewidths=.3, zorder=3)
    m, h = tci(dv.values)
    ax.axhspan(m - h, m + h, color=DFR_C, alpha=.18, lw=0)
    ax.axhline(m, color=DFR_C, ls="--", lw=1)
    ax.text(.97, .04, f"mean {sg(m,1)} ms\n95\\% CI [{sg(m-h,1)}, {sg(m+h,1)}]",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5)
    ax.set_title(title, loc="left", fontsize=8)
    ax.set_xlabel("Participant (ordered ID)")
    ax.set_xlim(0, len(dv) + 1); ax.set_xticks([1, 5, 10, 15, 20, 25])
    ax.grid(axis="y", color="0.9", lw=.5); ax.set_axisbelow(True)
axes[0].set_ylabel(r"DFR $-$ FFR (ms)")
fig.tight_layout(pad=0.3, w_pad=1.2)
save(fig, "paired_selection_latency")

# ------------------------------------------ 4. profile_accuracy_by_profile
order = [f"{s}-{l}" for s in "sml" for l in "LMH"]
pa = fr.groupby(["condition", "app"]).correct.mean().unstack().loc[order] * 100
fig, ax = plt.subplots(figsize=(TW, 3.0))
yp = np.arange(len(order)); h = .38
for j, (app, col) in enumerate([("FFR", FFR_C), ("DFR", DFR_C)]):
    bars = ax.barh(yp + (j - .5) * h, pa[app], h, color=col, label=app)
    ax.bar_label(bars, fmt="%.1f", padding=1.5, fontsize=6.5)
ax.set_yticks(yp, [r"\texttt{" + o + "}" for o in order]); ax.invert_yaxis()
ax.set_xlim(0, 85); ax.set_xticks(range(0, 81, 10))
ax.set_xlabel(r"Correct trials (\%)"); ax.set_ylabel("Foveated profile")
ax.grid(axis="x", color="0.9", lw=.5); ax.set_axisbelow(True)
ax.legend(frameon=False, ncols=2, loc="lower center", bbox_to_anchor=(.5, 1.0))
fig.tight_layout(pad=0.3)
save(fig, "profile_accuracy_by_profile")

# ------------------------------------------ 5. indicator_identification
ind_order = ["AirQuality", "Humidity", "Illuminance", "Temperature"]
ind_lab = ["Air quality", "Humidity", "Illuminance", "Temperature"]
ia = fr[fr.event].groupby(["cardName", "app"]).correct.mean().unstack().loc[ind_order] * 100
fig, ax = plt.subplots(figsize=(0.72 * TW, 1.9))
yi = np.arange(len(ind_order)); h = .38
for j, (app, col) in enumerate([("FFR", FFR_C), ("DFR", DFR_C)]):
    bars = ax.barh(yi + (j - .5) * h, ia[app], h, color=col, label=app)
    ax.bar_label(bars, fmt="%.1f", padding=1.5, fontsize=6.5)
ax.set_yticks(yi, ind_lab); ax.invert_yaxis()
ax.set_xlim(0, 85); ax.set_xticks(range(0, 81, 20))
ax.set_xlabel(r"Correct event-card identification (\%)")
ax.grid(axis="x", color="0.9", lw=.5); ax.set_axisbelow(True)
ax.legend(frameon=False, ncols=2, loc="lower center", bbox_to_anchor=(.5, 1.0))
fig.tight_layout(pad=0.3)
save(fig, "indicator_identification")

# sanity checks against the manuscript tables
assert round(pa.loc["s-L", "FFR"], 2) == 67.16 and round(ia.loc["Temperature", "DFR"], 2) == 72.11
print("checks passed")
