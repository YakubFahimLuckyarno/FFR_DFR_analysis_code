# FFR vs. DFR peripheral anomaly detection — data and analysis code

Data and analysis code for:

> Luckyarno, Y.F., Pratama, T.O., Persada, A.G., Krisna, E.A., Azvi, M.K.F., Waruwu, M.M., Wijaya, R., Fernando, E.
> *Task-Based Evaluation of Fixed and Dynamic Foveated Rendering for Peripheral Anomaly Detection in
> Immersive Building Environmental Monitoring.* Submitted to *The Visual Computer*.

The scripts reproduce every statistic, table, and data figure in the paper from the de-identified
trial-level logs. The Unity application used to collect the data is not part of this repository.

## Quick start

```bash
pip install -r requirements.txt                       # Python 3.10+
Rscript -e 'install.packages(c("lme4", "emmeans"))'   # R 4.3+
bash run_all.sh                                       # about 3 minutes
```

Or step by step, from the repository root:

| Step | Command | Produces |
|---|---|---|
| 1 | `python analysis/01_prepare_data.py` | `derived/` analysis datasets (complete cases, verified order) |
| 2 | `python analysis/02_paired_analysis.py` | `results/paired_results.txt` and CSV tables |
| 3 | `Rscript analysis/03_glmm_equivalence.R derived/trial_level_analyzed.csv results/glmm` | `results/glmm/` GLMM tests, estimated marginal means, LaTeX table |
| 4 | `Rscript analysis/04_glmm_sensitivity_all.R` | `results/glmm_sensitivity_all.csv` |
| 5 | `python analysis/05_make_figures.py` | `figures/*.pdf` (needs a LaTeX installation) |

The `derived/`, `results/` and `figures/` folders already hold the outputs of a full run, so
the results can be inspected without running anything.

## Where each result in the paper comes from

| Paper | Script | Output |
|---|---|---|
| Sect. 4.2 timing (onset 2,017 ms, dwell 1,015 ms, `responseSource`) | 02 | `paired_results.txt` |
| Table 3 (dataset accounting and telemetry audit) | 01, 02 | `table3_audit.csv` |
| Table 4, Panels A–C (paired outcomes, native controls, difference-in-differences) | 02 | `table4_paired_outcomes.csv` |
| Sect. 5.2 pooled totals, FR − Native contrasts, 90% CI, TOST, sensitivity power | 02 | `paired_results.txt`, `equivalence_power.csv` |
| Sect. 5.3.1 session order (period) and sequence-stratified effects | 02 | `paired_results.txt` |
| Table 5 (anomaly class) | 02 | `table5_anomaly_class.csv` |
| Fig. 7 / Fig. 8 values (profile, indicator) | 02 | `fig7_profile_correctness.csv`, `fig8_indicator_identification.csv` |
| Table 6 and Sect. 5.4 (GLMMs M1–M3, odds ratios, model-estimated probabilities) | 03 | `glmm/glmm_lrt_*.csv`, `glmm/glmm_did.csv`, `glmm/emm_*.csv` |
| Sect. 6.4, limitation 4 (all 31 identifiers: paired contrast; GLMM) | 02, 04 | `paired_results.txt`, `glmm_sensitivity_all.csv` |
| Sect. 5.1 (excluding the DFR trial logged as `custom`) | 02 | `paired_results.txt` |
| Figs. 4–8 | 05 | `figures/*.pdf` |

## Data

`data/trials/P??_Exp2_all_blocks.csv` — one file per participant (31 files, P01–P31). Each row is one trial
(practice and main). Participants P01, P27, P28 and P29 lack one or two complete blocks and are excluded
from the paired analyses (complete cases: 27). `01_prepare_data.py` applies this rule and prints which blocks
are missing.

`data/session_order.csv` — application that each participant actually completed first, taken from the
recorded session start times. Use this, not the logged `appOrder` field, which disagrees with the start times
for 11 of the 27 complete cases.

Main columns of the trial files:

| Column | Meaning |
|---|---|
| `participant` | pseudonymous ID (P01–P31) |
| `app` | application build: `FFR` or `DFR` |
| `condition` | `Native` or foveated profile `s/m/l-L/M/H` (clear field × level) |
| `frMode`, `frLevel`, `frClearFov` | logged foveation request (`disable`/`custom`/`gaze-custom`; low/medium/high; 10/20/30) |
| `practice` | 1 = practice trial (excluded from analysis) |
| `cardName`, `eventKind` | target card and anomaly class (`Danger`, `Warning`, `Missing`); empty = catch trial |
| `responded`, `responseCard`, `responseSource` | any selection (1/0), selected card (−1 = none), input used |
| `correct` | 1 = exact anomalous card selected (event) or no selection (catch) |
| `selectionMs` | time from anomaly onset to completed gaze-dwell selection |
| `firstGazeOnTargetMs` | time from anomaly onset to first gaze on the target card (empty if not logged) |
| `eventMs` | time from trial arming to anomaly onset |
| `gazeSource`, `gazeLossPct`, `saccadeLatencyMs`, `fixationWaitMs` | telemetry fields (see Sect. 5.1 on their limitations) |
| `appOrder`, `appPosition` | **logged** order — not reliable; see `session_order.csv` |

### De-identification

The trial files contain pseudonymous IDs only. Session dates, clock times, demographic data and the mapping
between pseudonymous IDs and the IDs entered on the headset are not included, because together they could
identify individuals in a small participant pool. Times in the trial files (`onsetTime`) are seconds since
application start.

## Software

Results in `results/` were produced with Python 3.13 (pandas 3.0, NumPy 2.5, SciPy 1.18, Matplotlib 3.11)
and R 4.3.3 (lme4 1.1-35.1, emmeans 1.10.0); see `results/glmm/session_info.txt`. GLMM estimates can differ
in the last decimal place across lme4 versions and optimizers.

## License

Code: MIT License. Data: CC BY 4.0. (Change both in `LICENSE` if your institution requires otherwise.)

## Contact

Yakub F. Luckyarno, Department of Nuclear Engineering and Engineering Physics, Universitas Gadjah Mada —
yakubfahimluckyarno@ugm.ac.id
