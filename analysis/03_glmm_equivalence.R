#!/usr/bin/env Rscript
# =============================================================================
# FFR vs DFR (Experiment 2) -- GLMM, native difference-in-differences,
# equivalence-bound (TOST) and sensitivity-power analysis.
#
# Usage:
#   Rscript analysis/03_glmm_equivalence.R derived/trial_level_analyzed.csv results/glmm
#
# Outputs (in outdir, default "./analysis_out"):
#   equivalence_summary.csv     paired DFR-FFR correctness, 95/90% CI, TOST, MDE
#   glmm_lrt_overall.csv        LRTs: overall correctness, foveated trials
#   glmm_lrt_card.csv           LRTs: correct card ID, foveated event trials
#   glmm_did.csv                native DiD (correctness GLMM, first-gaze LMM)
#   emm_app.csv / emm_event_class.csv / emm_indicator.csv / emm_profile.csv
#   tables/glmm_table.tex       LaTeX table \input by the manuscript
#   tables/stats_macros.tex     \newcommand macros with key numbers
#   session_info.txt            R + package versions (reproducibility)
#
# Requires: lme4, emmeans  (install.packages(c("lme4","emmeans")))
# =============================================================================

suppressPackageStartupMessages({
  library(lme4)
  library(emmeans)
})
options(contrasts = c("contr.sum", "contr.poly"))   # main effects = averaged effects
emm_options(lmer.df = "asymptotic")

args   <- commandArgs(trailingOnly = TRUE)
infile <- if (length(args) >= 1) args[1] else "derived/trial_level_analyzed.csv"
# RStudio / interactive use: if the CSV is not in the working directory,
# open a file picker so you can select trial_level_analyzed.csv yourself.
if (!file.exists(infile)) {
  if (interactive()) {
    message("Select trial_level_analyzed.csv in the dialog...")
    infile <- file.choose()
  } else stop("Input file not found: ", infile)
}
# Outputs go next to the input CSV unless a second argument is given.
outdir <- if (length(args) >= 2) args[2] else "results/glmm"
dir.create(file.path(outdir, "tables"), recursive = TRUE, showWarnings = FALSE)
cat("Input :", normalizePath(infile), "\nOutput:", normalizePath(outdir), "\n")

# -----------------------------------------------------------------------------
# 1. COLUMN MAPPING -- edit the first entry of any vector if your CSV differs.
#    Each vector lists candidate names; the first one found (case-insensitive)
#    is used. Set an entry to NA if the column truly does not exist.
# -----------------------------------------------------------------------------
COLS <- list(
  pid        = c("participant", "participant_id", "participantId", "pid", "subject"),
  app        = c("app", "application", "mode", "appMode", "build"),
  clear      = c("frClearFov", "clearFov", "clear_fov"),
  level      = c("frLevel", "level", "fr_level"),
  frmode     = c("frMode", "fr_mode"),
  profile    = c("profile", "condition", "profileCode", "condition_code"),
  practice   = c("practice", "isPractice", "is_practice"),
  correct    = c("correct", "isCorrect", "trialCorrect"),
  event_cls  = c("eventKind", "eventType", "event_type", "eventClass", "event_class", "anomaly"),
  is_event   = c("event", "isEvent", "is_event", "eventPresent", "event_present", "trialType"),
  target     = c("cardName", "targetIndicator", "target", "target_indicator", "indicator", "targetCard"),
  selected   = c("selectedIndicator", "selected", "response", "selectedCard"),
  responded  = c("responded", "anyResponse", "hasResponse"),
  sel_ms     = c("selectionMs", "selection_ms", "rt", "responseMs"),
  fg_ms      = c("firstGazeOnTargetMs", "firstTargetGazeMs", "first_target_gaze_ms", "firstGazeMs", "gazeArrivalMs"),
  # NOTE: appPosition in trial_level_analyzed.csv is the LOGGED order. If a file
  # verified_order.csv (columns: participant, first_app = FFR/DFR) sits next to the
  # input CSV, the timestamp-verified order from that file is used instead.
  order_pos  = c("session_position_verified", "appPositionVerified", "verified_position",
                 "sessionPosition", "appPosition", "appOrderPos")
)

raw <- read.csv(infile, stringsAsFactors = FALSE, check.names = FALSE)
find_col <- function(cands) {
  if (all(is.na(cands))) return(NA_character_)
  hit <- match(tolower(cands), tolower(names(raw)))
  hit <- hit[!is.na(hit)]
  if (length(hit)) names(raw)[hit[1]] else NA_character_
}
cm <- vapply(COLS, find_col, character(1))
cat("Column mapping used:\n"); print(cm)
need <- c("pid", "app", "correct")
if (any(is.na(cm[need]))) stop("Required columns missing: ", paste(need[is.na(cm[need])], collapse = ", "))

g <- function(k) if (is.na(cm[[k]])) rep(NA, nrow(raw)) else raw[[cm[[k]]]]
to01 <- function(x) {
  if (is.logical(x)) return(as.integer(x))
  x <- tolower(trimws(as.character(x)))
  out <- ifelse(x %in% c("1", "true", "t", "yes", "y"), 1L,
         ifelse(x %in% c("0", "false", "f", "no", "n", ""), 0L, NA_integer_))
  out
}

d <- data.frame(
  pid      = factor(g("pid")),
  app_raw  = as.character(g("app")),
  clear    = as.character(g("clear")),
  level    = as.character(g("level")),
  frmode   = tolower(as.character(g("frmode"))),
  profile  = as.character(g("profile")),
  practice = to01(g("practice")),
  correct  = to01(g("correct")),
  ev_cls   = as.character(g("event_cls")),
  is_ev    = g("is_event"),
  target   = as.character(g("target")),
  selected = as.character(g("selected")),
  sel_ms   = suppressWarnings(as.numeric(g("sel_ms"))),
  fg_ms    = suppressWarnings(as.numeric(g("fg_ms"))),
  order_pos= suppressWarnings(as.numeric(g("order_pos"))),
  stringsAsFactors = FALSE
)

# --- harmonise application label -------------------------------------------
ua <- toupper(d$app_raw)
d$app <- factor(ifelse(grepl("DFR|GAZE|DYN", ua), "DFR",
                ifelse(grepl("FFR|FIX", ua), "FFR", NA)), levels = c("FFR", "DFR"))
if (anyNA(d$app)) stop("Could not map some app labels to FFR/DFR: ",
                       paste(unique(d$app_raw[is.na(d$app)]), collapse = ", "))

# --- native vs foveated ------------------------------------------------------
is_native <- (d$frmode %in% c("disable", "disabled", "off", "none")) |
             grepl("^native$", tolower(d$profile)) |
             (is.na(d$clear) | d$clear %in% c("", "NA", "N/A")) & !is.na(d$frmode) & d$frmode == "disable"
is_native[is.na(is_native)] <- FALSE
d$fr_on <- factor(ifelse(is_native, "Native", "FR"), levels = c("Native", "FR"))

# --- event indicator ---------------------------------------------------------
ev_from_flag <- rep(NA_integer_, nrow(d))
if (!all(is.na(d$is_ev))) {
  iv <- tolower(trimws(as.character(d$is_ev)))
  ev_from_flag <- ifelse(iv %in% c("1", "true", "t", "yes", "event", "signal", "present", "target"), 1L,
                  ifelse(iv %in% c("0", "false", "f", "no", "catch", "noise", "absent", "nontarget",
                                   "no_event", "noevent", "none"), 0L, NA_integer_))
}
ec <- tolower(trimws(as.character(d$ev_cls)))
ev_from_cls <- ifelse(is.na(ec) | ec %in% c("", "none", "na", "n/a", "null", "catch", "normal",
                                            "nominal", "no_event", "noevent"), 0L, 1L)
# Use the explicit flag only if it is fully recognised and contains both events and catch trials;
# otherwise derive event presence from the event-class column.
flag_ok <- !anyNA(ev_from_flag) && all(c(0L, 1L) %in% ev_from_flag)
d$event <- if (flag_ok) ev_from_flag else ev_from_cls
cat(sprintf("\nEvent indicator derived from: %s\n",
            if (flag_ok) paste0("column '", cm[["is_event"]], "'") else paste0("column '", cm[["event_cls"]], "'")))
cat("Event-class values found:\n"); print(table(d$ev_cls, useNA = "ifany"))
cat("Event (1) vs catch (0) trials:\n"); print(table(d$event, useNA = "ifany"))
if (!all(c(0L, 1L) %in% d$event))
  stop("Could not identify both event and catch trials. Check the 'event_cls' / 'is_event' ",
       "entries in the COLS block against names(raw) and the tables printed above.")
d$ev_cls[d$event == 0L] <- "None"

# --- responded (any card) and correct card ----------------------------------
if (!is.na(cm[["responded"]])) {
  d$responded <- to01(raw[[cm[["responded"]]]])
} else {
  has_sel <- !is.na(d$selected) & !(tolower(d$selected) %in% c("", "none", "na", "null", "timeout", "-1"))
  d$responded <- as.integer(has_sel)
}
d$card_corr  <- ifelse(d$event == 1L, d$correct, NA_integer_)   # correct on event = exact card
if (all(is.na(d$selected)) && is.na(cm[["responded"]]))
  warning("No 'selected' column: hit/false-alarm rates cannot be recomputed; ",
          "catch-trial false alarm is derived as 1 - correct.")
if (is.na(cm[["responded"]]))
  d$responded[is.na(d$selected) & d$event == 0L] <- 1L - d$correct[is.na(d$selected) & d$event == 0L]

# --- profile codes (s/m/l x L/M/H) ------------------------------------------
lvl_map <- c(low = "L", l = "L", medium = "M", med = "M", m = "M", high = "H", h = "H")
d$level_c <- unname(lvl_map[tolower(d$level)])
d$clear_c <- factor(d$clear)
d$level_c <- factor(d$level_c, levels = c("L", "M", "H"))

# -----------------------------------------------------------------------------
# 2. COMPLETE-CASE FILTER (main trials, 20 app x profile blocks of 15 trials)
# -----------------------------------------------------------------------------
d <- d[is.na(d$practice) | d$practice == 0L, ]
d$block <- interaction(d$app, ifelse(d$fr_on == "Native", "Native",
                       paste(d$clear, d$level_c, sep = "_")), drop = TRUE)
cnt <- table(d$pid, d$block)
complete_ids <- rownames(cnt)[apply(cnt, 1, function(r) sum(r == 15) == 20)]
cat(sprintf("Participants: %d total, %d complete cases\n", nlevels(d$pid), length(complete_ids)))
cc <- droplevels(d[d$pid %in% complete_ids, ])
cat(sprintf("Main trials analysed: %d (FR %d, Native %d)\n",
            nrow(cc), sum(cc$fr_on == "FR"), sum(cc$fr_on == "Native")))
vfile <- file.path(dirname(normalizePath(infile)), "verified_order.csv")
if (file.exists(vfile)) {
  vo <- read.csv(vfile, stringsAsFactors = FALSE)
  names(vo) <- tolower(names(vo))
  if (!all(c("participant", "first_app") %in% names(vo)))
    stop("verified_order.csv needs columns 'participant' and 'first_app'")
  vo$first_app <- toupper(trimws(vo$first_app))
  bad <- vo$participant[!(vo$first_app %in% c("FFR", "DFR")) & vo$participant %in% complete_ids]
  if (length(bad)) stop("verified_order.csv: first_app must be FFR or DFR; fix rows for ", paste(bad, collapse = ", "))
  fa <- vo$first_app[match(as.character(cc$pid), vo$participant)]
  if (anyNA(fa)) stop("verified_order.csv lacks: ",
                      paste(unique(as.character(cc$pid)[is.na(fa)]), collapse = ", "))
  logged <- cc$order_pos
  cc$order_pos <- ifelse(as.character(cc$app) == fa, 1, 2)
  mism <- tapply(logged != cc$order_pos, cc$pid, any)
  cat(sprintf("Session order: timestamp-verified (verified_order.csv); %d first-%s / %d first-%s; ",
              sum(vo$first_app[vo$participant %in% complete_ids] == "DFR"), "DFR",
              sum(vo$first_app[vo$participant %in% complete_ids] == "FFR"), "FFR"))
  cat(sprintf("logged order differed for %d participants\n", sum(mism, na.rm = TRUE)))
} else if (!all(is.na(cc$order_pos))) {
  warning("verified_order.csv not found: session position uses the LOGGED column '",
          cm[["order_pos"]], "', which disagreed with file timestamps for 11/27 participants. ",
          "Create verified_order.csv (participant, first_app) before reporting order effects.")
}
if (all(is.na(cc$order_pos))) {
  warning("No verified session-position column: order covariate omitted from GLMMs.")
  use_order <- FALSE
} else {
  cc$order_pos <- factor(cc$order_pos); use_order <- TRUE
}

fr <- droplevels(cc[cc$fr_on == "FR", ])
fr$clear_c <- droplevels(fr$clear_c)

# -----------------------------------------------------------------------------
# 3. EQUIVALENCE BOUND + SENSITIVITY POWER (participant-level, primary outcome)
# -----------------------------------------------------------------------------
pm <- aggregate(correct ~ pid + app, data = fr, FUN = mean)
w  <- reshape(pm, idvar = "pid", timevar = "app", direction = "wide")
dif <- 100 * (w$correct.DFR - w$correct.FFR)
n  <- length(dif); m <- mean(dif); s <- sd(dif); se <- s / sqrt(n); df <- n - 1
t0 <- m / se; p0 <- 2 * pt(-abs(t0), df)
ci95 <- m + c(-1, 1) * qt(.975, df) * se
ci90 <- m + c(-1, 1) * qt(.95,  df) * se
tost <- function(margin) {
  p_lo <- pt((m + margin) / se, df, lower.tail = FALSE)   # H0: diff <= -margin
  p_hi <- pt((m - margin) / se, df)                      # H0: diff >= +margin
  max(p_lo, p_hi)
}
min_margin <- max(abs(ci90))                             # smallest bound equivalence would pass
mde <- power.t.test(n = n, sd = s, sig.level = .05, power = .80, type = "one.sample")$delta
eq <- data.frame(
  n = n, mean_diff_pp = m, sd_diff_pp = s, se_pp = se, t = t0, df = df, p = p0,
  ci95_lo = ci95[1], ci95_hi = ci95[2], ci90_lo = ci90[1], ci90_hi = ci90[2],
  tost_p_3pp = tost(3), tost_p_5pp = tost(5), tost_p_6pp = tost(6),
  min_equiv_margin_pp = min_margin, mde80_pp = mde
)
write.csv(eq, file.path(outdir, "equivalence_summary.csv"), row.names = FALSE)
cat("\nEquivalence / sensitivity:\n"); print(round(eq, 3))

# -----------------------------------------------------------------------------
# 4. GLMM helpers
# -----------------------------------------------------------------------------
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
fit_glmer <- function(f, dname) {
  # Try random app slope first; fall back to random intercept on failure/singularity.
  # dname = name (string) of a global data frame, so update()/refit() can find it.
  data <- get(dname, envir = globalenv())
  f_slope <- update(f, . ~ . + (1 + app | pid))
  m1 <- tryCatch(suppressMessages(glmer(f_slope, data = data, family = binomial, control = ctrl)),
                 error = function(e) NULL)
  if (!is.null(m1) && !isSingular(m1) && length(m1@optinfo$conv$lme4$messages) == 0) {
    m1@call$data <- as.name(dname); attr(m1, "re") <- "(1 + app | participant)"; return(m1)
  }
  m2 <- glmer(update(f, . ~ . + (1 | pid)), data = data, family = binomial, control = ctrl)
  m2@call$data <- as.name(dname); attr(m2, "re") <- "(1 | participant)"; m2
}
lrt <- function(full, reduced, term) {
  a <- anova(reduced, full)
  data.frame(term = term, chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>Chisq)`[2])
}
refit <- function(model, drop) update(model, as.formula(paste(". ~ . -", drop)))

ord <- if (use_order) " + order_pos" else ""

# -----------------------------------------------------------------------------
# 5. MODEL 1 -- overall correctness, foveated trials (app x clear x level)
# -----------------------------------------------------------------------------
cat("\nFitting Model 1 (overall correctness, foveated trials)...\n")
f_full <- as.formula(paste("correct ~ app * clear_c * level_c", ord))
m1_full <- fit_glmer(f_full, "fr")
re1 <- attr(m1_full, "re")
m1_2w  <- refit(m1_full, "app:clear_c:level_c")
m1_add <- update(m1_2w, . ~ . - app:clear_c - app:level_c - clear_c:level_c)
lrt1 <- rbind(
  lrt(m1_full, m1_2w, "Mode x clear field x level"),
  lrt(m1_2w, refit(m1_2w, "app:clear_c"),  "Mode x clear field"),
  lrt(m1_2w, refit(m1_2w, "app:level_c"),  "Mode x foveation level"),
  lrt(m1_2w, refit(m1_2w, "clear_c:level_c"), "Clear field x foveation level"),
  lrt(m1_add, refit(m1_add, "app"),     "Mode (FFR vs DFR)"),
  lrt(m1_add, refit(m1_add, "clear_c"), "Clear field"),
  lrt(m1_add, refit(m1_add, "level_c"), "Foveation level")
)
if (use_order) lrt1 <- rbind(lrt1, lrt(m1_add, refit(m1_add, "order_pos"), "Session position"))
lrt1$model <- "M1: overall correctness"
write.csv(lrt1, file.path(outdir, "glmm_lrt_overall.csv"), row.names = FALSE)

emm_app <- emmeans(m1_add, ~ app, type = "response")
app_or  <- summary(contrast(emmeans(m1_add, ~ app), "revpairwise"), infer = TRUE, type = "response")
app_pd  <- summary(contrast(regrid(emmeans(m1_add, ~ app)), "revpairwise"), infer = TRUE)
ea <- as.data.frame(summary(emm_app))
emm_app_out <- data.frame(
  what  = c(paste("model-estimated P(correct),", ea$app), "DFR/FFR odds ratio", "DFR-FFR probability difference"),
  est   = c(ea$prob, app_or$odds.ratio, app_pd$estimate),
  lcl   = c(ea$asymp.LCL, app_or$asymp.LCL, app_pd$asymp.LCL),
  ucl   = c(ea$asymp.UCL, app_or$asymp.UCL, app_pd$asymp.UCL))
write.csv(emm_app_out, file.path(outdir, "emm_app.csv"), row.names = FALSE)
emm_prof <- as.data.frame(summary(emmeans(m1_full, ~ app | clear_c * level_c, type = "response")))
write.csv(emm_prof, file.path(outdir, "emm_profile.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. MODEL 2 -- correct card identification, foveated EVENT trials
# -----------------------------------------------------------------------------
ev <- droplevels(fr[fr$event == 1L & !is.na(fr$card_corr), ])
cat(sprintf("Foveated event trials for Model 2: %d\n", nrow(ev)))
if (nrow(ev) == 0) stop("No foveated event trials found -- see the event tables printed earlier.")
has_cls <- length(unique(ev$ev_cls)) > 1
has_ind <- !all(is.na(ev$target)) && length(unique(ev$target)) > 1
ev$ev_cls <- factor(ev$ev_cls); ev$target <- factor(ev$target)
terms2 <- c("app", "clear_c", "level_c", if (has_cls) "ev_cls", if (has_ind) "target")
cat("\nFitting Model 2 (correct card, foveated event trials)...\n")
f2 <- as.formula(paste("card_corr ~", paste(terms2, collapse = " + "), ord))
m2 <- fit_glmer(f2, "ev")
re2 <- attr(m2, "re")
lab2 <- c(app = "Mode (FFR vs DFR)", clear_c = "Clear field", level_c = "Foveation level",
          ev_cls = "Anomaly class", target = "Indicator (card identity/position)")
lrt2 <- do.call(rbind, lapply(terms2, function(tm) lrt(m2, refit(m2, tm), lab2[[tm]])))
if (has_cls) lrt2 <- rbind(lrt2, lrt(update(m2, . ~ . + app:ev_cls), m2, "Mode x anomaly class"))
if (has_ind) lrt2 <- rbind(lrt2, lrt(update(m2, . ~ . + app:target), m2, "Mode x indicator"))
if (use_order) lrt2 <- rbind(lrt2, lrt(m2, refit(m2, "order_pos"), "Session position"))
lrt2$model <- "M2: correct card (event trials)"
write.csv(lrt2, file.path(outdir, "glmm_lrt_card.csv"), row.names = FALSE)
if (has_cls) write.csv(as.data.frame(summary(emmeans(m2, ~ ev_cls, type = "response"))),
                       file.path(outdir, "emm_event_class.csv"), row.names = FALSE)
if (has_ind) write.csv(as.data.frame(summary(emmeans(m2, ~ target, type = "response"))),
                       file.path(outdir, "emm_indicator.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 7. MODEL 3 -- native difference-in-differences (all 8,100 trials)
# -----------------------------------------------------------------------------
cat("\nFitting Model 3 (native DiD)...\n")
m3 <- fit_glmer(as.formula(paste("correct ~ app * fr_on", ord)), "cc")
re3 <- attr(m3, "re")
did_lrt <- lrt(m3, refit(m3, "app:fr_on"), "Mode x foveation on (DiD, correctness)")
did_or  <- summary(contrast(emmeans(m3, ~ app * fr_on), interaction = "revpairwise"),
                   infer = TRUE, type = "response")
# first-gaze LMM on log latency, event trials with a recorded arrival
fg <- droplevels(cc[cc$event == 1L & is.finite(cc$fg_ms) & cc$fg_ms > 0, ])
did_fg <- NULL
if (nrow(fg) > 100) {
  m4 <- lmer(as.formula(paste("log(fg_ms) ~ app * fr_on", ord, "+ (1 | pid)")), data = fg, REML = FALSE)
  m4r <- update(m4, . ~ . - app:fr_on)
  a4 <- anova(m4r, m4)
  ratio <- summary(contrast(emmeans(m4, ~ app * fr_on), interaction = "revpairwise"),
                   infer = TRUE, type = "response")
  did_fg <- data.frame(term = "Mode x foveation on (DiD, log first gaze)",
                       chisq = a4$Chisq[2], df = a4$Df[2], p = a4$`Pr(>Chisq)`[2],
                       est = ratio$ratio, lcl = ratio$asymp.LCL, ucl = ratio$asymp.UCL,
                       scale = "ratio of ratios")
  fg_missing <- aggregate(is.finite(fg_ms) ~ app, data = cc[cc$event == 1L & cc$fr_on == "FR", ], FUN = mean)
  print(fg_missing)
}
did <- rbind(cbind(did_lrt, est = did_or$odds.ratio, lcl = did_or$asymp.LCL,
                   ucl = did_or$asymp.UCL, scale = "ratio of odds ratios"), did_fg)
write.csv(did, file.path(outdir, "glmm_did.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 8. LaTeX outputs
# -----------------------------------------------------------------------------
fp <- function(p) ifelse(p < .001, "$<$0.001", sprintf("%.3f", p))
row <- function(r) sprintf("%s & %.2f & %d & %s\\\\", r$term, r$chisq, as.integer(r$df), fp(r$p))
tex <- c(
  "\\begin{table}[!t]",
  "\\caption{Likelihood-Ratio Tests from Binomial GLMMs (Complete Cases, $n=27$)}",
  "\\label{tab:glmm}",
  "\\centering\\small\\setlength{\\tabcolsep}{3pt}",
  "\\begin{tabular*}{\\columnwidth}{@{\\extracolsep{\\fill}}lrrr@{}}",
  "\\toprule",
  "\\textbf{Term} & $\\chi^2$ & \\textbf{df} & $p$\\\\",
  "\\midrule",
  sprintf("\\multicolumn{4}{@{}l}{\\textit{M1: overall correctness, %s foveated trials}}\\\\",
          format(nrow(fr), big.mark = ",")),
  vapply(seq_len(nrow(lrt1)), function(i) row(lrt1[i, ]), ""),
  "\\midrule",
  sprintf("\\multicolumn{4}{@{}l}{\\textit{M2: correct card, %s foveated event trials}}\\\\",
          format(nrow(ev), big.mark = ",")),
  vapply(seq_len(nrow(lrt2)), function(i) row(lrt2[i, ]), ""),
  "\\midrule",
  sprintf("\\multicolumn{4}{@{}l}{\\textit{M3: native difference-in-differences, %s trials}}\\\\",
          format(nrow(cc), big.mark = ",")),
  vapply(seq_len(nrow(did)), function(i) row(did[i, ]), ""),
  "\\bottomrule",
  "\\end{tabular*}",
  "\\par\\vspace{1mm}\\parbox{\\columnwidth}{\\footnotesize",
  sprintf(paste0("Random effects: M1 %s; M2 %s; M3 %s. Sum-to-zero contrasts; main effects tested in the ",
                 "additive model, two-way terms in the two-way model. %s ",
                 "First-gaze DiD uses a Gaussian LMM on log latency. All tests exploratory and unadjusted."),
          re1, re2, re3, if (use_order) "Timestamp-verified session position included as a covariate." else ""),
  "}",
  "\\end{table}"
)
writeLines(tex, file.path(outdir, "tables", "glmm_table.tex"))

mac <- function(name, val) sprintf("\\newcommand{\\%s}{%s}", name, val)
px <- function(p) ifelse(p < .001, "$p<0.001$", sprintf("$p=%.3f$", p))   # full expression
macros <- c(
  "% Auto-generated by ffr_dfr_glmm_equivalence.R -- do not edit by hand",
  mac("EqNinety", sprintf("[$%+.2f$, $%+.2f$]", ci90[1], ci90[2])),
  mac("EqMinMargin", sprintf("%.1f", min_margin)),
  mac("EqTOSTfive", px(tost(5))),
  mac("EqMDE", sprintf("%.1f", mde)),
  mac("GlmmModeOR", sprintf("%.2f [%.2f, %.2f]", app_or$odds.ratio, app_or$asymp.LCL, app_or$asymp.UCL)),
  mac("GlmmModeP", px(lrt1$p[lrt1$term == "Mode (FFR vs DFR)"])),
  mac("GlmmModeClearP", px(lrt1$p[lrt1$term == "Mode x clear field"])),
  mac("GlmmModeLevelP", px(lrt1$p[lrt1$term == "Mode x foveation level"])),
  mac("GlmmThreeWayP", px(lrt1$p[lrt1$term == "Mode x clear field x level"])),
  if (has_cls) mac("GlmmClassP", px(lrt2$p[lrt2$term == "Anomaly class"])),
  if (has_ind) mac("GlmmIndicatorP", px(lrt2$p[lrt2$term == "Indicator (card identity/position)"])),
  mac("GlmmDiDP", px(did$p[1]))
)
writeLines(macros, file.path(outdir, "tables", "stats_macros.tex"))

writeLines(capture.output(sessionInfo()), file.path(outdir, "session_info.txt"))
cat("\nDone. Outputs written to", normalizePath(outdir), "\n")
cat("Copy", file.path(outdir, "tables"), "next to the .tex file (as ./tables/) and recompile.\n")
