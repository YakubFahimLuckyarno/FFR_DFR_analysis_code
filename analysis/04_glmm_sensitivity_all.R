#!/usr/bin/env Rscript
# =============================================================================
# 04_glmm_sensitivity_all.R -- sensitivity check for the limitation in Sect. 6.4:
# model M1 (additive) refitted on ALL available foveated trials from the 31
# identifiers, including the four incomplete cases.
#
# Usage:  Rscript analysis/04_glmm_sensitivity_all.R      (from the repository root)
# Input:  derived/trials_main_all.csv     Output: results/glmm_sensitivity_all.csv
# =============================================================================
suppressPackageStartupMessages({ library(lme4); library(emmeans) })
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "asymptotic")

d <- read.csv("derived/trials_main_all.csv", stringsAsFactors = FALSE)
d <- d[d$is_fr %in% c(TRUE, "True"), ]
d$app   <- factor(d$app, levels = c("FFR", "DFR"))
d$clear <- factor(d$frClearFov)
d$level <- factor(d$frLevel, levels = c("low", "medium", "high"))
d$sess  <- factor(d$session_position_verified)
d$participant <- factor(d$participant)
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

m  <- glmer(correct ~ app + clear + level + sess + (1 + app | participant),
            data = d, family = binomial, control = ctrl)
m0 <- update(m, . ~ . - app)
lrt <- anova(m0, m)
or  <- summary(contrast(emmeans(m, ~ app), "revpairwise", type = "response"), infer = TRUE)

out <- data.frame(participants = nlevels(d$participant), trials = nrow(d),
                  odds_ratio_DFR_vs_FFR = or$odds.ratio,
                  lcl = or$asymp.LCL, ucl = or$asymp.UCL,
                  lrt_chisq = lrt$Chisq[2], lrt_p = lrt$`Pr(>Chisq)`[2],
                  singular = isSingular(m))
print(out, digits = 4)
dir.create("results", showWarnings = FALSE)
write.csv(out, "results/glmm_sensitivity_all.csv", row.names = FALSE)
