## ----setup, include = FALSE-----------------------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)
old_options <- options(width = 100)
set.seed(1)

## ----library--------------------------------------------------------------------------------------
library(masque)

## ----trial----------------------------------------------------------------------------------------
trial <- read.csv(system.file("extdata", "john_alpha.csv", package = "masque"))
r <- propose_roles(trial, mode = "local", detect = FALSE)
r <- set_role(r, c("rep", "block"), role = "design", action = "keep")
r <- set_role(r, "gen", role = "treatment", action = "keep")
r <- set_role(r, "yield", role = "outcome", action = "scramble")
r <- set_role(r, c("plot", "row", "col"), role = "id", action = "keep")
m <- mask(trial, r, mode = "local", seed = 1L)
clone <- synthetic(m)

## ----spec-----------------------------------------------------------------------------------------
spec <- control_spec(
  on = "gen",
  target = "yield",
  effect = list(sd = 0.5),
  strata = "rep",
  n = 19L,
  seed = 2026L
)
spec

## ----controls-clone-------------------------------------------------------------------------------
ctl <- controls(clone, roles(m), spec)
ctl

## ----pipeline-------------------------------------------------------------------------------------
genotype_p <- function(d) {
  blocks <- interaction(d$rep, d$block, drop = TRUE)
  fit <- stats::lm(yield ~ blocks + gen, data = d)
  stats::anova(fit)["gen", "Pr(>F)"]
}

## ----run------------------------------------------------------------------------------------------
p_clone <- genotype_p(clone)
p_null <- genotype_p(control_table(ctl, "null"))
p_neg <- vapply(seq_len(spec@n), function(i) {
  genotype_p(control_table(ctl, "negative", i))
}, numeric(1))
p_pos <- vapply(seq_len(spec@n), function(i) {
  genotype_p(control_table(ctl, "positive", i))
}, numeric(1))
data.frame(
  dataset = c("clone", "null"),
  p_value = round(c(p_clone, p_null), 3)
)
data.frame(
  controls = c("negative (19)", "positive (19)"),
  share_below_0.05 = round(c(mean(p_neg < 0.05), mean(p_pos < 0.05)), 2)
)

## ----recovery-------------------------------------------------------------------------------------
neg <- control_table(ctl, "negative", 1L)
pos <- control_table(ctl, "positive", 1L)
recovered <- tapply(pos$yield, pos$gen, mean) - tapply(neg$yield, neg$gen, mean)
planted <- ctl@truth$shift_realised[match(names(recovered), ctl@truth$level)]
all.equal(as.numeric(recovered), planted)

## ----residual-units-------------------------------------------------------------------------------
residual_sd <- function(d) {
  blocks <- interaction(d$rep, d$block, drop = TRUE)
  summary(stats::lm(yield ~ blocks + gen, data = d))$sigma
}
0.5 * ctl@truth$sd_y[1] / residual_sd(clone)

## ----controls-original----------------------------------------------------------------------------
ctl_owner <- controls(trial, r, spec, seed = 40371L)
p_real <- genotype_p(trial)
p_neg_owner <- vapply(seq_len(spec@n), function(i) {
  genotype_p(control_table(ctl_owner, "negative", i))
}, numeric(1))
p_pos_owner <- vapply(seq_len(spec@n), function(i) {
  genotype_p(control_table(ctl_owner, "positive", i))
}, numeric(1))

## ----verdict--------------------------------------------------------------------------------------
data.frame(
  reading = c(
    "false-positive rate (negatives)", "planted shift found (positives)",
    "permutation p-value of the real result"
  ),
  value = c(
    mean(p_neg_owner < 0.05), mean(p_pos_owner < 0.05),
    (sum(p_neg_owner <= p_real) + 1) / (spec@n + 1)
  )
)

## ----plan-mask------------------------------------------------------------------------------------
r_plan <- set_role(r, "gen", role = "treatment", action = "alias")
plan <- masque_plan(
  r_plan,
  conditional = "design",
  controls = control_spec(
    on = "gen", target = "yield", effect = list(sd = 0.5), n = 19L, seed = 2026L
  )
)
m_plan <- withCallingHandlers(
  mask(trial, plan, mode = "local", seed = 1L),
  masque_conditional_degraded = function(w) invokeRestart("muffleWarning")
)
recipe(m_plan)@plan@controls$default@strata

## ----plan-analyst---------------------------------------------------------------------------------
analyst_plan <- clone_plan(m_plan)
ctl_analyst <- controls(synthetic(m_plan), analyst_plan)
ctl_analyst@spec@strata

## ----plan-owner-----------------------------------------------------------------------------------
ctl_owner_plan <- controls(trial, analyst_plan, recipe = recipe(m_plan))
identical(ctl_owner_plan@seeds, ctl_analyst@seeds)

## ----teardown, include = FALSE------------------------------------------------
options(old_options)

