## ----setup, include = FALSE-----------------------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 4.5,
  dpi = 150
)
old_options <- options(width = 100)
set.seed(1)

## ----library--------------------------------------------------------------------------------------
library(masque)

## ----one-call-------------------------------------------------------------------------------------
f <- system.file("extdata", "john_alpha.csv", package = "masque")
df <- read.csv(f, stringsAsFactors = TRUE)
knitr::kable(
  head(df),
  caption = "The first six plots of the alpha-design trial."
)

## ----one-call-mask--------------------------------------------------------------------------------
m <- masque(df, seed = 5L, ask = FALSE)

## ----one-call-extract-----------------------------------------------------------------------------
synth <- synthetic(m)
knitr::kable(
  head(synth),
  caption = paste0(
    "The first six plots of the default clone: `rep`, `block` and `gen` ",
    "are replaced by codes, and `yield` is drawn independently."
  )
)

## ----one-call-checks------------------------------------------------------------------------------
identical(synth$plot, df$plot) && identical(synth$row, df$row) &&
  identical(synth$col, df$col)
codes_per_block <- tapply(as.character(synth$block), df$block, function(x) {
  length(unique(x))
})
all(codes_per_block == 1L)
range(synth$yield)
quantile(df$yield, c(0.01, 0.99))

## ----one-call-collaborate-------------------------------------------------------------------------
m_collab <- masque(df, mode = "collaborate", seed = 2L, ask = FALSE)
knitr::kable(
  head(synthetic(m_collab)),
  caption = paste0(
    "The first six plots of a collaborate clone: design labels are kept, ",
    "`gen` is replaced by codes, and `yield` is re-simulated."
  )
)

## ----plan-modes-----------------------------------------------------------------------------------
plan_null <- propose_roles(df)
knitr::kable(
  data.frame(
    col = plan_null$col,
    role = plan_null$role,
    null = plan_null$action,
    local = propose_roles(df, mode = "local")$action,
    collaborate = propose_roles(df, mode = "collaborate")$action
  ),
  caption = "The action each mode proposes for each column of the trial."
)

## ----plan-----------------------------------------------------------------------------------------
plan <- propose_roles(df)
knitr::kable(
  plan[, c("col", "role", "action", "kind")],
  caption = "The proposed masking plan for the alpha-design trial."
)

## ----set-role-------------------------------------------------------------------------------------
plan_id <- set_role(plan, "plot", role = "id")
knitr::kable(
  plan_id[, c("col", "role", "action")],
  caption = "The plan with `plot` as an identifier."
)

## ----edit-vectorised------------------------------------------------------------------------------
r2 <- set_role(plan, c("row", "col"), action = "drop")

## ----edit-direct----------------------------------------------------------------------------------
r2[col == "rep", `:=`(role = "covariate", action = NA_character_)]
knitr::kable(
  r2[, c("col", "role", "action")],
  caption = paste0(
    "A hand-edited plan: `row` and `col` dropped, `rep` made a ",
    "covariate."
  )
)

## ----role-options---------------------------------------------------------------------------------
knitr::kable(
  role_options(kind = "factor")[, c("role", "action")],
  caption = paste0(
    "Every (role, action) pair the package accepts for a factor ",
    "column."
  )
)

## ----pii-by-hand, eval = FALSE--------------------------------------------------------------------
# plan <- set_role(plan, "paddock", action = "drop")
# plan[col == "paddock", pii_suspected := TRUE]

## ----mask-----------------------------------------------------------------------------------------
m <- mask(df, plan, seed = 1L)
synth <- synthetic(m)
byte_identical_plot <- identical(synth$plot, df$plot)
gen_levels_changed <- !setequal(levels(synth$gen), levels(df$gen))
byte_identical_plot
gen_levels_changed
head(levels(synth$gen))

## ----fail-closed, error = TRUE--------------------------------------------------------------------
try({
bad_plan <- set_role(plan, "plot", role = "design", action = "scramble")
mask(df, bad_plan, seed = 1L)
})

## ----set------------------------------------------------------------------------------------------
set_dir <- system.file("extdata", "met_set", package = "masque")
ms <- masque(set_dir, seed = 1L, ask = FALSE)
ms

## ----set-year-------------------------------------------------------------------------------------
tabs <- read_set(set_dir)
tabs$agronomy[, year := factor(year)]
ms <- masque(tabs, seed = 1L, ask = FALSE, quiet = TRUE)
knitr::kable(
  head(synthetic(ms)$agronomy[, c("env", "loc", "year", "gen")], 3L),
  caption = "The first rows of the clone, with `year` now coded."
)

## ----data-card-roles------------------------------------------------------------------------------
knitr::kable(
  roles(m),
  caption = "The role table of the clone, as the data card reads it."
)

## ----data-card------------------------------------------------------------------------------------
card_file <- tempfile(fileext = ".yaml")
card <- data_card(
  m,
  file = card_file,
  name = "alpha_trial",
  spatial = c("row", "col"),
  unit = "plot"
)
writeLines(head(readLines(card_file), 30))

## ----data-card-gen--------------------------------------------------------------------------------
card_lines <- readLines(card_file)
gen_at <- grep('name: "gen"', card_lines, fixed = TRUE)
writeLines(card_lines[gen_at + 0:24])

## ----met-scope------------------------------------------------------------------------------------
met <- expand.grid(
  env = factor(c("E1", "E2")),
  rep = factor(seq_len(2L)),
  gen = factor(c("G1", "G2", "G3"))
)
met$yield <- seq_len(nrow(met)) + rep(c(0, 2), each = 6L)

ds <- detect_design(met)
ds@scope_label
ds@env_cols
ds@connectivity$status
ds@within_design_label

## ----met-explicit---------------------------------------------------------------------------------
ds_explicit <- detect_design(met, env = "env")

## ----met-plot, eval = requireNamespace("ggplot2", quietly = TRUE), fig.cap = "Treatments observed in each environment of the toy trial. The subtitle gives connectivity, the number of connected components and the design found within each environment.", fig.alt = "Bar chart: three treatments observed in each of the environments E1 and E2. The subtitle reports one connected component and an RCBD within each environment."----
plot(ds_explicit, df = met, engine = "ggplot2")

## ----met-plot-skip, eval = !requireNamespace("ggplot2", quietly = TRUE), echo = FALSE, results = "asis"----
# cat("ggplot2 is not installed on this build, so the coverage figure is",
#     "skipped; `plot(ds_explicit, df = met)` still draws the base-graphics",
#     "equivalent.\n")

## ----met-roles------------------------------------------------------------------------------------
met_roles <- propose_roles(met)
knitr::kable(
  met_roles[met_roles$col == "env", c("col", "role", "action")],
  caption = "How the default masking plan treats the `env` column."
)

## ----audit-tally, include = FALSE-----------------------------------------------------------------
audit <- audit_mask(m, print = FALSE)
grades <- c(audit$leakage_class, attr(audit, "joint")$leakage_class)
n_high <- sum(grades == "high")
n_medium <- sum(grades == "medium")

## ----session-info---------------------------------------------------------------------------------
sessionInfo()

## ----reset-options, include = FALSE-------------------------------------------
options(old_options)

