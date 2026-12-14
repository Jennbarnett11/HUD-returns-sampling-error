# =============================================================================
# 06_sensitivity.R
# Repeat the key results under three alternative sets of true rates (Section 3.5):
#   1. All 7 years pooled (FY2018-FY2024)
#   2. FY2024 only
#   3. A four-group binomial mixture as the data-generating model
# B = 1,000 replications each (set SRM_B_SENS to change).
# =============================================================================

source("R/00_functions.R")
source("R/04_true_rates.R")
source("R/05_simulate.R")

B <- B_sens
scenarios <- list(
  Main          = readRDS("output/true_rates_2022_2024.rds"),
  `All 7 years` = make_true_rates(2018:2024),
  `FY2024 only` = make_true_rates(2024),
  Mixture       = make_true_rates(2022:2024, dgm = "mixture")
)

key_results <- function(rates, B, main = FALSE) {
  if (main) { rq1 <- readRDS("output/rq1_results.rds"); rq2 <- readRDS("output/rq2_results.rds") }
  else      { rq1 <- run_rq1(rates, B); rq2 <- run_rq2(rates, B) }
  d3 <- rq2 %>% filter(pts12 == 3)
  c(`False credit, HUD 6 or 12, all CoCs`     = mean(rq1$hud_either[rq1$delta == 0]),
    `False credit, z-test, all CoCs`          = mean(rq1$z[rq1$delta == 0]),
    `z-test power, 2-point drop, smallest 25%` = mean(rq1$z[rq1$delta == .02 & rq1$grp == "Smallest 25%"]),
    `12-month accuracy, HUD`                  = mean(rq2$hud12),
    `12-month accuracy, Model`                = mean(rq2$mod12),
    `24-month accuracy, HUD`                  = mean(rq2$hud24),
    `24-month accuracy, Model`                = mean(rq2$mod24),
    `Deserve 3: awarded 3, HUD`               = mean(d3$got3_hud),
    `Deserve 3: awarded 3, Model`             = mean(d3$got3_mod)) * 100
}

tab6 <- sapply(names(scenarios), function(s) {
  cat("\n--", s, "--\n")
  key_results(scenarios[[s]], B, main = s == "Main")
})
tab6 <- data.frame(Result = rownames(tab6), round(tab6, 1), check.names = FALSE, row.names = NULL)
cat("\nTable 6: key results (%) under the main analysis and three sensitivity analyses\n")
cat("(report, 12-month accuracy HUD: 84.0 / 84.4 / 84.5 / 84.4)\n")
print(tab6)
write_csv(tab6, "output/tables/table6_sensitivity.csv")
