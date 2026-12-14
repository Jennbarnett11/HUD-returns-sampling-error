# =============================================================================
# 04_true_rates.R
# Build the "answer key": each CoC's true rates, which the simulation holds
# fixed and every rule is judged against (Section 3.2).
#
# True 12-month rate = posterior mean under the size beta-binomial fitted to the
# CoC's pooled counts:  (mu_i * phi + R) / (phi + N).
# With three years pooled, almost all the weight is on the CoC's own data.
# Each CoC's split of returns into months 0-6, 7-12 and 13-24 uses its own pooled
# shares, stabilized toward the national pattern as if `c_smooth` returns at that
# pattern were added (affects 6- and 24-month rates, not the 12-month rate).
# Cohort size in the simulation = the CoC's FY2024 cohort.
# =============================================================================

source("R/00_functions.R")
d <- read_csv(path_clean, show_col_types = FALSE)

make_true_rates <- function(years, c_smooth = 20, dgm = c("size_bb", "mixture")) {
  dgm <- match.arg(dgm)
  n24 <- d %>% filter(year == 2024) %>% select(coc_id, n_sim = n)
  pooled <- d %>% filter(year %in% years, coc_id %in% n24$coc_id) %>% group_by(coc_id) %>%
    summarise(N = sum(n), R6 = sum(r6), R12 = sum(r12), R24 = sum(r24), size = sum(n) / n())
  f <- fit_bb(pooled$R12, pooled$N, pooled$size)
  stopifnot(f$ok)
  s6_nat <- sum(pooled$R6) / sum(pooled$R12)
  q_nat  <- sum(pooled$R24 - pooled$R12) / sum(pooled$R12)
  out <- pooled %>% mutate(
    mu       = mu_from_fit(f, size),
    weight   = N / (N + f$phi),                                  # weight on own data
    obs_r12  = R12 / N,
    true_r12 = (mu * f$phi + R12) / (f$phi + N))                 # posterior mean
  if (dgm == "mixture") {
    # Sensitivity analysis: a structurally different data-generating model.
    # Four-group binomial mixture fitted by EM; each CoC's true rate is the rate
    # of the group it most likely belongs to.
    m <- em_binmix(pooled$R12, pooled$N, K = 4, starts = 20)
    out$true_r12 <- m$p[max.col(m$r, ties.method = "first")]
    attr(out, "mixture") <- m
  }
  out <- out %>% mutate(
    s6       = (R6 + c_smooth * s6_nat) / (R12 + c_smooth),
    q        = (R24 - R12 + c_smooth * q_nat) / (R12 + c_smooth),
    p_0to6   = true_r12 * s6,
    p_7to12  = true_r12 * (1 - s6),
    p_13to24 = true_r12 * q,
    true_r24 = true_r12 + p_13to24,
    pts12    = hud_points(true_r12, .07, .11),
    pts24    = hud_points(true_r24, .08, .16),
    pts12_raw = hud_points(obs_r12, .07, .11),
    dist12   = pmin(abs(true_r12 - .07), abs(true_r12 - .11))) %>%
    left_join(n24, by = "coc_id") %>%
    mutate(grp = size_group(n_sim))
  attr(out, "fit") <- f
  attr(out, "dgm") <- dgm
  out
}

if (sys.nframe() == 0) {
  rates <- make_true_rates(2022:2024)
  f <- attr(rates, "fit")
  cat("CoCs:", nrow(rates), "  phi:", round(f$phi, 1), "\n")
  cat("Weight on own data, median of smallest / largest quarter (report: ~94% / >99%):",
      r1(100 * median(rates$weight[rates$grp == "Smallest 25%"])), "/",
      r1(100 * median(rates$weight[rates$grp == "Largest 25%"])), "\n")
  cat("CoCs whose deserved 12-month points changed by the adjustment (report: 5):",
      sum(rates$pts12 != rates$pts12_raw), "\n")
  cat("True 12-month rate, median and IQR (report: 10.0%, 7.2% to 13.6%):",
      r1(100 * quantile(rates$true_r12, c(.5, .25, .75))), "\n")
  cat("Deserved 12-month points 3 / 1 / 0 (report: 93 / 127 / 165):",
      sum(rates$pts12 == 3), "/", sum(rates$pts12 == 1), "/", sum(rates$pts12 == 0), "\n")
  cat("Within 1 point of a 12-month cutoff (report: 119):", sum(rates$dist12 < .01), "\n")
  saveRDS(rates, "output/true_rates_2022_2024.rds")
  write_csv(rates %>% select(-grp), "output/tables/true_rates_2022_2024.csv")
}
