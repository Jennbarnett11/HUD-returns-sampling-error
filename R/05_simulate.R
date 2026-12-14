# =============================================================================
# 05_simulate.R
# Monte Carlo simulation (Sections 3.2-3.4). Planned with ADEMP (Morris et al., 2019).
#
# RQ1 (change rule): two years of returns per CoC with a known true drop
#   (0, 1, 2 or 4 points in the 12-month rate). How often does each rule credit
#   improvement? With no true drop, that is the false-credit (Type I error) rate;
#   with a real drop, it is power.
#     HUD FY2024-25: 12-month rate fell by >= 1 point (and: 6- OR 12-month fell by >= 1)
#     One-sided pooled two-proportion z-test, alpha = .05
#     One-sided Fisher's exact test (hypergeometric lower tail), alpha = .05
#
# RQ2 (threshold rule): one year of returns per CoC with no change. How often do
#   the points awarded equal the points the true rate deserves?
#     HUD FY2026: 12-month < 7% = 3 pts, < 11% = 1; 24-month < 8% = 3, < 16% = 1
#     Model-based: refit the size beta-binomial to the simulated year and award a
#       cutoff's points when P(true rate < cutoff | data) > .5
#
# Validation against analytic results, and the se of simulation (MCSE) for
# every reported estimate, are printed at the end.
# =============================================================================

source("R/00_functions.R")
source("R/04_true_rates.R")      # make_true_rates()

run_rq1 <- function(rates, B, seed = 300) {
  set.seed(seed)
  bind_rows(lapply(c(0, .01, .02, .04), function(dl) {
    cc <- rates %>% filter(dl == 0 | true_r12 > dl)          # rate must be able to fall that far
    nn <- cc$n_sim
    k  <- (cc$true_r12 - dl) / cc$true_r12                    # scale months 0-6 and 7-12
    cnt <- 0
    for (b in 1:B) {
      y1 <- draw_cohort(nn, cc$p_0to6, cc$p_7to12, cc$p_13to24)
      y2 <- draw_cohort(nn, cc$p_0to6 * k, cc$p_7to12 * k, cc$p_13to24)
      drop12 <- (y1[, "r12"] - y2[, "r12"]) / nn
      drop6  <- (y1[, "r6"]  - y2[, "r6"])  / nn
      pp <- (y1[, "r12"] + y2[, "r12"]) / (2 * nn)
      se <- sqrt(pp * (1 - pp) * 2 / nn)
      cnt <- cnt + cbind(
        hud12      = drop12 >= .01 - 1e-9,                     # unrounded rates
        hud_either = drop12 >= .01 - 1e-9 | drop6 >= .01 - 1e-9,
        z          = ifelse(se > 0, drop12 / se, 0) > qnorm(.95),
        fisher     = phyper(y2[, "r12"], nn, nn, y1[, "r12"] + y2[, "r12"]) < .05)
    }
    data.frame(coc_id = cc$coc_id, grp = cc$grp, n_sim = nn, true_r12 = cc$true_r12,
               delta = dl, cnt / B)
  }))
}

model_points <- function(y, n, c3, c1) {
  f  <- fit_bb(y, n, n)
  mu <- mu_from_fit(f, n)
  a  <- mu * f$phi + y
  b  <- (1 - mu) * f$phi + n - y                              # posterior Beta
  list(pts = ifelse(pbeta(c3, a, b) > .5, 3, ifelse(pbeta(c1, a, b) > .5, 1, 0)), ok = f$ok)
}

run_rq2 <- function(rates, B, seed = 500) {
  set.seed(seed)
  n <- rates$n_sim
  acc <- matrix(0, nrow(rates), 4, dimnames = list(NULL, c("hud12", "mod12", "hud24", "mod24")))
  over <- under <- got3_hud <- got3_mod <- tot_exact <- tot_err <- numeric(nrow(rates))
  fits_ok <- 0
  for (b in 1:B) {
    y  <- draw_cohort(n, rates$p_0to6, rates$p_7to12, rates$p_13to24)
    h12 <- hud_points(y[, "r12"] / n, .07, .11)
    h24 <- hud_points(y[, "r24"] / n, .08, .16)
    m12 <- model_points(y[, "r12"], n, .07, .11)
    m24 <- model_points(y[, "r24"], n, .08, .16)
    fits_ok <- fits_ok + m12$ok + m24$ok
    acc <- acc + cbind(h12 == rates$pts12, m12$pts == rates$pts12,
                       h24 == rates$pts24, m24$pts == rates$pts24)
    over  <- over  + (h12 > rates$pts12)
    under <- under + (h12 < rates$pts12)
    got3_hud <- got3_hud + (h12 == 3)
    got3_mod <- got3_mod + (m12$pts == 3)
    tot_exact <- tot_exact + ((h12 + h24) == (rates$pts12 + rates$pts24))
    tot_err   <- tot_err + abs((h12 + h24) - (rates$pts12 + rates$pts24))
  }
  cat("Model fits passing all three checks:", fits_ok, "of", 2 * B, "\n")
  data.frame(coc_id = rates$coc_id, grp = rates$grp, pts12 = rates$pts12, dist12 = rates$dist12,
             acc / B, over = over / B, under = under / B,
             got3_hud = got3_hud / B, got3_mod = got3_mod / B,
             total_exact = tot_exact / B, total_abs_err = tot_err / B)
}

# Summaries in the shape of the report's tables
summ_rq1 <- function(r) {
  bind_rows(r %>% group_by(delta, grp) %>% summarise(across(hud12:fisher, mean), .groups = "drop"),
            r %>% group_by(delta) %>% summarise(across(hud12:fisher, mean)) %>%
              mutate(grp = "All CoCs")) %>%
    mutate(grp = factor(grp, c(levels(r$grp), "All CoCs"))) %>% arrange(delta, grp) %>%
    mutate(across(hud12:fisher, \(x) round(100 * x, 1)))
}
summ_rq2 <- function(r) {
  bind_rows(r %>% group_by(grp) %>% summarise(across(hud12:mod24, mean)),
            r %>% summarise(across(hud12:mod24, mean)) %>% mutate(grp = "All CoCs")) %>%
    mutate(across(hud12:mod24, \(x) round(100 * x, 1)))
}

if (sys.nframe() == 0) {
  t0    <- Sys.time()
  rates <- readRDS("output/true_rates_2022_2024.rds")
  B     <- B_main
  cat("B =", B, "\n")

  # ---- RQ1 ----
  rq1 <- run_rq1(rates, B)
  saveRDS(rq1, "output/rq1_results.rds")
  tab4 <- summ_rq1(rq1)
  cat("\nTable 4: % of replications credited as improved",
      "\n(report, no change, all CoCs: HUD12 26.0, HUD 6 or 12 31.8, z 5.0, Fisher 3.9)\n")
  print(as.data.frame(tab4))
  write_csv(tab4, "output/tables/table4_change_rule.csv")
  cat("CoCs entering each condition:", paste(table(rq1$delta), collapse = " / "), "\n")
  cat("Median FY2024 exits, smallest / largest quarter (report: 189 / 2,478):",
      median(rates$n_sim[rates$grp == "Smallest 25%"]), "/",
      median(rates$n_sim[rates$grp == "Largest 25%"]), "\n")

  # ---- RQ2 ----
  rq2 <- run_rq2(rates, B)
  saveRDS(rq2, "output/rq2_results.rds")
  tab5 <- summ_rq2(rq2)
  cat("\nTable 5: classification accuracy (report, all CoCs: 84.0 / 83.8 / 88.6 / 89.3)\n")
  print(as.data.frame(tab5))
  write_csv(tab5, "output/tables/table5_threshold_rule.csv")

  cat("\nHUD 12-month over-awards / under-awards (report: 8.0 / 8.1):",
      r1(100 * mean(rq2$over)), "/", r1(100 * mean(rq2$under)), "\n")
  dist_band <- cut(rq2$dist12, c(-Inf, .01, .03, Inf), right = FALSE,
                   labels = c("within 1 pt", "1-3 pts", "more than 3 pts"))
  cat("HUD 12-month accuracy by distance from cutoff (report: 66.4 / 87.6 / 99.5):",
      r1(100 * tapply(rq2$hud12, dist_band, mean)), "\n")
  cat("Total returns score exactly right / mean abs error (report: 77.0 / 0.41):",
      r1(100 * mean(rq2$total_exact)), "/", round(mean(rq2$total_abs_err), 2), "\n")
  d3 <- rq2 %>% filter(pts12 == 3)
  cat("Deserve 3, awarded 3, HUD vs model, all (report: 82.2 vs 76.6):",
      r1(100 * mean(d3$got3_hud)), "vs", r1(100 * mean(d3$got3_mod)), "\n")
  cat("  smallest quarter (report: 79.8 vs 73.3):",
      r1(100 * mean(d3$got3_hud[d3$grp == "Smallest 25%"])), "vs",
      r1(100 * mean(d3$got3_mod[d3$grp == "Smallest 25%"])), "\n")

  # ---- Validation against analytic results ----
  n <- rates$n_sim; p <- rates$true_r12
  analytic_fc <- 1 - pnorm(.01 / sqrt(2 * p * (1 - p) / n))
  v1 <- rq1 %>% filter(delta == 0) %>% mutate(analytic = analytic_fc) %>%
    group_by(grp) %>% summarise(simulated = 100 * mean(hud12), analytic = 100 * mean(analytic))
  cat("\nValidation 1: HUD 12-month false credit, simulated vs normal approximation",
      "(report: within 0.3 pts)\n"); print(v1 %>% mutate(across(-grp, r1)))
  lt <- function(cut) pbinom(ceiling(cut * n - 1e-9) - 1, n, p)
  exact <- with(rates, ifelse(pts12 == 3, lt(.07), ifelse(pts12 == 1, lt(.11) - lt(.07), 1 - lt(.11))))
  cat("Validation 2: HUD 12-month accuracy, simulated vs exact binomial (report: within 0.1 pts):",
      r1(100 * mean(rq2$hud12)), "vs", r1(100 * mean(exact)), "\n")

  # ---- se of simulation ----
  # For a group mean of per-CoC proportions, MCSE = sqrt(sum p(1-p)/B) / J.
  mcse_grp <- function(p) 100 * sqrt(sum(p * (1 - p) / B)) / length(p)
  m1 <- rq1 %>% group_by(delta, grp) %>% summarise(across(hud12:fisher, mcse_grp), .groups = "drop")
  m2 <- rq2 %>% group_by(grp) %>% summarise(across(hud12:mod24, mcse_grp))
  cat("Largest MCSE for a reported group result: RQ1", round(max(m1[, -(1:2)]), 2),
      "pts; RQ2", round(max(m2[, -1]), 2), "pts (report: 0.07 / 0.06)\n")

  print(Sys.time() - t0)
}
