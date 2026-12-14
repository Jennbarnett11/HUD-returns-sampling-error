# =============================================================================
# 03_fit_models.R
# Fit four candidate models to CoCs' 12-month return counts, separately by year,
# compare by BIC (Table 1), then check the leading candidates by simulating
# 500 data sets from each fitted model with the real cohort sizes (Table 2).
#
#   Binomial:            one shared rate (all differences are sampling error)
#   Beta-binomial:       each CoC has its own true rate; rates ~ Beta(mu, phi)
#   Size beta-binomial:  logit(mu) depends on centered log cohort size
#   Binomial mixtures:   K = 2 to 6 latent groups, fitted by EM
#
# No likelihood-ratio test: the binomial lies on the boundary of the
# beta-binomial (phi -> infinity), where the chi-square reference does not hold.
# =============================================================================

source("R/00_functions.R")
d <- read_csv(path_clean, show_col_types = FALSE)
set.seed(620)

# ---- Table 1: BIC by year ---------------------------------------------------
fits <- list()
tab1 <- bind_rows(lapply(2018:2024, function(yy) {
  dy  <- d %>% filter(year == yy)
  y   <- dy$r12; n <- dy$n
  p   <- sum(y) / sum(n)
  bin <- -2 * ll_binom(p, y, n) + 1 * log(length(y))
  bb  <- fit_bb(y, n)
  sbb <- fit_bb(y, n, size = n)
  mix <- lapply(2:6, \(K) em_binmix(y, n, K, starts = 20))
  stopifnot(bb$ok, sbb$ok)
  fits[[as.character(yy)]] <<- list(y = y, n = n, p = p, bb = bb, sbb = sbb, mix = mix)
  best_24 <- mix[[which.min(sapply(mix[1:3], `[[`, "BIC"))]]
  tibble(year = yy, cocs = length(y),
         binomial = bin,
         mixture_best_K2to4 = best_24$BIC, mixture_K = best_24$K,
         beta_binomial = bb$BIC, size_beta_binomial = sbb$BIC,
         size_effect_b1 = sbb$par[2],
         mix_K2 = mix[[1]]$BIC, mix_K6 = mix[[5]]$BIC,
         em_hits_K4 = mix[[3]]$hits)
}))
cat("Table 1 (report FY2024: binomial 12,642; mixture K=4 4,546; BB 3,768; size BB 3,749; b1 0.126):\n")
print(tab1 %>% mutate(across(c(binomial, mixture_best_K2to4, beta_binomial, size_beta_binomial,
                               mix_K2, mix_K6), round), size_effect_b1 = round(size_effect_b1, 3)),
      width = 200)
write_csv(tab1, "output/tables/table1_model_bic.csv")

# Typical true rate by cohort size, FY2024 size model (report: 9.3% at 170, 10.7% at 600, 12.5% at 2,400)
f24 <- fits[["2024"]]
typ <- function(sz) plogis(f24$sbb$par[1] + f24$sbb$par[2] * (log(sz) - mean(log(f24$n))))
cat("\nTypical true rate at 170 / 600 / 2,400 exits:", r1(100 * typ(c(170, 600, 2400))), "\n")

saveRDS(fits, "output/model_fits.rds")

# ---- Table 2: fit check (parametric bootstrap), FY2024 ----------------------
y <- f24$y; n <- f24$n; J <- length(n); R <- 500
sim_binom <- function() rbinom(J, n, f24$p)
sim_bb    <- function() { mu <- plogis(f24$bb$par[1]); phi <- f24$bb$phi
                          rbinom(J, n, rbeta(J, mu * phi, (1 - mu) * phi)) }
sim_sbb   <- function() { mu <- mu_from_fit(f24$sbb, n); phi <- f24$sbb$phi
                          rbinom(J, n, rbeta(J, mu * phi, (1 - mu) * phi)) }
m4 <- f24$mix[[3]]
sim_mix4  <- function() rbinom(J, n, m4$p[sample.int(4, J, replace = TRUE, prob = m4$w)])

real <- features(y, n)
check <- lapply(list(Binomial = sim_binom, `Beta-binomial` = sim_bb,
                     `Size beta-binomial` = sim_sbb, `Mixture (K = 4)` = sim_mix4),
                function(f) { s <- t(replicate(R, features(f(), n)))
                              apply(s, 2, quantile, c(.025, .975)) })
tab2 <- bind_rows(lapply(names(check), function(m) {
  q <- check[[m]]
  tibble(model = m, feature = colnames(q), real = real[colnames(q)],
         lo = q[1, ], hi = q[2, ], passes = real >= lo & real <= hi)
}))
cat("\nTable 2: real value and middle 95% of 500 simulated data sets (FY2024):\n")
print(tab2 %>% mutate(across(c(real, lo, hi), \(x) round(x, 3))), n = 20)
write_csv(tab2, "output/tables/table2_fit_check.csv")
