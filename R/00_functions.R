# =============================================================================
# 00_functions.R
# Shared functions for "Sampling Error in HUD's Scoring of Returns to
# Homelessness: A Data-Calibrated Monte Carlo Evaluation".
#
# Every other script sources this file. It holds:
#   - log-likelihoods for the binomial and beta-binomial
#   - fit_bb():      beta-binomial by maximum likelihood (mean/precision form),
#                    with or without a cohort-size term
#   - em_binmix():   K-group binomial mixture by the EM algorithm
#   - features():    the three features used in the fit check
#   - draw_cohort(): nested 6/12/24-month return counts for one simulated year
#   - helpers for size groups and tables
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

# Paths are relative to the project root (open SRM620_returns.Rproj, or setwd()).
path_spm   <- "data/System-Performance-Measures-Data.xlsx"
path_clean <- "data/spm2_clean.csv"
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# Number of Monte Carlo replications. The report uses 5,000. Set the
# environment variable SRM_B (e.g. SRM_B=200) for a quick test run.
B_main <- as.integer(Sys.getenv("SRM_B", "5000"))
B_sens <- as.integer(Sys.getenv("SRM_B_SENS", "1000"))

# ---- Log-likelihoods ---------------------------------------------------------

ll_binom <- function(p, y, n) sum(dbinom(y, n, p, log = TRUE))

# Beta-binomial with Beta shape parameters a and b. Written on the log scale
# throughout, because likelihoods for large cohorts underflow otherwise.
ll_bb <- function(a, b, y, n) sum(lchoose(n, y) + lbeta(y + a, n - y + b) - lbeta(a, b))

# ---- Beta-binomial by maximum likelihood ------------------------------------
# Mean/precision form: mu = typical true rate, phi = precision (larger phi
# means CoCs are more alike); a = mu * phi, b = (1 - mu) * phi.
# With `size` supplied, logit(mu) = b0 + b1 * (centered log size).
#
# Lessons from the project (Section 2.6 of the report):
#   * Shape-parameter fits drifted to unstable values despite "convergence",
#     so the mean/precision form with method-of-moments starts and bounds is used.
#   * Fixing a parameter with equal lower/upper bounds breaks optim's
#     finite-difference gradient, so each model estimates only its own parameters.
#   * Every fit is checked three ways (the `ok` flag).
fit_bb <- function(y, n, size = NULL) {
  p_hat <- sum(y) / sum(n)
  rate  <- y / n
  v     <- var(rate) - mean(p_hat * (1 - p_hat) / n)        # method-of-moments start
  phi0  <- min(max(if (v > 0) p_hat * (1 - p_hat) / v - 1 else 1000, 1), 1e4)

  has_size <- !is.null(size)
  x <- if (has_size) log(size) - mean(log(size)) else rep(0, length(y))

  unpack <- function(th) if (has_size) c(th[1], th[2], th[3]) else c(th[1], 0, th[2])
  negll  <- function(th) {
    u   <- unpack(th)
    mu  <- plogis(u[1] + u[2] * x)
    phi <- exp(u[3])
    -ll_bb(mu * phi, (1 - mu) * phi, y, n)
  }
  start <- if (has_size) c(qlogis(p_hat), 0, log(phi0)) else c(qlogis(p_hat), log(phi0))
  lo    <- if (has_size) c(-10, -5, log(.01)) else c(-10, log(.01))
  hi    <- if (has_size) c(10, 5, log(1e5))  else c(10, log(1e5))

  opt <- optim(start, negll, method = "L-BFGS-B", lower = lo, upper = hi)
  u   <- unpack(opt$par)
  list(
    par = u,                       # b0, b1 (0 for the plain model), log phi
    phi = exp(u[3]),
    ll  = -opt$value,
    k   = length(start),
    BIC = 2 * opt$value + length(start) * log(length(y)),
    ok  = opt$convergence == 0 &&                    # optim reported convergence
          u[3] < log(1e5) - 1e-6 &&                  # phi not at its upper bound
          -opt$value >= ll_binom(p_hat, y, n)        # at least the binomial's log L
  )
}

# Typical true rate (mu) for each CoC under a fitted size beta-binomial.
mu_from_fit <- function(f, size) plogis(f$par[1] + f$par[2] * (log(size) - mean(log(size))))

# ---- Binomial mixture by EM --------------------------------------------------
# K latent groups, each with its own rate. Best of several random starts,
# because EM can stop at a local maximum. Groups are ordered by rate so labels
# do not switch between fits.
em_binmix <- function(y, n, K, starts = 20, maxit = 3000, tol = 1e-6) {
  best <- list(ll = -Inf, hits = 0)
  lls  <- numeric(starts)
  for (s in 1:starts) {
    p <- pmin(pmax(sort(quantile(y / n, sort(runif(K)), names = FALSE)), 1e-4), 1 - 1e-4)
    w <- rep(1 / K, K)
    ll_old <- -Inf
    for (it in 1:maxit) {
      lf <- matrix(sapply(1:K, \(j) log(w[j]) + dbinom(y, n, p[j], log = TRUE)), ncol = K)
      mx <- do.call(pmax, as.data.frame(lf))                    # log-sum-exp
      ll <- sum(mx + log(rowSums(exp(lf - mx))))
      r  <- exp(lf - mx); r <- r / rowSums(r)                   # E-step
      w  <- colMeans(r)                                         # M-step
      p  <- pmin(pmax(colSums(r * y) / colSums(r * n), 1e-6), 1 - 1e-6)
      if (abs(ll - ll_old) < tol) break
      ll_old <- ll
    }
    lls[s] <- ll
    if (ll > best$ll) best <- list(ll = ll, p = p, w = w, r = r)
  }
  o <- order(best$p)
  best$p <- best$p[o]; best$w <- best$w[o]; best$r <- best$r[, o, drop = FALSE]
  best$K    <- K
  best$BIC  <- -2 * best$ll + (2 * K - 1) * log(length(y))
  best$hits <- sum(lls > best$ll - 0.01)   # how many starts reached the best solution
  best
}

# ---- Fit-check features ------------------------------------------------------
# An adequate model, simulated with the real cohort sizes, should reproduce:
#   1. the across-CoC dispersion ratio (Pearson X2 / df around one shared rate)
#   2. the share of CoCs outside the 99.8% (+/- 3.09 SE) funnel limits
#   3. the correlation between log cohort size and rate
features <- function(y, n) {
  rate <- y / n
  pb   <- sum(y) / sum(n)
  c(across_ratio  = sum((y - n * pb)^2 / (n * pb * (1 - pb))) / (length(y) - 1),
    share_outside = mean(abs(rate - pb) > 3.09 * sqrt(pb * (1 - pb) / n)),
    cor_size_rate = cor(log(n), rate))
}

# ---- One simulated year of returns ------------------------------------------
# Each person falls into one of four outcomes (returned in months 0-6, 7-12,
# 13-24, or did not return). Drawn as a multinomial via three sequential
# binomials so the 6-, 12- and 24-month counts stay nested. Vectorized over CoCs.
draw_cohort <- function(n, p1, p2, p3) {
  x1 <- rbinom(length(n), n, p1)
  x2 <- rbinom(length(n), n - x1, p2 / (1 - p1))
  x3 <- rbinom(length(n), n - x1 - x2, p3 / (1 - p1 - p2))
  cbind(r6 = x1, r12 = x1 + x2, r24 = x1 + x2 + x3)
}

# ---- FY2026 points -------------------------------------------------------------
hud_points <- function(rate, c3, c1) ifelse(rate < c3, 3, ifelse(rate < c1, 1, 0))

# ---- Helpers -------------------------------------------------------------------
size_group <- function(n) {
  q <- quantile(n, c(.25, .5, .75))
  factor(cut(n, c(-Inf, q, Inf), labels = c("Smallest 25%", "25-50%", "50-75%", "Largest 25%")),
         levels = c("Smallest 25%", "25-50%", "50-75%", "Largest 25%"))
}
mcse_pct <- function(p, B) 100 * sqrt(p * (1 - p) / B)
r1 <- function(x) round(x, 1)
