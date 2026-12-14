# =============================================================================
# 02_explore.R
# Describe the data's structure before fitting any model (Section 3.1).
#   - Funnel plot: FY2024 12-month rate against cohort size, with 95% and
#     99.8% control limits around the national rate (Spiegelhalter, 2005)
#   - Across-CoC dispersion ratio by year (near 1 = one shared rate fits)
#   - Within-CoC dispersion across years, after removing national year shifts,
#     overall and by cohort-size quarter
#   - Year-to-year correlation of CoCs' rates (persistence and drift)
# =============================================================================

source("R/00_functions.R")
d <- read_csv(path_clean, show_col_types = FALSE)

# ---- Across-CoC dispersion, by year (report: 22 to 31; FY2024 X2 = 10,462, ratio 27.2) ----
across <- d %>% group_by(year) %>%
  summarise(cocs = n(), pbar = sum(r12) / sum(n),
            chisq = sum((r12 - n * pbar)^2 / (n * pbar * (1 - pbar))),
            df = n() - 1, ratio = chisq / df,
            share_outside_998 = mean(abs(rate12 - pbar) > 3.09 * sqrt(pbar * (1 - pbar) / n)))
print(across %>% mutate(across(c(pbar, chisq, ratio, share_outside_998), \(x) round(x, 3))))
write_csv(across, "output/tables/t_dispersion_across.csv")

# ---- Within-CoC dispersion across years (report: 9.0; 4.9 smallest to 17.4 largest quarter) ----
yr    <- d %>% group_by(year) %>% summarise(pbar_t = sum(r12) / sum(n))
p_all <- sum(d$r12) / sum(d$n)
# Size groups for this section: quarters of each CoC's median cohort size across years.
sizes <- d %>% group_by(coc_id) %>% summarise(n_med = median(n)) %>% mutate(grp = size_group(n_med))

within <- d %>% left_join(yr, by = "year") %>% group_by(coc_id) %>% filter(n() >= 2) %>%
  mutate(p_i = sum(r12) / sum(n),
         e = pmin(p_i * pbar_t / p_all, .999)) %>%          # CoC level x national year shift
  filter(p_i > 0) %>%
  summarise(chisq = sum((r12 - n * e)^2 / (n * e * (1 - e))), df = n() - 1, n_med = median(n)) %>%
  mutate(grp = size_group(n_med))

within_tab <- bind_rows(
  within %>% summarise(group = "All CoCs", ratio = sum(chisq) / sum(df)),
  within %>% filter(!is.na(grp)) %>% group_by(group = as.character(grp)) %>%
    summarise(ratio = sum(chisq) / sum(df)))
cat("\nWithin-CoC dispersion ratio:\n"); print(within_tab %>% mutate(ratio = round(ratio, 1)))
write_csv(within_tab, "output/tables/t_dispersion_within.csv")

# ---- Year-to-year correlation (report: .67 consecutive; .53 smallest, .82 largest; .33 six apart) ----
wide <- d %>% select(coc_id, year, rate12) %>% pivot_wider(names_from = year, values_from = rate12)
lag_cor <- function(lag, ids = NULL) {
  w <- if (is.null(ids)) wide else filter(wide, coc_id %in% ids)
  pairs <- lapply(2018:(2024 - lag), \(y) w[, c(as.character(y), as.character(y + lag))] |>
                    setNames(c("a", "b")))
  p <- bind_rows(pairs) %>% filter(!is.na(a), !is.na(b))
  cor(p$a, p$b)
}
cors <- tibble(lag = 1:6, cor = sapply(1:6, lag_cor))
cat("\nCorrelation of CoC rates k years apart:\n"); print(cors %>% mutate(cor = round(cor, 2)))
cat("Consecutive years, smallest quarter:",
    round(lag_cor(1, sizes$coc_id[sizes$grp == "Smallest 25%"]), 2),
    " largest quarter:", round(lag_cor(1, sizes$coc_id[sizes$grp == "Largest 25%"]), 2), "\n")
write_csv(cors, "output/tables/t_year_correlations.csv")

# ---- Figure 1: funnel plot, FY2024 ----
d24  <- d %>% filter(year == 2024)
pb   <- sum(d24$r12) / sum(d24$n)
grid <- tibble(n = exp(seq(log(min(d24$n)), log(max(d24$n)), length.out = 300))) %>%
  mutate(se = sqrt(pb * (1 - pb) / n),
         lo95 = pmax(pb - 1.96 * se, 0), hi95 = pb + 1.96 * se,
         lo998 = pmax(pb - 3.09 * se, 0), hi998 = pb + 3.09 * se)
fig1 <- ggplot(d24, aes(n, rate12)) +
  geom_point(alpha = .5, size = 1.3) +
  geom_line(data = grid, aes(n, lo95), linetype = "dashed") +
  geom_line(data = grid, aes(n, hi95), linetype = "dashed") +
  geom_line(data = grid, aes(n, lo998)) +
  geom_line(data = grid, aes(n, hi998)) +
  geom_hline(yintercept = c(.07, .11), colour = "firebrick") +
  scale_x_log10(labels = scales::comma) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "People who exited to permanent housing (log scale)",
       y = "Returned within 12 months",
       title = "FY2024 12-month return rate by cohort size",
       subtitle = "Dashed: 95% limits; solid: 99.8% limits; red: FY2026 cutoffs") +
  theme_minimal()
ggsave("output/figures/fig1_funnel.png", fig1, width = 7, height = 4.5, dpi = 200)
cat("\nFY2024 share outside 99.8% limits (report: .455, 175 of 385):",
    round(mean(abs(d24$rate12 - pb) > 3.09 * sqrt(pb * (1 - pb) / d24$n)), 3), "\n")
