# =============================================================================
# 07_figures.R
# Figures 2 and 3 from the saved simulation results (run 05_simulate.R first).
# Figure 1 (funnel plot) is made in 02_explore.R.
# =============================================================================

source("R/00_functions.R")
rq1 <- readRDS("output/rq1_results.rds")
rq2 <- readRDS("output/rq2_results.rds")

rule_labels <- c(hud12 = "HUD, 12-month", hud_either = "HUD, 6 or 12",
                 z = "z-test", fisher = "Fisher's exact")
pal <- c("HUD, 12-month" = "#B5651D", "HUD, 6 or 12" = "#E0A458",
         "z-test" = "#2F4B7C", "Fisher's exact" = "#7A9CC6")

# ---- Figure 2: credited as improved, by cohort size --------------------------
f2 <- rq1 %>% filter(delta %in% c(0, .02)) %>%
  pivot_longer(hud12:fisher, names_to = "rule", values_to = "credited") %>%
  group_by(delta, grp, rule) %>% summarise(credited = 100 * mean(credited), .groups = "drop") %>%
  mutate(rule = factor(rule_labels[rule], rule_labels),
         panel = ifelse(delta == 0, "A. True rate did not change (false credit)",
                        "B. True rate fell 2 points (power)"))
fig2 <- ggplot(f2, aes(grp, credited, colour = rule, group = rule)) +
  geom_line(linewidth = .8) + geom_point(size = 2) +
  geom_hline(data = data.frame(panel = unique(f2$panel)[1], y = 5),
             aes(yintercept = y), linetype = "dotted") +
  facet_wrap(~ panel, scales = "free_y") +
  scale_colour_manual(values = pal) +
  labs(x = "Cohort size group (FY2024 exits)", y = "% of replications credited as improved",
       colour = NULL, title = "Change rule: how often improvement is credited") +
  theme_minimal() + theme(legend.position = "bottom", axis.text.x = element_text(size = 8))
ggsave("output/figures/fig2_change_rule.png", fig2, width = 9, height = 4.5, dpi = 200)

# ---- Figure 3: threshold rule ------------------------------------------------
band <- cut(rq2$dist12, c(-Inf, .01, .03, Inf), right = FALSE,
            labels = c("Within 1 point", "1 to 3 points", "More than 3 points"))
f3a <- rq2 %>% mutate(band = band) %>% group_by(band) %>%
  summarise(`HUD FY2026` = 100 * mean(hud12), `Model-based` = 100 * mean(mod12)) %>%
  pivot_longer(-band, names_to = "rule", values_to = "acc") %>%
  mutate(panel = "A. 12-month accuracy by distance from nearest cutoff", x = band)
f3b <- rq2 %>% filter(pts12 == 3) %>% group_by(grp) %>%
  summarise(`HUD FY2026` = 100 * mean(got3_hud), `Model-based` = 100 * mean(got3_mod)) %>%
  pivot_longer(-grp, names_to = "rule", values_to = "acc") %>%
  mutate(panel = "B. CoCs that deserve 3 points: % awarded 3", x = grp)
f3 <- bind_rows(f3a %>% select(panel, x, rule, acc) %>% mutate(x = as.character(x)),
                f3b %>% select(panel, x, rule, acc) %>% mutate(x = as.character(x))) %>%
  mutate(x = factor(x, c(levels(band), levels(rq2$grp))))
fig3 <- ggplot(f3, aes(x, acc, fill = rule)) +
  geom_col(position = position_dodge(.75), width = .7) +
  facet_wrap(~ panel, scales = "free_x") +
  scale_fill_manual(values = c("HUD FY2026" = "#B5651D", "Model-based" = "#2F4B7C")) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = NULL, y = "%", fill = NULL, title = "Threshold rule: who gets the right points") +
  theme_minimal() + theme(legend.position = "bottom", axis.text.x = element_text(size = 8))
ggsave("output/figures/fig3_threshold_rule.png", fig3, width = 9, height = 4.5, dpi = 200)
cat("Wrote output/figures/fig2_change_rule.png and fig3_threshold_rule.png\n")
