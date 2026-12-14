# =============================================================================
# 01_read_data.R
# Read HUD's public System Performance Measures workbook (one sheet per fiscal
# year) and keep SPM 2: people who exited to permanent housing (the cohort, n)
# and the number who returned within 6, 12 and 24 months. FY2018-FY2024.
#
# Exclusion rule, set before analysis: drop CoC-years with zero or missing exits.
# Rows whose counts are internally impossible (returns > exits, or 6 > 12 > 24
# not nested) are also dropped and reported.
# Output: data/spm2_clean.csv
# =============================================================================

source("R/00_functions.R")

read_spm2_year <- function(sheet) {
  # Two header rows: the variable name is in row 2, or row 1 when row 2 is blank.
  hdr  <- read_excel(path_spm, sheet = sheet, col_names = FALSE, n_max = 2, .name_repair = "minimal")
  row1 <- as.character(unlist(hdr[1, ]))
  row2 <- as.character(unlist(hdr[2, ]))
  nm   <- trimws(gsub("\\s+", " ", ifelse(is.na(row2), row1, row2)))
  dat  <- read_excel(path_spm, sheet = sheet, col_names = FALSE, skip = 2, .name_repair = "minimal")

  num <- function(x) suppressWarnings(as.numeric(x))
  j   <- which(nm == "Total Persons Exited (SO+ES+TH+SH+PH)")
  stopifnot(length(j) == 1, grepl("6 mths", nm[j + 1]), grepl("12 mths", nm[j + 2]),
            grepl("24 mths", nm[j + 3]))
  data.frame(
    coc_id = trimws(as.character(dat[[which(startsWith(nm, "HUD CoC Number"))[1]]])),
    year   = as.integer(sheet),
    n      = num(dat[[j]]),
    r6     = num(dat[[j + 1]]),
    r12    = num(dat[[j + 2]]),
    r24    = num(dat[[j + 3]])
  )
}

raw <- bind_rows(lapply(as.character(2018:2024), read_spm2_year)) %>%
  filter(!is.na(coc_id), coc_id != "")   # keeps split IDs such as MO-604M, as HUD reports them

d <- raw %>%
  filter(!is.na(n), n > 0, !is.na(r24),
         r24 <= n, r6 <= r12, r12 <= r24) %>%
  mutate(rate6 = r6 / n, rate12 = r12 / n, rate24 = r24 / n)

# ---- What was removed, by year ----
removed <- raw %>% group_by(year) %>%
  summarise(rows = n(),
            zero_or_missing_exits = sum(is.na(n) | n == 0),
            impossible_counts = sum(!is.na(n) & n > 0 &
                                    (is.na(r24) | r24 > n | r6 > r12 | r12 > r24))) %>%
  left_join(count(d, year, name = "kept"), by = "year")
print(removed)
write_csv(removed, "output/tables/t0_exclusions_by_year.csv")

# ---- Check against published figures (pooled FY2021; Tsai & Byrne, 2023) ----
# Report: 6-month 8.9%, 12-month 13.1%, 24-month 17.8%.
chk <- d %>% filter(year == 2021) %>%
  summarise(cocs = n(), rate6 = 100 * sum(r6) / sum(n), rate12 = 100 * sum(r12) / sum(n),
            rate24 = 100 * sum(r24) / sum(n))
cat("\nPooled FY2021 rates (report: 8.9 / 13.1 / 17.8):\n"); print(r1(chk))

# ---- FY2024 cohort sizes (report: 9 to 28,320; median 593; IQR 303 to 1,328) ----
cat("\nFY2024 cohort size:\n")
print(summary(d$n[d$year == 2024]))

write_csv(d, path_clean)
cat("\nWrote", path_clean, ":", nrow(d), "CoC-years\n")
