
library(tidyverse)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Helper Functions for Clean Formatting
# ------------------------------------------------------------------------------
clean_terms <- function(term_vec) {
  term_vec %>%
    str_replace_all("Tide_htHigh|Tide_ht|Ht", "Shore height") %>%
    str_replace_all("Tile_clrBlack|Tile_clr|Clr", "Tile colour") %>%
    str_replace_all("ShellClrDark|ShellClr", "Shell colour") %>%
    str_replace_all("Temp_in", "Internal temperature") %>%
    str_replace_all("Temp_ex", "External temperature") %>%
    str_replace_all(":", " \u00D7 ")
}

format_p <- function(p) {
  case_when(
    is.na(p)  ~ NA_character_,
    p < 0.001 ~ "< 0.001",
    TRUE      ~ sprintf("%.3f", p)
  )
}

add_sig_stars <- function(p) {
  case_when(
    is.na(p)  ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}

# ------------------------------------------------------------------------------
# 2. Load Exported Stats
# ------------------------------------------------------------------------------
stats_tile      <- readRDS("output/rds/stats_tiletemp.rds")
stats_temp      <- readRDS("output/rds/stats_temperature.rds")
stats_molecular <- readRDS("output/rds/stats_molecular.rds")
stats_mpn       <- readRDS("output/rds/stats_mpn_supplementary.rds")
stats_mediation <- readRDS("output/rds/stats_mediation.rds")

# ------------------------------------------------------------------------------
# 3. Table 1: Master ANOVA & Firth LRT Summary
# ------------------------------------------------------------------------------
table1_anova <- bind_rows(
  stats_tile,
  stats_temp,
  stats_molecular,
  stats_mpn
) %>%
  mutate(
    Term = clean_terms(Term),
    p_formatted = format_p(p.value),
    Sig = add_sig_stars(p.value)
  ) %>%
  select(Response, Term, Statistic, `p-value` = p_formatted, Sig)

write_csv(table1_anova, "output/tables/Table1_ANOVA_Summary.csv")
print(table1_anova, n = Inf)

# ------------------------------------------------------------------------------
# 4. Table 2: Thermal Mediation Multiple Regression Coefficients
# ------------------------------------------------------------------------------
table2_mediation <- stats_mediation %>%
  mutate(
    Term = clean_terms(Term),
    p_formatted = format_p(p.value),
    Sig = add_sig_stars(p.value)
  ) %>%
  select(Response, Term, Estimate, Statistic, `p-value` = p_formatted, Sig)

write_csv(table2_mediation, "output/tables/Table2_Mediation_Summary.csv")
print(table2_mediation, n = Inf)