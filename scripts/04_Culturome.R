
library(tidyverse)
library(logistf)

options(contrasts = c("contr.sum", "contr.poly"))
dir.create("output/rds", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Import & Clean Data
# ------------------------------------------------------------------------------
dfMPN <- read.csv("data/MPN.csv") %>%
  drop_na(MPN.g, Tide_ht, Tile_clr, Shellclr) %>%
  mutate(
    # 1101 = right-censored at assay ceiling; 1100 = exact estimate (has 95% CI)
    censored = ifelse(MPN.g == 1101, 1, 0),
    Tide_ht  = factor(Tide_ht,  levels = c(0, 1), labels = c("Low-Shore", "High-Shore")),
    Tile_clr = factor(Tile_clr, levels = c(0, 1), labels = c("White", "Black")),
    Shellclr = factor(Shellclr, levels = c(0, 1), labels = c("Light", "Dark"))
  )

# ------------------------------------------------------------------------------
# 2. Firth's Penalized Logistic Regression & Overall LRT
# ------------------------------------------------------------------------------
firth_detect <- logistf(censored ~ Tide_ht * Tile_clr * Shellclr,
                        data = dfMPN,
                        firth = TRUE)

lrt_chisq <- 2 * (firth_detect$loglik["full"] - firth_detect$loglik["null"])
lrt_df    <- firth_detect$df
lrt_p     <- 1 - pchisq(lrt_chisq, lrt_df)

mpn_stats <- tibble(
  Response  = "Culturable Vibrio (MPN assay saturation)",
  Term      = "Overall model (Firth LRT)",
  Statistic = sprintf("\u03c7\u00b2(%d) = %.2f", lrt_df, lrt_chisq),
  p.value   = lrt_p
)

saveRDS(mpn_stats, "output/rds/stats_mpn_supplementary.rds")
print(mpn_stats)

