library(tidyverse)
library(car)
library(emmeans)
library(ggsignif)


options(contrasts = c("contr.sum", "contr.poly"))

dir.create("output/rds", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Import & Clean Data
# ------------------------------------------------------------------------------
dftiles <- read.csv("data/Tiletemps.csv") %>%
  na.omit() %>%
  mutate(
    Ht = factor(Ht, levels = c(0,1), labels = c("Low","High")),
    Clr = factor(Clr, levels = c(0,1), labels = c("White","Black"))
  )

# ------------------------------------------------------------------------------
# 2. Linear Model, Diagnostics & Type III ANOVA
# ------------------------------------------------------------------------------
lm_TempF <- lm(TempF ~ Ht * Clr, data = dftiles)

# Visual diagnostics (Levene/Shapiro are underpowered at this small n)
par(mfrow = c(1, 2))
qqnorm(resid(lm_TempF), main = "Tile Temp - Residual QQ")
qqline(resid(lm_TempF))
plot(fitted(lm_TempF), resid(lm_TempF),
     xlab = "Fitted", ylab = "Residuals", main = "Tile Temp - Resid vs Fitted")
abline(h = 0, lty = 2, col = "grey50")
par(mfrow = c(1, 1))

Anova(lm_TempF, type = 3)

# Holm-adjusted pairwise simple effects (Color within each Shore Height)
emm_tempf <- emmeans(lm_TempF, ~ Clr | Ht)
summary(emm_tempf)
pairs(emm_tempf, adjust = "holm")

# ------------------------------------------------------------------------------
# 3. Raw Summary Stats & Export Type III Stats for Master Table
# ------------------------------------------------------------------------------
summary_stats <- dftiles %>%
  group_by(Ht, Clr) %>%
  summarize(
    n    = n(),
    Mean = mean(TempF),
    SD   = sd(TempF),
    .groups = "drop"
  )
print(summary_stats)

extract_anova_lm <- function(model, response_name) {
  tab <- as.data.frame(Anova(model, type = 3))
  tab <- tab[!rownames(tab) %in% c("(Intercept)", "Residuals"), ]
  tab$Term <- rownames(tab)
  tab %>%
    transmute(
      Response  = response_name,
      Term,
      Statistic = sprintf("F(%.0f,%.0f) = %.2f", Df, df.residual(model), `F value`),
      p.value   = `Pr(>F)`
    )
}

tile_stats <- extract_anova_lm(lm_TempF, "Tile surface temperature")
saveRDS(tile_stats, "output/rds/stats_tiletemp.rds")
print(tile_stats)

# ------------------------------------------------------------------------------
# 4. Build & Export Panel A (Tile Surface Temperature)
# ------------------------------------------------------------------------------
dftiles_plot <- dftiles %>%
  mutate(
    Ht = factor(Ht,
                levels = c("High", "Low"),
                labels = c("High-Shore\n(11:48 AM)", "Low-Shore\n(12:30 PM)"))
  )

sig_df <- data.frame(
  Ht          = factor(c("High-Shore\n(11:48 AM)", "Low-Shore\n(12:30 PM)"),
                       levels = levels(dftiles_plot$Ht)),
  xmin        = c(1, 1),
  xmax        = c(2, 2),
  y_position  = c(37, 26.5),
  annotations = c("***", "ns") # High: p = 0.0005, Low: p = 0.0704
)

panel_tile <- ggplot(dftiles_plot, aes(x = Clr, y = TempF, fill = Clr)) +
  geom_boxplot(outlier.shape = NA, colour = "black") +
  geom_point(position = position_jitter(width = 0.1, seed = 42), alpha = 0.5) +
  facet_wrap(~ Ht, scales = "free_x") +
  scale_fill_manual(values = c("White" = "white", "Black" = "grey70")) +
  labs(x = "Tile Colour",
       y = "Surface Temperature (\u00B0C)") +
  coord_cartesian(ylim = c(18, 41)) +
  geom_signif(
    data        = sig_df,
    aes(xmin = xmin, xmax = xmax, y_position = y_position, annotations = annotations),
    manual      = TRUE,
    tip_length  = 0.02,
    textsize    = 3,
    inherit.aes = FALSE
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

panel_tile
saveRDS(panel_tile, "output/rds/panel_tile_temp.rds")
