library(tidyverse)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggsignif)
library(patchwork)

options(contrasts = c("contr.sum","contr.poly"))

dir.create("output/rds", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Import & Clean Data
# ------------------------------------------------------------------------------
dftemps <- read.csv("data/Oystertemps.csv") %>%
  na.omit() %>%
  mutate(
    Tide_ht = factor(Tide_ht, levels = c(0,1), labels = c("Low","High")),
    Tile_clr = factor(Tile_clr, levels = c(0,1), labels = c("White","Black")),
    ShellClr = factor(ShellClr, levels = c(0,1), labels = c("Light","Dark")),
    Tile_no = factor(Tile_no)
  )

# ------------------------------------------------------------------------------
# 2. Primary Linear Mixed Models & Diagnostics
# ------------------------------------------------------------------------------
check_lmm_diagnostics <- function(model, label) {
  cat("\n--- Diagnostics:", label, "---\n")
  cat("Singular fit:", isSingular(model), "\n")
  par(mfrow = c(1, 3))
  qqnorm(resid(model), main = paste(label, "- Residual QQ"))
  qqline(resid(model))
  plot(fitted(model), resid(model),
       xlab = "Fitted", ylab = "Residuals", main = paste(label, "- Resid vs Fitted"))
  abline(h = 0, lty = 2, col = "grey50")
  qqnorm(ranef(model)$Tile_no[[1]], main = paste(label, "- Random Effects QQ"))
  qqline(ranef(model)$Tile_no[[1]])
  par(mfrow = c(1, 1))
}

# Internal tissue temperature
lmm_tempin <- lmer(Temp_in ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = dftemps)
check_lmm_diagnostics(lmm_tempin, "Internal Temp")
anova(lmm_tempin, type = 3, ddf = "Satterthwaite")

# External shell temperature
lmm_tempex <- lmer(Temp_ex ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = dftemps)
check_lmm_diagnostics(lmm_tempex, "External Temp")
anova(lmm_tempex, type = 3, ddf = "Satterthwaite")

# Internal ~ External thermal buffering regression
# (LMM for statistically defensible p-value; simple lm only for visual fit & R^2)
lmm_temps_reg <- lmer(Temp_in ~ Temp_ex + (1 | Tile_no), data = dftemps)
lmm_reg_stats <- anova(lmm_temps_reg, type = 3, ddf = "Satterthwaite")
lm_temps_reg  <- lm(Temp_in ~ Temp_ex, data = dftemps)

# ------------------------------------------------------------------------------
# 3. Estimated Marginal Means (for reporting & plotting)
# ------------------------------------------------------------------------------
emm_in_ht <- emmeans(lmm_tempin, ~ Tide_ht, lmer.df = "satterthwaite")
emm_in_shell <- emmeans(lmm_tempin, ~ ShellClr, lmer.df = "satterthwaite")
emm_ex_ht <- emmeans(lmm_tempex, ~ Tide_ht, lmer.df = "satterthwaite")
emm_ex_shell <- emmeans(lmm_tempex, ~ ShellClr, lmer.df = "satterthwaite")

print(emm_in_ht);    print(pairs(emm_in_ht))
print(emm_in_shell); print(pairs(emm_in_shell))
print(emm_ex_ht);    print(pairs(emm_ex_ht))
print(emm_ex_shell); print(pairs(emm_ex_shell))

# ------------------------------------------------------------------------------
# 4. Export Type III Stats for Master Results Table
# ------------------------------------------------------------------------------
extract_anova <- function(model, response_name) {
  tab <- as.data.frame(anova(model, type = 3, ddf = "Satterthwaite"))
  tab$Term <- rownames(tab)
  tab %>%
    transmute(
      Response  = response_name,
      Term,
      Statistic = sprintf("F(%.0f,%.1f) = %.2f", NumDF, DenDF, `F value`),
      p.value   = `Pr(>F)`
    )
}

temp_stats <- bind_rows(
  extract_anova(lmm_tempin,    "Internal tissue temperature"),
  extract_anova(lmm_tempex,    "External shell temperature"),
  extract_anova(lmm_temps_reg, "Internal ~ External temperature (buffering)")
)

saveRDS(temp_stats, "output/rds/stats_temperature.rds")
print(temp_stats)


# ------------------------------------------------------------------------------
# 5. Build Individual Panels
# ------------------------------------------------------------------------------
make_temp_violin <- function(data, x_var, y_var, emm_obj, x_lab, y_lab,
                             sig_levels, sig_label) {
  emm_df <- as.data.frame(emm_obj)
  
  ggplot(data, aes(x = .data[[x_var]], y = .data[[y_var]], fill = .data[[x_var]])) +
    geom_violin(trim = FALSE, alpha = 0.5, color = NA) +
    geom_point(position = position_jitter(width = 0.05, seed = 42),
               alpha = 0.3, color = "grey35") +
    geom_errorbar(data = emm_df, inherit.aes = FALSE,
                  aes(x = .data[[x_var]], y = emmean, ymin = lower.CL, ymax = upper.CL),
                  width = 0.05, linewidth = 0.8, color = "grey20") +
    geom_point(data = emm_df, inherit.aes = FALSE,
               aes(x = .data[[x_var]], y = emmean),
               size = 3, color = "grey20", shape = 16) +
    geom_signif(comparisons = list(sig_levels),
                annotations = sig_label,
                y_position = 30, textsize = 3, vjust = -0.1) +
    scale_fill_manual(values = rep("grey80", 2)) +
    labs(x = x_lab, y = y_lab) +
    coord_cartesian(ylim = c(16, 31.5)) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none")
}
# External shell temperature panels
panel_ex_ht    <- make_temp_violin(dftemps, "Tide_ht",  "Temp_ex", emm_ex_ht,
                                   "Shore Height", "Shell Temperature (\u00B0C)",
                                   c("Low", "High"), "**")
panel_ex_shell <- make_temp_violin(dftemps, "ShellClr", "Temp_ex", emm_ex_shell,
                                   "Shell Colour", "Shell Temperature (\u00B0C)",
                                   c("Light", "Dark"), "***")
# Internal tissue temperature panels
panel_in_ht    <- make_temp_violin(dftemps, "Tide_ht",  "Temp_in", emm_in_ht,
                                   "Shore Height", "Internal Temperature (\u00B0C)",
                                   c("Low", "High"), "***")
panel_in_shell <- make_temp_violin(dftemps, "ShellClr", "Temp_in", emm_in_shell,
                                   "Shell Colour", "Internal Temperature (\u00B0C)",
                                   c("Light", "Dark"), "***")
# Internal vs. External regression panel
r2         <- summary(lm_temps_reg)$r.squared
pval_lmm   <- lmm_reg_stats$`Pr(>F)`[1]
pval_label <- ifelse(pval_lmm < 0.001, "p < 0.001", paste0("p = ", round(pval_lmm, 3)))
panel_reg <- ggplot(dftemps, aes(x = Temp_ex, y = Temp_in)) +
  geom_smooth(method = "lm", color = "grey40", fill = "grey85",
              linewidth = 0.8, alpha = 0.4) +
  geom_point(size = 3, alpha = 0.85, color = "grey30") +
  annotate("text",
           x = min(dftemps$Temp_ex) + 0.3,
           y = max(dftemps$Temp_in) - 0.3,
           label = paste0("R\u00B2 = ", round(r2, 2), "\n", pval_label),
           hjust = 0, vjust = 1, size = 3, color = "grey20") +
  labs(x = "External Shell Temperature (\u00B0C)",
       y = "Internal Tissue Temperature (\u00B0C)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")
saveRDS(panel_reg, "output/rds/panel_temp_regression.rds")

# ------------------------------------------------------------------------------
# 6. Assemble & Export Thermal Figure (Requires TileTemperatures.R to have run)
# ------------------------------------------------------------------------------
tile_panel_path <- "output/rds/panel_tile_temp.rds"

if (file.exists(tile_panel_path)) {
  panel_tile <- readRDS(tile_panel_path)
  
  ThermalFig <- (panel_tile + labs(tag = "A")) /
    ((panel_ex_ht + labs(tag = "B")) + (panel_ex_shell + labs(tag = "C"))) /
    ((panel_in_ht + labs(tag = "D")) + (panel_in_shell + labs(tag = "E"))) /
    (panel_reg + labs(tag = "F")) +
    plot_layout(heights = c(1, 1, 1, 1.2)) &
    theme(
      text         = element_text(size = 10),
      axis.title   = element_text(size = 11),
      axis.text    = element_text(size = 9),
      plot.tag     = element_text(size = 12, face = "bold"),
      plot.caption = element_text(size = 7, face = "italic", color = "grey30"),
      plot.margin  = margin(t = 14, r = 6, b = 14, l = 6)
    )
  
  ggsave("output/figures/ThermalCascade.tiff", ThermalFig,
         width = 25, height = 33, units = "cm", dpi = 600, compression = "lzw")
  saveRDS(ThermalFig, "output/rds/ThermalFig.rds")
} else {
  message("Skipping Figure 1 assembly: run 01_tile_temperature.R first to generate ", tile_panel_path)
}


