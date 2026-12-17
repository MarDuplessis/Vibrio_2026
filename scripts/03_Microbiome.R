library(tidyverse)
library(lme4)
library(lmerTest)
library(car)
library(emmeans)
library(scales)
library(ggsignif)
library(patchwork)

# Sum-to-zero contrasts for Type III ANOVA tests
options(contrasts = c("contr.sum", "contr.poly"))

# Ensure output directories exist
dir.create("output/rds", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Helper Functions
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

extract_lmer_coef <- function(model, response_name) {
  tab <- as.data.frame(summary(model)$coefficients)
  tab$Term <- rownames(tab)
  tab %>%
    filter(Term != "(Intercept)") %>%
    transmute(
      Response  = response_name,
      Term,
      Estimate  = round(Estimate, 3),
      Statistic = sprintf("t(%.1f) = %.2f", df, `t value`),
      p.value   = `Pr(>|t|)`
    )
}

# ------------------------------------------------------------------------------
# 2. Import, Clean & Impute Non-Detects (Cq = 40)
# ------------------------------------------------------------------------------
df_vib <- read.csv("data/Vib16S2.csv") %>%
  mutate(
    Tide_ht  = factor(Tide_ht,  levels = c(0, 1), labels = c("Low", "High")),
    Tile_clr = factor(Tile_clr, levels = c(0, 1), labels = c("White", "Black")),
    ShellClr = factor(ShellClr, levels = c(0, 1), labels = c("Light", "Dark")),
    Tile_no  = factor(Tile_no),
    
    # Impute qPCR non-detects to Cq = 40 and recalculate efficiency-corrected ratios
    Cq_TLH  = replace_na(Cq_TLH, 40),
    Cq_TDH  = replace_na(Cq_TDH, 40),
    Cq_TRH  = replace_na(Cq_TRH, 40),
    TLH.Vib = (2^-Cq_TLH) / (1.81^-Cq_Vib),
    TDH.Vib = (2^-Cq_TDH) / (1.81^-Cq_Vib),
    TRH.Vib = (2^-Cq_TRH) / (1.81^-Cq_Vib),
    
    # Log10 transformations for linear mixed models
    log_Vib     = log10(Copy_Vib),
    log_16S     = log10(Copy_16S),
    log_Vib_16S = log10(Vib.16S),
    log_TLH_Vib = log10(TLH.Vib),
    log_TDH_Vib = log10(TDH.Vib),
    log_TRH_Vib = log10(TRH.Vib)
  )


# ------------------------------------------------------------------------------
# 3. Primary Linear Mixed Models & Diagnostics
# ------------------------------------------------------------------------------
# Universal bacterial 16S rRNA
lmm_log16S <- lmer(log_16S ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = df_vib)
check_lmm_diagnostics(lmm_log16S, "Universal 16S")
anova(lmm_log16S, type = 3, ddf = "Satterthwaite")

# Vibrio-specific 16S rRNA
lmm_logVib <- lmer(log_Vib ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = df_vib)
check_lmm_diagnostics(lmm_logVib, "Vibrio 16S")
anova(lmm_logVib, type = 3, ddf = "Satterthwaite")

# Estimated Marginal Means for Vibrio 16S
emm_vib_ht    <- emmeans(lmm_logVib, ~ Tide_ht,  lmer.df = "satterthwaite")
emm_vib_shell <- emmeans(lmm_logVib, ~ ShellClr, lmer.df = "satterthwaite")
print(emm_vib_ht);    print(confint(pairs(emm_vib_ht, reverse = TRUE)))
print(emm_vib_shell); print(confint(pairs(emm_vib_shell, reverse = TRUE)))

# Virulence & species-marker ratios (tlh, tdh, trh : Vibrio 16S)
lmm_logTLHVib <- lmer(log_TLH_Vib ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = df_vib)
check_lmm_diagnostics(lmm_logTLHVib, "tlh:Vibrio")
anova(lmm_logTLHVib, type = 3, ddf = "Satterthwaite")

lmm_logTDHVib <- lmer(log_TDH_Vib ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = df_vib)
check_lmm_diagnostics(lmm_logTDHVib, "tdh:Vibrio")
anova(lmm_logTDHVib, type = 3, ddf = "Satterthwaite")

lmm_logTRHVib <- lmer(log_TRH_Vib ~ Tide_ht * Tile_clr * ShellClr + (1 | Tile_no), data = df_vib)
check_lmm_diagnostics(lmm_logTRHVib, "trh:Vibrio")
anova(lmm_logTRHVib, type = 3, ddf = "Satterthwaite")

# ------------------------------------------------------------------------------
# 4. Thermal Mediation Models & Multicollinearity Check
# ------------------------------------------------------------------------------
# Direct relationship: Vibrio ~ Internal Temp (LMM for p-value, lm for visual R^2)
lmm_logVib_temp <- lmer(log_Vib ~ Temp_in + (1 | Tile_no), data = df_vib)
lmm_vib_temp_stats <- anova(lmm_logVib_temp, type = 3, ddf = "Satterthwaite")
lm_vib_reg <- lm(log_Vib ~ Temp_in, data = df_vib)

# Multiple regression mediation check (Temperature + Treatments)
lmm_vib_multiple <- lmer(log_Vib ~ Temp_in + Tide_ht + Tile_clr + ShellClr + (1 | Tile_no),
                         data = df_vib)
summary(lmm_vib_multiple)
print(vif(lmm_vib_multiple)) # All VIF < 5 confirms no problematic multicollinearity

# ------------------------------------------------------------------------------
# 5. Export Stats for Master Results Tables
# ------------------------------------------------------------------------------
molecular_stats <- bind_rows(
  extract_anova(lmm_log16S,      "Universal bacterial 16S rRNA"),
  extract_anova(lmm_logVib,      "Vibrio-specific 16S rRNA"),
  extract_anova(lmm_logVib_temp, "Vibrio-specific 16S rRNA ~ Internal temperature"),
  extract_anova(lmm_logTLHVib,   "tlh:Vibrio 16S ratio"),
  extract_anova(lmm_logTDHVib,   "tdh:Vibrio 16S ratio"),
  extract_anova(lmm_logTRHVib,   "trh:Vibrio 16S ratio")
)
saveRDS(molecular_stats, "output/rds/stats_molecular.rds")
print(molecular_stats)

mediation_stats <- extract_lmer_coef(lmm_vib_multiple, "Vibrio ~ Temperature + Treatments")
saveRDS(mediation_stats, "output/rds/stats_mediation.rds")
print(mediation_stats)

# ------------------------------------------------------------------------------
# 6. Build Individual Panels & Assemble Figure 2
# ------------------------------------------------------------------------------
make_vibrio_violin <- function(data, x_var, emm_obj, x_lab, sig_levels, sig_label) {
  emm_df <- as.data.frame(emm_obj) %>%
    mutate(
      emmean_back   = 10^emmean,
      lower.CL_back = 10^lower.CL,
      upper.CL_back = 10^upper.CL
    )
  
  ggplot(data, aes(x = .data[[x_var]], y = Copy_Vib, fill = .data[[x_var]])) +
    geom_violin(trim = FALSE, alpha = 0.5, color = NA) +
    geom_point(position = position_jitter(width = 0.05, seed = 42),
               alpha = 0.3, color = "grey35") +
    geom_errorbar(data = emm_df, inherit.aes = FALSE,
                  aes(x = .data[[x_var]], y = emmean_back,
                      ymin = lower.CL_back, ymax = upper.CL_back),
                  width = 0.05, linewidth = 0.8, color = "grey20") +
    geom_point(data = emm_df, inherit.aes = FALSE,
               aes(x = .data[[x_var]], y = emmean_back),
               size = 3, color = "grey20", shape = 16) +
    geom_signif(comparisons = list(sig_levels),
                annotations = sig_label,
                y_position = 3.9, textsize = 3, vjust = -0.1) +
    scale_y_log10(labels = label_comma(), limits = c(0.1, 25000)) +
    scale_fill_manual(values = rep("grey80", 2)) +
    labs(x = x_lab, y = "Vibrio 16S rRNA (copies/\u00B5L)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none")
}

panel_vib_ht    <- make_vibrio_violin(df_vib, "Tide_ht",  emm_vib_ht,
                                      "Shore Height", c("Low", "High"), "*")
panel_vib_shell <- make_vibrio_violin(df_vib, "ShellClr", emm_vib_shell,
                                      "Shell Colour", c("Light", "Dark"), "*")

# Panel C: Vibrio ~ Internal Temperature regression
r2_vib         <- summary(lm_vib_reg)$r.squared
pval_vib_lmm   <- lmm_vib_temp_stats$`Pr(>F)`[1]
pval_vib_label <- ifelse(pval_vib_lmm < 0.001, "p < 0.001", paste0("p = ", round(pval_vib_lmm, 4)))

panel_vib_reg <- ggplot(df_vib, aes(x = Temp_in, y = log_Vib)) +
  geom_smooth(method = "lm", color = "grey40", fill = "grey85",
              linewidth = 0.8, alpha = 0.4) +
  geom_point(size = 3, alpha = 0.85, colour = "grey30") +
  annotate("text",
           x = min(df_vib$Temp_in, na.rm = TRUE) + 0.3,
           y = max(df_vib$log_Vib, na.rm = TRUE) - 0.3,
           label = paste0("R\u00B2 = ", round(r2_vib, 2), "\n", pval_vib_label),
           hjust = 0, vjust = 1, size = 3, color = "grey20") +
  scale_y_continuous(
    breaks = c(0, 1, 2, 3, 4),
    labels = c("1", "10", "100", "1,000", "10,000")
  ) +
  labs(x = "Internal Tissue Temperature (\u00B0C)",
       y = "Vibrio 16S rRNA (copies/\u00B5L)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

saveRDS(panel_vib_reg, "output/rds/panel_vib_regression.rds")

# Assemble & export Vibrio Figure
VibFig <- ((panel_vib_ht + labs(tag = "A")) + (panel_vib_shell + labs(tag = "B"))) /
  (panel_vib_reg + labs(tag = "C")) +
  plot_layout(heights = c(1, 1.2)) &
  theme(
    text        = element_text(size = 10),
    axis.title  = element_text(size = 11),
    axis.text   = element_text(size = 9),
    plot.tag    = element_text(size = 12, face = "bold"),
    plot.margin = margin(t = 14, r = 6, b = 14, l = 6)
  )

VibFig

ggsave("output/figures/VibFig.tiff", VibFig,
       width = 18, height = 20, units = "cm", dpi = 600, compression = "lzw")
saveRDS(VibFig, "output/rds/VibFig.rds")
