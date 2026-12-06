# ==========================================================
# BIOMASS ANALYSES WITH A GAUSSIAN (NORMAL) MODEL  --  VERSION 7 (needs only Biomass_final.xlsx and MAP.xlsx)
#   (A) Species richness vs aboveground biomass
#   (B) Aboveground biomass vs perennial grass cover
# As recommended by Ashish, both are fitted with a Gaussian (normal) GLMM:
# a random intercept per site, a quadratic (curved) fixed effect.
# CHANGES in v7: the 25 % "tame" drawing rule is removed; every site (3+ distinct x) gets its pure quadratic.
# CHANGES in v6 (after meeting with Ashish): per-site lines are now QUADRATIC curves (set site_curve <- "linear" for
# straight lines); p-value in italics, R with a superscript 2, g/m with a superscript 2 on the axes;
# the legend sits in the top right corner beside the p-value; no caption under the plots
# (put it in the poster caption instead).
# Plots: dots and per-site lines coloured by savanna type (FLS / BLS), one
# bold overall curve in black with its 95% CI band, the p-value of the whole
# fit and the marginal pseudo-R2 printed on the graph, and a legend.
#
# FILES NEEDED in the SAME folder as this script:
#   Biomass_final.xlsx              (Site_ID, Quadrat_ID, Biomass, Species, Grass_Cover)
#   MAP.xlsx                        (Site_ID, Savanna_type = FLS or BLS)
# HOW TO RUN (RStudio): Session > Set Working Directory > To Source File
#   Location, then click "Source" (or Ctrl+Enter line by line).
# Output files (all end in _gauss_v7):
#   richness_vs_biomass_overall / _with_site_trends / _by_site_panels
#   biomass_vs_cover_overall / _with_site_trends / _by_site_panels
#   site_trend_summary_gauss_v7.csv, model_output_gauss_v7.txt
# ==========================================================

# install.packages(c("tidyverse", "readxl", "glmmTMB", "DHARMa"))  # only once
library(tidyverse)
library(readxl)
library(glmmTMB)
library(DHARMa)

# ---------- STEP 1: read and check the data ----------
bio  <- read_excel("Biomass_final.xlsx", sheet = "Sheet1") |>
  dplyr::select(Site_ID, Quadrat_ID, Biomass, Species, Grass_Cover)
map  <- read_excel("MAP.xlsx") |> dplyr::select(Site_ID, Savanna_type)

# Richness is taken from the "Species" column of Biomass_final.xlsx.
# Savanna type (FLS / BLS) is added from MAP.xlsx.
d <- bio |> dplyr::left_join(map, by = "Site_ID")
d$Richness <- d$Species

# Sanity checks on the richness column (a typo such as 113 instead of 13 would show here)
summary(d$Richness)        # expected about 8 to 34 species here; a value far outside that is probably a typo
sort(d$Richness, decreasing = TRUE)[1:5]   # the five largest values: do they look plausible?

nrow(d)                    # expected 120
n_distinct(d$Site_ID)      # expected 40
table(table(d$Site_ID))    # expected: 3 quadrats at each of 40 sites
table(d$Quadrat_ID)        # expected: A2, B5, C8, 40 each
anyNA(d)                   # should be FALSE (every quadrat has a richness and a savanna type)
table(d$Savanna_type)      # expected: BLS 72, FLS 48 quadrats
summary(d[, c("Biomass", "Richness", "Grass_Cover")])

d$Site_ID      <- factor(d$Site_ID)
d$Savanna_type <- factor(d$Savanna_type, levels = c("FLS", "BLS"))
d$bio100  <- d$Biomass / 100       # 1 unit = 100 g/m2
d$cover10 <- d$Grass_Cover / 10    # 1 unit = 10 % cover

# Colours (same as the box plots) and legend labels with site counts
cols <- c(FLS = "#E69F00", BLS = "#56B4E9")
n_sites_type <- d |> dplyr::distinct(Site_ID, Savanna_type) |> dplyr::count(Savanna_type)
leg_labs <- setNames(paste0(c("FLS (fine-leaf)", "BLS (broad-leaf)"), ", ",
                            n_sites_type$n[match(c("FLS", "BLS"), n_sites_type$Savanna_type)], " sites"),
                     c("FLS", "BLS"))
type_scale <- scale_colour_manual(values = cols, labels = leg_labs, name = "Savanna type")

# ---------- STEP 2: raw data ----------
ggplot(d, aes(Biomass, Richness, colour = Savanna_type)) + geom_point() + type_scale + theme_classic()
ggplot(d, aes(Grass_Cover, Biomass, colour = Savanna_type)) + geom_point() + type_scale + theme_classic()

# ==========================================================
# THE MODELS (Gaussian / normal, identity link)
#   y ~ x + x^2 + (1 | Site_ID)
# A Gaussian model assumes the residuals (what the curve does not explain)
# are roughly bell-shaped with similar spread everywhere. We check this with
# DHARMa below; look at those checks before trusting the p-values.
# null = no effect, line = straight line, curve = x + x^2.
# ==========================================================

# ---------- PART A: richness ~ biomass ----------
a0 <- glmmTMB(Richness ~ 1 + (1 | Site_ID), family = gaussian, data = d)
a1 <- glmmTMB(Richness ~ bio100 + (1 | Site_ID), family = gaussian, data = d)
a2 <- glmmTMB(Richness ~ bio100 + I(bio100^2) + (1 | Site_ID), family = gaussian, data = d)
AIC(a0, a1, a2)
anova(a0, a2)      # THE main-fit test: does biomass matter at all (line + curve)?
anova(a0, a1); anova(a1, a2)
summary(a2); confint(a2)

bA <- fixef(a2)$cond
turnA  <- unname(-bA["bio100"] / (2 * bA["I(bio100^2)"]) * 100)
shapeA <- if (bA["I(bio100^2)"] < 0) "hump (maximum)" else "U-shape (minimum)"
cat("Richness ~ biomass:", shapeA, "| turning point:", round(turnA), "g/m2 | observed biomass range:",
    round(min(d$Biomass)), "to", round(max(d$Biomass)), "g/m2\n")

resA <- simulateResiduals(a2); plot(resA)
testUniformity(resA); testDispersion(resA); testOutliers(resA)

# robustness check (not used for the plots): without the highest 5 % of biomass
dA_core <- subset(d, Biomass <= quantile(d$Biomass, 0.95))
a2_core <- glmmTMB(Richness ~ bio100 + I(bio100^2) + (1 | Site_ID), family = gaussian, data = dA_core)
summary(a2_core)

# ---------- PART B: biomass ~ perennial grass cover ----------
b0 <- glmmTMB(Biomass ~ 1 + (1 | Site_ID), family = gaussian, data = d)
b1 <- glmmTMB(Biomass ~ cover10 + (1 | Site_ID), family = gaussian, data = d)
b2 <- glmmTMB(Biomass ~ cover10 + I(cover10^2) + (1 | Site_ID), family = gaussian, data = d)
AIC(b0, b1, b2)
anova(b0, b2)      # THE main-fit test
anova(b0, b1); anova(b1, b2)
summary(b2); confint(b2)

bB <- fixef(b2)$cond
turnB  <- unname(-bB["cover10"] / (2 * bB["I(cover10^2)"]) * 10)
shapeB <- if (bB["I(cover10^2)"] < 0) "hump (maximum)" else "U-shape (minimum)"
cat("Biomass ~ cover:", shapeB, "| turning point:", round(turnB, 1), "% cover | observed cover range:",
    round(min(d$Grass_Cover), 1), "to", round(max(d$Grass_Cover), 1), "%\n")

resB <- simulateResiduals(b2); plot(resB)
testUniformity(resB); testDispersion(resB); testOutliers(resB)

# robustness check: without zero-cover quadrats and the highest 5 % of biomass
dB_core <- subset(d, Grass_Cover > 0 & Biomass <= quantile(d$Biomass, 0.95))
b2_core <- glmmTMB(Biomass ~ cover10 + I(cover10^2) + (1 | Site_ID), family = gaussian, data = dB_core)
summary(b2_core)

# ==========================================================
# NUMBERS PRINTED ON THE PLOTS
# ==========================================================
p_main_A <- anova(a0, a2)[["Pr(>Chisq)"]][2]
p_main_B <- anova(b0, b2)[["Pr(>Chisq)"]][2]

# Pseudo R2 (marginal): squared correlation between the observed values and the
# predictions of the overall curve alone (site offsets ignored, re.form = NA).
# Conditional version (curve + each site's own baseline) is printed only in the
# console / output file.
pseudo_r2 <- function(model, y) {
  c(marginal    = cor(y, predict(model, type = "response", re.form = NA))^2,
    conditional = cor(y, predict(model, type = "response"))^2)
}
r2A <- pseudo_r2(a2, d$Richness)
r2B <- pseudo_r2(b2, d$Biomass)
print(round(rbind("richness ~ biomass" = r2A, "biomass ~ cover" = r2B), 3))
cat("\n=== MAIN FIT p-values (curve model vs null, likelihood-ratio test) ===\n",
    "Richness ~ biomass: p =", signif(p_main_A, 3), "\n",
    "Biomass ~ cover:    p =", signif(p_main_B, 3), "\n")

# Text printed at the top right of the plot, LEFT of the legend (p-value in italics,
# R with a superscript 2). Drawn as plotmath so the italic p and the superscript are real.
label_layers <- function(p, r2m, x_right = 0.62) {
  p_txt  <- if (p < 0.001) "< 0.001" else paste0("= ", format(signif(p, 2), scientific = FALSE))
  p_expr <- as.expression(bquote(bold("Main fit: ") ~ bolditalic(p) ~ bold(.(p_txt))))
  r_expr <- as.expression(bquote(bold(R^2) ~ bold(.(paste0("marginal = ", sprintf("%.2f", r2m))))))
  list(annotation_custom(grid::textGrob(p_expr, x = grid::unit(x_right, "npc"), y = grid::unit(0.965, "npc"),
                                        hjust = 1, vjust = 1, gp = grid::gpar(fontsize = 11))),
       annotation_custom(grid::textGrob(r_expr, x = grid::unit(x_right, "npc"), y = grid::unit(0.905, "npc"),
                                        hjust = 1, vjust = 1, gp = grid::gpar(fontsize = 11))))
}
# Legend inside the plot, top right corner (beside the p-value)
legend_top_right <- theme(legend.position = "inside", legend.position.inside = c(0.995, 0.995),
                          legend.justification = c(1, 1), legend.background = element_blank(),
                          legend.key.height = grid::unit(0.9, "lines"),
                          legend.title = element_text(size = 10), legend.text = element_text(size = 9))

# ---------- overall curves ----------
make_pred <- function(model, xvar, xmax, scale) {
  nd <- data.frame(x = seq(0, xmax, length.out = 200), Site_ID = d$Site_ID[1])
  names(nd)[1] <- xvar
  pr <- predict(model, newdata = nd, type = "response", re.form = NA, se.fit = TRUE)
  data.frame(x_raw = nd[[xvar]] * scale, predicted = pr$fit,
             conf.low = pr$fit - 1.96 * pr$se.fit, conf.high = pr$fit + 1.96 * pr$se.fit)
}
predA <- make_pred(a2, "bio100",  max(d$bio100),  100)
predB <- make_pred(b2, "cover10", max(d$cover10), 10)

effect_table <- function(pred, turn_x) {
  i <- which.min(abs(pred$x_raw - turn_x))
  e <- pred[c(1, i, nrow(pred)), ]
  e$change_vs_start_pct <- round(100 * (e$predicted / pred$predicted[1] - 1), 1)
  rownames(e) <- c("at lowest x (0)", "at turning point", "at highest x")
  round(e, 2)
}
effA <- effect_table(predA, turnA); print(effA)
effB <- effect_table(predB, turnB); print(effB)

# ---------- per-site lines ----------
# Ashish asked for CURVED (quadratic) within-site lines, as in the paper's figure.
# CAUTION: each site has only 3 quadrats and a quadratic has 3 parameters, so the curve
# passes EXACTLY through the 3 points (no leftover error). It is a smooth join-the-dots
# drawing, not an estimate with any uncertainty, and when two quadrats have similar x
# values it swings wildly between them (even below zero). Three options:
#   site_curve <- "tame"       quadratic, BUT a site falls back to a straight line if its
#                              curve overshoots that site's own y-range by more than 25 %
#                              (a drawing rule, not a statistical test)   
#   site_curve <- "quadratic"  pure quadratic for every site (some swing wildly)   <- default in v7 (no drawing rule)
#   site_curve <- "linear"     straight line for every site (as in v5)
# A site with 2 different x values always gets a straight line; a site with the SAME x in
# all three quadrats (e.g. SHIK_OG, 2.5 % cover) has nothing to draw and is skipped.
# Each line covers only that site's own x-range (no extrapolation).
site_curve <- "quadratic"
site_log <- c(quadratic = 0, straight_fallback = 0)
site_lines <- function(xvar, yvar, scale) {
  out <- do.call(rbind, lapply(levels(d$Site_ID), function(s) {
    ds <- d[d$Site_ID == s, ]
    nx <- length(unique(ds[[xvar]]))
    if (nx < 2) return(NULL)
    nd <- setNames(data.frame(seq(min(ds[[xvar]]), max(ds[[xvar]]), length.out = 60)), xvar)
    g_lin <- lm(reformulate(xvar, yvar), data = ds)
    fit <- as.numeric(predict(g_lin, newdata = nd))
    if (site_curve != "linear" && nx >= 3) {
      g_q <- lm(as.formula(paste(yvar, "~", xvar, "+ I(", xvar, "^2)")), data = ds)
      fq  <- as.numeric(predict(g_q, newdata = nd))
      yr  <- diff(range(ds[[yvar]]))
      tame_ok <- all(fq >= min(ds[[yvar]]) - 0.25 * yr & fq <= max(ds[[yvar]]) + 0.25 * yr)
      if (site_curve == "quadratic" || tame_ok) fit <- fq
    }
    data.frame(Site_ID = s, x_raw = nd[[xvar]] * scale, fit = fit)
  }))
  out <- dplyr::left_join(out, map, by = "Site_ID")
  out$Savanna_type <- factor(out$Savanna_type, levels = c("FLS", "BLS"))
  out
}
site_slopes <- function(xvar, yvar, label) {
  do.call(rbind, lapply(levels(d$Site_ID), function(s) {
    ds <- d[d$Site_ID == s, ]
    if (length(unique(ds[[xvar]])) < 2) return(NULL)
    cf <- summary(lm(reformulate(xvar, yvar), data = ds))$coefficients
    data.frame(analysis = label, Site_ID = s, slope = round(cf[xvar, "Estimate"], 3),
               p_value = round(cf[xvar, "Pr(>|t|)"], 3))
  }))
}
slA <- site_lines("bio100",  "Richness", 100)
slB <- site_lines("cover10", "Biomass",  10)
# how many sites are drawn as a true curve? (a curve has a bend: its second difference is not ~0)
n_curved <- function(sl) sum(tapply(sl$fit, sl$Site_ID, function(v) abs(max(diff(v, differences = 2))) > 1e-6))
cat("Sites drawn as curves: richness~biomass", n_curved(slA), "of", n_distinct(slA$Site_ID),
    "| biomass~cover", n_curved(slB), "of", n_distinct(slB$Site_ID), "\n")
ssA <- site_slopes("bio100",  "Richness", "richness ~ biomass (per +100 g/m2)")
ssB <- site_slopes("cover10", "Biomass",  "biomass ~ cover (per +10 % cover)")
table(sign(ssA$slope)); table(sign(ssB$slope))     # -1 falls, 1 rises
sum(ssA$p_value < 0.05); sum(ssB$p_value < 0.05)   # about 2 of 40 expected by chance
write.csv(rbind(ssA, ssB), "site_trend_summary_gauss_v7.csv", row.names = FALSE)

# ---------- the three plots for each analysis ----------
plot_set <- function(pred, sl, xvar, yvar, xlab, ylab, tag, lab) {
  base <- list(type_scale,
               scale_y_continuous(expand = expansion(mult = c(0.03, 0.24))),
               theme_classic(base_size = 13),
               theme(plot.caption.position = "plot"), legend_top_right)
  ann <- lab        # italic p-value and R2 (superscript), left of the legend
  p1 <- ggplot() +
    geom_point(data = d, aes(.data[[xvar]], .data[[yvar]], colour = Savanna_type), alpha = 0.6) +
    geom_ribbon(data = pred, aes(x_raw, ymin = conf.low, ymax = conf.high), alpha = 0.25, fill = "grey40") +
    geom_line(data = pred, aes(x_raw, predicted), colour = "black", linewidth = 1.2) +
    ann + base +
    labs(x = xlab, y = ylab)
  p2 <- ggplot() +
    geom_point(data = d, aes(.data[[xvar]], .data[[yvar]], colour = Savanna_type), alpha = 0.55, size = 1.5) +
    geom_line(data = sl, aes(x_raw, fit, group = Site_ID, colour = Savanna_type), alpha = 0.85, linewidth = 0.5) +
    geom_ribbon(data = pred, aes(x_raw, ymin = conf.low, ymax = conf.high), alpha = 0.25, fill = "grey40") +
    geom_line(data = pred, aes(x_raw, predicted), colour = "black", linewidth = 1.8) +
    ann + base +
    labs(x = xlab, y = ylab)
  p3 <- ggplot() +
    geom_point(data = d, aes(.data[[xvar]], .data[[yvar]], colour = Savanna_type), size = 1.3) +
    geom_line(data = pred, aes(x_raw, predicted), colour = "black", linewidth = 0.6, linetype = "dashed") +
    geom_line(data = sl, aes(x_raw, fit, colour = Savanna_type), linewidth = 0.8) +
    type_scale + facet_wrap(~ Site_ID, ncol = 8) +
    labs(x = xlab, y = ylab) +
    theme_bw(base_size = 10) + theme(strip.text = element_text(size = 7), legend.position = "bottom")
  print(p1); print(p2); print(p3)
  ggsave(paste0(tag, "_overall_gauss_v7.png"),          p1, width = 6.5, height = 4.9, dpi = 300)
  ggsave(paste0(tag, "_with_site_trends_gauss_v7.png"), p2, width = 7.5, height = 5.4, dpi = 300)
  ggsave(paste0(tag, "_by_site_panels_gauss_v7.png"),   p3, width = 14,  height = 9.5, dpi = 200)
}
plot_set(predA, slA, "Biomass", "Richness", expression(paste("Aboveground biomass (g/", m^2, ")")),
         expression(paste("Species richness (per 1 ", m^2, " quadrat)")), "richness_vs_biomass",
         label_layers(p_main_A, r2A["marginal"]))
plot_set(predB, slB, "Grass_Cover", "Biomass", "Perennial grass cover (%)",
         expression(paste("Aboveground biomass (g/", m^2, ")")), "biomass_vs_cover",
         label_layers(p_main_B, r2B["marginal"]))

# ---------- SAVE THE NUMBERS ----------
sink("model_output_gauss_v7.txt")
cat("\n===== A: richness ~ biomass (Gaussian) =====\n")
print(AIC(a0, a1, a2)); print(anova(a0, a2)); print(anova(a0, a1)); print(anova(a1, a2))
cat("MAIN FIT p =", signif(p_main_A, 3), "\n"); print(summary(a2)); print(confint(a2))
cat("Curve shape:", shapeA, "| turning point:", round(turnA), "g/m2\n"); print(effA)
print(testUniformity(resA, plot = FALSE)); print(testDispersion(resA, plot = FALSE)); print(testOutliers(resA, plot = FALSE))
cat("Pseudo R2:\n"); print(round(r2A, 3))
cat("Robustness (biomass <= 95th percentile):\n"); print(summary(a2_core))
cat("\n===== B: biomass ~ cover (Gaussian) =====\n")
print(AIC(b0, b1, b2)); print(anova(b0, b2)); print(anova(b0, b1)); print(anova(b1, b2))
cat("MAIN FIT p =", signif(p_main_B, 3), "\n"); print(summary(b2)); print(confint(b2))
cat("Curve shape:", shapeB, "| turning point:", round(turnB, 1), "% cover\n"); print(effB)
print(testUniformity(resB, plot = FALSE)); print(testDispersion(resB, plot = FALSE)); print(testOutliers(resB, plot = FALSE))
cat("Pseudo R2:\n"); print(round(r2B, 3))
cat("Robustness (cover > 0 and biomass <= 95th percentile):\n"); print(summary(b2_core))
cat("\nPer-site straight-line slopes (sign counts: -1 falls, 1 rises)\n")
print(table(sign(ssA$slope))); print(table(sign(ssB$slope)))
sink()

# Type warnings() in the Console after running to see any warnings.
# ==========================================================
# HOW TO READ
#  * With a curve, read the plot, the turning point and the effect tables,
#    not one coefficient alone. Gaussian coefficients are in the original
#    units (species, g/m2), not on a log scale.
#  * Only 120 quadrats (3 per site). Per-site curves pass exactly through 3 points each:
#    they show the pattern at each site only, with no uncertainty.
#  * A Gaussian model can predict impossible values (e.g. negative biomass)
#    outside the data; the plotted ranges stay within the observed data.
#  * Association, not cause. Biomass and cover come from the same quadrat.
# ==========================================================
