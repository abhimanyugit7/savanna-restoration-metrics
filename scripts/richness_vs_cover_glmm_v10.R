# ==========================================================
# Species richness vs perennial grass cover  --  VERSION 10 (dots and site curves coloured by savanna type FLS/BLS with legend; plots show p-value and marginal R2)
# GLMM fitted scatter plot, now with per-site trends (like Figure 4 of
# Young & Koerner 2022: thin line per site + bold overall trend).
#
# What changed compared with v4:
#   * Species_Richness now counts ALL species (annual and perennial, grasses and others) in the quadrat (not only
#     perennials), so the model family is re-chosen from the data.
#   * Grass_cover = perennial grass cover (for the grass species with annual
#     and perennial forms, only the perennial proportion is counted; worked
#     out in Excel).
#   * New Excel file: GrassCover_Richness_final.xlsx. Only four columns
#     are used: Site_ID, Quadrat_ID, Species_Richness, Grass_cover.
#   * New plots: overall + per-site trends in ONE plot, and one panel per site.
#
# HOW TO RUN (RStudio):
#   1. Put this script and GrassCover_Richness_final.xlsx and MAP.xlsx in the SAME folder.
#   2. Session > Set Working Directory > To Source File Location
#      (or setwd("D:/Sem_project") in the Console).
#   3. Click "Source" (top right of the editor), or run line by line with
#      Ctrl+Enter and read the Console output as you go.
# Output files (all new names, ending in _v10):
#   richness_vs_cover_overall_v10.png
#   richness_vs_cover_with_site_trends_v10.png
#   richness_vs_cover_by_site_panels_v10.png
#   site_trend_summary_v10.csv
#   model_output_v10.txt
# ==========================================================

# install.packages(c("tidyverse", "readxl", "glmmTMB", "DHARMa"))  # only once

library(tidyverse)  # data handling and plotting (ggplot2)
library(readxl)     # reads Excel files
library(glmmTMB)    # fits the GLMMs
library(DHARMa)     # checks whether a GLMM fits the data properly

# ---------- STEP 1: read and check the data ----------
# We keep only the four columns we need; the extra columns in the Excel
# file ("GrassCover - HC", "HC") are ignored.
d <- read_excel("GrassCover_Richness_final.xlsx", sheet = "richness") |>
  dplyr::select(Site_ID, Quadrat_ID, Species_Richness, Grass_cover)

# Savanna type of each site (FLS = fine-leaf, BLS = broad-leaf), from MAP.xlsx
map <- read_excel("MAP.xlsx") |> dplyr::select(Site_ID, Savanna_type)
d <- dplyr::left_join(d, map, by = "Site_ID")
table(d$Savanna_type, useNA = "ifany")   # expected: FLS 144 quadrats, BLS 216, no NA
anyNA(d$Savanna_type)                    # should be FALSE: every site has a type
d$Savanna_type <- factor(d$Savanna_type, levels = c("FLS", "BLS"))

glimpse(d)                 # column names and types
nrow(d)                    # expected 360
n_distinct(d$Site_ID)      # expected 40
table(table(d$Site_ID))    # expected: 9 quadrats at each of the 40 sites
summary(d)                 # ranges
anyNA(d)                   # should be FALSE

# Site_ID is a label (category), not a number
d$Site_ID <- factor(d$Site_ID)

# Cover in units of 10 percentage points (one unit = 10 % cover) so the
# model coefficients are on a friendly scale. (Cover is a sum over species,
# so in principle it can exceed 100 % where layers overlap; in this file the
# maximum is below 100 %.)
d$cover10 <- d$Grass_cover / 10

# ---------- STEP 2: look at the raw data first ----------
ggplot(d, aes(Grass_cover, Species_Richness)) +
  geom_point(alpha = 0.4) +
  labs(x = "Perennial grass cover (%)",
       y = "Species richness (per 1 m2 quadrat)") +
  theme_classic()

hist(d$Grass_cover, breaks = 30, main = "", xlab = "Grass cover (%)")

# ---------- STEP 3: choose the count distribution (family) ----------
# Richness is a count, so three families are candidates:
#   poisson : spread (variance) equals the mean
#   nbinom2 : spread LARGER than the mean (over-dispersion)
#   compois : spread can be larger OR smaller than the mean
# We fit the same model (hump-shaped in cover, random intercept per site)
# with each family and keep the one with the lowest AIC (lower = better).
# (1 | Site_ID) = every site gets its own baseline richness, because the
# 9 quadrats of one site resemble each other (they are not independent).
f_curve <- Species_Richness ~ cover10 + I(cover10^2) + (1 | Site_ID)

q_pois <- tryCatch(glmmTMB(f_curve, family = poisson, data = d), error = function(e) NULL)
q_nb   <- tryCatch(glmmTMB(f_curve, family = nbinom2, data = d), error = function(e) NULL)
q_cmp  <- tryCatch(glmmTMB(f_curve, family = compois, data = d), error = function(e) NULL)

fits    <- list(poisson = q_pois, nbinom2 = q_nb, compois = q_cmp)
fits    <- fits[!sapply(fits, is.null)]       # drop any family that failed to fit
aic_tab <- sapply(fits, AIC)
aic_tab                                       # AIC of each family
best_family <- names(which.min(aic_tab))
cat("\nFamily chosen by AIC:", best_family, "\n\n")

fam <- switch(best_family,
              poisson = poisson(), nbinom2 = nbinom2(), compois = compois())

# ---------- STEP 4: the three models in the chosen family ----------
m0 <- glmmTMB(Species_Richness ~ 1 + (1 | Site_ID),
              family = fam, data = d)                       # no cover effect (null)
m1 <- glmmTMB(Species_Richness ~ cover10 + (1 | Site_ID),
              family = fam, data = d)                       # straight line
m2 <- glmmTMB(Species_Richness ~ cover10 + I(cover10^2) + (1 | Site_ID),
              family = fam, data = d)                       # hump / U-shaped curve

AIC(m0, m1, m2)         # lower = better; a gap under about 2 = no real difference

# Likelihood ratio tests
anova(m0, m2)           # does cover matter AT ALL (line + curve together)?
anova(m0, m1)           # does a straight line beat the null?
anova(m1, m2)           # does the curve beat a straight line?

summary(m2)             # main results

# MAIN FIT: p-values in one place.
#  * "cover matters at all" = likelihood-ratio test of the curve model (m2) vs the
#    null model (m0): this is THE p-value of the main fit.
#  * "curve vs straight line" = anova(m1, m2).
#  * the coefficient p-values (Wald z-tests) are in summary(m2) above.
p_main  <- anova(m0, m2)[["Pr(>Chisq)"]][2]
p_curve <- anova(m1, m2)[["Pr(>Chisq)"]][2]
p_line  <- anova(m0, m1)[["Pr(>Chisq)"]][2]
cat("\n=== MAIN FIT p-values ===\n",
    "Cover effect (curve model vs null, LRT): p =", signif(p_main, 3), "\n",
    "Curve vs straight line (LRT):            p =", signif(p_curve, 3), "\n",
    "Straight line vs null (LRT):             p =", signif(p_line, 3), "\n")
print(round(coef(summary(m2))$cond, 5))     # estimates, SE, z, p for each term
confint(m2)             # 95% confidence intervals for the coefficients

# Turning point of the curve. For a + b*x + c*x^2 it lies at x = -b / (2c).
b_fix <- fixef(m2)$cond
turn_pct <- unname(-b_fix["cover10"] / (2 * b_fix["I(cover10^2)"]) * 10)   # in % cover
curve_shape <- if (b_fix["I(cover10^2)"] < 0) "hump (maximum)" else "U-shape (minimum)"
cat("Curve shape:", curve_shape, " | turning point at", round(turn_pct, 1), "% cover",
    " | observed cover range:", round(min(d$Grass_cover), 1), "to",
    round(max(d$Grass_cover), 1), "%\n")

# ---------- STEP 5: check that the model fits ----------
# DHARMa simulates fake datasets from the model and checks whether your real
# data look like them (a fit is good when the tests below are NOT significant).
res <- simulateResiduals(m2)
plot(res)                 # QQ plot (left) and residuals vs predictions (right)
testUniformity(res)       # numbers behind the QQ plot (p > 0.05 is good)
testDispersion(res)       # about 1 and p > 0.05 is good
# (A zero-inflation test is not used: it is unreliable when richness is rarely 0.)
# If the plot pane is too narrow the p-values get cut off: drag it wider,
# or read them from the three tests above.

# ---------- STEP 6: robustness check without extreme-cover quadrats ----------
# Do the results survive after dropping the quadrats with 0 % cover (and any
# with cover above 100 %)?
d_core <- subset(d, Grass_cover > 0 & Grass_cover <= 100)
nrow(d_core)
m2_core <- glmmTMB(Species_Richness ~ cover10 + I(cover10^2) + (1 | Site_ID),
                   family = fam, data = d_core)
summary(m2_core)

# ---------- STEP 7: overall (population-level) curve with CI band ----------
# re.form = NA means "ignore the site-specific offsets", i.e. the average curve.
nd <- data.frame(cover10 = seq(0, max(d$cover10), length.out = 200),
                 Site_ID = d$Site_ID[1])     # any existing site; ignored by re.form = NA
pr <- predict(m2, newdata = nd, type = "link", re.form = NA, se.fit = TRUE)

pred <- data.frame(cover_pct = nd$cover10 * 10,
                   predicted = exp(pr$fit),
                   conf.low  = exp(pr$fit - 1.96 * pr$se.fit),
                   conf.high = exp(pr$fit + 1.96 * pr$se.fit))

# How big is the effect? Predicted richness at 0 %, at the turning point, and at
# the highest cover.
i_turn <- if (b_fix["I(cover10^2)"] < 0) which.max(pred$predicted) else which.min(pred$predicted)
effect_tab <- pred[c(1, i_turn, nrow(pred)), ]
effect_tab$change_vs_0pct <- round(100 * (effect_tab$predicted / pred$predicted[1] - 1), 1)
rownames(effect_tab) <- c("at 0 %", "at turning point", "at highest cover")
print(round(effect_tab, 2))

# Pseudo R-squared for the plots (like the paper's R2 labels). GLMMs have no
# single R2, so we use the family-independent version: squared correlation
# between observed richness and the model's predictions.
#   marginal    : overall curve only (re.form = NA): what cover explains alone.
#   conditional : also includes each site's own baseline: cover + site differences.
r2_marg <- cor(d$Species_Richness, predict(m2, type = "response", re.form = NA))^2
r2_cond <- cor(d$Species_Richness, predict(m2, type = "response"))^2
cat("Pseudo R2: marginal =", round(r2_marg, 3), "| conditional =", round(r2_cond, 3), "\n")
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

# Colours for the two savanna types (same as in the box plots) + legend labels with site counts
cols <- c(FLS = "#E69F00", BLS = "#56B4E9")
n_sites_type <- d |> dplyr::distinct(Site_ID, Savanna_type) |> dplyr::count(Savanna_type)
leg_labs <- setNames(paste0(c("FLS (fine-leaf)", "BLS (broad-leaf)"), ", ",
                            n_sites_type$n[match(c("FLS", "BLS"), n_sites_type$Savanna_type)], " sites"),
                     c("FLS", "BLS"))
type_scale <- scale_colour_manual(values = cols, labels = leg_labs, name = "Savanna type")

ylab_txt <- expression(paste("Species richness (per 1 ", m^2, " quadrat)"))
xlab_txt <- "Perennial grass cover (%)"

# The overall (all-sites) curve is drawn in black with a grey band, so it is not
# confused with the BLS colour.
p_overall <- ggplot() +
  geom_point(data = d, aes(Grass_cover, Species_Richness, colour = Savanna_type),
             alpha = 0.55) +
  geom_ribbon(data = pred, aes(cover_pct, ymin = conf.low, ymax = conf.high),
              alpha = 0.25, fill = "grey40") +
  geom_line(data = pred, aes(cover_pct, predicted),
            colour = "black", linewidth = 1.2) +
  type_scale +
  label_layers(p_main, r2_marg) +
  labs(x = xlab_txt, y = ylab_txt) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.24))) +
  theme_classic(base_size = 13) +
  theme(plot.caption.position = "plot") + legend_top_right
print(p_overall)
ggsave("richness_vs_cover_overall_v10.png", p_overall, width = 6.5, height = 4.9, dpi = 300)

# ---------- STEP 8: trend within EACH site ----------
# For every site we fit its own small model using only its 9 quadrats, and draw
# the curve over that site's own cover range only (no extrapolation).
# "quasipoisson" is a simple count model that copes with any spread. With only
# 9 points per site these lines are noisy: they show whether sites AGREE with
# the overall trend, they are not precise estimates.
site_degree <- 2     # 2 = curved (as in the paper's figure); 1 = straight lines

fit_site <- function(ds, degree) {
  f <- if (degree >= 2) Species_Richness ~ cover10 + I(cover10^2) else Species_Richness ~ cover10
  g <- tryCatch(glm(f, family = quasipoisson, data = ds), error = function(e) NULL)
  if (is.null(g) || any(is.na(coef(g)))) {          # fall back to a straight line
    g <- glm(Species_Richness ~ cover10, family = quasipoisson, data = ds)
  }
  g
}

site_curves <- do.call(rbind, lapply(levels(d$Site_ID), function(s) {
  ds <- d[d$Site_ID == s, ]
  g  <- fit_site(ds, site_degree)
  nd_s <- data.frame(cover10 = seq(min(ds$cover10), max(ds$cover10), length.out = 50))
  data.frame(Site_ID   = s,
             cover_pct = nd_s$cover10 * 10,
             fit       = as.numeric(predict(g, newdata = nd_s, type = "response")))
}))

site_curves <- dplyr::left_join(site_curves, map, by = "Site_ID")
site_curves$Savanna_type <- factor(site_curves$Savanna_type, levels = c("FLS", "BLS"))

# Quick numbers: does each site slope up or down (straight-line trend per site)?
site_slopes <- do.call(rbind, lapply(levels(d$Site_ID), function(s) {
  ds <- d[d$Site_ID == s, ]
  g  <- glm(Species_Richness ~ cover10, family = quasipoisson, data = ds)
  cf <- summary(g)$coefficients
  data.frame(Site_ID = s,
             pct_change_per_10pct_cover = round(100 * (exp(cf["cover10", "Estimate"]) - 1), 1),
             p_value = round(cf["cover10", "Pr(>|t|)"], 3))
}))
table(sign(site_slopes$pct_change_per_10pct_cover))   # -1 = falls, 1 = rises with cover
sum(site_slopes$p_value < 0.05)                       # sites with p < 0.05 (about 2 of 40 expected by chance alone)
write.csv(site_slopes, "site_trend_summary_v10.csv", row.names = FALSE)

# Plot: quadrats (grey dots), one thin line per site, bold overall trend + CI band.
# Dots and thin site lines are coloured by savanna type; the bold overall line is black.
p_sites <- ggplot() +
  geom_point(data = d, aes(Grass_cover, Species_Richness, colour = Savanna_type),
             alpha = 0.5, size = 1.4) +
  geom_line(data = site_curves, aes(cover_pct, fit, group = Site_ID, colour = Savanna_type),
            alpha = 0.8, linewidth = 0.5) +
  geom_ribbon(data = pred, aes(cover_pct, ymin = conf.low, ymax = conf.high),
              alpha = 0.25, fill = "grey40") +
  geom_line(data = pred, aes(cover_pct, predicted),
            colour = "black", linewidth = 1.8) +
  type_scale +
  label_layers(p_main, r2_marg) +
  labs(x = xlab_txt, y = ylab_txt) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.24))) +
  theme_classic(base_size = 13) +
  theme(plot.caption.position = "plot") + legend_top_right
print(p_sites)
ggsave("richness_vs_cover_with_site_trends_v10.png", p_sites, width = 7.5, height = 5.4, dpi = 300)

# One panel per site (easier to read than 40 overlapping lines).
# Coloured line = that site's own trend (colour = savanna type); dashed black = overall trend.
p_panels <- ggplot() +
  geom_point(data = d, aes(Grass_cover, Species_Richness, colour = Savanna_type), size = 1) +
  geom_line(data = pred, aes(cover_pct, predicted),
            colour = "black", linewidth = 0.6, linetype = "dashed") +
  geom_line(data = site_curves, aes(cover_pct, fit, colour = Savanna_type), linewidth = 0.8) +
  type_scale +
  facet_wrap(~ Site_ID, ncol = 8) +
  labs(x = xlab_txt, y = ylab_txt) +
  theme_bw(base_size = 10) +
  theme(strip.text = element_text(size = 7), legend.position = "bottom")
print(p_panels)
ggsave("richness_vs_cover_by_site_panels_v10.png", p_panels, width = 14, height = 9, dpi = 200)

# ---------- STEP 9: save the numbers you will report ----------
sink("model_output_v10.txt")          # everything printed below goes into the file
cat("Family chosen by AIC:", best_family, "\n"); print(aic_tab)
print(AIC(m0, m1, m2))
print(anova(m0, m2)); print(anova(m0, m1)); print(anova(m1, m2))
cat("MAIN FIT p-values: cover effect (m2 vs null) p =", signif(p_main, 3),
    "| curve vs line p =", signif(p_curve, 3), "| line vs null p =", signif(p_line, 3), "\n")
print(summary(m2))
print(confint(m2))
cat("Curve shape:", curve_shape, "| turning point:", round(turn_pct, 1), "% cover\n")
print(round(effect_tab, 2))
print(testUniformity(res, plot = FALSE))
print(testDispersion(res, plot = FALSE))
cat("Pseudo R2: marginal =", round(r2_marg, 3), "| conditional =", round(r2_cond, 3), "\n")
print(summary(m2_core))
print(table(sign(site_slopes$pct_change_per_10pct_cover)))
sink()                               # back to normal printing

# Type warnings() in the Console after running to see any warnings.

# ==========================================================
# HOW TO READ THE RESULTS
# ----------------------------------------------------------
# summary(m2), fixed effects, on the LOG scale:
#   (Intercept)   log of expected richness at 0 % cover.
#   cover10       change per +10 % cover (at 0 %).
#   I(cover10^2)  curvature. Negative = hump, positive = U-shape.
#   With a curve, read the plot, the turning point and the effect table
#   (richness at 0 %, at the turning point, at the highest cover) rather
#   than one coefficient alone. exp(coefficient) is a multiplier on richness.
#   A small p-value says an effect is distinguishable from zero, NOT that it
#   is big: look at "change_vs_0pct" in the effect table to judge size.
#
# Random effect: Site_ID (Intercept) Std.Dev. = how much sites differ in
#   baseline richness after accounting for cover.
#
# Per-site lines (STEP 8): each uses only 9 quadrats, so they are noisy.
#   Ask: do most lines go the same way as the bold line? (see the counts
#   printed from site_slopes.)
#
# Cautions:
#  * Association across quadrats, not cause.
#  * Richness (all species) and cover (perennial grasses only) are different
#    things; check with your supervisor how to describe this in the Methods.
#  * Cover is summed over species, so it could exceed 100 % (not the case here).
#  * Grass_cover includes only the PERENNIAL share of the grass species that has
#    both annual and perennial forms (worked out in Excel).
# ==========================================================
