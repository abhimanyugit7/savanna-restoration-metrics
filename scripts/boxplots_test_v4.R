# ==========================================================
# FLS vs BLS: BOX PLOTS WITH A GLMM TEST  --  VERSION 4  (after meeting with Ashish)
# Question: are fine-leaf (FLS) and broad-leaf (BLS) savannas similar or different in
#   (1) total species richness   (n = 360 quadrats)
#   (2) perennial grass cover %  (n = 360 quadrats)
#   (3) aboveground biomass g/m2 (n = 120 quadrats: A2, B5, C8)
#
# WHAT CHANGED FROM v3
#   * Richness is a COUNT, so it is now tested with the same count family used for
#     richness vs grass cover (chosen by AIC among Poisson / negative binomial /
#     Conway-Maxwell-Poisson; it was compois before). Perennial grass cover (a
#     continuous percentage, not whole numbers) and biomass (continuous g/m2) cannot be
#     fitted with Poisson-type families, so they stay Gaussian.  <-- CONFIRM WITH ASHISH
#   * Figure simplified: no confidence-interval marks, no "Gaussian GLMM..." heading.
#     Top of each panel: only the p-value (italic). Below each box: only n and median.
#   * Biomass panel title now shows g/m with a true superscript 2.
#   * The CI / effect-size details are NOT on the figure; they are saved in
#     FLS_vs_BLS_tests_v4.csv so they can go into the figure caption.
#
# MODEL (every variable): y ~ Savanna_type + (1 | Site_ID)
#   Savanna_type = fixed effect (FLS is the reference); Site_ID = random intercept,
#   because quadrats of one site are not independent (and savanna type is a property of
#   the SITE: 16 FLS vs 24 BLS sites). p = likelihood-ratio test: model with
#   Savanna_type vs the same model without it.
#
# FILES NEEDED in the SAME folder:
#   GrassCover_Richness_final.xlsx (sheet "richness"), Biomass_final.xlsx, MAP.xlsx
# HOW TO RUN (RStudio): Session > Set Working Directory > To Source File
#   Location, then click "Source".
# Output files:
#   boxplots_FLS_vs_BLS_test_v4.png   (the figure)
#   FLS_vs_BLS_summary_v4.csv         (mean, SD, median, IQR, range, n)
#   FLS_vs_BLS_tests_v4.csv           (effect, 95% CI, p-values, family used)
#   FLS_vs_BLS_model_output_v4.txt    (full model output)
# ==========================================================

# install.packages(c("tidyverse", "readxl", "glmmTMB", "DHARMa"))  # only once
library(tidyverse)
library(readxl)
library(glmmTMB)
library(DHARMa)

# ---------- STEP 1: read and check the data ----------
rich <- read_excel("GrassCover_Richness_final.xlsx", sheet = "richness") |>
  dplyr::select(Site_ID, Quadrat_ID, Species_Richness, Grass_cover)
bio  <- read_excel("Biomass_final.xlsx", sheet = "Sheet1") |>
  dplyr::select(Site_ID, Quadrat_ID, Biomass)
map  <- read_excel("MAP.xlsx") |> dplyr::select(Site_ID, Savanna_type)

nrow(rich); nrow(bio); nrow(map)                 # expected 360, 120, 40
table(map$Savanna_type)                          # FLS 16, BLS 24 sites
setdiff(unique(rich$Site_ID), map$Site_ID)       # should be empty
setdiff(unique(bio$Site_ID),  map$Site_ID)       # should be empty
anyNA(rich); anyNA(bio); anyNA(map)              # all FALSE

lvl <- c("Total species richness", "Perennial grass cover (%)", "Biomass (g/m2)")
# panel titles as plotmath so the 2 in g/m^2 is a true superscript (works on any computer/font)
panel_labs <- c("Total species richness" = "bold(Total~species~richness)",
                "Perennial grass cover (%)" = "bold(Perennial~grass~cover~('%'))",
                "Biomass (g/m2)" = "bold(Biomass~(g/m^2))")
dat <- list(
  richness = rich |> dplyr::transmute(Site_ID, y = Species_Richness),
  cover    = rich |> dplyr::transmute(Site_ID, y = Grass_cover),
  biomass  = bio  |> dplyr::transmute(Site_ID, y = Biomass))
dat <- lapply(dat, function(x) {
  x <- dplyr::left_join(x, map, by = "Site_ID")
  x$Site_ID <- factor(x$Site_ID)
  x$Savanna_type <- factor(x$Savanna_type, levels = c("FLS", "BLS"))   # FLS = reference
  x })
cols <- c(FLS = "#E69F00", BLS = "#56B4E9")

# ---------- STEP 2: the GLMMs ----------
fit_pair <- function(d, family) {
  full <- glmmTMB(y ~ Savanna_type + (1 | Site_ID), family = family, data = d)
  null <- glmmTMB(y ~ 1 + (1 | Site_ID),           family = family, data = d)
  list(full = full, null = null, lrt = anova(null, full))
}
try_fit <- function(f, d) tryCatch(fit_pair(d, f), error = function(e) NULL)

# (a) Richness (count): choose the family by AIC, as for richness vs grass cover
cand <- list(poisson = try_fit(poisson, dat$richness), nbinom2 = try_fit(nbinom2, dat$richness),
             compois = try_fit(compois, dat$richness))
cand <- cand[!sapply(cand, is.null)]
aics <- sapply(cand, function(x) AIC(x$full)); aics[sapply(cand, function(x) !isTRUE(x$full$sdr$pdHess))] <- NA
best <- names(which.min(aics)); cat("\nRichness: family chosen by AIC =", best, "\n"); print(aics)

# (b) Cover and biomass: Gaussian (continuous, not counts)
g_cover   <- fit_pair(dat$cover,   gaussian)
g_biomass <- fit_pair(dat$biomass, gaussian)
g_rich    <- fit_pair(dat$richness, gaussian)      # kept only as a sensitivity check

main <- list(richness = cand[[best]], cover = g_cover, biomass = g_biomass)   # models used for the figure
main_family <- c(richness = paste0(best, " GLMM"), cover = "Gaussian GLMM", biomass = "Gaussian GLMM")
for (v in names(main)) { cat("\n=====", v, "(", main_family[[v]], ") =====\n"); print(summary(main[[v]]$full)); print(main[[v]]$lrt) }

# ---------- STEP 3: do the models fit? (DHARMa residual checks) ----------
# p > 0.05 on uniformity / dispersion = no evidence of misfit.
diag_tab <- do.call(rbind, lapply(names(main), function(v) {
  r <- simulateResiduals(main[[v]]$full)
  data.frame(variable = v, family = main_family[[v]],
             uniformity_p = round(testUniformity(r, plot = FALSE)$p.value, 3),
             dispersion_p = round(testDispersion(r, plot = FALSE)$p.value, 3),
             outlier_p = round(testOutliers(r, plot = FALSE)$p.value, 3))
}))
print(diag_tab)

# ---------- STEP 4: sensitivity checks ----------
# (a) other families: Gaussian for richness; Gamma (log) for biomass
gb <- try_fit(Gamma(link = "log"), dat$biomass)
sens_p <- c(richness = g_rich$lrt[["Pr(>Chisq)"]][2], cover = NA,
            biomass = if (is.null(gb)) NA else gb$lrt[["Pr(>Chisq)"]][2])
sens_name <- c(richness = "Gaussian GLMM", cover = "", biomass = "Gamma (log) GLMM")
# (b) one mean per site (n = 16 FLS vs 24 BLS): Welch t-test and Wilcoxon rank-sum
site_means <- lapply(dat, function(d) d |> dplyr::group_by(Site_ID, Savanna_type) |>
                       dplyr::summarise(m = mean(y), .groups = "drop"))
site_p <- sapply(site_means, function(s) c(welch = t.test(m ~ Savanna_type, data = s)$p.value,
                                           wilcoxon = suppressWarnings(wilcox.test(m ~ Savanna_type, data = s))$p.value))
print(round(site_p, 4))

# ---------- STEP 5: summary numbers (raw data) ----------
summ <- do.call(rbind, lapply(names(dat), function(v) {
  dat[[v]] |> dplyr::group_by(Savanna_type) |>
    dplyr::summarise(variable = lvl[match(v, names(dat))], n_quadrats = dplyr::n(), n_sites = dplyr::n_distinct(Site_ID),
                     mean = mean(y), sd = sd(y), median = median(y), q25 = quantile(y, 0.25), q75 = quantile(y, 0.75),
                     min = min(y), max = max(y), .groups = "drop") })) |>
  dplyr::select(variable, Savanna_type, everything()) |> dplyr::mutate(dplyr::across(where(is.numeric), \(x) round(x, 2)))
print(as.data.frame(summ)); write.csv(summ, "FLS_vs_BLS_summary_v4.csv", row.names = FALSE)

# ---------- STEP 6: test table (for the figure caption) ----------
# Gaussian: effect = difference BLS - FLS in the variable's own units.
# Poisson-type (log link): effect = RATIO BLS / FLS (exp of the coefficient), e.g. 1.07 = 7% higher in BLS.
tests <- do.call(rbind, lapply(names(main), function(v) {
  m <- main[[v]]$full; is_log <- !(main_family[[v]] == "Gaussian GLMM")
  b <- fixef(m)$cond[["Savanna_typeBLS"]]; ci <- confint(m)["Savanna_typeBLS", ]
  f <- if (is_log) exp else identity
  data.frame(variable = lvl[match(v, names(main))], family = main_family[[v]],
             effect_type = if (is_log) "ratio BLS/FLS" else "difference BLS-FLS",
             estimate = f(b), ci_low = f(ci[["2.5 %"]]), ci_high = f(ci[["97.5 %"]]),
             p_LRT = main[[v]]$lrt[["Pr(>Chisq)"]][2],
             p_sensitivity = sens_p[[v]], sensitivity_family = sens_name[[v]],
             p_site_means_welch = site_p["welch", v], p_site_means_wilcoxon = site_p["wilcoxon", v])
}))
tests[sapply(tests, is.numeric)] <- lapply(tests[sapply(tests, is.numeric)], \(x) signif(x, 3))
print(tests); write.csv(tests, "FLS_vs_BLS_tests_v4.csv", row.names = FALSE)

# ---------- STEP 7: the figure ----------
long <- do.call(rbind, lapply(names(dat), function(v) cbind(dat[[v]], variable = lvl[match(v, names(dat))])))
long$variable <- factor(long$variable, levels = lvl)

fmt_p <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", format(signif(p, 2), scientific = FALSE))
ymax <- long |> dplyr::group_by(variable) |> dplyr::summarise(top = max(y), bot = min(y), .groups = "drop")
# below each box: only n and median
box_lab <- summ |> dplyr::mutate(variable = factor(variable, levels = lvl),
                                 label = sprintf("n = %d\nmedian = %.1f", n_quadrats, median)) |>
  dplyr::left_join(ymax, by = "variable")
# top of each panel: only the p-value (italic)
head_lab <- tests |> dplyr::mutate(variable = factor(variable, levels = lvl),
                                   label = vapply(p_LRT, fmt_p, "")) |>
  dplyr::left_join(ymax, by = "variable")
means_df <- summ |> dplyr::mutate(variable = factor(variable, levels = lvl))

p <- ggplot(long, aes(Savanna_type, y, fill = Savanna_type)) +
  geom_boxplot(width = 0.5, alpha = 0.55, outlier.shape = NA, colour = "grey20") +
  geom_jitter(aes(colour = Savanna_type), width = 0.12, height = 0, size = 0.9, alpha = 0.45) +
  # white diamond = raw mean of the quadrats
  geom_point(data = means_df, aes(Savanna_type, mean), shape = 23, size = 3.2, fill = "white", colour = "black", stroke = 1) +
  geom_text(data = box_lab, aes(Savanna_type, bot, label = label), inherit.aes = FALSE,
            vjust = 1.15, size = 3.2, lineheight = 1) +
  geom_text(data = head_lab, aes(x = 1.5, y = top, label = label), inherit.aes = FALSE,
            vjust = -0.6, size = 4.2, fontface = "italic") +
  facet_wrap(~ variable, nrow = 1, scales = "free_y", labeller = as_labeller(panel_labs, label_parsed)) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_colour_manual(values = cols, guide = "none") +
  scale_x_discrete(labels = c(FLS = "FLS (fine-leaf)\n16 sites", BLS = "BLS (broad-leaf)\n24 sites")) +
  scale_y_continuous(expand = expansion(mult = c(0.22, 0.12)),
                     breaks = function(l) { b <- pretty(c(0, l[2])); b[b >= 0 & b <= l[2]] }) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())
print(p)
ggsave("boxplots_FLS_vs_BLS_test_v4.png", p, width = 12, height = 5.6, dpi = 300)

# ---------- STEP 8: save the full output ----------
sink("FLS_vs_BLS_model_output_v4.txt")
for (v in names(main)) { cat("\n=====", v, "(", main_family[[v]], ") =====\n"); print(summary(main[[v]]$full)); print(confint(main[[v]]$full)); print(main[[v]]$lrt) }
cat("\nRichness family AICs:\n"); print(aics)
cat("\nResidual checks:\n"); print(diag_tab)
cat("\nSite-mean tests (Welch / Wilcoxon):\n"); print(round(site_p, 4))
cat("\nSummary of raw data:\n"); print(as.data.frame(summ))
cat("\nTests:\n"); print(tests)
sink()
# Type warnings() in the Console after running to see any warnings.
# ==========================================================
# HOW TO READ
#  * Top of each panel = p-value of the FLS vs BLS test. Large p does NOT prove the
#    types are the same; it means no clear difference was detected (16 vs 24 sites).
#  * Effect size and 95% CI are in FLS_vs_BLS_tests_v4.csv (for the caption).
#  * Savanna type belongs to the SITE, so the real sample size is 40 sites, not 360
#    quadrats; the random intercept accounts for this and the site-mean tests are
#    the cross-check.
#  * Association only: FLS and BLS differ in rainfall (MAP) and likely much more.
# ==========================================================
