# Benchmarking and Prioritizing Restoration Metrics for a Tropical Savanna

Semester project (BI3313), BS-MS Biology, IISER Pune.
Author: Abhimanyu Mishra. Mentor: Dr. Ashish Nerlekar.

This repository contains the R analysis scripts, figures, poster and end-semester report for a study of three vegetation metrics used to judge savanna restoration (species richness, perennial grass cover and aboveground biomass) at 40 old-grassland sites in western Maharashtra, India. The raw field data are not included (see [Data availability](#data-availability)).

This is an undergraduate course project. The results are exploratory and have not been peer reviewed.

## Summary

Restoring a savanna needs measurable targets, but it is unclear which vegetation metrics are informative and whether one can substitute for another. Using 360 quadrats (120 with biomass) from 40 old-grassland sites, I compared species richness, perennial grass cover and aboveground biomass between drier fine-leaf (FLS) and wetter broad-leaf (BLS) savannas, and asked how the three metrics relate to each other. Models were generalized linear mixed models (GLMMs) with site as a random effect.

- Biomass was higher in BLS than in FLS (by about 80 g/m²). Richness and perennial grass cover did not differ significantly.
- Richness peaked at intermediate cover (about 42%) and intermediate biomass (about 190 g/m²).
- Each relationship explained only 6–7% of quadrat-level variation, so no single metric can serve as a proxy for the others.

## Main results

FLS vs BLS (GLMM with savanna type as a fixed effect and site as a random intercept; likelihood-ratio test against the null, 1 df).

| Metric | FLS: n quadrats (sites), median | BLS: n quadrats (sites), median | BLS vs FLS: effect (95% CI) | p |
|---|---|---|---|---|
| Species richness | 144 (16), 19.0 | 216 (24), 19.0 | ratio 1.08 (0.92 to 1.27) | 0.33 |
| Perennial grass cover (%) | 144 (16), 15.7 | 216 (24), 24.8 | +4.8 percentage points (−7.7 to 17.2) | 0.45 |
| Biomass (g/m²) | 48 (16), 61.3 | 72 (24), 135.5 | +80 g/m² (38 to 122) | < 0.001 |

Relationships among the metrics (quadratic GLMM with a random intercept for site; p is a likelihood-ratio test against the site-only null model, 2 df; R² is the marginal pseudo-R²).

| Model | p | R² | Peak at |
|---|---|---|---|
| Richness ~ cover + cover² + (1 \| Site) | 0.0035 | 0.06 | 42% cover (about 20 species) |
| Biomass ~ cover + cover² + (1 \| Site) | < 0.001 | 0.06 | No peak: rises to about 95% cover |
| Richness ~ biomass + biomass² + (1 \| Site) | 0.014 | 0.07 | 190 g/m² (about 21 species) |

Richness vs cover used a Conway–Maxwell–Poisson distribution (chosen by AIC); both biomass models were Gaussian.

## Figures

![Location of the 40 sampled sites on mean annual precipitation](figures/fig1_study_sites_map.jpg)

**Figure 1.** Location of the 40 sampled sites (black dots) on mean annual precipitation (MAP, mm).

![Sampling design at each site](figures/fig2_sampling_design.png)

**Figure 2.** Sampling design at each site: nine 1 × 1 m quadrats on three transects of a 20 × 20 m plot (A1–A3, B4–B6, C7–C9); biomass clipped in A2, B5 and C8. Design from Nerlekar et al. (2021); not to scale.

![FLS vs BLS box plots](figures/fig3_FLS_vs_BLS_boxplots.png)

**Figure 3.** FLS vs BLS for species richness (n = 144 FLS and 216 BLS quadrats), perennial grass cover (same quadrats) and biomass (n = 48 and 72 quadrats). Boxes show the median and interquartile range, points are individual quadrats, diamonds are means; p values are from GLMMs with site as a random effect.

![Richness vs perennial grass cover](figures/fig4_richness_vs_cover.png)

**Figure 4.** Richness vs perennial grass cover (n = 360 quadrats).

![Biomass vs perennial grass cover](figures/fig5_biomass_vs_cover.png)

**Figure 5.** Biomass vs perennial grass cover (n = 120 quadrats).

![Richness vs biomass](figures/fig6_richness_vs_biomass.png)

**Figure 6.** Richness vs biomass (n = 120 quadrats).

In Figures 4–6 the thick black curve is the overall fit with its 95% confidence band (grey); thin lines are within-site quadratic fits, shown only to describe within-site variation (in the biomass plots each uses just three points, so the curves can swing widely); points are quadrats; orange = FLS (16 sites), blue = BLS (24 sites).

Figures were taken from the poster and are the outputs of the scripts in `scripts/`.

## Study design

- **Sites.** 40 old-grassland sites in western Maharashtra spanning a mean annual precipitation (MAP) gradient. Using a 700 mm MAP cut-off, 16 sites are fine-leaf savanna (FLS, drier) and 24 are broad-leaf savanna (BLS, wetter).
- **Plots.** At each site a 20 × 20 m plot with three transects (at the 5th, 10th and 15th metre), each with three 1 × 1 m quadrats: nine quadrats per site.
- **Measurements.** In every quadrat, species richness (all species recorded) and perennial grass cover (%). For grass species with both annual and perennial forms, only the perennial share counted towards cover.
- **Biomass.** Clipped from the middle quadrat of each transect (A2, B5, C8): standing live and senesced material, litter excluded. Dried in an oven, weighed, and expressed in g/m².
- **Sample sizes.** 360 quadrats for richness and cover (FLS 144, BLS 216) and 120 quadrats for biomass (FLS 48, BLS 72).
- Soil was also sampled in the field but is not used in this analysis.

## Statistical analysis

Quadrats within a site share climate, soil and management history, so they are not independent. All models therefore use a random intercept for site, `(1 | Site_ID)`, fitted with `glmmTMB`; residuals were checked with `DHARMa`.

- **Relationships among metrics.** Richness ~ cover, biomass ~ cover and richness ~ biomass, each with a linear and a quadratic term. Richness (a count) was fitted with the family chosen by AIC among Poisson, negative binomial and Conway–Maxwell–Poisson; biomass models were Gaussian. Each relationship was tested with a likelihood-ratio test of the full model against a null with only the site intercept. Effect size is the marginal pseudo-R²: the squared correlation between observed values and the fixed-effects-only prediction. Peaks are the vertex of the fitted quadratic.
- **FLS vs BLS.** For each metric, a GLMM with savanna type as a fixed effect was compared with its null by a likelihood-ratio test (1 df). Richness used a Poisson distribution (chosen by AIC among count families); cover and biomass used Gaussian models. Effects are reported with 95% confidence intervals, as a BLS/FLS ratio for richness and a BLS − FLS difference for cover and biomass.
- **Robustness checks.** DHARMa residual checks, alternative distributions (Gaussian for richness, Gamma-log for biomass), and Welch and Wilcoxon tests on site means.

## Repository layout

```
.
├── README.md
├── scripts/
│   ├── boxplots_test_v4.R              FLS vs BLS tests and box plots
│   ├── richness_vs_cover_glmm_v10.R    richness vs perennial grass cover
│   └── biomass_gaussian_v7.R           biomass vs cover and richness vs biomass
├── figures/                            Figures 1-6 (as in the poster and report)
├── report/
│   ├── End_Semester_Report.tex         LaTeX source
│   └── End_Semester_Report.pdf         end-semester report (4 pages)
├── poster/
│   └── Benchmarking_Restoration_Metrics_Poster.pdf
└── data/
    └── README.md                       expected data files (data not included)
```

| Script | Produces |
|---|---|
| `boxplots_test_v4.R` | Figure 3 and Table 1 (`boxplots_FLS_vs_BLS_test_v4.png`, `FLS_vs_BLS_summary_v4.csv`, `FLS_vs_BLS_tests_v4.csv`, `FLS_vs_BLS_model_output_v4.txt`) |
| `richness_vs_cover_glmm_v10.R` | Figure 4 and the richness ~ cover row of Table 2 (`richness_vs_cover_*_v10.png`, `site_trend_summary_v10.csv`, `model_output_v10.txt`) |
| `biomass_gaussian_v7.R` | Figures 5 and 6 and the two biomass rows of Table 2 (`biomass_vs_cover_*_gauss_v7.png`, `richness_vs_biomass_*_gauss_v7.png`, `site_trend_summary_gauss_v7.csv`, `model_output_gauss_v7.txt`) |

## Reproducing the analysis

You need the three data files described in [`data/README.md`](data/README.md), which are not part of this repository.

**Requirements.** R and the packages `tidyverse`, `readxl`, `glmmTMB` and `DHARMa`. The scripts use the native pipe `|>` and `\(x)` function shorthand, so they need R 4.1 or later, and `legend.position = "inside"` needs ggplot2 3.5.0 or later. The exact versions used for the poster were not recorded.

**Run.** The scripts read the data files from the current working directory and write their outputs there. Put the three Excel files in `data/` and run, from the repository root:

```r
setwd("data")
source("../scripts/boxplots_test_v4.R", echo = TRUE)
source("../scripts/richness_vs_cover_glmm_v10.R", echo = TRUE)
source("../scripts/biomass_gaussian_v7.R", echo = TRUE)
```

`echo = TRUE` makes R print every line and its result, so you see the sanity checks (row counts, sites per savanna type) and the model output in the console as the script runs; without it `source()` prints nothing for lines that are not an explicit `print()`. You can also copy the data files next to a script in RStudio, set the working directory to the source file location and run it line by line, as the instructions at the top of each script describe.

Everything the scripts write (figures, CSV files and a text file with the full model output) ends up in `data/`, which is git-ignored, so re-running the analysis cannot add data or generated files to the repository by accident.

**Report.** The report builds with `latexmk -pdf End_Semester_Report.tex` from inside `report/` (it reads the figures from `../figures/`).

## Data availability

The raw field data (richness and cover per quadrat, biomass per quadrat, and the site list with savanna type and MAP) are not included in this repository, at the request of the principal investigator. `.gitignore` is set up so that spreadsheets and everything in `data/` are never committed. Please contact the project's principal investigator for access.

## Limitations

- Biomass was measured in only 3 of the 9 quadrats per site.
- Forty sites is a modest sample, and all are old grasslands, so the values describe reference-type conditions rather than tested restoration targets.
- The quadratic form is a flexible description, not a mechanistic model. The Gaussian models for cover and biomass showed some misfit in residual checks, so their p values should be read with caution, and the within-site curves rest on only 3–9 points.
- Fire, grazing and soil were not included in the models.

## References

- Brooks, M. E., Kristensen, K., van Benthem, K. J., et al. (2017). glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. *The R Journal*, 9(2), 378–400.
- Campos, B. H., Pilon, N., & Durigan, G. (2025). What to expect from restored Cerrado grasslands? Indicators and reference values from pristine ecosystems. *Restoration Ecology*, 33, e70010.
- Grman, E., Zirbel, C. R., Bauer, J. T., Groves, A. M., Bassett, T., & Brudvig, L. A. (2020). Super-abundant C4 grasses are a mixed blessing in restored prairies. *Restoration Ecology*, 29, e13281.
- Parr, C. L., Lehmann, C. E. R., Bond, W. J., et al. (2014). Tropical grassy biomes: misunderstood, neglected, and under threat. *Trends in Ecology & Evolution*, 29, 205–213.
- Veldman, J. W., Buisson, E., Durigan, G., et al. (2015). Toward an old-growth concept for grasslands, savannas, and woodlands. *Frontiers in Ecology and the Environment*, 13, 154–162.
- Young, A. L., & Koerner, S. E. (2022). Understory dynamics in North Carolina longleaf pine savannas: Biodiversity, dominance, and biomass. *Journal of Vegetation Science*, 33, e13126.

## Acknowledgements

I thank Dr. Ashish Nerlekar for his supervision and guidance, and Nakul and Pushkar for handling the fieldwork and collecting the data used in this study.
