# Data

The data files are not included in this repository, at the request of the principal investigator. Everything in this folder except this file is git-ignored.

To re-run the scripts, place these three Excel files in this folder. Column names are as the scripts read them.

| File | Sheet | Columns used | Rows |
|---|---|---|---|
| `MAP.xlsx` | first sheet | `Site_ID`, `Savanna_type` (`FLS` or `BLS`) | 40 sites (16 FLS, 24 BLS) |
| `GrassCover_Richness_final.xlsx` | `richness` | `Site_ID`, `Quadrat_ID`, `Species_Richness`, `Grass_cover` (perennial grass cover, %) | 360 quadrats (9 per site) |
| `Biomass_final.xlsx` | `Sheet1` | `Site_ID`, `Quadrat_ID`, `Biomass` (g/m²), `Species` (richness), `Grass_Cover` (%) | 120 quadrats (A2, B5, C8 at each site) |

When a script is run with `echo = TRUE` (see the main README), it prints the row counts and the number of sites per savanna type at the start, so you can confirm the files match this description.
