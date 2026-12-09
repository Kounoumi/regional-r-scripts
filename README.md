# Regional malaria simulations in Benin

This repository contains R analyses for Alibori, Atacora, Borgou, and Donga. Each script includes a reference simulation, comparisons with observed data, and confidence-band calculations. The intervention scenarios compare two outcomes:

- Reported treated malaria cases across all ages.
- Clinical malaria cases in children under five (CU5).

The scenario plots show incidence rates. The axes give the units and population for each outcome. The intervention combinations vary by region.

## Scripts and figures

| Region | R script | Reported cases, all ages | Clinical cases in CU5 |
| --- | --- | --- | --- |
| Alibori | [Alibori_Propre.R](Alibori_Propre.R) | `Fig_Alibori_Scenario1_Fit.tiff` | `Fig_Alibori_Scenario2.tiff` |
| Atacora | [Atacora_Propre.R](Atacora_Propre.R) | `Fig_Atacora_Scenario1.tiff` | `Fig_Atacora_CU5_Scenarios.tiff` |
| Borgou | [Borgou_Propre.R](Borgou_Propre.R) | `Fig_Borgou_Scenario1.tiff` | `Fig_Borgou_CU5_Scenarios.tiff` |
| Donga | [Donga_Propre.R](Donga_Propre.R) | `Fig_Donga_Scenario1.tiff` | `Fig_Donga_CU5_Scenarios.tiff` |

Each regional script also defines a model-fit figure named `Fig_<Region>_Model_Fit.tiff`. These TIFF files are generated outputs.

## Set up and run

The scenario runs used R 4.5.2. Install the R packages referenced by the scripts:

```r
install.packages(c(
  "deSolve", "readxl", "tidyverse", "patchwork",
  "scales", "triangle", "corrplot", "lhs"
))
```

Start a fresh R session with the repository root as the working directory. Load `patchwork` before sourcing the script so the multi-panel figures can be assembled:

```r
library(patchwork)
source("Atacora_Propre.R", encoding = "UTF-8")
```

Substitute the script name for the region you want to run. The scripts look for inputs in `data/` and write their TIFF exports to the working directory. The ODE simulations can take several minutes or longer.

## Excel inputs

The [data folder](data/) contains the 23 workbooks referenced by the scripts. They include the observed clinical, incidence, and prevalence series and the region-specific ITN, IRS, tau, and rho inputs. Keep the workbook filenames and worksheet names as supplied because the scripts use them to load the data.

## Verification

Both scenario sections were run for each region using a local runner that resolved the original spreadsheet paths. All eight sections completed without evaluation errors and produced figures. After the workbooks were added to the repository, the relative paths and named worksheets were checked against the uploaded copies. A fresh end-to-end run of each full combined script is still unverified.
