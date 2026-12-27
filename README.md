# time-irreversibility-test

R code for the paper "Spurious and genuine time irreversibility in fractional time series with drift: Applications to global temperature and river flows".

The code tests whether the rises and the falls of a time series are symmetric once its linear trend is removed. The model is a fractional Brownian motion with drift.

## Files

| File | Content |
|---|---|
| `loadpackages.R` | Packages, parallel computing and theme of the figures |
| `main_functions.R` | Functions: simulation of the model, estimators of H, symmetry test and its bootstrap version, A-DFA, visibility graphs |
| `figure_1.R` | Section 1: Figure 1 |
| `simulations.R` | Section 4: Tables 1, 2, 3 and Figure 2 |
| `robustness.R` | Section 4: Tables 4, 5, 6 and Figures 3, 4, 5 |
| `application_1.R` | Section 5.1, global temperature: Tables 7, 8, 9, 10 and Figures 6, 7 |
| `application_2.R` | Section 5.2, Nile River: Table 11 and Figure 8 |
| `application_3.R` | Section 5.3, Gila River: Tables 12 to 15 and Figure 9 |

`loadpackages.R` and `main_functions.R` are called by the other scripts. Table 16 (Section 5.4) has no script of its own: it summarizes the results of the three applications.

## Running the code

Run the scripts from this folder. `robustness.R` uses the results of `simulations.R`, so `simulations.R` comes first. The applications can be run in any order.

```
Rscript figure_1.R
Rscript simulations.R
Rscript robustness.R
Rscript application_1.R
Rscript application_2.R
Rscript application_3.R
```

The figures are saved in `../Figures/`. Tables 1, 2, 3, 8 and 11 are saved in LaTeX in `../Tables/`, and the numbers of the other tables are printed in the console.

The simulations of Section 4 are already stored in `results/`, so `simulations.R` and `robustness.R` take less than one minute. To run these simulations again, delete the files `sim*.rds`: this takes about 6 minutes for `simulations.R` and up to 105 minutes for `robustness.R` on 11 cores. Each application takes one to two minutes. The random seeds are fixed, and the results do not depend on the number of cores.

## Testing your own series

`X` is a regular series without missing values, for example `X <- c(0, cumsum(Nile - mean(Nile)))` for the storage balance of the Nile at Aswan.

```
source("loadpackages.R")
source("main_functions.R")
symmetry_test(X)[c("H_centred", "T")]
boot_pvalue(diff(X), B = 999)
```

The first result gives the estimate of H and the statistic T_n, and the second one the p-value of the bootstrap version, which is the one used in the paper. If the level or the slope of the trend changes strongly, split the series first.

## Data

- Global temperature: HadCRUT5 monthly series, version 5.2.0.0, Met Office Hadley Centre (https://www.metoffice.gov.uk/hadobs/hadcrut5/).
- Nile: data set `Nile` of R, and data set `NileMin` of the package `longmemo`.
- Gila River near Gila, New Mexico: mean daily discharge in cubic feet per second, USGS station 09430500, downloaded on 26 December 2026 (https://waterdata.usgs.gov/monitoring-location/09430500/).

## Versions

R 4.6.2, ggplot2 4.0.5, patchwork 1.3.2, future 1.83.0, future.apply 1.21.0, data.table 1.18.6.1, scales 1.4.0, longmemo 1.1.4.
