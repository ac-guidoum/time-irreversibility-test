# time-irreversibility-test

R code for the paper "Testing for time irreversibility in fractional time series with drift: The moment approach applied to river flows and global temperature".

The code tests whether the rises and the falls of a time series are symmetric once its linear trend is removed. The model is a fractional Brownian motion with drift.

## Files

| File | Content |
|---|---|
| `loadpackages.R` | Packages, parallel computing and theme of the figures |
| `main_functions.R` | Functions: simulation of the model, estimators of H, symmetry test and its bootstrap version, A-DFA, visibility graphs |
| `simulations.R` | Section IV: Tables I, II, III and Figure 1 |
| `robustness.R` | Section IV: Tables IV, V and Figures 2, 3 |
| `application_1.R` | Section V A, Nile river: Table VI and Figure 4 |
| `application_2.R` | Section V B, Colorado River: Tables VII, VIII, IX and Figure 5 |
| `application_3.R` | Section V C, global temperature: Tables X, XI, XII, XIII and Figure 6 |

`loadpackages.R` and `main_functions.R` are called by the other scripts.

## Running the code

Run the scripts from this folder. `robustness.R` uses the results of `simulations.R`, so `simulations.R` comes first. The applications can be run in any order.

```
Rscript simulations.R
Rscript robustness.R
Rscript application_1.R
Rscript application_2.R
Rscript application_3.R
```

The figures are saved in `../Figures/`. Tables I, II, III, VI and XI are saved in LaTeX in `../Tables/`, and the numbers of the other tables are printed in the console.

The simulations of Section IV are already stored in `results/`, so the first two scripts take less than one minute. To run these simulations again, delete the files `sim*.rds`: this takes about 4 minutes for `simulations.R` and 30 minutes for `robustness.R` on 11 cores. Each application takes about one minute. The random seeds are fixed, and the results do not depend on the number of cores.

## Data

- Nile: data set `Nile` of R, and data set `NileMin` of the package `longmemo`.
- Colorado River at Lees Ferry: annual natural flows, water years 1906 to 2020, in million acre-feet. They are the sums of the monthly values of the Bureau of Reclamation (file of 15 December 2022, https://www.usbr.gov/lc/region/g4000/NaturalFlow/current.html).
- Global temperature: HadCRUT5 monthly series, version 5.2.0.0, Met Office Hadley Centre (https://www.metoffice.gov.uk/hadobs/hadcrut5/).

## Versions

R 4.6.2, ggplot2 4.0.5, patchwork 1.3.2, future 1.83.0, future.apply 1.21.0, data.table 1.18.6.1, scales 1.4.0, longmemo 1.1.4.
