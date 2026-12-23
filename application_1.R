## Nile river, Section V A: Table VI and Figure 4.
## Annual flows at Aswan, 1871-1970 (n = 100, data set Nile of R), and annual
## minima at Roda, 622-1284 (n = 663, data set NileMin of longmemo).
## The model is fitted to the storage balance X_t = sum_{j <= t} (y_j - mean(y)).

source("loadpackages.R")
source("main_functions.R")

if (!requireNamespace("longmemo", quietly = TRUE))
  stop("Package 'longmemo' is required: install.packages(\"longmemo\")")
data("NileMin", package = "longmemo")

## order of the deficit / surplus moments
P_MOM    <- 1.5
## horizons t (years)
HORIZONS <- 1:40
## lags of the centered estimator of H
K        <- 10
## bootstrap replications
B_BOOT   <- 1999

## centered surplus / deficit moments over overlapping windows
one_sided_profile <- function(y, horizons = HORIZONS, p = P_MOM) {
  X <- c(0, cumsum(y - mean(y))); n <- length(y)
  rbindlist(lapply(horizons, function(t) {
    d <- X[(t + 1):(n + 1)] - X[1:(n + 1 - t)]
    data.table(t = t,
               surplus = mean(pmax(d, 0)^p)^(1 / p),
               deficit = mean(pmax(-d, 0)^p)^(1 / p))
  }))
}

## scaling exponents of the surplus and deficit moments
one_sided_slopes <- function(y, horizons = HORIZONS, p = P_MOM) {
  pr <- one_sided_profile(y, horizons, p)
  c(H_surplus = ols_slope(log(pr$t), log(pr$surplus)),
    H_deficit = ols_slope(log(pr$t), log(pr$deficit)))
}

analyse_nile <- function(y, label, seed, adfa = TRUE) {
  n <- length(y)
  X <- c(0, cumsum(y))
  wh <- longmemo::WhittleEst(y)
  H_wh <- unname(wh$coef[1, 1])
  tst <- symmetry_test(X, p = 1.5, K = K)
  sl <- one_sided_slopes(y)
  D_obs <- unname(sl["H_deficit"] - sl["H_surplus"])

  ## parametric bootstrap under the fitted symmetric model (fGn, H = Whittle)
  D_boot <- future.apply::future_sapply(seq_len(B_BOOT), function(b) {
    s <- one_sided_slopes(fgn_dh(n, H_wh))
    unname(s["H_deficit"] - s["H_surplus"])
  }, future.seed = seed,
  future.globals = c("one_sided_slopes", "one_sided_profile", "fgn_dh", "ols_slope",
                     "HORIZONS", "P_MOM", "n", "H_wh"),
  future.packages = "data.table")
  ## when a one-sided moment is zero at some horizon the gap is infinite
  cat(label, ": replications with an infinite gap:", sum(!is.finite(D_boot)), "\n")
  p_D <- mean(!is.finite(D_boot) | abs(D_boot) >= abs(D_obs))

  out <- c(n = n, H_whittle = H_wh, se_whittle = unname(wh$coef[1, 2]),
           H_centred = unname(tst["H_centred"]), sl, D = D_obs, p_D = p_D,
           T_n = unname(tst["T"]), p_T = unname(tst["p_value"]),
           p_boot = boot_pvalue_par(y, seed + 2L))
  if (adfa) {
    dH <- adfa_dH(X)
    boot <- future.apply::future_sapply(seq_len(B_BOOT), function(b)
      adfa_dH(fbm_drift(n, H_wh)), future.seed = seed + 1L,
      future.globals = c("adfa_dH", "fbm_drift", "fgn_dh", "ols_slope", "n", "H_wh"))
    out <- c(out, adfa_dH = dH, p_adfa = mean(abs(boot) >= abs(dH)))
  }
  data.table(series = label, t(out))
}

res_flows  <- analyse_nile(as.numeric(datasets::Nile), "Flows, Aswan 1871--1970", 2027L, adfa = FALSE)
res_minima <- analyse_nile(as.numeric(NileMin), "Minima, Roda 622--1284", 2028L, adfa = TRUE)
res_nile <- rbind(res_flows, res_minima, fill = TRUE)
print(res_nile[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
saveRDS(res_nile, file.path(path_res, "application_1_nile.rds"))

## flows at Aswan after removing the level shift of 1898 (Cobb, 1978)
y_f <- as.numeric(datasets::Nile)
before <- 1871:1970 <= 1898
z_f <- y_f - ifelse(before, mean(y_f[before]), mean(y_f[!before]))
res_shift <- analyse_nile(z_f, "Flows, shift of 1898 removed", 2038L, adfa = FALSE)
print(res_shift[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
saveRDS(res_shift, file.path(path_res, "application_1_shift.rds"))

## storage needed for a constant release equal to the mean flow (Hurst):
## range of the balance X_t, in years of mean flow
storage_range <- function(y) diff(range(c(0, cumsum(y - mean(y)))))
storage <- c(raw = storage_range(y_f), corrected = storage_range(z_f)) / mean(y_f)
cat("storage in years of mean flow\n"); print(round(storage, 2))

## the same correction applied to series without any level shift: the
## date is estimated by least squares, at least 10 years from both ends
fit_shift <- function(y, m = 10) {
  n <- length(y); s <- cumsum(y)[m:(n - m)]; k <- m:(n - m)
  b <- k[which.max(s^2 / k + (sum(y) - s)^2 / (n - k))]
  g <- seq_len(n) <= b
  list(date = b, z = y - ifelse(g, mean(y[g]), mean(y[!g])))
}
cat("estimated date:", 1870 + fit_shift(y_f)$date, "\n")
H_f <- res_flows$H_whittle
sim_shift <- future.apply::future_replicate(5000, {
  y <- fgn_dh(100, H_f)
  z <- fit_shift(y)$z
  c(H_raw = unname(stats_path(c(0, cumsum(y)), 1.5, 10)["H_centred"]),
    H_cor = unname(stats_path(c(0, cumsum(z)), 1.5, 10)["H_centred"]),
    ratio = storage_range(z) / storage_range(y))
}, future.seed = 2041L)
saveRDS(sim_shift, file.path(path_res, "application_1_simshift.rds"))
cat("mean over the simulated series\n"); print(round(rowMeans(sim_shift), 3))
cat("P(H_cor <= observed), P(drop >= observed), P(ratio <= observed)\n")
print(c(mean(sim_shift["H_cor", ] <= res_shift$H_centred),
        mean(sim_shift["H_raw", ] - sim_shift["H_cor", ] >= res_flows$H_centred - res_shift$H_centred),
        mean(sim_shift["ratio", ] <= storage[2] / storage[1])))

## power of T_n for series as short as the two Nile records
power_nile <- CJ(n = c(100, 663), H = c(0.6, 0.82), a = c(0, 0.05, 0.1, 0.2))
power_nile[, rejection := future.apply::future_mapply(function(n, H, a) {
  g <- seq(0.02, 0.95, by = 0.02)
  grid <- list(H = g, s2 = vapply(g, function(h) sigma2_B(1.5, h, N = n), numeric(1)))
  mean(replicate(2000, {
    s <- stats_path(c(0, cumsum(alt_increments(n, H, a))), 1.5, 10)
    abs(T_stat(s["B"], s["H_centred"], s["log_gamma"], 1.5, grid)) > qnorm(0.975)
  }))
}, n, H, a, future.seed = 2042L)]
power_nile[, skewness := (6 * a + 8 * a^3) / (1 + 2 * a^2)^1.5]
print(power_nile)
saveRDS(power_nile, file.path(path_res, "application_1_power.rds"))

## Table (LaTeX)
fmt <- function(x, d = 2) ifelse(is.na(x), "--", sprintf(paste0("$%.", d, "f$"), x))
row <- function(r) paste(c(r$series, r$n,
                           paste0(fmt(r$H_whittle), " (", fmt(r$se_whittle), ")"),
                           fmt(r$H_centred), fmt(r$H_surplus), fmt(r$H_deficit),
                           fmt(r$p_D), fmt(r$T_n), fmt(r$p_T), fmt(r$p_boot),
                           if ("p_adfa" %in% names(r)) fmt(r$p_adfa) else "--"),
                         collapse = " & ")
writeLines(c(
  "\\begin{table}[!htbp]", "\\centering\\small",
  "\\caption{Nile river. $\\hat H_{\\mathrm W}$: Whittle estimate (standard error); $\\hat H$: centred estimator ($p=1.5$, $K=10$); $\\hat H^{+}$, $\\hat H^{-}$: log--log slopes of the surplus and deficit moments $(\\E(((X_{s+t}-X_s)^{\\pm})^{3/2}))^{2/3}$ over $t=1,\\dots,40$; $p_{D}$: bootstrap $p$-value of $\\hat H^{-}-\\hat H^{+}$ under the fitted symmetric model ($1999$ replications); $T_n$ ($p=1.5$, $k=1$) and its $p$-value; $p_{\\mathrm{boot}}$: $p$-value of the bootstrap version; $p_{\\mathrm{ADFA}}$: bootstrap $p$-value of the A-DFA difference.}\\label{tab:nile}",
  "\\setlength{\\tabcolsep}{2.5pt}\\footnotesize",
  "\\begin{tabular}{lcccccccccc}", "\\toprule",
  "Series & $n$ & $\\hat H_{\\mathrm W}$ & $\\hat H$ & $\\hat H^{+}$ & $\\hat H^{-}$ & $p_D$ & $T_n$ & $p$-value & $p_{\\mathrm{boot}}$ & $p_{\\mathrm{ADFA}}$\\\\",
  "\\midrule",
  paste0(row(res_nile[1]), " \\\\"), paste0(row(res_shift), " \\\\"), paste0(row(res_nile[2]), " \\\\"),
  "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  file.path(path_tab, "tab_nile.tex"))

## Figure: the flows, the storage balance and the one-sided moments
## the data set Nile is in 10^8 m^3, that is, 0.1 km^3
KM3 <- 0.1
years <- 1871:1970
## same years on the horizontal axes of panels (a) and (b)
YEARS_AXIS <- c(1871, 1898, 1920, 1945, 1970)
COL_COR <- "#7570b3"
flows <- data.table(year = years, flow = KM3 * y_f, level = KM3 * (y_f - z_f),
                    panel = "(a) Annual flows at Aswan")
## the periods before and after the shift, shaded and numbered as in Figure 6
zones <- data.table(xmin = c(1871, 1898.5), xmax = c(1898.5, 1970), zone = c("I", "II"),
                    panel = flows$panel[1])
p_a <- ggplot(flows, aes(year, flow)) +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone),
            alpha = ALPHA_ZONE, inherit.aes = FALSE, show.legend = FALSE) +
  geom_line(colour = "grey30", linewidth = 0.45) +
  geom_vline(xintercept = 1898.5, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_line(aes(y = level, group = year > 1898), colour = "#b30000", linewidth = 1) +
  geom_text(data = zones, aes((xmin + xmax) / 2, 146, label = zone), inherit.aes = FALSE,
            fontface = "bold", size = 4) +
  facet_wrap(~panel) +
  zone_fill(c("blue", "orange")) +
  scale_x_continuous(breaks = YEARS_AXIS, minor_breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(limits = c(43, 150)) +
  labs(x = "year", y = expression(bold(paste("flow (", km^3, ")"))))

bal <- rbind(
  data.table(year = 1870:1970, X = c(0, cumsum(y_f - mean(y_f))) / mean(y_f), type = "observed"),
  data.table(year = 1870:1970, X = c(0, cumsum(z_f)) / mean(y_f), type = "shift removed"))
bal[, panel := "(b) Storage balance at Aswan"]
p_b <- ggplot(bal, aes(year, X, colour = type, linetype = type)) +
  geom_vline(xintercept = 1898.5, linetype = "dashed", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~panel) +
  scale_colour_manual(values = c("observed" = "black", "shift removed" = COL_COR), name = NULL) +
  scale_linetype_manual(values = c("observed" = "solid", "shift removed" = "longdash"), name = NULL) +
  scale_x_continuous(breaks = YEARS_AXIS, minor_breaks = NULL, expand = c(0, 0)) +
  labs(x = "year", y = "balance (years of flow)") +
  theme(plot.margin = margin(5.5, 16, 5.5, 5.5))

prof <- rbind(
  data.table(series = "(c) Moments, flows at Aswan", one_sided_profile(KM3 * y_f)),
  data.table(series = "(d) Moments, minima at Roda", one_sided_profile(as.numeric(NileMin))))
prof <- melt(prof, id.vars = c("series", "t"), variable.name = "side", value.name = "moment")
p_cd <- ggplot(prof, aes(t, moment, colour = side, shape = side, linetype = side)) +
  geom_point(size = 1.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6) +
  facet_wrap(~series, scales = "free_y") +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 40)) + scale_y_log10() +
  scale_colour_manual(values = c(surplus = COL_UP, deficit = COL_DOWN), name = NULL) +
  scale_shape_manual(values = c(surplus = 17, deficit = 16), name = NULL) +
  scale_linetype_manual(values = c(surplus = "dashed", deficit = "solid"), name = NULL) +
  labs(x = "horizon t (years, log scale)", y = "one-sided moment")
fig <- (p_a | p_b) / p_cd
ggsave(file.path(path_fig, "fig_nile.pdf"), fig, width = FIG_WIDTH, height = 5.4, device = cairo_pdf)
