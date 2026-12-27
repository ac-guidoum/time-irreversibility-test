## Global temperature, Section 5.1: Tables 8, 9, 10, 11 and Figures 6, 7.
## HadCRUT5 monthly anomalies, version 5.2.0.0 (deg C, relative to 1961-1990):
## https://www.metoffice.gov.uk/hadobs/hadcrut5/
## The model is fitted to the anomalies on each segment of the trend.

source("loadpackages.R")
source("main_functions.R")

if (!requireNamespace("longmemo", quietly = TRUE))
  stop("Package 'longmemo' is required: install.packages(\"longmemo\")")

f <- file.path("data", "HadCRUT.5.2.0.0.analysis.summary_series.global.monthly.csv")
if (!file.exists(f)) stop("Data file not found: ", f)
hc <- fread(f)
setnames(hc, 1:2, c("time", "anomaly"))
hc[, year := as.numeric(substr(time, 1, 4))]
hc[, t := as.numeric(substr(time, 1, 4)) + (as.numeric(substr(time, 6, 7)) - 0.5) / 12]

## order of the one-sided moments (test and naive exponents)
P      <- 1.5
## lags k = 1, ..., 10 months
K      <- 10
## bootstrap replications for the A-DFA p-value
B_BOOT <- 999
## minimal segment length (years) and maximal number of change points
MINSEG <- 15
MMAX   <- 4

## change points of the trend (annual means, complete years only)
ann <- hc[year <= 2025, .(y = mean(anomaly)), by = year]
yr_a <- ann$year
y_a <- ann$y
rss_breaks <- function(b) {
  X <- cbind(1, yr_a)
  for (tb in b) X <- cbind(X, pmax(yr_a - tb, 0))
  sum(lm.fit(X, y_a)$residuals^2)
}
f_brk <- file.path(path_res, "application_1_breaks.rds")
if (file.exists(f_brk)) {
  brk <- readRDS(f_brk)
} else {
  cand <- (min(yr_a) + MINSEG):(max(yr_a) - MINSEG)
  brk <- list(list(m = 0, b = integer(0), rss = rss_breaks(integer(0))))
  for (m in seq_len(MMAX)) {
    cmb <- combn(cand, m)
    keep <- apply(cmb, 2, function(b) all(diff(c(min(yr_a), b, max(yr_a))) >= MINSEG))
    cmb <- cmb[, keep, drop = FALSE]
    r <- future.apply::future_sapply(seq_len(ncol(cmb)), function(i) rss_breaks(cmb[, i]),
                                     future.globals = c("rss_breaks", "cmb", "yr_a", "y_a"))
    brk[[m + 1]] <- list(m = m, b = cmb[, which.min(r)], rss = min(r))
  }
  saveRDS(brk, f_brk)
}
n_a <- length(y_a)
bic <- vapply(brk, function(z) n_a * log(z$rss / n_a) + (2 + 2 * z$m) * log(n_a), numeric(1))
print(data.table(m = 0:MMAX, breaks = vapply(brk, function(z) paste(z$b, collapse = " "), ""), BIC = round(bic, 1)))
## Table 8: residual standard deviation and BIC, difference with the smallest BIC
print(data.table(m = 0:MMAX, resid_sd = round(vapply(brk, function(z) sqrt(z$rss / n_a), numeric(1)), 4),
                 BIC = round(bic, 1), diff = round(bic - min(bic), 1)))
BREAKS <- brk[[which.min(bic)]]$b
lims <- c(min(hc$year), BREAKS, max(hc$year) + 1)
PERIODS <- lapply(seq_len(length(lims) - 1), function(i) c(lims[i], lims[i + 1] - 1))
fit_a <- lm.fit(cbind(1, yr_a, sapply(BREAKS, function(tb) pmax(yr_a - tb, 0))), y_a)
ann[, trend := y_a - fit_a$residuals]

## Whittle estimate of H for the monthly anomalies around the piecewise trend
## (stationary long-memory model discussed at the end of the section)
X_t <- cbind(1, hc$t, sapply(BREAKS, function(tb) pmax(hc$t - tb, 0)))
fit_m <- lm.fit(X_t, hc$anomaly)
cat("slopes of the piecewise trend (deg C per decade):", round(10 * cumsum(fit_m$coefficients[-1]), 3), "\n")
cat("Whittle estimate (se), detrended anomalies:",
    round(longmemo::WhittleEst(fit_m$residuals)$coef[1, 1:2], 3), "\n")

analyse_period <- function(per, seed) {
  X <- hc[year >= per[1] & year <= per[2], anomaly]
  n <- length(X) - 1
  tst <- symmetry_test(X, p = P, K = K)
  H <- unname(tst["H_centred"]); g <- exp(unname(tst["log_gamma"]))
  beta <- (X[n + 1] - X[1]) / n
  pred_minus <- H + naive_bias(H, beta / g, K, "minus", p = P)
  pred_plus  <- H + naive_bias(H, beta / g, K, "plus",  p = P)
  dH <- adfa_dH(X)
  boot <- future.apply::future_sapply(seq_len(B_BOOT), function(b)
    adfa_dH(fbm_drift(n, H, beta = beta, gamma = g)), future.seed = seed,
    future.globals = c("adfa_dH", "fbm_drift", "fgn_dh", "ols_slope", "n", "H", "beta", "g"))
  data.table(period = sprintf("%d--%d", per[1], per[2]), n = n + 1,
             beta_decade = 120 * beta, H = H, gamma = g,
             naive_falls = unname(tst["H_naive_minus"]), pred_falls = pred_minus,
             naive_rises = unname(tst["H_naive_plus"]),  pred_rises = pred_plus,
             T_n = unname(tst["T"]), p_T = unname(tst["p_value"]),
             p_boot = boot_pvalue_par(diff(X), seed + 100L),
             ex_kurtosis = mean((diff(X) - beta)^4) / mean((diff(X) - beta)^2)^2 - 3,
             adfa = dH, p_adfa = mean(abs(boot) >= abs(dH), na.rm = TRUE))
}

res_temp <- rbindlist(lapply(seq_along(PERIODS), function(i) analyse_period(PERIODS[[i]], 3000L + i)))
print(res_temp[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
saveRDS(res_temp, file.path(path_res, "application_1_temperature.rds"))

## gap between the exponents of the rises and falls as the longest lag K
## increases (Table 10 and Figure 7): observed, predicted by the proposition
## "Drift-induced bias", and 95% intervals over M series simulated from the
## symmetric model with and without trend
KMAX <- 24
KS   <- 3:KMAX
M    <- 10000

## slopes of the log moments over k = 1, ..., K for every K, rises minus falls
gap_K <- function(X, center) {
  n <- length(X) - 1
  bh <- if (center) (X[n + 1] - X[1]) / n else 0
  l <- vapply(seq_len(KMAX), function(k) {
    d <- X[(k + 1):(n + 1)] - X[1:(n + 1 - k)] - k * bh
    a <- abs(d) * sqrt(abs(d))
    up <- d > 0
    log(sum(a[up]) / sum(a[!up])) / P
  }, numeric(1))
  lk <- log(seq_len(KMAX))
  vapply(KS, function(K) ols_slope(lk[1:K], l[1:K]), numeric(1))
}

gap_temp <- rbindlist(lapply(seq_len(nrow(res_temp)), function(i) {
  r <- res_temp[i]
  yr <- as.numeric(strsplit(r$period, "--")[[1]])
  X <- hc[year >= yr[1] & year <= yr[2], anomaly]
  n <- length(X) - 1
  b <- (X[n + 1] - X[1]) / n
  sims <- function(beta, center, seed) {
    force(beta)
    force(center)
    do.call(cbind, future.apply::future_lapply(1:40, function(j)
      replicate(M / 40, gap_K(fbm_drift(n, r$H, beta, r$gamma), center)),
      future.seed = seed,
      future.globals = c("gap_K", "ols_slope", "fbm_drift", "fgn_dh", "KMAX", "KS", "P", "M",
                         "n", "r", "beta", "center")))
  }
  S1 <- sims(b, FALSE, 3300L + i)
  S0 <- sims(0, FALSE, 3400L + i)
  SC <- sims(b, TRUE, 3500L + i)
  o <- gap_K(X, FALSE)
  oc <- gap_K(X, TRUE)
  q <- function(S) apply(S, 1, quantile, c(0.025, 0.975))
  data.table(period = r$period, K = KS, observed = o,
             predicted = vapply(KS, function(K) naive_bias(r$H, b / r$gamma, K, "plus") -
                                  naive_bias(r$H, b / r$gamma, K, "minus"), numeric(1)),
             lo = q(S1)[1, ], hi = q(S1)[2, ], lo0 = q(S0)[1, ], hi0 = q(S0)[2, ],
             p_no_trend = (1 + rowSums(abs(S0) >= abs(o))) / (M + 1),
             centered = oc, loc = q(SC)[1, ], hic = q(SC)[2, ],
             p_centered = (1 + rowSums(abs(SC) >= abs(oc))) / (M + 1))
}))
saveRDS(gap_temp, file.path(path_res, "application_1_gap.rds"))
print(gap_temp[K %in% c(10, 24), lapply(.SD, function(v) if (is.numeric(v)) round(v, 4) else v)])

## durations over which the model is reliable (Table 11): observed standard
## deviation and frequency of the rises, and 95% intervals over 10000
## series simulated from the model fitted on the last segment
DURATIONS <- c(1, 6, 12, 24, 30, 36, 60, 120)
change_stats <- function(X, lags) {
  n <- length(X) - 1
  v <- vapply(lags, function(k) {
    d <- X[(k + 1):(n + 1)] - X[1:(n + 1 - k)]
    c(sd(d), 100 * mean(d > 0))
  }, numeric(2))
  c(v[1, ], v[2, ])
}
r4 <- res_temp[length(PERIODS)]
X4 <- hc[year >= PERIODS[[length(PERIODS)]][1] & year <= PERIODS[[length(PERIODS)]][2], anomaly]
sim_rel <- future.apply::future_replicate(10000,
  change_stats(fbm_drift(length(X4) - 1, r4$H, beta = r4$beta_decade / 120, gamma = r4$gamma), DURATIONS),
  future.seed = 3200L)
int_rel <- apply(sim_rel, 1, quantile, c(0.025, 0.975))
i_sd <- seq_along(DURATIONS)
i_fr <- i_sd + length(DURATIONS)
validity <- data.table(k = DURATIONS, warming = r4$beta_decade / 120 * DURATIONS,
                       sd = change_stats(X4, DURATIONS)[i_sd],
                       sd_model = r4$gamma * DURATIONS^r4$H, sd_low = int_rel[1, i_sd], sd_high = int_rel[2, i_sd],
                       freq = change_stats(X4, DURATIONS)[i_fr], freq_low = int_rel[1, i_fr], freq_high = int_rel[2, i_fr])
validity[, inside := sd >= sd_low & sd <= sd_high]
validity[, freq_model := 100 * pnorm(warming / sd_model)]
print(validity, digits = 4)
saveRDS(validity, file.path(path_res, "application_1_validity.rds"))

## p-values corrected for the four segments (Holm)
print(res_temp[, .(period, T_n = p.adjust(p_T, "holm"), boot = p.adjust(p_boot, "holm"),
                   adfa = p.adjust(p_adfa, "holm"))])

## segment 1912-1939: effect of the limits, share of the centered rises
ends <- CJ(from = c(1908, 1910, 1912, 1914), to = c(1935, 1937, 1939, 1941, 1943))
ends[, p_value := mapply(function(a, b)
  unname(symmetry_test(hc[year >= a & year <= b, anomaly], p = P, K = K)["p_value"]), from, to)]
ends[, p_boot := mapply(function(a, b, s)
  boot_pvalue_par(diff(hc[year >= a & year <= b, anomaly]), s), from, to, 3200L + seq_len(.N))]
print(ends)
x2 <- hc[year >= 1912 & year <= 1939]
d2 <- diff(x2$anomaly); d2 <- d2 - mean(d2)
cat("share of centered rises:", mean(d2 > 0), " largest:", d2[which.max(abs(d2))],
    x2$time[which.max(abs(d2)) + 1], "\n")

## segment 1912-1939: effect of December 1929, the largest monthly change,
## replaced by the mean of the two neighboring months
i_dec <- which(x2$time == "1929-12")
x2_mod <- x2$anomaly
x2_mod[i_dec] <- mean(x2_mod[c(i_dec - 1, i_dec + 1)])
cat("without December 1929: p-value of T_n",
    round(unname(symmetry_test(x2_mod, p = P, K = K)["p_value"]), 3), " bootstrap version",
    round(boot_pvalue_par(diff(x2_mod), 3102L), 3), "\n")

## segment 1970-2026: effect of its end, because of a possible recent acceleration
for (to in c(2009, 2014)) {
  y <- diff(hc[year >= 1970 & year <= to, anomaly])
  cat("1970 to", to, ": bootstrap p-value", round(boot_pvalue_par(y, 3110L + to), 3), "\n")
}

## gap predicted with the least-squares slope instead of the centered estimator
for (i in c(2, 4)) {
  x <- hc[year >= PERIODS[[i]][1] & year <= PERIODS[[i]][2], anomaly]
  b <- unname(coef(lm(x ~ seq_along(x)))[2])
  gap <- vapply(c(10, KMAX), function(k) naive_bias(res_temp$H[i], b / res_temp$gamma[i], k, "plus") -
                  naive_bias(res_temp$H[i], b / res_temp$gamma[i], k, "minus"), numeric(1))
  cat(res_temp$period[i], ": least-squares slope per decade", round(120 * b, 3),
      " predicted gap for K = 10 and 24:", round(gap, 3), "\n")
}

## power of T_n for the four segments
power_temp <- CJ(i = seq_along(PERIODS), a = c(0, 0.05, 0.1))
power_temp[, rejection := future.apply::future_mapply(function(i, a) {
  n <- res_temp$n[i] - 1
  g <- seq(0.02, 0.6, by = 0.02)
  grid <- list(H = g, s2 = vapply(g, function(h) sigma2_B(1.5, h, N = n), numeric(1)))
  mean(replicate(2000, {
    s <- stats_path(c(0, cumsum(alt_increments(n, res_temp$H[i], a))), 1.5, 10)
    abs(T_stat(s["B"], s["H_centred"], s["log_gamma"], 1.5, grid)) > qnorm(0.975)
  }))
}, i, a, future.seed = 3100L)]
print(power_temp)
saveRDS(power_temp, file.path(path_res, "application_1_power.rds"))

## Table (LaTeX)
fm <- function(x, d = 2) sprintf(paste0("$%.", d, "f$"), x)
## three decimals for a p-value that would be rounded to the level 0.05
fm_p <- function(x) fm(x, if (round(x, 2) == 0.05) 3 else 2)
rows <- vapply(seq_len(nrow(res_temp)), function(i) {
  r <- res_temp[i]
  paste(c(r$period, r$n, fm(r$beta_decade), fm(r$H), fm(r$gamma),
          paste0(fm(r$naive_falls), " (", fm(r$pred_falls), ")"),
          paste0(fm(r$naive_rises), " (", fm(r$pred_rises), ")"),
          fm(r$T_n), fm_p(r$p_boot), fm_p(r$p_adfa)), collapse = " & ")
}, character(1))
writeLines(c(
  "\\begin{table}[!htbp]", "\\centering\\small",
  "\\caption{Global monthly temperature anomalies (HadCRUT5) modeled as fBm with drift, on the segments delimited by the change points of the trend estimated in Section~\\ref{sec:temperature}. $\\hat\\beta$: trend ($^\\circ$C per decade); $\\hat H$, $\\hat\\gamma$: centered estimators ($p=1.5$, $k=1,\\dots,10$ months); naive exponents of the falls and rises, with in parentheses the value $\\hat H+b_K^{\\mp}$ predicted by Proposition~\\ref{prop:bias} at the fitted parameters; symmetry test $T_n$ and $p$-value of its bootstrap version; bootstrap $p$-value of the A-DFA difference ($999$ replications).}\\label{tab:temperature}",
  "\\setlength{\\tabcolsep}{2.5pt}\\footnotesize",
  "\\begin{tabular}{lccccccccc}", "\\toprule",
  "Segment & $n$ & $\\hat\\beta$ & $\\hat H$ & $\\hat\\gamma$ & falls (pred.) & rises (pred.) & $T_n$ & $p$-value & $p_{\\mathrm{ADFA}}$\\\\",
  "\\midrule", paste0(rows, " \\\\"), "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  file.path(path_tab, "tab_temperature.tex"))

## Figure: (a) series and piecewise trend; (b) one-sided moments, last segment
last <- length(PERIODS)
per <- PERIODS[[last]]
X <- hc[year >= per[1] & year <= per[2], anomaly]
n <- length(X) - 1
r3 <- res_temp[last]
beta <- r3$beta_decade / 120
mom <- rbindlist(lapply(seq_len(K), function(k) {
  d <- X[(k + 1):(n + 1)] - X[1:(n + 1 - k)]
  dc <- d - k * beta
  data.table(k = k,
             obs = c(mean(pmax(d, 0)^P)^(1 / P), mean(pmax(-d, 0)^P)^(1 / P),
                     mean(pmax(dc, 0)^P)^(1 / P), mean(pmax(-dc, 0)^P)^(1 / P)),
             fit = c(r3$gamma * k^r3$H * pi_p(P, beta * k^(1 - r3$H) / r3$gamma)^(1 / P),
                     r3$gamma * k^r3$H * pi_p(P, -beta * k^(1 - r3$H) / r3$gamma)^(1 / P),
                     rep(r3$gamma * k^r3$H * pi_p(P, 0)^(1 / P), 2)),
             what = c("rises, uncentered", "falls, uncentered", "rises, centered", "falls, centered"))
}))
mom[, what := factor(what, levels = c("rises, uncentered", "falls, uncentered", "rises, centered", "falls, centered"))]
hc[, panel := "(a) Monthly anomalies (HadCRUT5)"]
mom[, panel := sprintf("(b) Segment %s, %d-%d", as.roman(last), per[1], per[2])]
## the segments delimited by the change points, shaded and numbered I, II, ...
zones <- data.table(xmin = vapply(PERIODS, `[`, numeric(1), 1),
                    xmax = vapply(PERIODS, `[`, numeric(1), 2) + 1)
zones[, zone := factor(as.character(as.roman(.I)), levels = as.character(as.roman(.I)))]
zones[, panel := hc$panel[1]]
fa <- ggplot(hc) +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone),
            alpha = ALPHA_ZONE, show.legend = FALSE) +
  geom_line(aes(t, anomaly), linewidth = 0.25, colour = "grey30") +
  geom_vline(xintercept = BREAKS, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_line(data = ann, aes(year + 0.5, trend), colour = "#b30000", linewidth = 1) +
  geom_text(data = zones, aes((xmin + xmax) / 2, 1.55, label = zone),
            fontface = "bold", size = 4) +
  facet_wrap(~panel) +
  zone_fill(c("blue", "orange", "green", "red")) +
  scale_x_continuous(breaks = c(lims[1], BREAKS, per[2]), minor_breaks = NULL, expand = c(0, 0)) +
  labs(x = "year", y = "anomaly (\u00b0C)")
fb <- ggplot(mom, aes(k, obs, colour = what, shape = what)) +
  geom_line(aes(y = fit, linetype = what), linewidth = 0.6) +
  geom_point(size = 1.9) +
  facet_wrap(~panel) +
  scale_x_log10(breaks = c(1, 2, 5, 10)) + scale_y_log10() +
  scale_colour_manual(values = c(COL_UP, COL_DOWN, COL_UP, COL_DOWN), name = NULL) +
  scale_shape_manual(values = c(17, 16, 2, 1), name = NULL) +
  scale_linetype_manual(values = c("solid", "solid", "dashed", "dashed"), name = NULL) +
  labs(x = "lag k (months, log scale)", y = "one-sided moment (log scale)")
ggsave(file.path(path_fig, "fig_temperature.pdf"),
       fa + fb + plot_layout(widths = c(1, 1), guides = "collect") &
         theme(legend.position = "top", legend.key.width = unit(0.9, "cm"),
               legend.text = element_text(size = 9.5, face = "bold.italic")),
       width = FIG_WIDTH, height = 3.8, device = cairo_pdf)

## Figure: gap between the exponents, four segments
lab <- c("1850--1911" = "(a) 1850-1911, weak trend", "1912--1939" = "(b) 1912-1939, warming",
         "1940--1969" = "(c) 1940-1969, weak trend", "1970--2026" = "(d) 1970-2026, warming")
gap_temp[, panel := factor(lab[period], levels = lab)]
bands <- rbind(gap_temp[, .(panel, K, ymin = lo0, ymax = hi0, model = "symmetric model without trend")],
               gap_temp[, .(panel, K, ymin = lo, ymax = hi, model = "symmetric model with trend")])
pts <- rbind(gap_temp[, .(panel, K, y = observed, what = "observed")],
             gap_temp[, .(panel, K, y = centered, what = "observed, trend removed")])
f_gap <- ggplot(gap_temp, aes(K)) +
  geom_ribbon(data = bands, aes(ymin = ymin, ymax = ymax, fill = model), alpha = ALPHA_ZONE) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(aes(y = predicted, linetype = "predicted from the trend"), colour = "#b30000", linewidth = 0.8) +
  geom_point(data = pts, aes(y = y, shape = what), size = 1.4) +
  facet_wrap(~panel, ncol = 2) +
  scale_fill_manual(values = unname(COL_ZONES[c("orange", "blue")]), name = NULL) +
  scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_linetype_manual(values = "solid", name = NULL) +
  scale_x_continuous(breaks = c(3, 6, 10, 12, 18, 24), minor_breaks = NULL) +
  labs(x = "longest lag K (months)", y = "exponent of rises minus exponent of falls") +
  guides(fill = guide_legend(order = 1, ncol = 1, theme = theme(legend.key.width = unit(0.4, "cm"),
                                                              legend.key.height = unit(0.28, "cm"))),
         shape = guide_legend(order = 2, ncol = 1), linetype = guide_legend(order = 3)) +
  theme(legend.box = "horizontal", legend.box.just = "center", legend.key.width = unit(0.55, "cm"),
        legend.key.height = unit(0.36, "cm"), legend.key.spacing.y = unit(0.08, "cm"),
        legend.spacing.x = unit(0.35, "cm"), legend.text = element_text(size = 9, face = "bold.italic"))
ggsave(file.path(path_fig, "fig_temperature_gap.pdf"), f_gap, width = FIG_WIDTH, height = 5, device = cairo_pdf)
