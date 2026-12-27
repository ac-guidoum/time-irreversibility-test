## Simulations of Section 4.
##   A. Variance of sqrt(N) B_{n,1}(p): Table 1 and Fig. 2(d)-(g)
##   B. Bias of the naive one-sided exponents: Fig. 2(a)-(c)
##   C. Size and power of the symmetry test: Table 3
##   D. Estimation of H with a drift: Table 2
## The results are stored in results/; RERUN <- TRUE computes them again.

source("loadpackages.R")
source("main_functions.R")

RERUN  <- FALSE
SEED   <- 20261221L
## drift (gamma = 1)
BETA   <- 0.5
## order p of the one-sided moments
P_TEST <- 1.5
## lags k = 1, ..., K in the log-log regressions
K_REG  <- 10

## objects exported to the parallel workers (all functions of main_functions.R)
GLOB <- c(as.character(lsf.str(envir = globalenv())), "BETA", "P_TEST", "K_REG")

## generic parallel Monte Carlo driver: one future per design point,
## reproducible parallel RNG streams (L'Ecuyer-CMRG) through future.seed
run_design <- function(design, fun, file, seed = SEED) {
  force(fun)
  force(seed)
  f <- file.path(path_res, file)
  if (!RERUN && file.exists(f)) return(readRDS(f))
  t0 <- Sys.time()
  res <- future.apply::future_lapply(seq_len(nrow(design)), function(i) fun(design[i, ]),
                                     future.seed = seed, future.scheduling = 2,
                                     future.globals = c(GLOB, "design", "fun"))
  saveRDS(list(design = design, res = res), f)
  cat(sprintf("%s: %d design points in %.1f s\n", file, nrow(design),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  list(design = design, res = res)
}

## A. Variance of sqrt(N) B_{n,1}(p)
desA <- expand.grid(p = c(0.5, 1.5), H = c(0.3, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9),
                    n = c(1024, 4096, 16384), M = 2000)
sim_var <- function(d) {
  vapply(seq_len(d$M), function(m) {
    X <- fbm_drift(d$n, d$H, beta = BETA)
    dc <- diff(X) - (X[d$n + 1] - X[1]) / d$n
    sqrt(length(dc)) * mean(g_p(dc, d$p))
  }, numeric(1))
}
simA <- run_design(desA, sim_var, "simA_variance.rds")
## order p = 2.5 (zone III of Fig. 4)
desA2 <- expand.grid(p = 2.5, H = unique(desA$H), n = unique(desA$n), M = 2000)
simA2 <- run_design(desA2, sim_var, "simA2_variance.rds", seed = SEED + 1L)

## anti-persistent increments, H = 0.2
desA3 <- expand.grid(p = c(0.5, 1.5, 2.5), H = 0.2, n = unique(desA$n), M = 2000)
simA3 <- run_design(desA3, sim_var, "simA3_variance.rds", seed = SEED + 2L)

tabA <- data.table(rbind(desA, desA2, desA3))
tabA[, var_mc := vapply(c(simA$res, simA2$res, simA3$res), var, numeric(1))]
pv <- tabA$p; Hv <- tabA$H; nv <- tabA$n
tabA[, s2_N := unlist(future_lapply(seq_len(.N), function(i) sigma2_B(pv[i], Hv[i], N = nv[i]),
                                    future.seed = TRUE, future.globals = c(GLOB, "pv", "Hv", "nv")))]
tabA[, s2_inf := unlist(future_lapply(seq_len(.N), function(i) sigma2_B(pv[i], Hv[i]),
                                      future.seed = TRUE, future.globals = c(GLOB, "pv", "Hv")))]
tabA[, ratio := var_mc / s2_N]

## B. Bias of the naive one-sided slope (p = 1.5)
desB <- expand.grid(bg = c(0.25, 0.5, 1), H = seq(0.2, 0.9, by = 0.1), n = 4096, M = 200)
simB <- run_design(desB, function(d) {
  t(vapply(seq_len(d$M), function(m) {
    st <- stats_path(fbm_drift(d$n, d$H, beta = d$bg), p = P_TEST, K = K_REG)
    st[c("H_naive_minus", "H_naive_plus")]
  }, numeric(2)))
}, "simB_bias.rds")

## C-D. Symmetry test and estimation of H
desC <- rbind(
  expand.grid(H = c(0.3, 0.5, 0.6, 0.7, 0.75, 0.8), n = c(1024, 4096), a = 0, M = 2000),
  expand.grid(H = c(0.6, 0.75), n = 4096, a = c(0.01, 0.02, 0.03, 0.05, 0.1, 0.2), M = 1000)
)
simC <- run_design(desC, function(d) {
  t(vapply(seq_len(d$M), function(m) {
    inc <- if (d$a == 0) fgn_dh(d$n, d$H) else alt_increments(d$n, d$H, d$a)
    X <- fbm_drift(d$n, d$H, beta = BETA, increments = inc)
    c(stats_path(X, P_TEST, K_REG), dH_adfa = adfa_dH(X))
  }, numeric(7)))
}, "simC_test.rds")
## anti-persistent increments, H = 0.2
desC2 <- expand.grid(H = 0.2, n = c(1024, 4096), a = 0, M = 2000)
simC2 <- run_design(desC2, function(d) {
  t(vapply(seq_len(d$M), function(m) {
    X <- fbm_drift(d$n, d$H, beta = BETA)
    c(stats_path(X, P_TEST, K_REG), dH_adfa = adfa_dH(X))
  }, numeric(7)))
}, "simC2_test.rds", seed = SEED + 3L)
desC <- rbind(desC, desC2)
simC <- list(design = desC, res = c(simC$res, simC2$res))

grids <- lapply(c(1024, 4096), function(n) sigma2_grid(P_TEST, N = n))
names(grids) <- c("1024", "4096")
Tn_of <- function(r, n) T_stat(r[, "B"], r[, "H_centred"], r[, "log_gamma"], P_TEST, grids[[as.character(n)]])

resC <- data.table(desC)
resC[, size_or_power_T := vapply(seq_len(.N), function(i)
  mean(abs(Tn_of(simC$res[[i]], n[i])) > qnorm(0.975)), numeric(1))]
## power of T_n for the design points of Table 3 that are not in desC
desP <- expand.grid(H = c(0.3, 0.5, 0.6, 0.7, 0.75, 0.8), n = c(1024, 4096),
                    a = c(0.01, 0.02, 0.03, 0.05), M = 1000)
desP <- desP[!(desP$n == 4096 & desP$H %in% c(0.6, 0.75)), ]
simP <- run_design(desP, function(d) {
  t(vapply(seq_len(d$M), function(m) {
    X <- fbm_drift(d$n, d$H, beta = BETA, increments = alt_increments(d$n, d$H, d$a))
    stats_path(X, P_TEST, K_REG)
  }, numeric(6)))
}, "simP_power.rds")
## anti-persistent increments, H = 0.2
desP2 <- expand.grid(H = 0.2, n = c(1024, 4096), a = c(0.01, 0.02, 0.03, 0.05), M = 1000)
simP2 <- run_design(desP2, function(d) {
  t(vapply(seq_len(d$M), function(m) {
    X <- fbm_drift(d$n, d$H, beta = BETA, increments = alt_increments(d$n, d$H, d$a))
    stats_path(X, P_TEST, K_REG)
  }, numeric(6)))
}, "simP2_power.rds", seed = SEED + 4L)
desP <- rbind(desP, desP2)
simP <- list(design = desP, res = c(simP$res, simP2$res))
resP <- data.table(desP)
resP[, size_or_power_T := vapply(seq_len(.N), function(i)
  mean(abs(Tn_of(simP$res[[i]], n[i])) > qnorm(0.975)), numeric(1))]
resT <- rbind(resC[, .(H, n, a, size_or_power_T)], resP[, .(H, n, a, size_or_power_T)])

## A-DFA with oracle Monte Carlo thresholds from the null runs (same H and n)
thr <- resC[, .(H, n, a, idx = .I)][a == 0]
thr[, c("lo", "hi") := as.list(quantile(simC$res[[idx]][, "dH_adfa"], c(0.025, 0.975), na.rm = TRUE)), by = idx]
resC[, power_adfa := vapply(seq_len(.N), function(i) {
  th <- thr[H == resC$H[i] & n == resC$n[i]]
  x <- simC$res[[i]][, "dH_adfa"]
  mean(x < th$lo | x > th$hi, na.rm = TRUE)
}, numeric(1))]

## Tables (LaTeX) and figures (ggplot2)
f2 <- function(x, d = 2) ifelse(is.finite(x), sprintf(paste0("$%.", d, "f$"), x), "$\\infty$")

## Table 1: simulated variances and their limit
rows <- sapply(c(0.2, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9), function(h) {
  cells <- unlist(lapply(c(0.5, 1.5, 2.5), function(pp) {
    s <- tabA[p == pp & H == h][order(n)]
    c(f2(s$var_mc, 3), f2(s$s2_inf[1], 3))
  }))
  paste0("$", sprintf("%.2f", h), "$ & ", paste(cells, collapse = " & "), " \\\\")
})
writeLines(c(
  "\\begin{table}[!htbp]", "\\centering\\small",
  "\\caption{Variance of $\\sqrt N\\,B_{n,1}(p)$: values estimated from $M=2000$ simulated paths of length $n$, and theoretical limit $\\sigma_B^2$ of Theorem~\\ref{thm:main}, Eq.~\\eqref{eq:main}. For $H<\\frac56$, the simulated values should approach $\\sigma_B^2$ as $n$ increases; for $H>\\frac56$, the limit is infinite. Parameters: $\\beta=0.5$, $\\gamma=1$.}\\label{tab:variance}",
  "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{c|cccc|cccc|cccc}", "\\toprule",
  " & \\multicolumn{4}{c|}{$p=0.5$} & \\multicolumn{4}{c|}{$p=1.5$} & \\multicolumn{4}{c}{$p=2.5$}\\\\",
  " & \\multicolumn{3}{c}{Simulated variance} & Limit & \\multicolumn{3}{c}{Simulated variance} & Limit & \\multicolumn{3}{c}{Simulated variance} & Limit\\\\",
  "$H$ & $n=1024$ & $n=4096$ & $n=16384$ & $\\sigma_B^2$ & $n=1024$ & $n=4096$ & $n=16384$ & $\\sigma_B^2$ & $n=1024$ & $n=4096$ & $n=16384$ & $\\sigma_B^2$\\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  file.path(path_tab, "tab_variance.tex"))

## Table 3: rejection rate of T_n under symmetry (a = 0) and asymmetry (a > 0)
rows <- sapply(c(0.2, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8), function(h) {
  cells <- unlist(lapply(c(1024, 4096), function(nn)
    resT[H == h & n == nn & a %in% c(0, 0.01, 0.02, 0.03, 0.05)][order(a)]$size_or_power_T * 100))
  paste0("$", sprintf("%.2f", h), "$ & ", paste(f2(cells, rep(c(2, 1, 1, 1, 1), 2)), collapse = " & "), " \\\\")
})
writeLines(c(
  "\\begin{table*}[!t]", "\\centering\\small",
  "\\caption{Rejection rate (\\%) of the symmetry test, $|T_n|>1.96$, at the nominal level $5\\%$ ($p=1.5$, $k=1$, $\\beta=0.5$, $\\gamma=1$). Column $a=0$: the fluctuations are symmetric, and the rate should be close to $5\\%$. Columns $a>0$: the fluctuations are asymmetric [Eq.~\\eqref{eq:alt}], and the rate should be as high as possible. The rates are based on $2000$ paths for $a=0$ and $1000$ paths for $a>0$.}\\label{tab:test}",
  "\\begin{tabular}{ccccccccccc}", "\\toprule",
  " & \\multicolumn{5}{c}{$n=1024$} & \\multicolumn{5}{c}{$n=4096$}\\\\",
  "$H$ & $a=0$ & $0.01$ & $0.02$ & $0.03$ & $0.05$ & $a=0$ & $0.01$ & $0.02$ & $0.03$ & $0.05$\\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table*}"),
  file.path(path_tab, "tab_test.tex"))

## Table 2: estimation of H (mean and RMSE)
rows <- sapply(c(0.2, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8), function(h) {
  r <- simC$res[[which(desC$a == 0 & desC$H == h & desC$n == 4096)]]
  est <- sapply(c("H_centred", "H_naive_minus", "H_qv2"), function(v) {
    e <- r[is.finite(r[, v]), v]
    sprintf("$%.3f$ & $%.3f$", mean(e), sqrt(mean((e - h)^2)))
  })
  paste0("$", sprintf("%.2f", h), "$ & ", paste(est, collapse = " & "), " \\\\")
})
writeLines(c(
  "\\begin{table}[!t]", "\\centering\\small",
  "\\caption{Estimation of $H$ in the presence of a drift. For each estimator, the mean of the $M=2000$ estimates should be close to the true value $H$ of the first column, and the root mean square error (RMSE) should be small. $\\hat H$: centered estimator, Eq.~\\eqref{eq:Hhat}. $\\hat H^{-}_{\\mathrm{naive}}$: naive estimator based on the falls, Eq.~\\eqref{eq:naive}. $\\hat H_{\\mathrm{QV}}$: quadratic variations, Eq.~\\eqref{eq:QV}. Parameters: $n=4096$, $p=1.5$, $K=10$, $\\beta=0.5$, $\\gamma=1$.}\\label{tab:hurst}",
  "\\begin{tabular}{ccccccc}", "\\toprule",
  " & \\multicolumn{2}{c}{$\\hat H$} & \\multicolumn{2}{c}{$\\hat H^{-}_{\\mathrm{naive}}$} & \\multicolumn{2}{c}{$\\hat H_{\\mathrm{QV}}$}\\\\",
  "$H$ & Mean & RMSE & Mean & RMSE & Mean & RMSE\\\\",
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  file.path(path_tab, "tab_hurst.tex"))

## Figure 2: (a)-(c) naive bias, theory vs Monte Carlo; (d)-(g) normal QQ-plots
Hgrid <- seq(0.15, 0.95, by = 0.01)
th_df <- rbindlist(lapply(c(0.25, 0.5, 1), function(b) rbindlist(lapply(c("minus", "plus"), function(s)
  data.table(H = Hgrid, bg = b, side = s,
             bias = vapply(Hgrid, function(h) naive_bias(h, b, K_REG, s, p = P_TEST), numeric(1)))))))
mc_df <- rbindlist(lapply(seq_len(nrow(desB)), function(i) {
  r <- simB$res[[i]]
  data.table(H = desB$H[i], bg = desB$bg[i], side = c("minus", "plus"),
             bias = c(mean(r[, 1], na.rm = TRUE), mean(r[, 2], na.rm = TRUE)) - desB$H[i])
}))
lab_side <- c(minus = "falls", plus = "rises")
lab_bg <- c(`0.25` = "(a) \u03b2/\u03b3 = 0.25", `0.5` = "(b) \u03b2/\u03b3 = 0.5", `1` = "(c) \u03b2/\u03b3 = 1")
pa <- ggplot(th_df, aes(H, bias, colour = side, linetype = side, shape = side)) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(data = mc_df, size = 1.9) +
  facet_wrap(~bg, labeller = as_labeller(lab_bg)) +
  scale_colour_manual(values = c(minus = COL_DOWN, plus = COL_UP), labels = lab_side, name = NULL) +
  scale_linetype_manual(values = c(minus = "solid", plus = "dashed"), labels = lab_side, name = NULL) +
  scale_shape_manual(values = c(minus = 16, plus = 17), labels = lab_side, name = NULL) +
  scale_x_continuous(breaks = c(0.2, 0.4, 0.6, 0.8)) +
  coord_cartesian(ylim = c(-2.2, 1.2)) +
  labs(x = "Hurst index H", y = "bias of the naive exponent")

qq_df <- rbindlist(lapply(c(0.2, 0.5, 0.8, 0.9), function(h) {
  v <- c(simA$res, simA3$res)[[which(rbind(desA, desA3)$p == 1.5 & rbind(desA, desA3)$H == h & rbind(desA, desA3)$n == 16384)]]
  z <- sort((v - mean(v)) / sd(v))
  data.table(H = h, theo = qnorm(ppoints(length(z))), emp = z)
}))
lab_qq <- c(`0.2` = "(d) H = 0.20", `0.5` = "(e) H = 0.50", `0.8` = "(f) H = 0.80", `0.9` = "(g) H = 0.90")
pb <- ggplot(qq_df, aes(theo, emp)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.5, colour = COL_UP) +
  geom_point(size = 0.7) +
  facet_wrap(~H, nrow = 1, labeller = as_labeller(lab_qq)) +
  labs(x = "standard normal quantiles", y = "sample quantiles")

ggsave(file.path(path_fig, "fig_bias_qq.pdf"), pa / pb,
       width = FIG_WIDTH, height = 5.6, device = cairo_pdf)

## console summary
print(tabA[, .(p, H, n, var_mc = round(var_mc, 3), s2_inf = round(s2_inf, 3))][order(p, H, n)])
print(dcast(resT, H + n ~ a, value.var = "size_or_power_T"))
print(resC[, .(H, n, a, T_n = round(100 * size_or_power_T, 1), ADFA = round(100 * power_adfa, 1))])
cat("Tables written to", normalizePath(path_tab), "\nFigures written to", normalizePath(path_fig), "\n")
