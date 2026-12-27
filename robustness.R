## Simulations of Section 4 (continued), to be run after simulations.R.
##   E. Order p and type of asymmetry: Fig. 4
##   F. Non-Gaussian increments (Table 4) and change of slope (Table 7)
##   S. Bootstrap version for short series (Table 5)
##   G. Other changes of slope: text of Section 4
##   H. Visibility graphs and A-DFA: Fig. 3
##   V. Short series, test and visibility graphs: Table 6 and Fig. 5
## The results are stored in results/; delete them to compute them again.

source("loadpackages.R")
source("main_functions.R")

N_OBS  <- 4096
P_TEST <- 1.5
BETA   <- 0.5
P_SET  <- c(0.25, 0.5, 0.75, 1.25, 1.5, 2, 2.5, 3, 4)
Z975   <- qnorm(0.975)

increments <- function(type, n, H, a) {
  switch(type,
         null    = fgn_dh(n, H),
         quad    = alt_increments(n, H, a),
         scale   = alt_scale(n, H, a),
         student = qt(pnorm(fgn_dh(n, H)), a) * sqrt((a - 2) / a),
         slope   = fgn_dh(n, H) + a * (seq_len(n) > n / 4))
}
grid_for <- function(p) sigma2_grid(p, N_OBS, H_grid = seq(0.05, 0.95, by = 0.01))
G_TEST <- grid_for(P_TEST)
Tn_test <- function(B, H, lg) T_stat(B, H, lg, P_TEST, G_TEST)

## E. Order p and type of asymmetry
desE <- CJ(type = c("null", "quad", "scale"), H = c(0.6, 0.75), M = 2000)
desE[, a := c(null = 0, quad = 0.02, scale = 0.04)[type]]
simE <- run_chunks(desE, function(d, m) do.call(rbind, lapply(seq_len(m), function(r)
  stats_multi(c(0, cumsum(BETA + increments(d$type, N_OBS, d$H, d$a))), P_SET))),
  "simE_order.rds", 41L, vars = c("N_OBS", "BETA", "P_SET"))
## anti-persistent increments (H < 1/2)
desE2 <- CJ(type = c("null", "quad", "scale"), H = c(0.2, 0.3), M = 2000)
desE2[, a := c(null = 0, quad = 0.02, scale = 0.04)[type]]
simE2 <- run_chunks(desE2, function(d, m) do.call(rbind, lapply(seq_len(m), function(r)
  stats_multi(c(0, cumsum(BETA + increments(d$type, N_OBS, d$H, d$a))), P_SET))),
  "simE2_order.rds", 49L, vars = c("N_OBS", "BETA", "P_SET"))
## no memory (H = 1/2), and H close to the limit 5/6 of the theorem
desE3 <- CJ(type = c("null", "quad", "scale"), H = c(0.5, 0.8), M = 2000)
desE3[, a := c(null = 0, quad = 0.02, scale = 0.04)[type]]
simE3 <- run_chunks(desE3, function(d, m) do.call(rbind, lapply(seq_len(m), function(r)
  stats_multi(c(0, cumsum(BETA + increments(d$type, N_OBS, d$H, d$a))), P_SET))),
  "simE3_order.rds", 51L, vars = c("N_OBS", "BETA", "P_SET"))
G_SET <- future_lapply(P_SET, grid_for, future.seed = TRUE)
summary_E <- function(sim, des) {
  s <- copy(sim$res)
  s[, Tn := T_stat(B, H, lg, .BY$p, G_SET[[match(.BY$p, P_SET)]]), by = p]
  s <- s[, .(rej = mean(abs(Tn) > Z975)), by = .(i, p)]
  cbind(des[s$i, .(type, H)], s[, .(p, rej)])
}
E <- rbind(summary_E(simE2, desE2), summary_E(simE, desE), summary_E(simE3, desE3))

## local approximation of the power
local_power <- function(type, p, H) {
  m <- if (type == "quad") 0.02 * 2 * dpi0(p, 3) else 0.04 * p * (mu_abs(p) - mu_abs(1) * mu_abs(p - 1))
  d <- m * sqrt(N_OBS) / sqrt(sigma2_B(p, H, N = N_OBS))
  pnorm(d - Z975) + pnorm(-d - Z975)
}
th <- CJ(type = c("quad", "scale"), H = c(0.2, 0.3, 0.5, 0.6, 0.75, 0.8), p = seq(0.225, 4, by = 0.05))
th[, rej := future_mapply(local_power, type, p, H,
                          future.globals = c("local_power", "dpi0", "mu_abs", "sigma2_B", "odd_weights",
                                             "rho_k", "V3", "N_OBS", "Z975"))]
cat("E. rejection rates\n")
print(dcast(E, type + H ~ p, value.var = "rej"))
print(th[, .(best_p = p[which.max(rej)]), by = .(type, H)])
thw <- dcast(th, H + p ~ type, value.var = "rej")
cat("orders for which the two powers differ by less than 5 points, and best order in the worst case\n")
print(thw[abs(quad - scale) < 0.05, .(from = min(p), to = max(p)), by = H])
print(thw[, .(best_p = p[which.max(pmin(quad, scale))]), by = H])

## Figure 4 of the paper: power against the order p
H_FIG <- c(0.2, 0.5, 0.8)
zones <- data.table(xmin = c(0.1, 1.2, 1.8), xmax = c(1.2, 1.8, 4.2), zone = factor(c("I", "II", "III")))
lab <- c(quad = "asymmetry in the extreme values", scale = "asymmetry of scale")
fig3 <- ggplot(th[H %in% H_FIG], aes(p, rej, colour = type, linetype = type, shape = type)) +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone),
            alpha = ALPHA_ZONE, inherit.aes = FALSE, show.legend = FALSE) +
  annotate("segment", x = 1.5, xend = 1.5, y = -Inf, yend = 0.935, colour = "#b30000", linewidth = 0.8) +
  annotate("segment", x = 1, xend = 1, y = -Inf, yend = 0.935, linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.7) +
  geom_point(data = E[type != "null" & H %in% H_FIG], size = 1.9) +
  geom_text(data = zones, aes((xmin + xmax) / 2, 0.97, label = zone), inherit.aes = FALSE,
            fontface = "bold", size = 4) +
  facet_wrap(~H, labeller = as_labeller(c(`0.2` = "(a) H = 0.20", `0.5` = "(b) H = 0.50",
                                          `0.8` = "(c) H = 0.80"))) +
  zone_fill(c("blue", "green", "orange")) +
  scale_colour_manual(values = c(COL_UP, COL_DOWN), labels = lab, name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed"), labels = lab, name = NULL) +
  scale_shape_manual(values = c(16, 17), labels = lab, name = NULL) +
  scale_x_continuous(breaks = seq(0.5, 4, by = 0.5), labels = scales::label_number(accuracy = 0.1),
                     minor_breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent, limits = c(0.3, 1), breaks = seq(0.3, 1, 0.1),
                     minor_breaks = NULL) +
  labs(x = "order p", y = "rejection rate")
ggsave(file.path(path_fig, "fig_order.pdf"), fig3, width = FIG_WIDTH, height = 3.4, device = cairo_pdf)

## F. Symmetric non-Gaussian increments, and change of slope
H_ROB <- c(0.2, 0.5, 0.8)
desF <- rbind(CJ(type = "null", H = H_ROB, a = 0, M = 2000),
              CJ(type = "student", H = H_ROB, a = c(5, 10), M = 2000),
              CJ(type = "quad", H = H_ROB, a = 0.02, M = 2000),
              CJ(type = "slope", H = H_ROB, a = c(0.3, 1), M = 2000),
              CJ(type = "scale", H = H_ROB, a = 0.04, M = 2000))
simF <- run_chunks(desF, function(d, m) t(vapply(seq_len(m), function(r) {
  y <- increments(d$type, N_OBS, d$H, d$a)
  pv <- boot_pvalue_simple(y)
  c(stats_multi(c(0, cumsum(y)), P_TEST)[1, 2:4], p_boot = pv[[1]], p_skew = pv[[2]], p_sign = pv[[3]])
}, numeric(6))), "simF_bootstrap.rds", 52L, size = 20, vars = c("N_OBS", "P_TEST"))
summary_F <- function(sim, des) {
  s <- sim$res[, .(T_n = mean(abs(Tn_test(B, H, lg)) > Z975), boot = mean(p_boot <= 0.05),
                   skew = mean(p_skew <= 0.05), sign = mean(p_sign <= 0.05), H_hat = mean(H)), by = i]
  cbind(des[s$i, .(type, H, a)], s[, .(T_n, boot, skew, sign, H_hat)])
}
resF <- summary_F(simF, desF)
cat("F. T_n, bootstrap version, and skewness and sign tests with the same bootstrap\n")
print(resF)

## S. Bootstrap version for symmetric Gaussian series
## with the lengths and the estimates of H of the series of Section 5
desS <- data.table(series = c("Temperature, 1912-1939", "Temperature, 1970-2026",
                              "Nile, flows at Aswan", "Nile, minima at Roda"),
                   n = c(335, 681, 100, 663), H = c(0.21, 0.24, 0.80, 0.83), M = 2000)
simS <- run_chunks(desS, function(d, m) matrix(vapply(seq_len(m), function(r)
  boot_pvalue(fgn_dh(d$n, d$H)), numeric(1)), ncol = 1, dimnames = list(NULL, "p_boot")),
  "simS_short.rds", 50L, size = 100)
resS <- simS$res[, .(boot = mean(p_boot <= 0.05)), by = i]
cat("S. bootstrap version, short series\n")
print(cbind(desS[resS$i], boot = resS$boot))

## G. Curved or broken trends, symmetric fluctuations
desG <- rbind(CJ(shape = c("curve", "middle", "quarter"), delta = c(0.1, 0.3, 1, 2), H = H_ROB, M = 2000))
slope_shape <- function(shape, n) {
  u <- seq_len(n) / n
  switch(shape, curve = u, middle = 1 * (u > 0.5), quarter = 1 * (u > 0.25))
}
simG <- run_chunks(desG, function(d, m) t(vapply(seq_len(m), function(r)
  stats_multi(c(0, cumsum(d$delta * slope_shape(d$shape, N_OBS) + fgn_dh(N_OBS, d$H))), P_TEST)[1, 2:4],
  numeric(3))), "simG_trend.rds", 53L, vars = c("N_OBS", "P_TEST"))
resG <- simG$res[, .(rej = mean(abs(Tn_test(B, H, lg)) > Z975), H_hat = mean(H)), by = i]
resG <- cbind(desG[resG$i, .(shape, delta, H)], resG[, .(rej, H_hat)])
cat("G. rejection rates and mean of the estimator of H\n")
print(dcast(resG, shape + H ~ delta, value.var = c("rej", "H_hat")), digits = 3)

## H. Visibility graphs and A-DFA with oracle thresholds
desH <- rbind(CJ(type = "null", H = H_ROB, a = 0, M = 2000),
              CJ(type = "quad", H = H_ROB, a = c(0.01, 0.02, 0.03, 0.05, 0.1, 0.2), M = 1000))
simH <- run_chunks(desH, function(d, m) t(vapply(seq_len(m), function(r) {
  X <- c(0, cumsum(BETA + increments(d$type, N_OBS, d$H, d$a)))
  Xd <- X - seq(X[1], X[N_OBS + 1], length.out = N_OBS + 1)
  c(adfa = adfa_dH(X), hvg = hvg_kld(Xd), nvg = nvg_kld(Xd), stats_multi(X, P_TEST)[1, 2:4])
}, numeric(6))), "simH_visibility.rds", 54L, vars = c("N_OBS", "BETA", "P_TEST"))
summary_H <- function(sim, des) {
  s <- sim$res[, {
  z <- sim$res[i == which(des$type == "null" & des$H == des$H[.BY$i])]
  q <- quantile(z$adfa, c(0.025, 0.975), na.rm = TRUE)
  .(adfa = mean(adfa < q[1] | adfa > q[2], na.rm = TRUE),
    hvg = mean(hvg > quantile(z$hvg, 0.95)), nvg = mean(nvg > quantile(z$nvg, 0.95)))
  }, by = i]
  cbind(des[s$i, .(type, H, a)], s[, -1])
}
resH <- summary_H(simH, desH)
cat("H. visibility graphs and A-DFA\n")
print(resH)

## Figure 3 of the paper: T_n, visibility graph and A-DFA on the same paths
pw <- simH$res[, .(T_n = mean(abs(Tn_test(B, H, lg)) > Z975)), by = i]
pw <- cbind(desH[pw$i, .(H, a)], T_n = pw$T_n)
pw <- merge(pw, resH[, .(H, a, ADFA = adfa, HVG = hvg)], by = c("H", "a"))
pw[a == 0, ADFA := 0.05]
print(pw)
pw <- melt(pw, id.vars = c("H", "a"), variable.name = "method", value.name = "power")
pw[, method := factor(method, levels = c("T_n", "HVG", "ADFA"))]
labm <- c(T_n = "symmetry test", HVG = "visibility graph", ADFA = "A-DFA")
fig2 <- ggplot(pw, aes(a, power, colour = method, shape = method, linetype = method)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_wrap(~H, labeller = as_labeller(c(`0.2` = "(a) H = 0.20", `0.5` = "(b) H = 0.50", `0.8` = "(c) H = 0.80"))) +
  scale_x_continuous(breaks = seq(0, 0.2, by = 0.05), labels = c("0", "0.05", "0.1", "0.15", "0.2")) +
  scale_y_continuous(labels = scales::percent) +
  scale_colour_manual(values = c(COL_UP, "#7570b3", COL_DOWN), labels = labm, name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash", "dashed"), labels = labm, name = NULL) +
  scale_shape_manual(values = c(16, 15, 17), labels = labm, name = NULL) +
  labs(x = "asymmetry parameter a", y = "rejection rate")
ggsave(file.path(path_fig, "fig_power.pdf"), fig2, width = FIG_WIDTH, height = 3.4, device = cairo_pdf)

## V. Short series: bootstrap version, horizontal visibility graph with oracle
## thresholds, and exponent of the natural visibility graph
N_SHORT <- c(100, 250, 500, 1000)
desV <- CJ(H = H_ROB, n = N_SHORT, a = c(0, 0.1, 0.2), M = 2000)
simV <- run_chunks(desV, function(d, m) t(vapply(seq_len(m), function(r) {
  y <- alt_increments(d$n, d$H, d$a)
  X <- c(0, cumsum(y))
  c(p_boot = boot_pvalue(y), hvg = hvg_kld(X - seq(0, X[d$n + 1], length.out = d$n + 1)))
}, numeric(2))), "simV_short_power.rds", 55L)
resV <- simV$res[, {
  k <- desV[.BY$i]
  z <- simV$res[i == which(desV$H == k$H & desV$n == k$n & desV$a == 0), hvg]
  .(test = mean(p_boot <= 0.05), HVG = mean(hvg > quantile(z, 0.95)))
}, by = i]
resV <- cbind(desV[resV$i, .(H, a, n)], resV[, .(test, HVG)])
cat("V. short series: rejection rates of the bootstrap version and of the visibility graph\n")
print(dcast(resV, a + H ~ n, value.var = c("test", "HVG")))

desW <- CJ(H = H_ROB, n = c(N_SHORT, 2000, 5000), M = 1000)
simW <- run_chunks(desW, function(d, m) matrix(vapply(seq_len(m), function(r)
  nvg_exponent(cumsum(fgn_dh(d$n, d$H))), numeric(1)), ncol = 1, dimnames = list(NULL, "g")),
  "simV_exponent.rds", 56L)
resW <- simW$res[, .(mean = mean(g), low = quantile(g, 0.025), high = quantile(g, 0.975)), by = i]
resW <- cbind(desW[resW$i, .(H, n)], resW[, .(mean, low, high)])
cat("exponent of the visibility graph: mean and 95% interval\n")
print(resW)

## Figure 5: (a) exponent of the visibility graph and (b) rejection rates, against the length
labH <- c(`0.2` = "H = 0.20", `0.5` = "H = 0.50", `0.8` = "H = 0.80")
g1 <- ggplot(resW, aes(n, mean, colour = factor(H), fill = factor(H), shape = factor(H))) +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.2, colour = NA) +
  geom_vline(xintercept = 1000, linetype = "dashed", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_wrap(~"(a) Exponent of the natural graph") +
  scale_x_log10(breaks = c(100, 250, 500, 1000, 2000, 5000), minor_breaks = NULL) +
  scale_colour_manual(values = c("#1f78b4", "#636363", "#b8860b"), labels = labH, name = NULL) +
  scale_fill_manual(values = c("#1f78b4", "#636363", "#b8860b"), labels = labH, name = NULL) +
  scale_shape_manual(values = c(16, 15, 17), labels = labH, name = NULL) +
  labs(x = "length of the series (log scale)", y = "estimated exponent") +
  theme(legend.key.width = unit(0.6, "cm"), legend.text = element_text(size = 9, face = "bold.italic"))
pwV <- melt(resV[H == 0.5 & a == 0.1], id.vars = c("H", "a", "n"), variable.name = "method", value.name = "power")
labV <- c(test = "symmetry test", HVG = "horizontal graph")
g2 <- ggplot(pwV, aes(n, power, colour = method, shape = method, linetype = method)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_wrap(~"(b) Rejection rate, H = 0.50, a = 0.1") +
  scale_x_log10(breaks = N_SHORT, minor_breaks = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = c(COL_UP, "#7570b3"), labels = labV, name = NULL) +
  scale_shape_manual(values = c(16, 15), labels = labV, name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash"), labels = labV, name = NULL) +
  labs(x = "length of the series (log scale)", y = "rejection rate") +
  theme(legend.key.width = unit(0.8, "cm"), legend.text = element_text(size = 9, face = "bold.italic"))
ggsave(file.path(path_fig, "fig_length.pdf"), g1 + g2, width = FIG_WIDTH, height = 3.1, device = cairo_pdf)
