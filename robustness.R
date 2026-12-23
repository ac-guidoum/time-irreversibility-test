## Simulations of Section IV (continued), to be run after simulations.R.
##   E. Order p and type of asymmetry: Fig. 3
##   F. Non-Gaussian increments (Table IV) and change of slope (Table V)
##   G. Other changes of slope: text of Section IV
##   H. Visibility graphs and A-DFA: Fig. 2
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
G_SET <- future_lapply(P_SET, grid_for, future.seed = TRUE)
summary_E <- function(sim, des) {
  s <- copy(sim$res)
  s[, Tn := T_stat(B, H, lg, .BY$p, G_SET[[match(.BY$p, P_SET)]]), by = p]
  s <- s[, .(rej = mean(abs(Tn) > Z975)), by = .(i, p)]
  cbind(des[s$i, .(type, H)], s[, .(p, rej)])
}
E <- rbind(summary_E(simE2, desE2), summary_E(simE, desE))

## local approximation of the power
local_power <- function(type, p, H) {
  m <- if (type == "quad") 0.02 * 2 * dpi0(p, 3) else 0.04 * p * (mu_abs(p) - mu_abs(1) * mu_abs(p - 1))
  d <- m * sqrt(N_OBS) / sqrt(sigma2_B(p, H, N = N_OBS))
  pnorm(d - Z975) + pnorm(-d - Z975)
}
th <- CJ(type = c("quad", "scale"), H = c(0.2, 0.3, 0.6, 0.75), p = seq(0.225, 4, by = 0.05))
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

## Figure 3 of the paper: power against the order p
zones <- data.table(xmin = c(0.1, 1.2, 1.8), xmax = c(1.2, 1.8, 4.2), zone = factor(c("I", "II", "III")))
lab <- c(quad = "asymmetry in the extreme values", scale = "asymmetry of scale")
fig3 <- ggplot(th[H != 0.2], aes(p, rej, colour = type, linetype = type, shape = type)) +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone),
            alpha = ALPHA_ZONE, inherit.aes = FALSE, show.legend = FALSE) +
  annotate("segment", x = 1.5, xend = 1.5, y = -Inf, yend = 0.935, colour = "#b30000", linewidth = 0.8) +
  annotate("segment", x = 1, xend = 1, y = -Inf, yend = 0.935, linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.7) +
  geom_point(data = E[type != "null" & H != 0.2], size = 1.9) +
  geom_text(data = zones, aes((xmin + xmax) / 2, 0.97, label = zone), inherit.aes = FALSE,
            fontface = "bold", size = 4) +
  facet_wrap(~H, labeller = as_labeller(c(`0.3` = "(a) H = 0.30", `0.6` = "(b) H = 0.60",
                                          `0.75` = "(c) H = 0.75"))) +
  zone_fill(c("blue", "green", "orange")) +
  scale_colour_manual(values = c(COL_UP, COL_DOWN), labels = lab, name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed"), labels = lab, name = NULL) +
  scale_shape_manual(values = c(16, 17), labels = lab, name = NULL) +
  scale_x_continuous(breaks = seq(0.5, 4, by = 0.5), labels = scales::label_number(accuracy = 0.1),
                     minor_breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent, limits = c(0.4, 1), breaks = seq(0.4, 1, 0.1),
                     minor_breaks = NULL) +
  labs(x = "order p", y = "rejection rate")
ggsave(file.path(path_fig, "fig_order.pdf"), fig3, width = FIG_WIDTH, height = 3.4, device = cairo_pdf)

## F. Symmetric non-Gaussian increments
desF <- rbind(CJ(type = "student", H = c(0.6, 0.75), a = 5, M = 2000),
              CJ(type = "null", H = c(0.6, 0.75), a = 0, M = 2000),
              CJ(type = "quad", H = c(0.6, 0.75), a = 0.02, M = 2000))
simF <- run_chunks(desF, function(d, m) t(vapply(seq_len(m), function(r) {
  y <- increments(d$type, N_OBS, d$H, d$a)
  c(stats_multi(c(0, cumsum(y)), P_TEST)[1, 2:4], p_boot = boot_pvalue(y))
}, numeric(4))), "simF_bootstrap.rds", 42L, size = 20, vars = c("N_OBS", "P_TEST"))
## Student distribution with 10 degrees of freedom, and change of slope
desF2 <- rbind(CJ(type = "student", H = c(0.6, 0.75), a = 10, M = 2000),
               CJ(type = "slope", H = c(0.6, 0.75), a = 1, M = 2000))
simF2 <- run_chunks(desF2, function(d, m) t(vapply(seq_len(m), function(r) {
  y <- increments(d$type, N_OBS, d$H, d$a)
  c(stats_multi(c(0, cumsum(y)), P_TEST)[1, 2:4], p_boot = boot_pvalue(y))
}, numeric(4))), "simF2_bootstrap.rds", 45L, size = 20, vars = c("N_OBS", "P_TEST"))
## small change of slope
desF3 <- CJ(type = "slope", H = c(0.6, 0.75), a = 0.3, M = 2000)
simF3 <- run_chunks(desF3, function(d, m) t(vapply(seq_len(m), function(r) {
  y <- increments(d$type, N_OBS, d$H, d$a)
  c(stats_multi(c(0, cumsum(y)), P_TEST)[1, 2:4], p_boot = boot_pvalue(y))
}, numeric(4))), "simF3_bootstrap.rds", 46L, size = 20, vars = c("N_OBS", "P_TEST"))
## anti-persistent increments (H < 1/2)
desF4 <- rbind(CJ(type = "null", H = 0.3, a = 0, M = 2000),
               CJ(type = "student", H = 0.3, a = c(5, 10), M = 2000),
               CJ(type = "quad", H = 0.3, a = 0.02, M = 2000),
               CJ(type = "slope", H = 0.3, a = c(0.3, 1), M = 2000))
simF4 <- run_chunks(desF4, function(d, m) t(vapply(seq_len(m), function(r) {
  y <- increments(d$type, N_OBS, d$H, d$a)
  c(stats_multi(c(0, cumsum(y)), P_TEST)[1, 2:4], p_boot = boot_pvalue(y))
}, numeric(4))), "simF4_bootstrap.rds", 47L, size = 20, vars = c("N_OBS", "P_TEST"))
summary_F <- function(sim, des) {
  s <- sim$res[, .(T_n = mean(abs(Tn_test(B, H, lg)) > Z975), boot = mean(p_boot <= 0.05), H_hat = mean(H)), by = i]
  cbind(des[s$i, .(type, H, a)], s[, .(T_n, boot, H_hat)])
}
resF <- rbind(summary_F(simF, desF), summary_F(simF2, desF2), summary_F(simF3, desF3),
              summary_F(simF4, desF4))
cat("F. T_n and bootstrap version\n")
print(resF)

## G. Curved or broken trends, symmetric fluctuations
desG <- rbind(CJ(shape = c("curve", "middle", "quarter"), delta = c(0.1, 0.3, 1, 2), H = c(0.6, 0.75), M = 2000))
slope_shape <- function(shape, n) {
  u <- seq_len(n) / n
  switch(shape, curve = u, middle = 1 * (u > 0.5), quarter = 1 * (u > 0.25))
}
simG <- run_chunks(desG, function(d, m) t(vapply(seq_len(m), function(r)
  stats_multi(c(0, cumsum(d$delta * slope_shape(d$shape, N_OBS) + fgn_dh(N_OBS, d$H))), P_TEST)[1, 2:4],
  numeric(3))), "simG_trend.rds", 43L, vars = c("N_OBS", "P_TEST"))
resG <- simG$res[, .(rej = mean(abs(Tn_test(B, H, lg)) > Z975), H_hat = mean(H)), by = i]
resG <- cbind(desG[resG$i, .(shape, delta, H)], resG[, .(rej, H_hat)])
cat("G. rejection rates and mean of the estimator of H\n")
print(dcast(resG, shape + H ~ delta, value.var = c("rej", "H_hat")), digits = 3)

## H. Visibility graphs and A-DFA with oracle thresholds
desH <- rbind(CJ(type = "null", H = c(0.6, 0.75), a = 0, M = 2000),
              CJ(type = "quad", H = c(0.6, 0.75), a = c(0.01, 0.02, 0.03, 0.05, 0.1, 0.2), M = 1000),
              CJ(type = "scale", H = c(0.6, 0.75), a = 0.04, M = 1000))
simH <- run_chunks(desH, function(d, m) t(vapply(seq_len(m), function(r) {
  X <- c(0, cumsum(BETA + increments(d$type, N_OBS, d$H, d$a)))
  Xd <- X - seq(X[1], X[N_OBS + 1], length.out = N_OBS + 1)
  c(adfa = adfa_dH(X), hvg = hvg_kld(Xd), nvg = nvg_kld(Xd))
}, numeric(3))), "simH_visibility.rds", 44L, vars = c("N_OBS", "BETA"))
## same comparison for H = 0.3, with the statistics of T_n on the same paths
desH2 <- rbind(CJ(type = "null", H = 0.3, a = 0, M = 2000),
               CJ(type = "quad", H = 0.3, a = c(0.01, 0.02, 0.03, 0.05, 0.1, 0.2), M = 1000))
simH2 <- run_chunks(desH2, function(d, m) t(vapply(seq_len(m), function(r) {
  X <- c(0, cumsum(BETA + increments(d$type, N_OBS, d$H, d$a)))
  Xd <- X - seq(X[1], X[N_OBS + 1], length.out = N_OBS + 1)
  c(adfa = adfa_dH(X), hvg = hvg_kld(Xd), nvg = nvg_kld(Xd), stats_multi(X, P_TEST)[1, 2:4])
}, numeric(6))), "simH2_visibility.rds", 48L, vars = c("N_OBS", "BETA", "P_TEST"))
summary_H <- function(sim, des) {
  s <- sim$res[, {
  z <- sim$res[i == which(des$type == "null" & des$H == des$H[.BY$i])]
  q <- quantile(z$adfa, c(0.025, 0.975), na.rm = TRUE)
  .(adfa = mean(adfa < q[1] | adfa > q[2], na.rm = TRUE),
    hvg = mean(hvg > quantile(z$hvg, 0.95)), nvg = mean(nvg > quantile(z$nvg, 0.95)))
  }, by = i]
  cbind(des[s$i, .(type, H, a)], s[, -1])
}
resH <- rbind(summary_H(simH, desH), summary_H(simH2, desH2))
cat("H. visibility graphs and A-DFA\n")
print(resH)

## Figure 2 of the paper: T_n and A-DFA (simulations.R), visibility graph
simC <- readRDS(file.path(path_res, "simC_test.rds"))
desC <- as.data.table(simC$design)
pw <- rbindlist(lapply(which(desC$n == N_OBS & desC$H %in% c(0.6, 0.75)), function(j) {
  r <- simC$res[[j]]
  z <- simC$res[[which(desC$n == N_OBS & desC$H == desC$H[j] & desC$a == 0)]][, "dH_adfa"]
  q <- quantile(z, c(0.025, 0.975), na.rm = TRUE)
  data.table(H = desC$H[j], a = desC$a[j],
             T_n = mean(abs(Tn_test(r[, "B"], r[, "H_centred"], r[, "log_gamma"])) > Z975),
             ADFA = if (desC$a[j] == 0) 0.05 else mean(r[, "dH_adfa"] < q[1] | r[, "dH_adfa"] > q[2], na.rm = TRUE))
}))
## H = 0.3: T_n from Table II (simulations.R) for a <= 0.05, from simH2 otherwise
simP <- readRDS(file.path(path_res, "simP_power.rds"))
desP <- as.data.table(simP$design)
rej_T <- function(r) mean(abs(Tn_test(r[, "B"], r[, "H_centred"], r[, "log_gamma"])) > Z975)
j0 <- which(desC$n == N_OBS & desC$H == 0.3 & desC$a == 0)
jP <- which(desP$n == N_OBS & desP$H == 0.3)
big <- simH2$res[, .(T_n = mean(abs(Tn_test(B, H, lg)) > Z975)), by = i]
big[, a := desH2$a[i]]
pw3 <- rbind(data.table(a = 0, T_n = rej_T(simC$res[[j0]])),
             data.table(a = desP$a[jP], T_n = vapply(simP$res[jP], rej_T, numeric(1))),
             big[a > 0.05, .(a, T_n)])
pw3 <- merge(pw3, resH[H == 0.3 & type %in% c("null", "quad"), .(a, ADFA = adfa)], by = "a")
pw3[a == 0, ADFA := 0.05]
pw <- rbind(pw, pw3[, .(H = 0.3, a, T_n, ADFA)])
pw <- merge(pw, resH[type %in% c("null", "quad"), .(H, a, HVG = hvg)], by = c("H", "a"))
print(pw)
pw <- melt(pw, id.vars = c("H", "a"), variable.name = "method", value.name = "power")
pw[, method := factor(method, levels = c("T_n", "HVG", "ADFA"))]
labm <- c(T_n = "symmetry test", HVG = "visibility graph", ADFA = "A-DFA")
fig2 <- ggplot(pw, aes(a, power, colour = method, shape = method, linetype = method)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  facet_wrap(~H, labeller = as_labeller(c(`0.3` = "H = 0.30", `0.6` = "H = 0.60", `0.75` = "H = 0.75"))) +
  scale_x_continuous(breaks = seq(0, 0.2, by = 0.05), labels = c("0", "0.05", "0.1", "0.15", "0.2")) +
  scale_y_continuous(labels = scales::percent) +
  scale_colour_manual(values = c(COL_UP, "#7570b3", COL_DOWN), labels = labm, name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash", "dashed"), labels = labm, name = NULL) +
  scale_shape_manual(values = c(16, 15, 17), labels = labm, name = NULL) +
  labs(x = "asymmetry parameter a", y = "rejection rate")
ggsave(file.path(path_fig, "fig_power.pdf"), fig2, width = FIG_WIDTH, height = 3.4, device = cairo_pdf)
