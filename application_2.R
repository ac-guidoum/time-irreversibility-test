## Colorado River at Lees Ferry, Section V B: Tables VII, VIII, IX and Figure 5.
## Annual natural flows, water years 1906-2020 (n = 115), sums of the monthly
## values of the Bureau of Reclamation (file of 15 December 2022):
## https://www.usbr.gov/lc/region/g4000/NaturalFlow/current.html
## X_t is the volume of water received after t years.

source("loadpackages.R")
source("main_functions.R")
if (!requireNamespace("longmemo", quietly = TRUE))
  stop("Package 'longmemo' is required: install.packages(\"longmemo\")")

## one million acre-feet is 1.23348 km^3
d <- fread(file.path("data", "colorado_lees_ferry_annual.csv"))
y <- 1.23348 * d$flow_maf
year <- d$water_year
n <- length(y)
m <- mean(y)
H_W <- unname(longmemo::WhittleEst(y)$coef[1, 1])
se_W <- unname(longmemo::WhittleEst(y)$coef[1, 2])
skew <- mean((y - m)^3) / mean((y - m)^2)^1.5
kurt <- mean((y - m)^4) / mean((y - m)^2)^2 - 3
cat("n =", n, " mean =", m, " sd =", sd(y), " H_W =", H_W, "(", se_W, ")",
    " years above the mean =", sum(y > m), "\n skewness =", skew, " excess kurtosis =", kurt,
    " Shapiro-Wilk p =", shapiro.test(y)$p.value, "\n")

## symmetry test at lag k and order p
test_k <- function(y, k = 1, p = 1.5, K = 10) {
  n <- length(y)
  X <- c(0, cumsum(y))
  N <- n - k + 1
  s <- stats_path(X, p, K)
  H <- unname(s["H_centred"])
  g <- exp(unname(s["log_gamma"]))
  B <- mean(g_p(X[(k + 1):(n + 1)] - X[1:(n + 1 - k)] - k * mean(y), p))
  sB <- g^p * sqrt(sigma2_B(p, H, k = k, N = N))
  Tn <- sqrt(N) * B / sB
  c(n = n, H = H, gamma = g, B = B, sigma_B = sB, T = Tn, p_value = 2 * pnorm(-abs(Tn)))
}
remove_shift <- function(b) {
  g <- year <= b
  y - ifelse(g, mean(y[g]), mean(y[!g]))
}
## the changes of 1929 (least squares) and 2000 (known drought) together
period <- cut(year, c(1905, 1929, 1999, 2020), labels = c("I", "II", "III"))
level <- ave(y, period)
z2 <- y - level
cases <- list(
  list("reference", y, 1, 1.5), list("k = 2", y, 2, 1.5), list("k = 5", y, 5, 1.5),
  list("k = 10", y, 10, 1.5), list("p = 0.5", y, 1, 0.5), list("p = 2", y, 1, 2),
  list("p = 3", y, 1, 3), list("period I", y[period == "I"], 1, 1.5),
  list("period II", y[period == "II"], 1, 1.5), list("period III", y[period == "III"], 1, 1.5), list("shift 1929 removed", remove_shift(1929), 1, 1.5),
  list("shift 1999 removed", remove_shift(1999), 1, 1.5),
  list("both removed", z2, 1, 1.5))
tests <- rbindlist(lapply(seq_along(cases), function(i) {
  z <- cases[[i]]
  p_boot <- if (z[[3]] == 1) boot_pvalue_par(z[[2]], 3100L + i, p = z[[4]]) else NA_real_
  data.table(case = z[[1]], t(test_k(z[[2]], z[[3]], z[[4]])), p_boot = p_boot)
}))
print(tests[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])

## size of the two versions of the test for series as short as the periods
size_short <- sapply(c(I = 24, II = 70, III = 21), function(nn) {
  g <- seq(0.02, 0.95, by = 0.01)
  gr <- list(H = g, s2 = vapply(g, function(h) sigma2_B(1.5, h, N = nn), numeric(1)))
  rowMeans(future.apply::future_replicate(2000, {
    e <- fgn_dh(nn, H_W)
    s <- stats_path(c(0, cumsum(e)), 1.5, 10)
    c(T = unname(abs(T_stat(s["B"], s["H_centred"], s["log_gamma"], 1.5, gr)) > qnorm(0.975)),
      boot = boot_pvalue(e) <= 0.05)
  }, future.seed = 3127L))
})
cat("size (nominal 0.05) for the length of each period\n")
print(round(size_short, 3))

## distribution of T_n under the fitted symmetric model, and power
H_grid <- seq(0.02, 0.95, by = 0.01)
grid <- list(H = H_grid, s2 = vapply(H_grid, function(h) sigma2_B(1.5, h, N = n), numeric(1)))
sim_T <- function(a) {
  s <- stats_path(c(0, cumsum(alt_increments(n, H_W, a))), 1.5, 10)
  unname(T_stat(s["B"], s["H_centred"], s["log_gamma"], 1.5, grid))
}
T_null <- future.apply::future_replicate(10000, sim_T(0), future.seed = 3121L)
cat("P(|T| > 1.96) =", mean(abs(T_null) > qnorm(0.975)),
    "  P(|T| >= observed) =", mean(abs(T_null) >= abs(tests$T[1])), "\n")
power <- sapply(c(0.05, 0.1, 0.2), function(a)
  mean(abs(future.apply::future_replicate(5000, sim_T(a), future.seed = 3122L)) > qnorm(0.975)))
cat("power for a = 0.05, 0.1, 0.2:", power, "\n")

## moments of the surpluses and deficits over t = 1, ..., 40 years
profile <- function(y, p = 1.5) {
  X <- c(0, cumsum(y - mean(y)))
  n <- length(y)
  t(sapply(1:40, function(t) {
    u <- X[(t + 1):(n + 1)] - X[1:(n + 1 - t)]
    c(surplus = mean(pmax(u, 0)^p), deficit = mean(pmax(-u, 0)^p))^(1 / p)
  }))
}
slopes <- function(y, h = 1:40) apply(log(profile(y)[h, ]), 2, function(v) ols_slope(log(h), v))
sl <- slopes(y)
sl20 <- slopes(y, 1:20)
gap2 <- future.apply::future_replicate(1999, {
  e <- fgn_dh(n, H_W)
  c(h40 = unname(diff(slopes(e))), h20 = unname(diff(slopes(e, 1:20))))
}, future.seed = 3123L)
gap <- gap2["h40", ]
gap20 <- gap2["h20", ]
p_D <- mean(!is.finite(gap) | abs(gap) >= abs(diff(sl)))
p_D20 <- mean(!is.finite(gap20) | abs(gap20) >= abs(diff(sl20)))
cat("exponents:", sl, "  p-value of the gap:", p_D, "\n")
cat("exponents for t = 1, ..., 20:", sl20, "  p-value of the gap:", p_D20, "\n")

## shift of the mean flow, date estimated by least squares
storage_range <- function(y) diff(range(c(0, cumsum(y - mean(y)))))
fit_shift <- function(y, m = 10) {
  n <- length(y)
  k <- m:(n - m)
  s <- cumsum(y)[k]
  b <- k[which.max(s^2 / k + (sum(y) - s)^2 / (n - k))]
  g <- seq_len(n) <= b
  list(date = b, z = y - ifelse(g, mean(y[g]), mean(y[!g])))
}
b <- year[fit_shift(y)$date]
z <- fit_shift(y)$z
H_c <- function(y) unname(stats_path(c(0, cumsum(y)), 1.5, 10)["H_centred"])
cat("estimated date:", b, "  means:", mean(y[year <= b]), mean(y[year > b]),
    "  means before and after 1999:", mean(y[year <= 1999]), mean(y[year > 1999]), "\n")
cat("Whittle after correction:", longmemo::WhittleEst(z)$coef[1, 1],
    "  R:", storage_range(y) / m, storage_range(z) / m, "\n")
cat("means of the three periods:", tapply(y, period, mean),
    "  R after removing both changes:", storage_range(z2) / m, "\n")
sim_shift <- future.apply::future_replicate(5000, {
  e <- fgn_dh(n, H_W)
  f <- fit_shift(e)$z
  c(drop = H_c(e) - H_c(f), ratio = storage_range(f) / storage_range(e))
}, future.seed = 3124L)
cat("P(drop >= observed), P(ratio <= observed):",
    mean(sim_shift["drop", ] >= H_c(y) - H_c(z)),
    mean(sim_shift["ratio", ] <= storage_range(z) / storage_range(y)), "\n")

## smallest reservoir, full at the start, that delivers a constant
## release equal to alpha times the mean flow
capacity <- function(y, alpha) {
  q <- alpha * mean(y)
  need <- 0
  C <- 0
  for (v in y) {
    need <- max(0, need + q - v)
    C <- max(C, need)
  }
  C / mean(y)
}
ALPHA <- c(0.7, 0.8, 0.9, 1)
## the sample variance of fGn underestimates its variance by 1 - n^(2H-2)
sd_H <- sd(y) / sqrt(1 - n^(2 * H_W - 2))
cap_sim <- function(H, s, seed) future.apply::future_replicate(10000, {
  e <- m + s * fgn_dh(n, H)
  sapply(ALPHA, function(a) capacity(e, a))
}, future.seed = seed)
cap_long <- cap_sim(H_W, sd_H, 3125L)
cap_ind <- cap_sim(0.5, sd(y), 3126L)
obs <- sapply(ALPHA, function(a) capacity(y, a))
q3 <- function(S) t(apply(S, 1, quantile, c(0.5, 0.025, 0.975)))
cap <- data.table(alpha = ALPHA, observed = obs, long = q3(cap_long),
                  p_long = rowMeans(cap_long >= obs), ind = q3(cap_ind),
                  p_ind = rowMeans(cap_ind >= obs))
print(round(cap, 3))
saveRDS(list(tests = tests, T_null = T_null, power = power, slopes = sl, p_D = p_D, slopes_20 = sl20, p_D_20 = p_D20,
             sim_shift = sim_shift, capacity = cap), file.path(path_res, "application_2_colorado.rds"))

## Figure
AXIS <- c(1906, 1929, 1950, 1975, 2000, 2020)
CHANGES <- c(1929.5, 1999.5)
COL_COR <- "#7570b3"
flows <- data.table(year, flow = y, level, period, panel = "(a) Annual flows at Lees Ferry")
zones <- data.table(xmin = c(1906, CHANGES), xmax = c(CHANGES, 2020), zone = c("I", "II", "III"),
                    panel = flows$panel[1])
p_a <- ggplot(flows, aes(year, flow)) +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone),
            alpha = ALPHA_ZONE, inherit.aes = FALSE, show.legend = FALSE) +
  geom_line(colour = "grey30", linewidth = 0.45) +
  geom_vline(xintercept = CHANGES, linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = level, group = period), colour = "#b30000", linewidth = 1) +
  geom_text(data = zones, aes((xmin + xmax) / 2, 33, label = zone), inherit.aes = FALSE,
            fontface = "bold", size = 4) +
  facet_wrap(~panel) +
  zone_fill(c("blue", "orange", "red")) +
  scale_x_continuous(breaks = AXIS, minor_breaks = NULL, expand = c(0, 0)) +
  scale_y_continuous(limits = c(5, 34)) +
  labs(x = "water year", y = expression(bold(paste("flow (", km^3, ")"))))
bal <- rbind(
  data.table(year = c(1905, year), X = c(0, cumsum(y - m)) / m, type = "observed"),
  data.table(year = c(1905, year), X = c(0, cumsum(z2)) / m, type = "changes removed"))
bal[, `:=`(type = factor(type, c("observed", "changes removed")), panel = "(b) Storage balance")]
p_b <- ggplot(bal, aes(year, X, colour = type, linetype = type)) +
  geom_vline(xintercept = CHANGES, linetype = "dashed", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~panel) +
  scale_x_continuous(breaks = AXIS, minor_breaks = NULL, expand = c(0, 0)) +
  scale_colour_manual(values = c("observed" = "black", "changes removed" = COL_COR), name = NULL) +
  scale_linetype_manual(values = c("observed" = "solid", "changes removed" = "longdash"), name = NULL) +
  labs(x = "water year", y = "balance (years of flow)") +
  theme(plot.margin = margin(5.5, 16, 5.5, 5.5))
prof <- melt(data.table(t = 1:40, profile(y), panel = "(c) Moments of surpluses and deficits"),
             id.vars = c("t", "panel"), variable.name = "side", value.name = "moment")
p_c <- ggplot(prof, aes(t, moment, colour = side, shape = side, linetype = side)) +
  geom_point(size = 1.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6) +
  facet_wrap(~panel) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 40)) + scale_y_log10() +
  scale_colour_manual(values = c(surplus = COL_UP, deficit = COL_DOWN), name = NULL) +
  scale_shape_manual(values = c(surplus = 17, deficit = 16), name = NULL) +
  scale_linetype_manual(values = c(surplus = "dashed", deficit = "solid"), name = NULL) +
  labs(x = "horizon t (years, log scale)", y = expression(bold(paste("moment (", km^3, ")"))))
p_d <- ggplot(data.table(T = T_null, panel = "(d) Symmetry test"), aes(T)) +
  geom_histogram(aes(y = after_stat(density)), breaks = seq(-5, 5, by = 0.25),
                 fill = "#cfe2f3", colour = "white", linewidth = 0.2) +
  stat_function(fun = dnorm, linewidth = 0.6) +
  geom_vline(xintercept = qnorm(c(0.025, 0.975)), linetype = "dashed", linewidth = 0.5) +
  geom_vline(xintercept = tests$T[1], colour = "#b30000", linewidth = 1) +
  facet_wrap(~panel) +
  coord_cartesian(xlim = c(-4, 4)) +
  labs(x = expression(bold(T[n])), y = "density")
fig <- (p_a | p_b) / (p_c | p_d)
ggsave(file.path(path_fig, "fig_colorado.pdf"), fig, width = FIG_WIDTH, height = 5.4, device = cairo_pdf)
