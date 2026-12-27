## Gila River near Gila, New Mexico, Section 5.3: Tables 12 to 15, Figure 9.
## Mean daily discharge, USGS station 09430500 (parameter 00060):
## https://waterdata.usgs.gov/monitoring-location/09430500/
## Decision rule fixed before the data were opened: rises rarer but larger than
## falls (T_n > 0) and symmetry rejected by the bootstrap version, for the whole
## record and for at least 80% of the blocks of 10 years.

source("loadpackages.R")
source("main_functions.R")

P      <- 1.5
B_BOOT <- 999
BLOCK  <- 3652

d <- fread(file.path("data", "gila_daily_09430500.csv"))
d[, date := as.Date(date)]
## longest period without missing day
d[, run := cumsum(c(1, diff(as.integer(date)) != 1))]
d <- d[run == d[, .N, by = run][which.max(N), run]]
d[, flow := discharge_cfs * 0.0283168]
cat("period:", format(range(d$date)), " days:", nrow(d), "\n")

## removal of the seasonal cycle of the level (4 harmonics)
remove_season <- function(y, date, J = 4) {
  w <- 2 * pi * outer(as.integer(format(date, "%j")) / 365.25, seq_len(J))
  unname(residuals(lm(y ~ cbind(cos(w), sin(w)))))
}

test_daily <- function(x, B) {
  st <- stats_multi(x, P)
  s2 <- sigma2_B(P, min(max(st[1, "H"], 0.02), 0.95), N = length(x) - 1)
  y <- diff(x)
  c(n = length(y), H = unname(st[1, "H"]),
    T = unname(st[1, "B"] / sqrt(s2 * exp(2 * P * st[1, "lg"]))),
    rises = 100 * mean(y > mean(y)), p_boot = boot_pvalue(y, B),
    skewness = mean((y - mean(y))^3) / sd(y)^3)
}

x <- remove_season(log(d$flow), d$date)
dx <- diff(x)
n_b <- nrow(d) %/% BLOCK
blocks <- lapply(seq_len(n_b), function(b) {
  i <- ((b - 1) * BLOCK + 1):(b * BLOCK)
  remove_season(log(d$flow[i]), d$date[i])
})
names(blocks) <- paste("block", seq_len(n_b))
month <- as.integer(format(d$date[-1], "%m"))
keep <- abs(dx - mean(dx)) <= quantile(abs(dx - mean(dx)), 0.99)
series <- c(list(whole = x, reversed = rev(x),
                 monthly_variance = c(0, cumsum((dx - ave(dx, month)) / ave(dx, month, FUN = sd))),
                 without_largest = c(0, cumsum(dx[keep]))), blocks)

f_tab <- file.path(path_res, "application_3_gila.rds")
if (file.exists(f_tab)) {
  res <- readRDS(f_tab)
} else {
  res <- future.apply::future_lapply(series, test_daily, B = B_BOOT, future.seed = 4001L,
    future.globals = c("test_daily", "P", "stats_multi", "sigma2_B", "odd_weights", "rho_k", "V3", "dpi0",
                       "mu_abs", "ols_slope", "boot_pvalue", "boot_ratio", "boot_values", "ratio_R"))
  res <- data.table(series = names(series), do.call(rbind, res))
  saveRDS(res, f_tab)
}
print(res, digits = 3)

## naive exponents of the rises and falls, and gap predicted from the trend alone
st <- stats_path(x, P)
th <- (x[length(x)] - x[1]) / (length(x) - 1) / exp(st[["log_gamma"]])
cat("naive exponents, falls and rises:", round(c(st[["H_naive_minus"]], st[["H_naive_plus"]]), 3),
    " gap:", round(st[["H_naive_plus"]] - st[["H_naive_minus"]], 3),
    " predicted from the trend:",
    round(naive_bias(st[["H_centred"]], th, 10, "plus") - naive_bias(st[["H_centred"]], th, 10, "minus"), 4), "\n")

## A-DFA and horizontal visibility graph, with the null model of the bootstrap
f_oth <- file.path(path_res, "application_3_others.rds")
if (!file.exists(f_oth)) {
  y0 <- dx - mean(dx)
  q0 <- sort(c(y0, -y0))
  h0 <- stats_multi(c(0, cumsum(qnorm(rank(dx) / (length(dx) + 1)))), P)[1, "H"]
  null <- future.apply::future_sapply(1:399, function(i) {
    y <- c(0, cumsum(q0[pmax(1, ceiling(pnorm(fgn_dh(length(dx), h0)) * length(q0)))]))
    c(adfa_dH(y), hvg_kld(y))
  }, future.seed = 4003L, future.globals = c("q0", "h0", "dx", "fgn_dh", "adfa_dH", "hvg_kld", "degree_kld", "ols_slope"))
  o <- c(adfa_dH(x), hvg_kld(x))
  saveRDS(c(adfa = o[1], p_adfa = (1 + sum(abs(null[1, ]) >= abs(o[1]))) / 400,
            hvg = o[2], p_hvg = (1 + sum(null[2, ] >= o[2])) / 400), f_oth)
}
print(readRDS(f_oth))

## ratio R_n of the changes over k days, 95% interval by resampling of
## periods of three years
KD <- c(1, 2, 5, 10, 20, 30, 60, 90, 120, 182, 365)
ratio_scale <- function(k) {
  n <- length(x)
  v <- x[(k + 1):n] - x[1:(n - k)]
  v <- v - mean(v)
  g <- (seq_along(v) - 1) %/% (3 * 365)
  num <- tapply(sign(v) * abs(v)^P, g, sum)
  den <- tapply(abs(v)^P, g, sum)
  m <- length(num)
  s <- replicate(10000, {
    i <- sample(m, m, TRUE)
    sum(num[i]) / sum(den[i])
  })
  c(k = k, R = sum(num) / sum(den), low = unname(quantile(s, 0.025)), high = unname(quantile(s, 0.975)))
}
scale_R <- as.data.table(t(future.apply::future_sapply(KD, ratio_scale, future.seed = 4002L,
                                                       future.globals = c("ratio_scale", "x", "P"))))
print(scale_R, digits = 2)
saveRDS(scale_R, file.path(path_res, "application_3_scale.rds"))

## distribution of T_n under the symmetric model of the bootstrap, 999 samples
f_null <- file.path(path_res, "application_3_null.rds")
if (!file.exists(f_null)) {
  y0 <- dx - mean(dx)
  q0 <- sort(c(y0, -y0))
  n0 <- length(dx)
  h0 <- stats_multi(c(0, cumsum(qnorm(rank(dx) / (n0 + 1)))), P)[1, "H"]
  G0 <- sigma2_grid(P, N = n0)
  null_part <- function(part) {
    set.seed(4004 + part)
    t(vapply(1:333, function(b) {
      e <- q0[pmax(1, ceiling(pnorm(fgn_dh(n0, h0)) * 2 * n0))]
      s <- stats_multi(c(0, cumsum(e)), P)
      c(T = unname(T_stat(s[1, "B"], s[1, "H"], s[1, "lg"], P, G0)), R = ratio_R(e, P))
    }, numeric(2)))
  }
  null_T <- future.apply::future_lapply(1:3, null_part, future.seed = NULL,
    future.globals = c("null_part", "q0", "n0", "h0", "G0", "P", "fgn_dh", "rho_k", "stats_multi",
                       "ols_slope", "mu_abs", "T_stat", "ratio_R"))
  saveRDS(do.call(rbind, null_T), f_null)
}
null_T <- readRDS(f_null)[, "T"]
T_obs <- res[series == "whole", T]
cat("T_n under symmetry: sd", round(sd(null_T), 1), " range", round(range(null_T), 1),
    " |T_n| > 1.96:", round(mean(abs(null_T) > 1.96), 3), " observed:", round(T_obs, 1), "\n")

## sudden changes of the flow from one day to the next: observed numbers of rises
## and falls, and number expected on each side under a symmetric model
## (EPS: tolerance, so that exact ratios such as 2 are counted)
EPS <- 1e-9
lf <- diff(log(d$flow))
years <- length(lf) / 365.25
sudden <- rbindlist(lapply(c(1.5, 2, 3), function(f) {
  up <- sum(lf >= log(f) - EPS)
  down <- sum(lf <= -log(f) + EPS)
  data.table(factor = f, rises = up, falls = down, symmetric = (up + down) / 2,
             missed = 100 * (1 - (up + down) / (2 * up)),
             rises_per_year = up / years, symmetric_per_year = (up + down) / 2 / years)
}))
print(sudden, digits = 3)

## doublings that reach the median of the annual maxima (complete hydrological years)
hyear_day <- as.integer(format(d$date + 92, "%Y"))
annual_max <- tapply(d$flow, hyear_day, max)[table(hyear_day) >= 365]
cat("doublings reaching the median annual maximum:",
    sum(d$flow[-1][lf >= log(2) - EPS] >= median(annual_max)), "\n")

## largest rise from one day to the next in each hydrological year (October to
## September). Symmetric model: the dates and the sizes of the daily changes are
## kept, and the direction of each change is drawn at random.
hyear <- as.integer(format(d$date[-1] + 92, "%Y"))
full <- as.integer(names(which(table(hyear) >= 365)))
in_full <- hyear %in% full
size_y <- split(abs(lf[in_full]), hyear[in_full])
annual_summary <- function(m) c(median = exp(median(m)), one_in_ten = exp(unname(quantile(m, 0.9))),
                                doubled = sum(m >= log(2) - EPS), five = sum(m >= log(5) - EPS))
annual_obs <- annual_summary(tapply(lf[in_full], hyear[in_full], max))
annual_sim <- function(i) annual_summary(vapply(size_y, function(s)
  max(s * sample(c(-1, 1), length(s), TRUE)), numeric(1)))
annual <- future.apply::future_sapply(1:10000, annual_sim, future.seed = 4007L,
                                      future.globals = c("annual_sim", "annual_summary", "size_y", "EPS"))
cat("hydrological years:", length(full), " from", min(full), "to", max(full), "\n")
print(cbind(observed = annual_obs, symmetric = apply(annual, 1, median),
            t(apply(annual, 1, quantile, c(0.025, 0.975))),
            as_large = rowMeans(annual >= annual_obs)), digits = 4)

## ratio R_n for k = 1 day by season, 95% interval by resampling of periods of three years
season <- c("winter", "winter", "spring", "spring", "spring", "summer", "summer", "summer",
            "autumn", "autumn", "autumn", "winter")[month]
season_R <- function(s) {
  w <- season == s
  v <- dx[w] - mean(dx[w])
  g <- ((seq_along(dx) - 1) %/% (3 * 365))[w]
  num <- tapply(sign(v) * abs(v)^P, g, sum)
  den <- tapply(abs(v)^P, g, sum)
  m <- length(num)
  b <- replicate(10000, {
    i <- sample(m, m, TRUE)
    sum(num[i]) / sum(den[i])
  })
  data.table(season = s, R = sum(num) / sum(den), low = quantile(b, 0.025), high = quantile(b, 0.975),
             doubled = sum(lf[w] >= log(2) - EPS), halved = sum(lf[w] <= -log(2) + EPS))
}
tab_season <- rbindlist(future.apply::future_lapply(c("winter", "spring", "summer", "autumn"), season_R,
  future.seed = 4006L, future.packages = "data.table",
  future.globals = c("season_R", "season", "dx", "lf", "P", "EPS")))
print(tab_season, digits = 3)

## Figure: (a) one year of flow; (b) sizes of the daily rises and falls;
## (c) ratio R_n against the time scale; (d) distribution of T_n under symmetry
top <- d$date[which.max(d$flow)]
cat("largest daily flow:", round(max(d$flow)), "m3/s on", format(top), "\n")
yr <- as.integer(format(top, "%Y"))
one <- d[date >= as.Date(paste0(yr, "-01-01")) & date <= as.Date(paste0(yr, "-12-31"))]
one[, panel := sprintf("(a) Daily flow, %d", yr)]
z <- dx - mean(dx)
size <- rbind(data.table(s = sort(z[z > 0]), what = "rises"), data.table(s = sort(-z[z < 0]), what = "falls"))
size[, prob := (.N - seq_len(.N) + 1) / length(z), by = what]
size <- size[s >= 0.01]
size[, panel := "(b) Size of the daily changes"]
scale_R[, panel := "(c) Asymmetry and time scale"]
cat("changes above 0.5 (log-flow), rises and falls:", sum(z > 0.5), sum(z < -0.5), "\n")

fa <- ggplot(one, aes(date, flow)) +
  geom_line(linewidth = 0.5, colour = "grey30") +
  facet_wrap(~panel) +
  scale_y_log10() +
  scale_x_date(labels = function(v) month.abb[as.integer(format(v, "%m"))], date_breaks = "2 months", expand = c(0.01, 0)) +
  labs(x = "month", y = expression(bold("flow (m"^3 * "/s, log scale)")))
fb <- ggplot(size, aes(s, prob, colour = what, linetype = what)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~panel) +
  scale_x_log10() +
  scale_y_log10(labels = scales::label_log()) +
  scale_colour_manual(values = c(rises = COL_UP, falls = COL_DOWN), name = NULL) +
  scale_linetype_manual(values = c(rises = "dashed", falls = "solid"), name = NULL) +
  labs(x = "size s (log scale)", y = "proportion larger than s")
fc <- ggplot(scale_R, aes(k, R)) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_errorbar(aes(ymin = low, ymax = high), width = 0.06, linewidth = 0.5) +
  geom_point(size = 1.8, colour = COL_UP) +
  facet_wrap(~panel) +
  scale_x_log10(breaks = c(1, 5, 20, 90, 365)) +
  labs(x = "time scale k (days, log scale)", y = expression(bold("ratio R"[n])))
COL_NULL <- "#7570b3"
gauss <- data.table(T = seq(-70, 70, by = 0.5))
gauss[, dens := dnorm(T, 0, sd(null_T))]
lab_d <- c(gauss = "Gaussian curve", obs = bquote(bold(T[n] == .(sprintf("%.1f", T_obs)))))
fd <- ggplot(data.table(T = null_T, panel = "(d) Symmetry test"), aes(T)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 5, boundary = 0, fill = "grey75",
                 colour = "grey45", linewidth = 0.2, alpha = 0.7) +
  geom_line(data = gauss, aes(T, dens, colour = "gauss", linetype = "gauss"), linewidth = 0.9) +
  geom_vline(data = data.table(x = T_obs), aes(xintercept = x, colour = "obs", linetype = "obs"), linewidth = 0.9,
             key_glyph = "path") +
  scale_colour_manual(values = c(gauss = COL_NULL, obs = "black"), labels = lab_d, name = NULL) +
  scale_linetype_manual(values = c(gauss = "solid", obs = "dashed"), labels = lab_d, name = NULL) +
  facet_wrap(~panel) +
  scale_x_continuous(breaks = seq(-50, 150, by = 50)) +
  coord_cartesian(xlim = c(-68, 146), ylim = c(0, 0.036)) +
  labs(x = expression(bold("test statistic T"[n])), y = "density") +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification = c(0, 1),
        legend.direction = "vertical", legend.key.width = unit(1.1, "cm"), legend.key.height = unit(0.4, "cm"),
        legend.text = element_text(size = 9), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank())
ggsave(file.path(path_fig, "fig_gila.pdf"),
       (fa + fb) / (fc + fd),
       width = FIG_WIDTH, height = 5, device = cairo_pdf)
