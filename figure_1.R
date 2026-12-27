## Introduction, Figure 1: gap between the exponents of the rises and falls
## for the global temperature, the Nile and the Gila River.
## The data are prepared as in application_1.R, application_2.R and application_3.R.

source("loadpackages.R")
source("main_functions.R")

P <- 1.5

## one-sided moments of the changes over k steps, without centering
moments <- function(k, X, p) {
  v <- X[(k + 1):length(X)] - X[1:(length(X) - k)]
  c(k = k, rises = mean(pmax(v, 0)^p)^(1 / p), falls = mean(pmax(-v, 0)^p)^(1 / p))
}

hc <- fread(file.path("data", "HadCRUT.5.2.0.0.analysis.summary_series.global.monthly.csv"))
setnames(hc, 1:2, c("time", "anomaly"))
X_temp <- hc[as.numeric(substr(time, 1, 4)) >= 1970, anomaly]

y_nile <- 0.1 * as.numeric(datasets::Nile)
X_nile <- c(0, cumsum(y_nile - mean(y_nile)))

d <- fread(file.path("data", "gila_daily_09430500.csv"))
d[, date := as.Date(date)]
d[, run := cumsum(c(1, diff(as.integer(date)) != 1))]
d <- d[run == d[, .N, by = run][which.max(N), run]]
w <- 2 * pi * outer(as.integer(format(d$date, "%j")) / 365.25, 1:4)
X_gila <- unname(residuals(lm(log(d$discharge_cfs * 0.0283168) ~ cbind(cos(w), sin(w)))))

X_all <- list(X_temp, X_nile, X_gila)
K_all <- c(10, 40, 10)
job <- rbindlist(lapply(1:3, function(i) data.table(i = i, k = seq_len(K_all[i]))))
M <- future.apply::future_lapply(seq_len(nrow(job)), function(j) moments(job$k[j], X_all[[job$i[j]]], P),
                                 future.globals = c("job", "moments", "X_all", "P"),
                                 future.packages = "data.table")
M <- cbind(i = job$i, as.data.table(do.call(rbind, M)))
H <- M[, .(rises = ols_slope(log(k), log(rises)), falls = ols_slope(log(k), log(falls))), by = i]
H[, gap := rises - falls]
print(H, digits = 3)

name <- c("(a) Global temperature", "(b) Nile at Aswan", "(c) Gila River")
unit_k <- c("months", "years", "days")
breaks_y <- list(c(0.06, 0.08, 0.10, 0.12), c(10, 30, 100), c(0.1, 0.2, 0.3))
unit_y <- c("\u00b0C", "km\u00b3", "log flow")
L <- melt(M, id.vars = c("i", "k"), variable.name = "side", value.name = "moment")
L[, panel := name[i]]
G <- H[, .(i, txt = sub("-", "\u2212", sprintf("gap: %.2f", gap)))]
H <- melt(H[, .(i, rises, falls)], id.vars = "i", variable.name = "side", value.name = "slope")
H[, txt := sprintf("%s: slope %.2f", side, slope)]
H[, vj := ifelse(side == "rises", 1.8, 3.3)]

panel_plot <- function(j) {
  ggplot(L[i == j], aes(k, moment, colour = side, shape = side, linetype = side)) +
    geom_point(size = 1.3) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6) +
    geom_text(data = H[i == j], aes(x = 1, y = Inf, label = txt, colour = side, vjust = vj),
               inherit.aes = FALSE, hjust = 0, size = 2.7, fontface = "bold", show.legend = FALSE) +
    geom_text(data = G[i == j], aes(x = 1, y = Inf, label = txt), vjust = 4.8,
               inherit.aes = FALSE, hjust = 0, size = 2.7, fontface = "bold") +
    facet_wrap(~panel) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 20, 40), minor_breaks = NULL) +
    scale_y_log10(breaks = breaks_y[[j]], minor_breaks = NULL, expand = expansion(mult = c(0.05, 0.05))) +
    scale_colour_manual(values = c(rises = COL_UP, falls = COL_DOWN), name = NULL) +
    scale_shape_manual(values = c(rises = 17, falls = 16), name = NULL) +
    scale_linetype_manual(values = c(rises = "dashed", falls = "solid"), name = NULL) +
    labs(x = sprintf("time scale k (%s)", unit_k[j]), y = sprintf("one-sided moment (%s)", unit_y[j]))
}
fig1 <- wrap_plots(lapply(1:3, panel_plot), nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "top", strip.text = element_text(size = 9.5),
        axis.title = element_text(size = 9), axis.text = element_text(size = 8),
        axis.title.y = element_text(margin = margin(0, 2, 0, 0)),
        axis.text.y = element_text(angle = 90, hjust = 0.5, vjust = 0.5, margin = margin(0, 1.5, 0, 0)),
        plot.margin = margin(1, 2, 1, 2))
ggsave(file.path(path_fig, "fig_gap.pdf"), fig1, width = FIG_WIDTH, height = 2.9, device = cairo_pdf)
