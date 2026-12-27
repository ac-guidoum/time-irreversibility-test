## Functions used in the simulations and in the applications.
## Model: X_t = X_0 + beta t + gamma W_t^H, observed at t = 0, 1, ..., n.
## The notation is that of Sections 2 and 3 of the paper.

## Simulation of fractional Gaussian noise (exact, Davies-Harte)
fgn_dh <- function(n, H) {
  kk <- 0:n
  r <- 0.5 * ((kk + 1)^(2 * H) - 2 * kk^(2 * H) + abs(kk - 1)^(2 * H))
  ## circulant embedding, length 2n
  cc <- c(r, r[n:2])
  m <- length(cc)
  lam <- Re(fft(cc))
  lam[lam < 0] <- 0
  w <- complex(real = rnorm(m), imaginary = rnorm(m))
  Re(fft(sqrt(lam / m) * w))[1:n]
}

## path X_0, ..., X_n of fBm with drift
fbm_drift <- function(n, H, beta = 0, gamma = 1, increments = NULL) {
  if (is.null(increments)) increments <- fgn_dh(n, H)
  c(0, cumsum(beta + gamma * increments))
}

## One-sided moments pi_p(theta) = E(((Z + theta)^+)^p)  (Lemma 1)
pi_p <- function(p, theta) {
  if (p == 0) return(pnorm(theta))
  if (p == 1) return(theta * pnorm(theta) + dnorm(theta))
  vapply(theta, function(th)
    integrate(function(z) (z + th)^p * dnorm(z), lower = -th, upper = Inf,
              rel.tol = 1e-10)$value, numeric(1))
}

## closed form (14):  pi_p^{(q)}(0) = Gamma(p+1) / (2^{(p-q)/2+1} Gamma(1+(p-q)/2))
dpi0 <- function(p, q) {
  a <- 1 + (p - q) / 2
  ifelse(a <= 0 & abs(a - round(a)) < 1e-12, 0,
         gamma(p + 1) / (2^((p - q) / 2 + 1) * gamma(a)))
}

## weights psi^{(q)}(0)^2 / q!  for odd q >= 3 (computed on the log scale)
odd_weights <- function(p, Q = 401) {
  q <- seq(3, Q, by = 2)
  a <- 1 + (p - q) / 2
  pole <- a <= 0 & abs(a - round(a)) < 1e-12
  logabs <- lgamma(p + 1) - lgamma(ifelse(pole, 0.5, a)) -
    ((p - q) / 2 + 1) * log(2) + log(2)
  w <- exp(2 * logabs - lgamma(q + 1))
  w[pole] <- 0
  list(q = q, w = w)
}

## V_3(p) = E|Z|^{2p} - c_1^2   (Lemma 3, part (c))
V3 <- function(p) 2^p * gamma(p + 0.5) / sqrt(pi) - (2 * dpi0(p, 1))^2

## E|Z|^p
mu_abs <- function(p) 2^(p / 2) * gamma((p + 1) / 2) / sqrt(pi)

## correlation of the normalized lag-k increments, eq. (3)
rho_k <- function(r, H, k = 1) {
  x <- abs(r) / k
  0.5 * (abs(x + 1)^(2 * H) - 2 * x^(2 * H) + abs(x - 1)^(2 * H))
}

## Asymptotic variance of sqrt(N) B_{n,k}(p) divided by gamma^{2p}
## N = Inf : limit sigma_B^2 of the main theorem (analytic tail for q = 3)
## N finite: sum over |r| < N with weights (1 - |r|/N)
sigma2_B <- function(p, H, k = 1, N = Inf, R = 2e5) {
  ow <- odd_weights(p)
  if (is.finite(N)) {
    r <- seq_len(N - 1); lam <- 1 - r / N
  } else {
    if (H >= 5 / 6) return(Inf)
    r <- seq_len(R); lam <- rep(1, R)
  }
  rho <- rho_k(r, H, k)
  pw <- rho^3
  tot <- 0
  for (i in seq_along(ow$q)) {
    if (i > 1) pw <- pw * rho * rho
    tot <- tot + ow$w[i] * sum(lam * pw)
  }
  ## tail r > R of the q = 3 term
  if (!is.finite(N)) {
    a <- 3 * (2 * H - 2)
    C <- (H * (2 * H - 1) * k^(2 - 2 * H))^3
    tot <- tot + ow$w[1] * C * R^(a + 1) / (-(a + 1))
  }
  k^(2 * p * H) * (V3(p) + 2 * tot)
}

## Statistics computed on a path
g_p <- function(x, p) sign(x) * abs(x)^p

ols_slope <- function(x, y) {
  xc <- x - mean(x)
  sum(xc * (y - mean(y))) / sum(xc^2)
}

## B_{n,1}(p) (scaled by sqrt(N)), centered estimator of (H, log gamma),
## naive one-sided estimators (falls, rises) and second-order quadratic variations
stats_path <- function(X, p, K = 10) {
  n <- length(X) - 1
  bh <- (X[n + 1] - X[1]) / n
  lk <- log(seq_len(K))
  la <- lm <- lp <- numeric(K)
  B <- NA_real_
  for (k in seq_len(K)) {
    d <- X[(k + 1):(n + 1)] - X[1:(n + 1 - k)]
    dc <- d - k * bh
    if (k == 1) B <- sqrt(length(dc)) * mean(g_p(dc, p))
    la[k] <- log(mean(abs(dc)^p)) / p
    vm <- mean(pmax(-d, 0)^p); vp <- mean(pmax(d, 0)^p)
    lm[k] <- if (vm > 0) log(vm) / p else NA
    lp[k] <- if (vp > 0) log(vp) / p else NA
  }
  HA <- ols_slope(lk, la)
  lgA <- mean(la) - HA * mean(lk) - log(mu_abs(p)) / p
  Hm <- if (all(is.finite(lm))) ols_slope(lk, lm) else NA
  Hp <- if (all(is.finite(lp))) ols_slope(lk, lp) else NA
  V <- function(a) mean((X[(2 * a + 1):(n + 1)] - 2 * X[(a + 1):(n + 1 - a)] + X[1:(n + 1 - 2 * a)])^2)
  Hqv <- 0.5 * log2(V(2) / V(1))
  c(B = B, H_centred = HA, log_gamma = lgA, H_naive_minus = Hm,
    H_naive_plus = Hp, H_qv2 = Hqv)
}

## drift-induced bias of the naive one-sided slope (proposition "Drift-induced bias")
naive_bias <- function(H, beta_over_gamma, K = 10, side = c("minus", "plus"), p = 1.5) {
  side <- match.arg(side)
  lk <- log(seq_len(K))
  w <- (lk - mean(lk)) / sum((lk - mean(lk))^2)
  th <- beta_over_gamma * seq_len(K)^(1 - H)
  s <- if (side == "minus") -1 else 1
  sum(w * log(pi_p(p, s * th)) / p)
}

## Symmetry test (corollary "Symmetry test")
## sigma2_B on a grid of H, for interpolation at the estimated H
sigma2_grid <- function(p, N, k = 1, H_grid = seq(0.01, 0.95, by = 0.005)) {
  ## evaluate before export to the workers
  force(p); force(N); force(k)
  s2 <- future.apply::future_sapply(H_grid, function(h) sigma2_B(p, h, k = k, N = N),
                                    future.seed = TRUE,
                                    future.globals = c("sigma2_B", "odd_weights", "rho_k",
                                                       "V3", "dpi0", "p", "k", "N"))
  list(H = H_grid, s2 = s2)
}

## T_n from the output of stats_path (vectorized over replications)
T_stat <- function(B, H_hat, log_gamma_hat, p, grid) {
  s2 <- approx(grid$H, grid$s2, xout = pmin(pmax(H_hat, min(grid$H)), max(grid$H)))$y
  B / sqrt(s2 * exp(2 * p * log_gamma_hat))
}

## p-value and decision for an observed series
symmetry_test <- function(X, p = 1.5, K = 10, alpha = 0.05) {
  st <- stats_path(X, p, K)
  N <- length(X) - 1
  grid <- list(H = seq(0.01, 0.95, by = 0.01))
  grid$s2 <- vapply(grid$H, function(h) sigma2_B(p, h, N = N), numeric(1))
  Tn <- T_stat(st["B"], st["H_centred"], st["log_gamma"], p, grid)
  c(st, T = unname(Tn), p_value = 2 * pnorm(-abs(unname(Tn))))
}

## Asymmetric DFA (Alvarez-Ramirez et al., 2009): H^+ - H^-
adfa_dH <- function(X) {
  x <- diff(X)
  y <- cumsum(x - mean(x))
  n <- length(y)
  scales <- 2^(3:floor(log2(n / 8)))
  Fp <- Fm <- numeric(length(scales))
  for (i in seq_along(scales)) {
    s <- scales[i]; m <- n %/% s
    Y <- matrix(y[1:(m * s)], nrow = m, byrow = TRUE)
    t <- seq_len(s) - (s + 1) / 2
    Yc <- Y - rowMeans(Y)
    b <- drop(Yc %*% t) / sum(t^2)
    F2 <- rowMeans((Yc - outer(b, t))^2)
    Fp[i] <- sqrt(mean(F2[b > 0])); Fm[i] <- sqrt(mean(F2[b < 0]))
  }
  ols_slope(log(scales), log(Fp)) - ols_slope(log(scales), log(Fm))
}

## asymmetric alternative: xi + a (xi^2 - 1), normalized to unit variance
alt_increments <- function(n, H, a) {
  xi <- fgn_dh(n, H)
  (xi + a * (xi^2 - 1)) / sqrt(1 + 2 * a^2)
}

## scale asymmetry: positive values multiplied by 1 + a, negative ones by 1 - a
alt_scale <- function(n, H, a) {
  xi <- fgn_dh(n, H)
  xi + a * (abs(xi) - sqrt(2 / pi))
}

## Statistics for several orders p on the same path (as stats_path())
stats_multi <- function(X, P, K = 10) {
  n <- length(X) - 1
  bh <- (X[n + 1] - X[1]) / n
  lk <- log(seq_len(K))
  la <- matrix(0, K, length(P))
  B <- numeric(length(P))
  for (k in seq_len(K)) {
    dc <- X[(k + 1):(n + 1)] - X[1:(n + 1 - k)] - k * bh
    l <- log(abs(dc))
    for (j in seq_along(P)) {
      ap <- exp(P[j] * l)
      la[k, j] <- log(mean(ap)) / P[j]
      if (k == 1) B[j] <- sqrt(n) * mean(sign(dc) * ap)
    }
  }
  H <- apply(la, 2, function(y) ols_slope(lk, y))
  cbind(p = P, B = B, H = H, lg = colMeans(la) - H * mean(lk) - log(mu_abs(P)) / P)
}

## Bootstrap version of the symmetry test (non-Gaussian increments)
## Null model: odd increasing transformation of fractional Gaussian noise
ratio_R <- function(y, p = 1.5) {
  d <- y - mean(y)
  a <- abs(d)
  ap <- if (p == 1.5) a * sqrt(a) else a^p
  sum(sign(d) * ap) / sum(ap)
}

## bootstrap values of a statistic; one FFT gives two independent samples
boot_values <- function(y, B, stat, p = 1.5, K = 10) {
  n <- length(y)
  ns <- qnorm(rank(y) / (n + 1))
  h <- min(max(stats_multi(c(0, cumsum(ns)), p, K)[1, "H"], 0.02), 0.98)
  d <- y - mean(y)
  q <- sort(c(d, -d))
  r <- rho_k(0:n, h)
  cc <- c(r, r[n:2])
  m <- length(cc)
  sl <- sqrt(pmax(Re(fft(cc)), 0) / m)
  out <- vapply(seq_len(ceiling(B / 2)), function(b) {
    f <- fft(sl * complex(real = rnorm(m), imaginary = rnorm(m)))[1:n]
    c(stat(q[pmax(1, ceiling(pnorm(Re(f)) * 2 * n))]),
      stat(q[pmax(1, ceiling(pnorm(Im(f)) * 2 * n))]))
  }, numeric(2 * length(stat(y))))
  matrix(out, nrow = length(stat(y)))[, seq_len(B), drop = FALSE]
}

## bootstrap values of R_n
boot_ratio <- function(y, B, p = 1.5, K = 10)
  as.vector(boot_values(y, B, function(z) ratio_R(z, p), p, K))

boot_pvalue <- function(y, B = 199, p = 1.5, K = 10) {
  (1 + sum(abs(boot_ratio(y, B, p, K)) >= abs(ratio_R(y, p)))) / (B + 1)
}

## R_n, skewness and difference between the proportions of rises and falls,
## all computed on the centered increments
simple_stats <- function(y) {
  d <- y - mean(y)
  c(ratio = ratio_R(y), skewness = mean(d^3) / mean(d^2)^1.5, sign = mean(sign(d)))
}

## p-values of these statistics with the same bootstrap samples
boot_pvalue_simple <- function(y, B = 199) {
  s <- abs(boot_values(y, B, simple_stats))
  (1 + rowSums(s >= abs(simple_stats(y)))) / (B + 1)
}

## same p-value with the bootstrap samples computed in parallel (data analysis)
boot_pvalue_par <- function(y, seed, chunks = 20, size = 500, p = 1.5, K = 10) {
  ## evaluate before export to the workers
  force(y)
  r <- unlist(future.apply::future_lapply(seq_len(chunks), function(i) boot_ratio(y, size, p, K),
    future.seed = seed,
    future.globals = c("boot_ratio", "boot_values", "stats_multi", "ratio_R", "rho_k", "ols_slope", "mu_abs",
                       "y", "size", "p", "K")))
  (1 + sum(abs(r) >= abs(ratio_R(y, p)))) / (length(r) + 1)
}

## Directed visibility graphs (Lacasa et al., 2012): Kullback-Leibler
## divergence between the out- and in-degree distributions
degree_kld <- function(out, inn) {
  m <- max(out, inn) + 1
  a <- tabulate(out + 1, m) / length(out)
  b <- tabulate(inn + 1, m) / length(inn)
  k <- a > 0 & b > 0
  sum(a[k] * log(a[k] / b[k]))
}

## horizontal visibility graph (stack algorithm)
hvg_kld <- function(x) {
  n <- length(x)
  out <- inn <- st <- integer(n)
  top <- 0L
  for (j in seq_len(n)) {
    while (top > 0L) {
      i <- st[top]
      out[i] <- out[i] + 1L
      inn[j] <- inn[j] + 1L
      if (x[i] > x[j]) break
      top <- top - 1L
    }
    top <- top + 1L
    st[top] <- j
  }
  degree_kld(out, inn)
}

## natural visibility graph: the maximum of a segment separates its two sides
nvg_degrees <- function(x) {
  n <- length(x)
  out <- inn <- integer(n)
  lo <- hi <- integer(n + 1)
  lo[1] <- 1L
  hi[1] <- n
  top <- 1L
  while (top > 0L) {
    l <- lo[top]
    h <- hi[top]
    top <- top - 1L
    if (l >= h) next
    m <- l - 1L + which.max(x[l:h])
    if (m < h) {
      s <- (x[(m + 1L):h] - x[m]) / seq_len(h - m)
      v <- m + which(s > c(-Inf, cummax(s)[-length(s)]))
      out[m] <- out[m] + length(v)
      inn[v] <- inn[v] + 1L
      top <- top + 1L
      lo[top] <- m + 1L
      hi[top] <- h
    }
    if (m > l) {
      s <- (x[(m - 1L):l] - x[m]) / seq_len(m - l)
      v <- m - which(s > c(-Inf, cummax(s)[-length(s)]))
      inn[m] <- inn[m] + length(v)
      out[v] <- out[v] + 1L
      top <- top + 1L
      lo[top] <- l
      hi[top] <- m - 1L
    }
  }
  list(out = out, inn = inn)
}
nvg_kld <- function(x) {
  d <- nvg_degrees(x)
  degree_kld(d$out, d$inn)
}

## exponent of the degree distribution P(k) ~ k^(-g) of the natural visibility
## graph for k >= kmin, by maximum likelihood (Cadiz et al., 2025)
nvg_exponent <- function(x, kmin = 7) {
  d <- nvg_degrees(x)
  k <- d$out + d$inn
  k <- k[k >= kmin]
  1 + length(k) / sum(log(k / (kmin - 0.5)))
}

## Parallel Monte Carlo driver: each design point is split into chunks
## of replications; fun(d, m) returns a matrix with m rows
run_chunks <- function(design, fun, file, seed, rerun = FALSE, size = 50, vars = NULL) {
  f <- file.path(path_res, file)
  if (!rerun && file.exists(f)) return(readRDS(f))
  t0 <- Sys.time()
  jobs <- rep(seq_len(nrow(design)), times = ceiling(design$M / size))
  glob <- c(as.character(lsf.str(envir = globalenv())), "design", "fun", "jobs", "size", vars)
  out <- future.apply::future_lapply(seq_along(jobs), function(j)
    cbind(i = jobs[j], fun(design[jobs[j], ], size)),
    future.seed = seed, future.globals = glob, future.scheduling = 4,
    future.packages = "data.table")
  res <- list(design = design, res = data.table::as.data.table(do.call(rbind, out)))
  saveRDS(res, f)
  cat(sprintf("%s: %.0f s\n", file, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  res
}
