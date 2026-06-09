## ============================================================
## Section 6: CATE estimation and local overlap
## Main simulation and Figure 3
## ============================================================

set.seed(123)

library(ggplot2)
library(patchwork)

fig_dir <- "figures"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

expit <- function(z) {
  1 / (1 + exp(-z))
}

make_dat <- function(n = 2000, gamma = 0.5, sigma = 1) {
  x <- runif(n, -1, 1)
  
  e <- expit(gamma * x)
  
  mu0 <- 2 + x + 2 * x^2
  tau <- 1 + 0.8 * sin(pi * x)
  
  a <- rbinom(n, size = 1, prob = e)
  y <- mu0 + a * tau + rnorm(n, mean = 0, sd = sigma)
  
  ## Oracle marginal outcome regression:
  ## m(x) = E(Y | X = x) = mu0(x) + e(x) tau(x)
  m <- mu0 + e * tau
  
  data.frame(
    x = x,
    a = a,
    y = y,
    e = e,
    m = m,
    mu0 = mu0,
    tau = tau,
    gamma = gamma
  )
}

local_r_oracle <- function(dat, grid, h = 0.15) {
  u <- dat$y - dat$m
  v <- dat$a - dat$e
  
  out <- lapply(grid, function(x0) {
    w <- exp(-0.5 * ((dat$x - x0) / h)^2)
    
    num <- sum(w * v * u)
    den <- sum(w * v^2)
    
    ## Normalized local treatment-residual variation.
    info <- den / sum(w)
    
    ## Group-specific local effective sample sizes.
    w1 <- w * (dat$a == 1)
    w0 <- w * (dat$a == 0)
    
    n_eff_1 <- sum(w1)^2 / sum(w1^2)
    n_eff_0 <- sum(w0)^2 / sum(w0^2)
    
    data.frame(
      x = x0,
      tau_hat = num / den,
      info = info,
      den = den,
      n_eff_1 = n_eff_1,
      n_eff_0 = n_eff_0
    )
  })
  
  do.call(rbind, out)
}

theta_h <- function(x0, gamma = 0.5, h = 0.15, n_grid = 20001) {
  xs <- seq(-1, 1, length.out = n_grid)
  
  e <- expit(gamma * xs)
  tau <- 1 + 0.8 * sin(pi * xs)
  
  w <- exp(-0.5 * ((xs - x0) / h)^2)
  comp <- e * (1 - e)
  
  sum(w * comp * tau) / sum(w * comp)
}

theta_grid <- function(grid, gamma = 0.5, h = 0.15) {
  data.frame(
    x = grid,
    theta = sapply(grid, theta_h, gamma = gamma, h = h),
    gamma = gamma
  )
}

## ------------------------------------------------------------
## Generate data
## ------------------------------------------------------------

grid <- seq(-0.95, 0.95, length.out = 100)

dat_good <- make_dat(n = 2000, gamma = 0.5)
dat_poor <- make_dat(n = 2000, gamma = 4)

dat_all <- rbind(dat_good, dat_poor)
dat_all$gamma_label <- factor(
  paste0("gamma = ", dat_all$gamma),
  levels = c("gamma = 0.5", "gamma = 4")
)

## ------------------------------------------------------------
## Oracle local R-learner estimates
## ------------------------------------------------------------

h_main <- 0.15

est_good <- local_r_oracle(dat_good, grid = grid, h = h_main)
est_good$gamma <- 0.5

est_poor <- local_r_oracle(dat_poor, grid = grid, h = h_main)
est_poor$gamma <- 4

est <- rbind(est_good, est_poor)
est$tau_true <- 1 + 0.8 * sin(pi * est$x)
est$gamma_label <- factor(
  paste0("gamma = ", est$gamma),
  levels = c("gamma = 0.5", "gamma = 4")
)

theta_good <- theta_grid(grid, gamma = 0.5, h = h_main)
theta_poor <- theta_grid(grid, gamma = 4, h = h_main)

theta <- rbind(theta_good, theta_poor)
theta$gamma_label <- factor(
  paste0("gamma = ", theta$gamma),
  levels = c("gamma = 0.5", "gamma = 4")
)

## ------------------------------------------------------------
## Data for propensity score curves
## ------------------------------------------------------------

curve_dat <- do.call(
  rbind,
  lapply(c(0.5, 4), function(gamma) {
    xs <- seq(-1, 1, length.out = 400)
    
    data.frame(
      x = xs,
      e = expit(gamma * xs),
      gamma = gamma
    )
  })
)

curve_dat$gamma_label <- factor(
  paste0("gamma = ", curve_dat$gamma),
  levels = c("gamma = 0.5", "gamma = 4")
)

## ------------------------------------------------------------
## Data for CATE curves
## ------------------------------------------------------------

plot_tau <- merge(
  est,
  theta,
  by = c("x", "gamma", "gamma_label"),
  all.x = TRUE
)

tau_long <- rbind(
  data.frame(
    x = plot_tau$x,
    gamma_label = plot_tau$gamma_label,
    curve = "true CATE: tau(x)",
    value = plot_tau$tau_true
  ),
  data.frame(
    x = plot_tau$x,
    gamma_label = plot_tau$gamma_label,
    curve = "local target: theta_h(x)",
    value = plot_tau$theta
  ),
  data.frame(
    x = plot_tau$x,
    gamma_label = plot_tau$gamma_label,
    curve = "oracle estimate: tau_hat_h(x)",
    value = plot_tau$tau_hat
  )
)

tau_long$curve <- factor(
  tau_long$curve,
  levels = c(
    "true CATE: tau(x)",
    "local target: theta_h(x)",
    "oracle estimate: tau_hat_h(x)"
  )
)

## ------------------------------------------------------------
## Figure 3: propensity score, CATE estimate, local information
## ------------------------------------------------------------

p_e <- ggplot() +
  geom_line(
    data = curve_dat,
    aes(x = x, y = e),
    linewidth = 0.8
  ) +
  geom_point(
    data = dat_all,
    aes(x = x, y = a),
    position = position_jitter(width = 0, height = 0.025),
    alpha = 0.25,
    size = 0.5
  ) +
  facet_wrap(~ gamma_label, nrow = 1) +
  labs(
    x = NULL,
    y = "A and e(x)",
    title = "(a) "
  ) +
  theme_bw(base_size = 11)

p_tau <- ggplot(
  tau_long,
  aes(x = x, y = value, linetype = curve)
) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ gamma_label, nrow = 1) +
  labs(
    x = NULL,
    y = "CATE",
    title = "(b) ",
    linetype = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

p_info <- ggplot(
  est,
  aes(x = x, y = info)
) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ gamma_label, nrow = 1) +
  labs(
    x = "x",
    y = "local residual variation",
    title = "(c) "
  ) +
  theme_bw(base_size = 11)

fig3 <- p_e / p_tau / p_info +
  plot_layout(heights = c(1, 1.35, 1)) #+
  #plot_annotation(title = "Local overlap and stability of CATE estimation")

print(fig3)

ggsave(
  filename = file.path(fig_dir, "fig3_overlap_oracle.pdf"),
  plot = fig3,
  width = 8.5,
  height = 8.0,
  units = "in"
)

ggsave(
  filename = file.path(fig_dir, "fig3_overlap_oracle.png"),
  plot = fig3,
  width = 8.5,
  height = 8.0,
  units = "in",
  dpi = 300
)

## ============================================================
## Supplementary figure: local effective sample sizes
## ============================================================

eff_long <- rbind(
  data.frame(
    x = est$x,
    gamma_label = est$gamma_label,
    group = "treated",
    n_eff = est$n_eff_1
  ),
  data.frame(
    x = est$x,
    gamma_label = est$gamma_label,
    group = "control",
    n_eff = est$n_eff_0
  )
)

eff_long$group <- factor(
  eff_long$group,
  levels = c("treated", "control")
)

fig_neff <- ggplot(
  eff_long,
  aes(x = x, y = n_eff, linetype = group)
) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ gamma_label, nrow = 1) +
  labs(
    x = "x",
    y = "local effective sample size",
    #title = "Group-specific local effective sample sizes",
    linetype = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(fig_neff)

ggsave(
  filename = file.path(fig_dir, "fig_neff_overlap.pdf"),
  plot = fig_neff,
  width = 8.5,
  height = 4.0,
  units = "in"
)

ggsave(
  filename = file.path(fig_dir, "fig_neff_overlap.png"),
  plot = fig_neff,
  width = 8.5,
  height = 4.0,
  units = "in",
  dpi = 300
)

## ============================================================
## Estimated nuisance version with cross-fitting
## ============================================================

crossfit_residuals <- function(dat, K = 5, df_e = 5, df_m = 8) {
  n <- nrow(dat)
  fold <- sample(rep(seq_len(K), length.out = n))
  
  e_hat <- rep(NA_real_, n)
  m_hat <- rep(NA_real_, n)
  
  for (k in seq_len(K)) {
    train <- fold != k
    test <- fold == k
    
    fit_e <- glm(
      a ~ splines::ns(x, df = df_e),
      data = dat[train, ],
      family = binomial()
    )
    
    fit_m <- lm(
      y ~ splines::ns(x, df = df_m),
      data = dat[train, ]
    )
    
    e_hat[test] <- predict(
      fit_e,
      newdata = dat[test, ],
      type = "response"
    )
    
    m_hat[test] <- predict(
      fit_m,
      newdata = dat[test, ]
    )
  }
  
  ## Truncate estimated propensity scores to avoid numerical instability.
  e_hat <- pmin(pmax(e_hat, 0.01), 0.99)
  
  dat$e_hat <- e_hat
  dat$m_hat <- m_hat
  dat$u_hat <- dat$y - dat$m_hat
  dat$v_hat <- dat$a - dat$e_hat
  
  dat
}

local_r_estimated <- function(dat, grid, h = 0.15) {
  out <- lapply(grid, function(x0) {
    w <- exp(-0.5 * ((dat$x - x0) / h)^2)
    
    num <- sum(w * dat$v_hat * dat$u_hat)
    den <- sum(w * dat$v_hat^2)
    
    info <- den / sum(w)
    
    data.frame(
      x = x0,
      tau_hat = num / den,
      info = info,
      den = den
    )
  })
  
  do.call(rbind, out)
}

set.seed(123)

dat_good_cf <- crossfit_residuals(dat_good, K = 5)
dat_poor_cf <- crossfit_residuals(dat_poor, K = 5)

est_good_cf <- local_r_estimated(dat_good_cf, grid = grid, h = h_main)
est_good_cf$gamma <- 0.5

est_poor_cf <- local_r_estimated(dat_poor_cf, grid = grid, h = h_main)
est_poor_cf$gamma <- 4

est_cf <- rbind(est_good_cf, est_poor_cf)
est_cf$tau_true <- 1 + 0.8 * sin(pi * est_cf$x)
est_cf$gamma_label <- factor(
  paste0("gamma = ", est_cf$gamma),
  levels = c("gamma = 0.5", "gamma = 4")
)

## ------------------------------------------------------------
## Plot: oracle nuisance vs estimated nuisance
## ------------------------------------------------------------

nuisance_long <- rbind(
  data.frame(
    x = est$x,
    gamma_label = est$gamma_label,
    curve = "true CATE: tau(x)",
    value = est$tau_true
  ),
  data.frame(
    x = est$x,
    gamma_label = est$gamma_label,
    curve = "oracle nuisance",
    value = est$tau_hat
  ),
  data.frame(
    x = est_cf$x,
    gamma_label = est_cf$gamma_label,
    curve = "estimated nuisance with cross-fitting",
    value = est_cf$tau_hat
  )
)

nuisance_long$curve <- factor(
  nuisance_long$curve,
  levels = c(
    "true CATE: tau(x)",
    "oracle nuisance",
    "estimated nuisance with cross-fitting"
  )
)

fig_nuisance <- ggplot(
  nuisance_long,
  aes(x = x, y = value, linetype = curve)
) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ gamma_label, nrow = 1) +
  labs(
    x = "x",
    y = "CATE",
    title = "Oracle nuisance and estimated nuisance versions",
    linetype = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(fig_nuisance)

ggsave(
  filename = file.path(fig_dir, "fig_nuisance_comparison.pdf"),
  plot = fig_nuisance,
  width = 8.5,
  height = 4.5,
  units = "in"
)

ggsave(
  filename = file.path(fig_dir, "fig_nuisance_comparison.png"),
  plot = fig_nuisance,
  width = 8.5,
  height = 4.5,
  units = "in",
  dpi = 300
)

## ============================================================
## Bandwidth sensitivity analysis
## ============================================================

h_values <- c(0.08, 0.15, 0.30)

estimate_for_bandwidths <- function(dat, gamma_value, grid, h_values) {
  out <- lapply(h_values, function(h) {
    tmp <- local_r_oracle(dat, grid = grid, h = h)
    tmp$h <- h
    tmp$gamma <- gamma_value
    tmp
  })
  
  do.call(rbind, out)
}

est_bw_good <- estimate_for_bandwidths(
  dat = dat_good,
  gamma_value = 0.5,
  grid = grid,
  h_values = h_values
)

est_bw_poor <- estimate_for_bandwidths(
  dat = dat_poor,
  gamma_value = 4,
  grid = grid,
  h_values = h_values
)

est_bw <- rbind(est_bw_good, est_bw_poor)

est_bw$gamma_label <- factor(
  paste0("gamma = ", est_bw$gamma),
  levels = c("gamma = 0.5", "gamma = 4")
)

est_bw$h_label <- factor(
  paste0("h = ", est_bw$h),
  levels = paste0("h = ", h_values)
)

hat_bw <- data.frame(
  x = est_bw$x,
  gamma_label = est_bw$gamma_label,
  h_label = est_bw$h_label,
  curve = "oracle estimate",
  value = est_bw$tau_hat
)

true_bw_base <- unique(est_bw[, c("x", "gamma_label", "h_label")])

true_bw <- data.frame(
  x = true_bw_base$x,
  gamma_label = true_bw_base$gamma_label,
  h_label = true_bw_base$h_label,
  curve = "true CATE",
  value = 1 + 0.8 * sin(pi * true_bw_base$x)
)

bw_long <- rbind(true_bw, hat_bw)

bw_long$curve <- factor(
  bw_long$curve,
  levels = c("true CATE", "oracle estimate")
)

fig_bandwidth <- ggplot(
  bw_long,
  aes(x = x, y = value, linetype = curve)
) +
  geom_line(linewidth = 0.8) +
  facet_grid(h_label ~ gamma_label) +
  labs(
    x = "x",
    y = "CATE",
    title = "Sensitivity of local CATE estimates to bandwidth",
    linetype = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(fig_bandwidth)

ggsave(
  filename = file.path(fig_dir, "fig_bandwidth_sensitivity.pdf"),
  plot = fig_bandwidth,
  width = 8.5,
  height = 7.0,
  units = "in"
)

ggsave(
  filename = file.path(fig_dir, "fig_bandwidth_sensitivity.png"),
  plot = fig_bandwidth,
  width = 8.5,
  height = 7.0,
  units = "in",
  dpi = 300
)

## ============================================================
## Supplementary experiment: discontinuous CATE and smoothing
## ============================================================

make_dat_step <- function(n = 2000, sigma = 1) {
  x <- runif(n, -1, 1)
  
  e <- rep(0.5, n)
  
  mu0 <- 2 + x + 2 * x^2
  tau <- 1 + 2 * (x > 0)
  
  a <- rbinom(n, size = 1, prob = e)
  y <- mu0 + a * tau + rnorm(n, mean = 0, sd = sigma)
  
  ## Oracle marginal outcome regression.
  m <- mu0 + e * tau
  
  data.frame(
    x = x,
    a = a,
    y = y,
    e = e,
    m = m,
    mu0 = mu0,
    tau = tau,
    gamma = 0
  )
}

theta_h_step <- function(x0, h = 0.15, n_grid = 20001) {
  xs <- seq(-1, 1, length.out = n_grid)
  
  e <- rep(0.5, n_grid)
  tau <- 1 + 2 * (xs > 0)
  
  w <- exp(-0.5 * ((xs - x0) / h)^2)
  comp <- e * (1 - e)
  
  sum(w * comp * tau) / sum(w * comp)
}

set.seed(123)

dat_step <- make_dat_step(n = 2000)
grid_step <- seq(-0.95, 0.95, length.out = 150)

step_est <- do.call(
  rbind,
  lapply(h_values, function(h) {
    tmp <- local_r_oracle(dat_step, grid = grid_step, h = h)
    tmp$h <- h
    tmp
  })
)

step_theta <- do.call(
  rbind,
  lapply(h_values, function(h) {
    data.frame(
      x = grid_step,
      theta = sapply(grid_step, theta_h_step, h = h),
      h = h
    )
  })
)

step_est$h_label <- factor(
  paste0("h = ", step_est$h),
  levels = paste0("h = ", h_values)
)

step_theta$h_label <- factor(
  paste0("h = ", step_theta$h),
  levels = paste0("h = ", h_values)
)

step_long <- rbind(
  data.frame(
    x = step_est$x,
    h_label = step_est$h_label,
    curve = "true CATE",
    value = 1 + 2 * (step_est$x > 0)
  ),
  data.frame(
    x = step_theta$x,
    h_label = step_theta$h_label,
    curve = "local target: theta_h(x)",
    value = step_theta$theta
  ),
  data.frame(
    x = step_est$x,
    h_label = step_est$h_label,
    curve = "oracle estimate",
    value = step_est$tau_hat
  )
)

step_long$curve <- factor(
  step_long$curve,
  levels = c(
    "true CATE",
    "local target: theta_h(x)",
    "oracle estimate"
  )
)

fig_step <- ggplot(
  step_long,
  aes(x = x, y = value, linetype = curve)
) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ h_label, nrow = 1) +
  labs(
    x = "x",
    y = "CATE",
    title = "Discontinuous CATE and smoothing by local regression",
    linetype = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(fig_step)

ggsave(
  filename = file.path(fig_dir, "fig_step_cate_smoothing.pdf"),
  plot = fig_step,
  width = 8.5,
  height = 4.5,
  units = "in"
)

ggsave(
  filename = file.path(fig_dir, "fig_step_cate_smoothing.png"),
  plot = fig_step,
  width = 8.5,
  height = 4.5,
  units = "in",
  dpi = 300
)