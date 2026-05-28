# ============================================================
#  SIMULATION STUDY: Parallel Transport vs. Linear Interpolation
#  Metric: Integrated Squared Error (ISE) across iterations
#  Quiceno & Ortiz (2026)
# ============================================================

set.seed(2026)
library(ggplot2)
library(dplyr)
library(tidyr)

# -------------------------------------------------------
# Core q-exponential functions  (0 < q < 1 convention)
# -------------------------------------------------------
eq_fn  = function(x, q) { b = 1+(1-q)*x; ifelse(b>0, b^(1/(1-q)), 0) }
lnq_fn = function(x, q) (x^(1-q)-1)/(1-q)

dqexp = function(x, lambda, q) {
  b = 1-(1-q)*lambda*x
  (2-q)*lambda*ifelse(b>0, b^(1/(1-q)), 0)
}

rqexp = function(n, lambda, q) {
  u = runif(n)
  (1-(1-u)^((1-q)/(2-q)))/((1-q)*lambda)
}

# MLE for lambda (numerical, fixed q)
mle_lambda = function(x, q) {
  nll = function(lam) {
    if(lam<=0) return(1e10)
    d = dqexp(x, lam, q); d = pmax(d, 1e-300)
    -sum(log(d))
  }
  optim(1/mean(x), nll, method="Brent", lower=1e-5, upper=200)$par
}

# Integrated Squared Error between two densities on a grid
ISE = function(f1, f2, dx) sum((f1 - f2)^2) * dx

# -------------------------------------------------------
# Simulation parameters
# -------------------------------------------------------
q        = 0.75        # fixed, known
N_sim    = 500         # Monte Carlo replications
n_obs    = 200         # observations per window
x_eval   = seq(0.001, 8, length.out = 600)
dx       = diff(range(x_eval)) / length(x_eval)
lam_ref  = 1.0         # reference density for coordinate chart

# True lambda values at endpoints (two observed windows)
lam_A    = 0.6         # window 1 (background seismicity)
lam_B    = 2.4         # window 2 (aftershock period)

# True interpolating parameter (the "ground truth" at t* = 0.5)
t_star   = 0.5

# Ground truth coordinates and lambda at t*
u_A_true = lnq_fn(lam_A / lam_ref, q)
u_B_true = lnq_fn(lam_B / lam_ref, q)
u_true   = (1 - t_star) * u_A_true + t_star * u_B_true
lam_true = lam_ref * eq_fn(u_true, q)   # true lambda at t*

# True density at t* on evaluation grid
f_true   = dqexp(x_eval, lam_true, q)

cat("=== Simulation Study: Parallel Transport vs. Linear Interpolation ===\n")
cat(sprintf("q = %.2f | λ_A = %.2f | λ_B = %.2f | t* = %.2f\n",
            q, lam_A, lam_B, t_star))
cat(sprintf("True λ(t*) via manifold curve = %.4f\n", lam_true))
cat(sprintf("Running %d Monte Carlo replications (n = %d per window)...\n\n",
            N_sim, n_obs))

# -------------------------------------------------------
# Monte Carlo loop
# -------------------------------------------------------
results = lapply(seq_len(N_sim), function(sim) {
  
  # 1. Sample data in both windows
  x_A = rqexp(n_obs, lam_A, q)
  x_B = rqexp(n_obs, lam_B, q)
  
  # 2. MLE in each window
  lam_A_hat = mle_lambda(x_A, q)
  lam_B_hat = mle_lambda(x_B, q)
  
  # 3a. MANIFOLD interpolation via parallel transport curve λ(t*)
  u_A_hat   = lnq_fn(lam_A_hat / lam_ref, q)
  u_B_hat   = lnq_fn(lam_B_hat / lam_ref, q)
  u_hat     = (1 - t_star) * u_A_hat + t_star * u_B_hat
  lam_mfld  = lam_ref * eq_fn(u_hat, q)
  f_mfld    = dqexp(x_eval, lam_mfld, q)
  
  # 3b. LINEAR mixture of densities at t*
  f_lin = (1 - t_star) * dqexp(x_eval, lam_A_hat, q) +
    t_star  * dqexp(x_eval, lam_B_hat, q)
  
  # 3c. NAIVE midpoint: arithmetic mean of lambda estimates
  lam_naive = (lam_A_hat + lam_B_hat) / 2
  f_naive   = dqexp(x_eval, lam_naive, q)
  
  # 4. ISE for each method
  data.frame(
    sim         = sim,
    ISE_mfld    = ISE(f_mfld,  f_true, dx),
    ISE_lin     = ISE(f_lin,   f_true, dx),
    ISE_naive   = ISE(f_naive, f_true, dx),
    lam_mfld    = lam_mfld,
    lam_lin_eff = NA,   # linear mixture has no single lambda
    lam_naive   = lam_naive,
    lam_A_hat   = lam_A_hat,
    lam_B_hat   = lam_B_hat
  )
})

res_df = bind_rows(results)

# -------------------------------------------------------
# Summary statistics
# -------------------------------------------------------
summary_tbl = res_df |>
  summarise(
    Mean_ISE_Manifold = mean(ISE_mfld),
    Mean_ISE_Linear   = mean(ISE_lin),
    Mean_ISE_Naive    = mean(ISE_naive),
    SD_ISE_Manifold   = sd(ISE_mfld),
    SD_ISE_Linear     = sd(ISE_lin),
    SD_ISE_Naive      = sd(ISE_naive),
    Median_ISE_Manifold = median(ISE_mfld),
    Median_ISE_Linear   = median(ISE_lin),
    Median_ISE_Naive    = median(ISE_naive),
    Pct_Mfld_beats_Lin  = mean(ISE_mfld < ISE_lin) * 100,
    Pct_Mfld_beats_Naive= mean(ISE_mfld < ISE_naive) * 100
  )

cat("=== Results Summary ===\n")
cat(sprintf("%-28s %10s %10s %10s\n", "Metric", "Manifold", "Linear", "Naive"))
cat(strrep("-", 60), "\n")
cat(sprintf("%-28s %10.6f %10.6f %10.6f\n", "Mean ISE",
            summary_tbl$Mean_ISE_Manifold,
            summary_tbl$Mean_ISE_Linear,
            summary_tbl$Mean_ISE_Naive))
cat(sprintf("%-28s %10.6f %10.6f %10.6f\n", "Median ISE",
            summary_tbl$Median_ISE_Manifold,
            summary_tbl$Median_ISE_Linear,
            summary_tbl$Median_ISE_Naive))
cat(sprintf("%-28s %10.6f %10.6f %10.6f\n", "SD ISE",
            summary_tbl$SD_ISE_Manifold,
            summary_tbl$SD_ISE_Linear,
            summary_tbl$SD_ISE_Naive))
cat(sprintf("%-28s %9.1f%% %9.1f%%\n",
            "% times Manifold wins",
            summary_tbl$Pct_Mfld_beats_Lin,
            summary_tbl$Pct_Mfld_beats_Naive))

# Relative efficiency
cat(sprintf("\nRelative ISE reduction (Manifold vs. Linear):  %.1f%%\n",
            (1 - summary_tbl$Mean_ISE_Manifold / summary_tbl$Mean_ISE_Linear)*100))
cat(sprintf("Relative ISE reduction (Manifold vs. Naive):   %.1f%%\n",
            (1 - summary_tbl$Mean_ISE_Manifold / summary_tbl$Mean_ISE_Naive)*100))

# -------------------------------------------------------
# Wilcoxon signed-rank test (ISE_manifold < ISE_linear)
# -------------------------------------------------------
wtest = wilcox.test(res_df$ISE_mfld, res_df$ISE_lin,
                     paired = TRUE, alternative = "less")
cat(sprintf("\nWilcoxon signed-rank test (Manifold < Linear):\n"))
cat(sprintf("  V = %.0f,  p-value = %.2e\n", wtest$statistic, wtest$p.value))

# -------------------------------------------------------
# FIGURE 1: Boxplots of ISE across methods
# -------------------------------------------------------
res_long = res_df |>
  select(sim, ISE_mfld, ISE_lin, ISE_naive) |>
  pivot_longer(-sim, names_to = "method", values_to = "ISE") |>
  mutate(method = recode(method,
                         ISE_mfld  = "Manifold\n(Parallel Transport)",
                         ISE_lin   = "Linear\nMixture",
                         ISE_naive = "Naive\n(Arithmetic Mean λ)"
  ))

pal = c("Manifold\n(Parallel Transport)" = "#1f77b4",
         "Linear\nMixture"               = "#d62728",
         "Naive\n(Arithmetic Mean λ)"    = "#2ca02c")

fig_box = ggplot(res_long, aes(x = method, y = ISE, fill = method)) +
  geom_boxplot(outlier.size = 0.6, outlier.alpha = 0.4, width = 0.5) +
  stat_summary(fun = mean, geom = "point", shape = 23,
               size = 3, fill = "white", color = "black") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_y_log10() +
  labs(
    title    = "ISE of interpolated densities at t* = 0.5",
    subtitle = paste0("N = ", N_sim, " simulations | q = ", q,
                      " | n = ", n_obs, " per window | λ_A = ", lam_A,
                      ", λ_B = ", lam_B),
    x = "", y = "Integrated Squared Error (log scale)"
  ) +
  theme_bw(base_size = 13) +
  theme(plot.subtitle = element_text(size = 10))

print(fig_box)

# -------------------------------------------------------
# FIGURE 2: Cumulative mean ISE across iterations
# -------------------------------------------------------
res_cum = res_df |>
  arrange(sim) |>
  mutate(
    cum_mfld  = cumsum(ISE_mfld)  / sim,
    cum_lin   = cumsum(ISE_lin)   / sim,
    cum_naive = cumsum(ISE_naive) / sim
  ) |>
  select(sim, cum_mfld, cum_lin, cum_naive) |>
  pivot_longer(-sim, names_to = "method", values_to = "cum_ISE") |>
  mutate(method = recode(method,
                         cum_mfld  = "Manifold (Parallel Transport)",
                         cum_lin   = "Linear Mixture",
                         cum_naive = "Naive (Arithmetic Mean λ)"
  ))

fig_cum = ggplot(res_cum, aes(x = sim, y = cum_ISE,
                               color = method, linetype = method)) +
  geom_line(linewidth = 0.85) +
  scale_color_manual(values = c(
    "Manifold (Parallel Transport)" = "#1f77b4",
    "Linear Mixture"                = "#d62728",
    "Naive (Arithmetic Mean λ)"     = "#2ca02c")) +
  scale_linetype_manual(values = c(
    "Manifold (Parallel Transport)" = "solid",
    "Linear Mixture"                = "dashed",
    "Naive (Arithmetic Mean λ)"     = "dotdash")) +
  labs(
    title    = "Cumulative mean ISE across simulation iterations",
    subtitle = paste0("q = ", q,
                      " | n = ", n_obs, " per window | λ_A = ", lam_A,
                      ", λ_B = ", lam_B),
    x = "Iteration", y = "Cumulative Mean ISE",
    color = "", linetype = ""
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom",
        plot.subtitle = element_text(size = 10))

print(fig_cum)