
# QR-GARCH-MIDAS-SAV (μ ≠ 0)
#  Packages 
req_pkgs <- c("readxl","writexl","dplyr","lubridate","zoo","tseries","numDeriv","future","future.apply","data.table","parallel")
for (p in req_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

library(readxl)
library(writexl)
library(dplyr)
library(lubridate)
library(zoo)
library(tseries)
library(numDeriv)
library(future)
library(future.apply)
library(data.table)
library(parallel)

#  Parallel plan 
is_windows <- .Platform$OS.type == "windows"
n_workers  <- max(1, parallel::detectCores() - 1)
if (is_windows) plan(multisession, workers = n_workers) else plan(multicore, workers = n_workers)

# Logging helpers 
log_line <- function(...) { cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = ""); flush.console() }
log_tick <- function(msg=".") { cat(msg); flush.console() }

# Load data 
oil <- read_excel("/content/OIL.xlsx")
mpu <- read_excel("/content/MPU.xlsx")

# Standardize dates & merge
oil <- oil %>% mutate(Date = as.Date(Date), YearMonth = format(Date, "%Y-%m"))
mpu <- mpu %>% mutate(Date = as.Date(Date), YearMonth = format(Date, "%Y-%m"))

merged_data <- oil %>% left_join(mpu %>% select(YearMonth, MPU), by = "YearMonth") %>% filter(!is.na(MPU))

final_data <- merged_data %>% select(Date, Return, MPU) %>% arrange(Date)
final_data$Return  <- final_data$Return * 100
final_data$log_MPU <- log(final_data$MPU)
final_data <- final_data %>% filter(!is.na(Return))

# Train/test split
n <- nrow(final_data); split_row <- floor(n * 0.8)
in_sample  <- final_data[1:split_row, ]
out_sample <- final_data[(split_row+1):n, ]
in_sample$Month  <- format(in_sample$Date, "%Y-%m")
out_sample$Month <- format(out_sample$Date, "%Y-%m")

# Lag builder 
get_lagged_matrix <- function(sample, colname, K) {
  stopifnot(colname == "MPU")
  monthly <- sample %>% group_by(Month) %>%
    summarise(value = first(.data[[colname]]), .groups = "drop") %>%
    arrange(Month)
  monthly$delta <- c(0, diff(monthly$value))
  vec_value <- setNames(monthly$value, monthly$Month)
  vec_delta <- setNames(monthly$delta, monthly$Month)

  idx_for <- function(m, vec) {
    idx <- which(names(vec) == m)
    vals <- vec[pmax(1, idx:(idx-K+1))]
    if (length(vals) < K) vals <- c(rep(vals[1], K - length(vals)), vals)
    rev(vals)
  }
  lagged_level <- do.call(rbind, lapply(sample$Month, idx_for, vec = vec_value))
  lagged_delta <- do.call(rbind, lapply(sample$Month, idx_for, vec = vec_delta))
  colnames(lagged_level) <- paste0("MPU_lag", 1:K)
  colnames(lagged_delta) <- paste0("dMPU_lag", 1:K)
  list(level = lagged_level, delta = lagged_delta)
}

# MIDAS weights 
midas_beta_weights <- function(K, omega) {
  k <- 1:K; x <- k / K
  w <- (x^(omega - 1)) * ((1 - x)^(omega - 1))
  w / sum(w)
}

#  Core model (SAV, μ ≠ 0) 
calc_QR_GARCH_MIDAS_SAV_mean <- function(params, returns, lagged_MPU_mat, lagged_delta_MPU_mat, tau, Month) {
  mu    <- params["mu"];    alpha <- params["alpha"]; beta <- params["beta"]
  gamma <- params["gamma"]; theta <- params["theta"]; omega <- params["omega"]

  K <- ncol(lagged_MPU_mat)
  w <- midas_beta_weights(K, omega)

  midas_term <- as.numeric(lagged_MPU_mat %*% w)
  delta_term <- as.numeric(lagged_delta_MPU_mat %*% w)
  exp_term   <- exp(theta * midas_term)
  mult_term  <- exp(theta * delta_term)

  n <- length(returns)
  Q <- numeric(n)
  Q[1] <- stats::quantile(returns, tau, na.rm = TRUE)

  for (t in 2:n) {
    r_lag <- returns[t-1] - mu
    Q_lag <- Q[t-1]
    is_first_day <- (Month[t] != Month[t-1])
    if (is_first_day) {
      Q[t] <- mu + alpha * exp_term[t] +
        mult_term[t] * (beta * abs(r_lag) + gamma * (Q_lag - mu))
    } else {
      Q[t] <- mu + alpha * exp_term[t] +
        beta * abs(r_lag) + gamma * (Q_lag - mu)
    }
  }
  Q
}

quantile_loss_SAV_mean <- function(params, returns, lagged_MPU_mat, lagged_delta_MPU_mat, tau, Month) {
  Q_pred <- tryCatch(
    calc_QR_GARCH_MIDAS_SAV_mean(params, returns, lagged_MPU_mat, lagged_delta_MPU_mat, tau, Month),
    error = function(e) rep(NA_real_, length(returns))
  )
  if (anyNA(Q_pred) || any(!is.finite(Q_pred))) return(1e10)
  residuals <- returns - Q_pred
  if (anyNA(residuals) || any(!is.finite(residuals))) return(1e10)
  sum((tau - (residuals < 0)) * residuals)
}

# Lagged matrices
K_in <- 29
lags_in  <- get_lagged_matrix(in_sample,  "MPU", K_in)
lags_out <- get_lagged_matrix(out_sample, "MPU", K_in)
lagged_MPU_matrix_in        <- lags_in$level
lagged_delta_MPU_matrix_in  <- lags_in$delta
lagged_MPU_matrix_out       <- lags_out$level
lagged_delta_MPU_matrix_out <- lags_out$delta

# Multi-start optimization (parallel, frequent logs)
set.seed(123)
tau <- 0.01
lower_bounds <- c(mu = -5, alpha = -2, beta = -2, gamma = 0.05, theta = -2, omega = 1.5)
upper_bounds <- c(mu =  5, alpha =  2, beta =  2, gamma = 0.999, theta =  2, omega = 50)

n_start <- 40
gen_start <- function() c(
  mu    = runif(1, -1.0, 1.0),
  alpha = runif(1, -0.8, 0.8),
  beta  = runif(1, -1.0, 1.0),
  gamma = runif(1,  0.3, 0.98),
  theta = runif(1, -0.3, 0.3),
  omega = runif(1,  5.0, 30.0)
)
starts <- as.data.frame(t(replicate(n_start, gen_start())))
colnames(starts) <- names(lower_bounds)

optim_worker <- function(init_params_i) {
  res <- tryCatch(
    optim(
      par   = init_params_i,
      fn    = quantile_loss_SAV_mean,
      returns = in_sample$Return,
      lagged_MPU_mat = lagged_MPU_matrix_in,
      lagged_delta_MPU_mat = lagged_delta_MPU_matrix_in,
      tau = tau,
      Month = in_sample$Month,
      method = "L-BFGS-B",
      lower = lower_bounds,
      upper = upper_bounds,
      control = list(maxit = 10000)
    ),
    error = function(e) NULL
  )
  if (is.null(res)) return(list(ok = FALSE, value = NA_real_, par = rep(NA, length(lower_bounds)), conv = 99))
  list(ok = TRUE, value = res$value, par = res$par, conv = res$convergence)
}

log_line("Optimizing %d starts on %d workers ...", n_start, n_workers)

# Process in small chunks for frequent updates
opt_chunk <- 6
best_par <- NULL; best_loss <- Inf
results_list <- vector("list", n_start)
t0 <- Sys.time()

for (chunk_start in seq(1, n_start, by = opt_chunk)) {
  chunk_end <- min(chunk_start + opt_chunk - 1, n_start)
  idx_seq <- chunk_start:chunk_end
  log_line(">> OPT chunk %d-%d", chunk_start, chunk_end)

  chunk_results <- future_lapply(
    idx_seq,
    function(i) optim_worker(unlist(starts[i, ])),
    future.seed = TRUE
  )

  results_list[idx_seq] <- chunk_results

  loss_vec <- sapply(results_list[seq_len(chunk_end)], function(x) if (is.null(x)) NA_real_ else x$value)
  conv_vec <- sapply(results_list[seq_len(chunk_end)], function(x) if (is.null(x)) NA_integer_ else x$conv)
  conv_idx <- which(!is.na(conv_vec) & conv_vec == 0)
  if (length(conv_idx)) {
    cur_best_idx <- conv_idx[which.min(loss_vec[conv_idx])]
    cur_best_loss <- loss_vec[cur_best_idx]
    if (is.finite(cur_best_loss) && cur_best_loss < best_loss) {
      best_loss <- cur_best_loss
      best_par  <- results_list[[cur_best_idx]]$par
    }
  }
  done <- chunk_end; pct <- 100 * done / n_start
  elapsed <- difftime(Sys.time(), t0, units = "secs")
  log_line(".. done %d/%d (%.1f%%) | converged %d | best loss=%.6f | elapsed %ss",
           done, n_start, pct, length(conv_idx), best_loss, round(as.numeric(elapsed),1))
  log_tick("\n")
}

if (is.null(best_par) || !is.finite(best_loss)) stop("No converged solutions found. Increase n_start or review loss.")
log_line("Best parameters found. Loss=%.6f", best_loss); print(best_par)

#In-sample & Out-of-sample VaR
in_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean <- calc_QR_GARCH_MIDAS_SAV_mean(
  params = best_par, returns = in_sample$Return,
  lagged_MPU_mat = lagged_MPU_matrix_in, lagged_delta_MPU_mat = lagged_delta_MPU_matrix_in,
  tau = tau, Month = in_sample$Month
)
out_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean <- calc_QR_GARCH_MIDAS_SAV_mean(
  params = best_par, returns = out_sample$Return,
  lagged_MPU_mat = lagged_MPU_matrix_out, lagged_delta_MPU_mat = lagged_delta_MPU_matrix_out,
  tau = tau, Month = out_sample$Month
)

# Error bootstrap (parallel, frequent logs)
n_boot <- 1000
e_hat <- in_sample$Return - in_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean
acf_out <- acf(e_hat, plot = FALSE)
use_diff <- any(abs(acf_out$acf[-1]) > 0.2)
de_hat <- if (use_diff) diff(e_hat) else NULL
log_line("Bootstrap %d reps | differenced residuals: %s", n_boot, if (use_diff) "YES" else "NO")

boot_worker <- function(i) {
  boot_e_hat <- if (use_diff) {
    boot_de_hat <- sample(de_hat, length(de_hat), replace = TRUE)
    c(e_hat[1], e_hat[1] + cumsum(boot_de_hat))
  } else {
    sample(e_hat, length(e_hat), replace = TRUE)
  }
  pseudo_return <- in_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean + boot_e_hat
  opt <- tryCatch(
    optim(
      par = best_par,
      fn  = quantile_loss_SAV_mean,
      returns = pseudo_return,
      lagged_MPU_mat = lagged_MPU_matrix_in,
      lagged_delta_MPU_mat = lagged_delta_MPU_matrix_in,
      tau = tau,
      Month = in_sample$Month,
      method = "L-BFGS-B",
      lower = lower_bounds,
      upper = upper_bounds,
      control = list(maxit = 1000)
    ),
    error = function(e) NULL
  )
  if (!is.null(opt) && opt$convergence == 0) opt$par else rep(NA_real_, length(best_par))
}

boot_params <- matrix(NA_real_, nrow = n_boot, ncol = length(best_par))
colnames(boot_params) <- names(best_par)

boot_chunk <- 12
t0 <- Sys.time(); done_total <- 0L
for (chunk_start in seq(1, n_boot, by = boot_chunk)) {
  chunk_end <- min(chunk_start + boot_chunk - 1, n_boot)
  idx_seq <- chunk_start:chunk_end
  log_line(">> BOOT chunk %d-%d", chunk_start, chunk_end)

  chunk_results <- future_lapply(idx_seq, function(i) boot_worker(i), future.seed = TRUE)
  boot_params[idx_seq, ] <- do.call(rbind, chunk_results)

  done_total <- chunk_end
  succ <- sum(complete.cases(boot_params[1:done_total, , drop = FALSE]))
  pct <- 100 * done_total / n_boot
  elapsed <- difftime(Sys.time(), t0, units = "secs"); eps <- as.numeric(elapsed)/done_total
  eta <- eps * (n_boot - done_total)
  log_line(".. done %d/%d (%.1f%%) | successful=%d | elapsed %ss | est. remaining %ss",
           done_total, n_boot, pct, succ, round(as.numeric(elapsed),1), round(eta,1))
  log_tick("\n")
}

boot_params <- as.data.frame(boot_params)
boot_params <- boot_params[complete.cases(boot_params), , drop = FALSE]
log_line("Bootstrap complete. Successful draws: %d / %d", nrow(boot_params), n_boot)
print(summary(boot_params))

# Bootstrap summaries 
param_est   <- best_par
param_means <- colMeans(boot_params)
param_sds   <- apply(boot_params, 2, sd)
param_pvals <- 2 * pmin(colMeans(boot_params < 0), colMeans(boot_params > 0))

params_summary <- data.frame(
  Parameter  = names(param_est),
  Estimate   = round(as.numeric(param_est), 6),
  Mean_Boot  = round(as.numeric(param_means), 6),
  Std_Error  = round(as.numeric(param_sds), 6),
  p_value    = signif(as.numeric(param_pvals), 3)
)
print(params_summary)

# backtests 
tau <- 0.01
hits <- as.numeric(out_sample$Return < out_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean)
N <- length(hits); num_hits <- sum(hits)
hit_ratio <- num_hits / N
rq_loss <- sum((tau - (out_sample$Return < out_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean)) *
               (out_sample$Return - out_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean))

pi_hat <- hit_ratio
LRuc <- -2 * ( num_hits * log(tau/pi_hat) + (N-num_hits)*log((1-tau)/(1-pi_hat)) )
pval_LRuc <- 1 - pchisq(LRuc, df = 1)

hits_lag <- hits[-length(hits)]
hits_now <- hits[-1]
states <- c(0,1)
transit <- matrix(0, 2, 2, dimnames = list(from = states, to = states))
tab <- table(factor(hits_lag, levels = states), factor(hits_now, levels = states))
transit[rownames(tab), colnames(tab)] <- tab

n00 <- transit["0","0"]; n01 <- transit["0","1"]; n10 <- transit["1","0"]; n11 <- transit["1","1"]
pi01 <- ifelse((n00+n01) > 0, n01/(n00+n01), 0)
pi11 <- ifelse((n10+n11) > 0, n11/(n10+n11), 0)
pi1  <- (n01+n11) / (n00+n01+n10+n11)

logL0 <- ((n00+n01)*log(1-pi1+1e-10) + (n10+n11)*log(pi1+1e-10))
logL1 <- (n00*log(1-pi01+1e-10) + n01*log(pi01+1e-10) +
          n10*log(1-pi11+1e-10) + n11*log(pi11+1e-10))
LRind <- -2 * (logL0 - logL1); pval_LRind <- 1 - pchisq(LRind, df = 1)
LRcc <- LRuc + LRind;        pval_LRcc  <- 1 - pchisq(LRcc,  df = 2)

cat("==== Out-of-sample VaR backtest results ====\n")
cat(sprintf("Hit ratio: %.3f (expected %.3f)\n", hit_ratio, tau))
cat(sprintf("RQ loss: %.4f\n", rq_loss))
cat(sprintf("Kupiec LRuc: %.4f (p=%.4f)\n", LRuc, pval_LRuc))
cat(sprintf("Christoffersen LRind: %.4f (p=%.4f)\n", LRind, pval_LRind))
cat(sprintf("Christoffersen LRcc: %.4f (p=%.4f)\n", LRcc, pval_LRcc))

# Engle–Manganelli DQ test (nR^2)
DQ_test <- function(hits, qhat, tau = 0.01, L = 4) {
  stopifnot(length(hits) == length(qhat))
  H <- stats::embed(hits, L + 1)
  Q <- stats::embed(qhat, L + 1)
  y  <- H[, 1] - tau
  Xh <- H[, 2:(L + 1), drop = FALSE]
  Xq <- Q[, 2:(L + 1), drop = FALSE]
  X <- cbind(1, Xh, Xq)
  fit <- lm(y ~ X - 1)
  n_eff <- length(y); k <- ncol(X)
  R2 <- summary(fit)$r.squared
  DQ_stat <- n_eff * R2
  DQ_pval <- 1 - pchisq(DQ_stat, df = k)
  list(stat = DQ_stat, p.value = DQ_pval, df = k, R2 = R2, n = n_eff)
}

L <- 4
qhat <- out_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean
res_dq <- DQ_test(hits = hits, qhat = qhat, tau = tau, L = L)
cat(sprintf("Dynamic Quantile (DQ): %.4f (df=%d)  p=%.4g\n",
            res_dq$stat, res_dq$df, res_dq$p.value))
DQ_stat <- as.numeric(res_dq$stat)
DQ_pval <- as.numeric(res_dq$p.value)

# Full-sample VaR for plot & export
full_data <- rbind(in_sample, out_sample)
full_data$Month <- format(full_data$Date, "%Y-%m")
K_full <- 29
lags_full <- get_lagged_matrix(full_data, "MPU", K_full)
lagged_MPU_matrix_full       <- lags_full$level
lagged_delta_MPU_matrix_full <- lags_full$delta

full_data$VaR_1pct_QRGARCHMIDAS_SAV_mean <- calc_QR_GARCH_MIDAS_SAV_mean(
  params = best_par, returns = full_data$Return,
  lagged_MPU_mat = lagged_MPU_matrix_full, lagged_delta_MPU_mat = lagged_delta_MPU_matrix_full,
  tau = tau, Month = full_data$Month
)

options(repr.plot.width = 12, repr.plot.height = 5)
plot(full_data$Date, full_data$Return, type = "l", col = "grey50",
     main = "Daily Returns and 1% VaR (Full Sample, SAV μ≠0)", xlab = "Date", ylab = "Return / VaR")
lines(full_data$Date, full_data$VaR_1pct_QRGARCHMIDAS_SAV_mean, col = "red", lwd = 2)
legend("topright", legend = c("Return", "VaR (1%)"), col = c("grey50", "red"), lty = 1, lwd = c(1,2))

hits_oos <- as.integer(out_sample$Return < out_sample$VaR_1pct_QRGARCHMIDAS_SAV_mean)
acf(hits_oos, main = "ACF of VaR Violation Indicator")
tseries::runs.test(factor(hits_oos))

# Export 
VaR_cols <- grep("^VaR_1pct_QRGARCHMIDAS", names(in_sample), value = TRUE)
if (!length(VaR_cols)) stop("No VaR columns found!")
col_VaR <- VaR_cols[length(VaR_cols)]
select_safe <- function(df, cols) df[, intersect(cols, names(df)), drop = FALSE]

in_sample_export  <- select_safe(in_sample,  c("Date","Return",col_VaR)) %>% mutate(Sample = "In")
out_sample_export <- select_safe(out_sample, c("Date","Return",col_VaR)) %>% mutate(Sample = "Out")
all_VaR <- bind_rows(in_sample_export, out_sample_export) %>% arrange(Date)

write_xlsx(list(
  InSampleVaR      = in_sample_export,
  OutSampleVaR     = out_sample_export,
  CombinedVaR      = all_VaR,
  ParameterSummary = params_summary,
  VaRBacktest      = data.frame(
    Statistic = c("Hit ratio","RQ loss","Kupiec LRuc","Kupiec p",
                  "Christoffersen LRind","Christoffersen p",
                  "Christoffersen LRcc","Christoffersen p",
                  "Dynamic Quantile (DQ)","DQ p-value"),
    Value = c(hit_ratio, rq_loss, LRuc, pval_LRuc, LRind, pval_LRind, LRcc, pval_LRcc, DQ_stat, DQ_pval)
  )
), path = "VaR_Model_Results_QR_SAV_meanMu.xlsx")

log_line("✅ Exported all results to VaR_Model_Results_QR_SAV_meanMu.xlsx")

