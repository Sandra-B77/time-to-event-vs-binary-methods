## Survival vs Binary Simulations
## Comparing time-to-event methods with fixed-time binary methods
## under censoring, PH and non-PH settings
# ============================================================
# 0. Packages
# ============================================================
pkgs <- c(
  "data.table", "survival", "future", "future.apply",
  "sandwich", "lmtest", "ggplot2", "survRM2"
)

to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)

library(data.table)
library(survival)
library(future)
library(future.apply)
library(sandwich)
library(lmtest)
library(ggplot2)
library(survRM2)

# Optional Firth logistic
has_logistf <- requireNamespace("logistf", quietly = TRUE)

# ============================================================
# 1. Seed helper
# ============================================================
safe_seed <- function(x) {
  m <- .Machine$integer.max
  if (is.null(x) || length(x) == 0) return(1L)
  if (length(x) > 1) x <- x[1]
  s <- suppressWarnings(as.numeric(x))
  if (is.na(s) || !is.finite(s)) s <- 1
  s <- (abs(floor(s)) %% (m - 1)) + 1
  as.integer(s)
}

# ============================================================
# 2. Truth / Estimands
# ============================================================
A_truth <- function(F0, HR, t = 1,
                    dgm = list(type = "exp"),
                    censor = list(type = "none")) {
  stopifnot(F0 > 0, F0 < 1, HR > 0, t > 0)
  stopifnot(!is.null(dgm$type))
  
  H0_1 <- -log(1 - F0)
  type <- dgm$type
  
  if (type %in% c("exp", "weibull", "piecewise_ph")) {
    H1_1 <- HR * H0_1
    ph_target_valid <- TRUE
  } else if (type == "delayed_effect_exp") {
    delay <- dgm$delay
    stopifnot(is.finite(delay), delay >= 0, delay <= t)
    H0_delay <- H0_1 * (delay / t)
    H0_post  <- H0_1 - H0_delay
    H1_1 <- H0_delay + HR * H0_post
    ph_target_valid <- FALSE
  } else {
    stop("Unknown dgm$type")
  }
  
  F1 <- 1 - exp(-H1_1)
  
  OR_true <- (F1 / (1 - F1)) / (F0 / (1 - F0))
  RR_true <- F1 / F0
  RD_true <- F1 - F0
  
  # Closed-form RMST for exponential / piecewise cumulative incidence truth at t=1
  # For delayed effect and PH cases we will use numeric integration if needed
  # RMST = integral_0^t S(u) du
  rmst_control <- NA_real_
  rmst_trt <- NA_real_
  
  if (type == "exp") {
    lambda0 <- H0_1 / t
    lambda1 <- H1_1 / t
    rmst_control <- (1 - exp(-lambda0 * t)) / lambda0
    rmst_trt     <- (1 - exp(-lambda1 * t)) / lambda1
  } else if (type == "weibull") {
    # Numerical integration
    shape <- dgm$shape
    scale0 <- t / (H0_1)^(1 / shape)
    scale1 <- scale0 / (HR)^(1 / shape)
    
    S0 <- function(u) exp(-(u / scale0)^shape)
    S1 <- function(u) exp(-(u / scale1)^shape)
    
    rmst_control <- integrate(S0, lower = 0, upper = t)$value
    rmst_trt     <- integrate(S1, lower = 0, upper = t)$value
  } else if (type == "piecewise_ph") {
    tau <- dgm$tau
    r   <- dgm$r
    lambda01 <- H0_1 / (tau + r * (t - tau))
    lambda02 <- r * lambda01
    lambda11 <- HR * lambda01
    lambda12 <- HR * lambda02
    
    S_piece <- function(u, lam1, lam2, tau) {
      ifelse(u <= tau,
             exp(-lam1 * u),
             exp(-lam1 * tau - lam2 * (u - tau)))
    }
    
    S0 <- function(u) S_piece(u, lambda01, lambda02, tau)
    S1 <- function(u) S_piece(u, lambda11, lambda12, tau)
    
    rmst_control <- integrate(S0, lower = 0, upper = t)$value
    rmst_trt     <- integrate(S1, lower = 0, upper = t)$value
  } else if (type == "delayed_effect_exp") {
    delay <- dgm$delay
    lambda0 <- H0_1 / t
    lambda1 <- HR * lambda0
    
    S0 <- function(u) exp(-lambda0 * u)
    S1 <- function(u) {
      ifelse(u <= delay,
             exp(-lambda0 * u),
             exp(-lambda0 * delay - lambda1 * (u - delay)))
    }
    
    rmst_control <- integrate(S0, lower = 0, upper = t)$value
    rmst_trt     <- integrate(S1, lower = 0, upper = t)$value
  }
  
  list(
    t = t,
    F0 = F0,
    F1 = F1,
    H0_1 = H0_1,
    H1_1 = H1_1,
    HR = HR,
    logHR = log(HR),
    OR = OR_true,
    logOR = log(OR_true),
    RR = RR_true,
    logRR = log(RR_true),
    RD = RD_true,
    RMST_diff = rmst_trt - rmst_control,
    dgm = dgm,
    censor = censor,
    ph_target_valid = ph_target_valid
  )
}

# ============================================================
# 3. Data-generating mechanisms
# ============================================================
sim_T_exp <- function(n, lambda) rexp(n, rate = lambda)

sim_T_weibull_ph <- function(n, F0, HR, shape, t = 1, trt) {
  H0_1 <- -log(1 - F0)
  scale0 <- t / (H0_1)^(1 / shape)
  scale1 <- scale0 / (HR)^(1 / shape)
  scale <- ifelse(trt == 1L, scale1, scale0)
  rweibull(n, shape = shape, scale = scale)
}

sim_T_piecewise_ph <- function(n, F0, HR, tau = 0.5, r = 2, t = 1, trt) {
  H0_1 <- -log(1 - F0)
  lambda01 <- H0_1 / (tau + r * (t - tau))
  lambda02 <- r * lambda01
  
  lam1 <- ifelse(trt == 1L, HR * lambda01, lambda01)
  lam2 <- ifelse(trt == 1L, HR * lambda02, lambda02)
  
  u <- runif(n)
  x <- -log(u)
  
  H_tau <- lam1 * tau
  T <- numeric(n)
  
  in1 <- x <= H_tau
  T[in1] <- x[in1] / lam1[in1]
  
  in2 <- !in1
  T[in2] <- tau + (x[in2] - H_tau[in2]) / lam2[in2]
  
  T
}

sim_T_delayed_exp <- function(n, lambda0, HR, delay = 0.3, t = 1, trt) {
  T <- numeric(n)
  is_trt <- trt == 1L
  
  T[!is_trt] <- rexp(sum(!is_trt), rate = lambda0)
  
  m <- sum(is_trt)
  if (m > 0) {
    T1 <- rexp(m, rate = lambda0)
    Ttrt <- numeric(m)
    
    early_event <- T1 <= delay
    Ttrt[early_event] <- T1[early_event]
    
    survive <- !early_event
    if (any(survive)) {
      T2 <- rexp(sum(survive), rate = HR * lambda0)
      Ttrt[survive] <- delay + T2
    }
    T[is_trt] <- Ttrt
  }
  T
}

sim_C_random <- function(n, t = 1, censor_prob = 0) {
  if (censor_prob <= 0) return(rep(Inf, n))
  nu <- -log(1 - censor_prob) / t
  rexp(n, rate = nu)
}

D_generate <- function(n_total, truth, alloc = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(safe_seed(seed))
  
  n1 <- as.integer(round(n_total * alloc))
  n0 <- n_total - n1
  trt <- c(rep(0L, n0), rep(1L, n1))
  n <- length(trt)
  
  t_admin <- truth$t
  dgm <- truth$dgm
  cens <- truth$censor
  
  if (dgm$type == "exp") {
    lambda0 <- truth$H0_1 / t_admin
    lambda1 <- truth$H1_1 / t_admin
    rate <- ifelse(trt == 1L, lambda1, lambda0)
    T_event <- sim_T_exp(n, rate)
    
  } else if (dgm$type == "weibull") {
    T_event <- sim_T_weibull_ph(
      n, F0 = truth$F0, HR = truth$HR,
      shape = dgm$shape, t = t_admin, trt = trt
    )
    
  } else if (dgm$type == "piecewise_ph") {
    T_event <- sim_T_piecewise_ph(
      n, F0 = truth$F0, HR = truth$HR,
      tau = dgm$tau, r = dgm$r, t = t_admin, trt = trt
    )
    
  } else if (dgm$type == "delayed_effect_exp") {
    lambda0 <- truth$H0_1 / t_admin
    T_event <- sim_T_delayed_exp(
      n, lambda0 = lambda0, HR = truth$HR,
      delay = dgm$delay, t = t_admin, trt = trt
    )
  } else {
    stop("Unsupported dgm$type")
  }
  
  censor_prob <- if (!is.null(cens$censor_prob)) cens$censor_prob else 0
  C_rand <- sim_C_random(n, t = t_admin, censor_prob = censor_prob)
  
  time <- pmin(T_event, C_rand, t_admin)
  status <- as.integer(T_event <= pmin(C_rand, t_admin))
  
  # Naive binary endpoint:
  # Missing if censored before t without event
  y <- ifelse(time < t_admin & status == 0L, NA_integer_,
              as.integer(T_event <= t_admin))
  
  data.table(
    id = 1:n,
    trt = trt,
    time = time,
    status = status,
    y = y
  )
}

# ============================================================
# 4. Helper functions
# ============================================================
get_km_at_t <- function(dat, t_eval = 1) {
  sf <- survfit(Surv(time, status) ~ trt, data = dat)
  
  ss <- summary(sf, times = t_eval, extend = TRUE)
  
  out <- data.table(
    strata = ss$strata,
    surv = ss$surv,
    se_surv = ss$std.err
  )
  
  # Make sure both groups are present
  if (nrow(out) < 2) return(NULL)
  
  out[, trt := ifelse(grepl("trt=1", strata), 1L, 0L)]
  out <- out[order(trt)]
  
  S0 <- out$surv[out$trt == 0L]
  S1 <- out$surv[out$trt == 1L]
  seS0 <- out$se_surv[out$trt == 0L]
  seS1 <- out$se_surv[out$trt == 1L]
  
  F0 <- 1 - S0
  F1 <- 1 - S1
  
  seF0 <- seS0
  seF1 <- seS1
  
  list(F0 = F0, F1 = F1, seF0 = seF0, seF1 = seF1)
}

delta_log_rr_se <- function(F1, F0, seF1, seF0) {
  sqrt((seF1 / F1)^2 + (seF0 / F0)^2)
}

delta_log_or_se <- function(F1, F0, seF1, seF0) {
  g1 <- 1 / (F1 * (1 - F1))
  g0 <- 1 / (F0 * (1 - F0))
  sqrt((g1 * seF1)^2 + (g0 * seF0)^2)
}

mcse_prob <- function(p, R) sqrt(p * (1 - p) / R)

# ============================================================
# 5. Estimators
# ============================================================
E_estimate <- function(dat, t_eval = 1, do_firth = FALSE) {
  out <- list()
  
  # --------------------------
  # Replicate-level diagnostics
  # --------------------------
  out$mean_status <- mean(dat$status)
  out$censor_prop <- mean(dat$time < t_eval & dat$status == 0L)
  out$missing_y_prop <- mean(is.na(dat$y))
  out$event_rate_arm0 <- mean(dat$status[dat$trt == 0L])
  out$event_rate_arm1 <- mean(dat$status[dat$trt == 1L])
  out$complete_case_n <- sum(!is.na(dat$y))
  
  # --------------------------
  # Cox PH
  # --------------------------
  fit_cox <- try(coxph(Surv(time, status) ~ trt, data = dat), silent = TRUE)
  if (!inherits(fit_cox, "try-error")) {
    b <- coef(fit_cox)[["trt"]]
    se <- sqrt(vcov(fit_cox)[1, 1])
    z <- b / se
    
    out$cox_logHR <- b
    out$cox_se <- se
    out$cox_p <- 2 * pnorm(-abs(z))
    out$cox_converged <- 1L
  } else {
    out$cox_logHR <- NA_real_
    out$cox_se <- NA_real_
    out$cox_p <- NA_real_
    out$cox_converged <- 0L
  }
  
  # --------------------------
  # Log-rank
  # --------------------------
  sdif <- try(survdiff(Surv(time, status) ~ trt, data = dat, rho = 0), silent = TRUE)
  if (!inherits(sdif, "try-error")) {
    out$logrank_p <- pchisq(sdif$chisq, df = 1, lower.tail = FALSE)
    out$logrank_ok <- 1L
  } else {
    out$logrank_p <- NA_real_
    out$logrank_ok <- 0L
  }
  
  # --------------------------
  # Exponential parametric model
  # Poisson trick
  # --------------------------
  fit_pois_exp <- try(
    glm(status ~ trt + offset(log(time)), family = poisson(), data = dat),
    silent = TRUE
  )
  if (!inherits(fit_pois_exp, "try-error")) {
    b <- coef(fit_pois_exp)[["trt"]]
    se <- sqrt(vcov(fit_pois_exp)[["trt", "trt"]])
    z <- b / se
    out$exp_logHR <- b
    out$exp_se <- se
    out$exp_p <- 2 * pnorm(-abs(z))
    out$exp_converged <- 1L
  } else {
    out$exp_logHR <- NA_real_
    out$exp_se <- NA_real_
    out$exp_p <- NA_real_
    out$exp_converged <- 0L
  }
  
  # --------------------------
  # Naive binary complete-case
  # --------------------------
  bin_dat <- dat[!is.na(y)]
  has_two_groups <- length(unique(bin_dat$trt)) == 2
  has_var_y <- length(unique(bin_dat$y)) > 1
  
  if (nrow(bin_dat) > 1 && has_two_groups) {
    # Naive logistic OR
    fit_logit <- try(glm(y ~ trt, family = binomial(), data = bin_dat), silent = TRUE)
    if (!inherits(fit_logit, "try-error")) {
      b <- coef(fit_logit)[["trt"]]
      se <- sqrt(vcov(fit_logit)[["trt", "trt"]])
      z <- b / se
      out$logit_logOR <- b
      out$logit_se <- se
      out$logit_p <- 2 * pnorm(-abs(z))
      out$logit_converged <- 1L
    } else {
      out$logit_logOR <- NA_real_
      out$logit_se <- NA_real_
      out$logit_p <- NA_real_
      out$logit_converged <- 0L
    }
    
    # Optional Firth logistic
    if (do_firth && has_logistf && has_var_y) {
      fit_firth <- try(logistf::logistf(y ~ trt, data = bin_dat), silent = TRUE)
      if (!inherits(fit_firth, "try-error")) {
        b <- coef(fit_firth)[["trt"]]
        se <- sqrt(diag(vcov(fit_firth)))[["trt"]]
        z <- b / se
        out$firth_logOR <- b
        out$firth_se <- se
        out$firth_p <- 2 * pnorm(-abs(z))
        out$firth_ok <- 1L
      } else {
        out$firth_logOR <- NA_real_
        out$firth_se <- NA_real_
        out$firth_p <- NA_real_
        out$firth_ok <- 0L
      }
    } else {
      out$firth_logOR <- NA_real_
      out$firth_se <- NA_real_
      out$firth_p <- NA_real_
      out$firth_ok <- 0L
    }
    
    # Naive RD
    p1 <- mean(bin_dat$y[bin_dat$trt == 1L])
    p0 <- mean(bin_dat$y[bin_dat$trt == 0L])
    n1 <- sum(bin_dat$trt == 1L)
    n0 <- sum(bin_dat$trt == 0L)
    
    rd <- p1 - p0
    se_rd <- sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
    z_rd <- ifelse(se_rd > 0, rd / se_rd, NA_real_)
    
    out$rd <- rd
    out$rd_se <- se_rd
    out$rd_p <- ifelse(is.finite(z_rd), 2 * pnorm(-abs(z_rd)), NA_real_)
    
    # Naive RR with robust Poisson SE
    fit_rr <- try(glm(y ~ trt, family = poisson(link = "log"), data = bin_dat), silent = TRUE)
    if (!inherits(fit_rr, "try-error")) {
      vc <- try(sandwich::vcovHC(fit_rr, type = "HC0"), silent = TRUE)
      if (!inherits(vc, "try-error")) {
        b <- coef(fit_rr)[["trt"]]
        se <- sqrt(vc["trt", "trt"])
        z <- b / se
        out$rr_log <- b
        out$rr_se <- se
        out$rr_p <- 2 * pnorm(-abs(z))
        out$rr_method <- "modified_poisson_robust"
      } else {
        out$rr_log <- NA_real_
        out$rr_se <- NA_real_
        out$rr_p <- NA_real_
        out$rr_method <- "failed"
      }
    } else {
      out$rr_log <- NA_real_
      out$rr_se <- NA_real_
      out$rr_p <- NA_real_
      out$rr_method <- "failed"
    }
    
  } else {
    out$logit_logOR <- NA_real_
    out$logit_se <- NA_real_
    out$logit_p <- NA_real_
    out$logit_converged <- 0L
    
    out$firth_logOR <- NA_real_
    out$firth_se <- NA_real_
    out$firth_p <- NA_real_
    out$firth_ok <- 0L
    
    out$rd <- NA_real_
    out$rd_se <- NA_real_
    out$rd_p <- NA_real_
    
    out$rr_log <- NA_real_
    out$rr_se <- NA_real_
    out$rr_p <- NA_real_
    out$rr_method <- NA_character_
  }
  
  # --------------------------
  # Proper fixed-time KM methods at t = 1
  # --------------------------
  km <- try(get_km_at_t(dat, t_eval = t_eval), silent = TRUE)
  
  if (!inherits(km, "try-error") && !is.null(km)) {
    F0 <- km$F0
    F1 <- km$F1
    seF0 <- km$seF0
    seF1 <- km$seF1
    
    # KM arm-specific risks
    out$km_F0 <- F0
    out$km_F1 <- F1
    out$km_seF0 <- seF0
    out$km_seF1 <- seF1
    
    # KM-based RD
    rd_km <- F1 - F0
    se_rd_km <- sqrt(seF1^2 + seF0^2)
    z_rd_km <- ifelse(se_rd_km > 0, rd_km / se_rd_km, NA_real_)
    
    out$km_rd <- rd_km
    out$km_rd_se <- se_rd_km
    out$km_rd_p <- ifelse(is.finite(z_rd_km), 2 * pnorm(-abs(z_rd_km)), NA_real_)
    
    # KM-based RR
    if (all(c(F1, F0) > 0)) {
      log_rr_km <- log(F1 / F0)
      se_log_rr_km <- delta_log_rr_se(F1, F0, seF1, seF0)
      z_rr_km <- ifelse(se_log_rr_km > 0, log_rr_km / se_log_rr_km, NA_real_)
      
      out$km_rr_log <- log_rr_km
      out$km_rr_se <- se_log_rr_km
      out$km_rr_p <- ifelse(is.finite(z_rr_km), 2 * pnorm(-abs(z_rr_km)), NA_real_)
    } else {
      out$km_rr_log <- NA_real_
      out$km_rr_se <- NA_real_
      out$km_rr_p <- NA_real_
    }
    
    # KM-based OR
    if (all(c(F1, F0) > 0) && all(c(F1, F0) < 1)) {
      log_or_km <- log((F1 / (1 - F1)) / (F0 / (1 - F0)))
      se_log_or_km <- delta_log_or_se(F1, F0, seF1, seF0)
      z_or_km <- ifelse(se_log_or_km > 0, log_or_km / se_log_or_km, NA_real_)
      
      out$km_or_log <- log_or_km
      out$km_or_se <- se_log_or_km
      out$km_or_p <- ifelse(is.finite(z_or_km), 2 * pnorm(-abs(z_or_km)), NA_real_)
    } else {
      out$km_or_log <- NA_real_
      out$km_or_se <- NA_real_
      out$km_or_p <- NA_real_
    }
    
  } else {
    out$km_F0 <- NA_real_
    out$km_F1 <- NA_real_
    out$km_seF0 <- NA_real_
    out$km_seF1 <- NA_real_
    
    out$km_rd <- NA_real_
    out$km_rd_se <- NA_real_
    out$km_rd_p <- NA_real_
    
    out$km_rr_log <- NA_real_
    out$km_rr_se <- NA_real_
    out$km_rr_p <- NA_real_
    
    out$km_or_log <- NA_real_
    out$km_or_se <- NA_real_
    out$km_or_p <- NA_real_
  }
  
  # --------------------------
  # RMST difference up to t = 1
  # --------------------------
  rmst_fit <- try(
    survRM2::rmst2(time = dat$time, status = dat$status, arm = dat$trt, tau = t_eval),
    silent = TRUE
  )
  
  if (!inherits(rmst_fit, "try-error")) {
    # arm=1 minus arm=0
    b <- rmst_fit$unadjusted.result["RMST (arm=1)-(arm=0)", "Est."]
    se <- rmst_fit$unadjusted.result["RMST (arm=1)-(arm=0)", "se"]
    p <- rmst_fit$unadjusted.result["RMST (arm=1)-(arm=0)", "p"]
    
    out$rmst_diff <- as.numeric(b)
    out$rmst_se <- as.numeric(se)
    out$rmst_p <- as.numeric(p)
    out$rmst_ok <- 1L
  } else {
    out$rmst_diff <- NA_real_
    out$rmst_se <- NA_real_
    out$rmst_p <- NA_real_
    out$rmst_ok <- 0L
  }
  
  out
}

# ============================================================
# 6. Performance summary helpers
# ============================================================
summ_one <- function(est, se, p, target, alpha = 0.05, allow_target = TRUE) {
  ok <- is.finite(est) & is.finite(se) & is.finite(p)
  est_ok <- est[ok]
  se_ok <- se[ok]
  p_ok <- p[ok]
  
  if (length(est_ok) == 0) {
    return(list(
      n_ok = 0L, bias = NA_real_, emp_sd = NA_real_, mean_se = NA_real_,
      rmse = NA_real_, cover95 = NA_real_, reject = NA_real_,
      mcse_reject = NA_real_, mcse_bias = NA_real_
    ))
  }
  
  ci_lo <- est_ok - qnorm(0.975) * se_ok
  ci_hi <- est_ok + qnorm(0.975) * se_ok
  reject <- mean(p_ok < alpha)
  
  if (!allow_target || !is.finite(target)) {
    return(list(
      n_ok = length(est_ok),
      bias = NA_real_,
      emp_sd = sd(est_ok),
      mean_se = mean(se_ok),
      rmse = NA_real_,
      cover95 = NA_real_,
      reject = reject,
      mcse_reject = mcse_prob(reject, length(p_ok)),
      mcse_bias = NA_real_
    ))
  }
  
  diff <- est_ok - target
  
  list(
    n_ok = length(est_ok),
    bias = mean(diff),
    emp_sd = sd(est_ok),
    mean_se = mean(se_ok),
    rmse = sqrt(mean(diff^2)),
    cover95 = mean(ci_lo <= target & target <= ci_hi),
    reject = reject,
    mcse_reject = mcse_prob(reject, length(p_ok)),
    mcse_bias = sd(diff) / sqrt(length(diff))
  )
}

# ============================================================
# 7. Main summary function
# ============================================================
M_summarize <- function(res_dt, truth, alpha = 0.05) {
  
  # Cox / exponential target only valid in PH scenarios
  cox_target <- if (truth$ph_target_valid) truth$logHR else NA_real_
  exp_target <- if (truth$ph_target_valid) truth$logHR else NA_real_
  
  cox   <- summ_one(res_dt$cox_logHR,   res_dt$cox_se,   res_dt$cox_p,   cox_target, alpha,
                    allow_target = truth$ph_target_valid)
  expm  <- summ_one(res_dt$exp_logHR,   res_dt$exp_se,   res_dt$exp_p,   exp_target, alpha,
                    allow_target = truth$ph_target_valid)
  logit <- summ_one(res_dt$logit_logOR, res_dt$logit_se, res_dt$logit_p, truth$logOR, alpha)
  firth <- summ_one(res_dt$firth_logOR, res_dt$firth_se, res_dt$firth_p, truth$logOR, alpha)
  rd    <- summ_one(res_dt$rd,          res_dt$rd_se,    res_dt$rd_p,    truth$RD, alpha)
  rr    <- summ_one(res_dt$rr_log,      res_dt$rr_se,    res_dt$rr_p,    truth$logRR, alpha)
  
  km_rd <- summ_one(res_dt$km_rd,       res_dt$km_rd_se, res_dt$km_rd_p, truth$RD, alpha)
  km_rr <- summ_one(res_dt$km_rr_log,   res_dt$km_rr_se, res_dt$km_rr_p, truth$logRR, alpha)
  km_or <- summ_one(res_dt$km_or_log,   res_dt$km_or_se, res_dt$km_or_p, truth$logOR, alpha)
  
  rmst  <- summ_one(res_dt$rmst_diff,   res_dt$rmst_se,  res_dt$rmst_p,  truth$RMST_diff, alpha)
  
  logrank_reject <- mean(res_dt$logrank_p < alpha, na.rm = TRUE)
  logrank_mcse <- mcse_prob(logrank_reject, sum(is.finite(res_dt$logrank_p)))
  
  data.table(
    F0 = truth$F0,
    F1 = truth$F1,
    HR = truth$HR,
    logHR = truth$logHR,
    logOR = truth$logOR,
    logRR = truth$logRR,
    RD = truth$RD,
    RMST_diff = truth$RMST_diff,
    ph_target_valid = truth$ph_target_valid,
    dgm_type = truth$dgm$type,
    censor_prob = ifelse(is.null(truth$censor$censor_prob), 0, truth$censor$censor_prob),
    
    # scenario-level diagnostics
    mean_status = mean(res_dt$mean_status, na.rm = TRUE),
    mean_censor_prop = mean(res_dt$censor_prop, na.rm = TRUE),
    mean_missing_y_prop = mean(res_dt$missing_y_prop, na.rm = TRUE),
    mean_event_rate_arm0 = mean(res_dt$event_rate_arm0, na.rm = TRUE),
    mean_event_rate_arm1 = mean(res_dt$event_rate_arm1, na.rm = TRUE),
    mean_complete_case_n = mean(res_dt$complete_case_n, na.rm = TRUE),
    
    # failure summaries
    cox_fail_rate = mean(res_dt$cox_converged == 0, na.rm = TRUE),
    logit_fail_rate = mean(res_dt$logit_converged == 0, na.rm = TRUE),
    firth_fail_rate = mean(res_dt$firth_ok == 0, na.rm = TRUE),
    rmst_fail_rate = mean(res_dt$rmst_ok == 0, na.rm = TRUE),
    
    # Cox
    cox_n_ok = cox$n_ok,
    cox_bias = cox$bias,
    cox_emp_sd = cox$emp_sd,
    cox_mean_se = cox$mean_se,
    cox_rmse = cox$rmse,
    cox_cover95 = cox$cover95,
    cox_reject = cox$reject,
    cox_mcse_reject = cox$mcse_reject,
    cox_mcse_bias = cox$mcse_bias,
    
    # Exponential
    exp_n_ok = expm$n_ok,
    exp_bias = expm$bias,
    exp_emp_sd = expm$emp_sd,
    exp_mean_se = expm$mean_se,
    exp_rmse = expm$rmse,
    exp_cover95 = expm$cover95,
    exp_reject = expm$reject,
    exp_mcse_reject = expm$mcse_reject,
    exp_mcse_bias = expm$mcse_bias,
    
    # Log-rank
    logrank_reject = logrank_reject,
    logrank_mcse_reject = logrank_mcse,
    
    # Naive logistic
    logit_n_ok = logit$n_ok,
    logit_bias = logit$bias,
    logit_emp_sd = logit$emp_sd,
    logit_mean_se = logit$mean_se,
    logit_rmse = logit$rmse,
    logit_cover95 = logit$cover95,
    logit_reject = logit$reject,
    logit_mcse_reject = logit$mcse_reject,
    logit_mcse_bias = logit$mcse_bias,
    
    # Optional Firth
    firth_n_ok = firth$n_ok,
    firth_bias = firth$bias,
    firth_emp_sd = firth$emp_sd,
    firth_mean_se = firth$mean_se,
    firth_rmse = firth$rmse,
    firth_cover95 = firth$cover95,
    firth_reject = firth$reject,
    
    # Naive RD
    rd_n_ok = rd$n_ok,
    rd_bias = rd$bias,
    rd_emp_sd = rd$emp_sd,
    rd_mean_se = rd$mean_se,
    rd_rmse = rd$rmse,
    rd_cover95 = rd$cover95,
    rd_reject = rd$reject,
    
    # Naive RR
    rr_n_ok = rr$n_ok,
    rr_bias = rr$bias,
    rr_emp_sd = rr$emp_sd,
    rr_mean_se = rr$mean_se,
    rr_rmse = rr$rmse,
    rr_cover95 = rr$cover95,
    rr_reject = rr$reject,
    
    # KM fixed-time RD
    km_rd_n_ok = km_rd$n_ok,
    km_rd_bias = km_rd$bias,
    km_rd_emp_sd = km_rd$emp_sd,
    km_rd_mean_se = km_rd$mean_se,
    km_rd_rmse = km_rd$rmse,
    km_rd_cover95 = km_rd$cover95,
    km_rd_reject = km_rd$reject,
    
    # KM fixed-time RR
    km_rr_n_ok = km_rr$n_ok,
    km_rr_bias = km_rr$bias,
    km_rr_emp_sd = km_rr$emp_sd,
    km_rr_mean_se = km_rr$mean_se,
    km_rr_rmse = km_rr$rmse,
    km_rr_cover95 = km_rr$cover95,
    km_rr_reject = km_rr$reject,
    
    # KM fixed-time OR
    km_or_n_ok = km_or$n_ok,
    km_or_bias = km_or$bias,
    km_or_emp_sd = km_or$emp_sd,
    km_or_mean_se = km_or$mean_se,
    km_or_rmse = km_or$rmse,
    km_or_cover95 = km_or$cover95,
    km_or_reject = km_or$reject,
    
    # RMST
    rmst_n_ok = rmst$n_ok,
    rmst_bias = rmst$bias,
    rmst_emp_sd = rmst$emp_sd,
    rmst_mean_se = rmst$mean_se,
    rmst_rmse = rmst$rmse,
    rmst_cover95 = rmst$cover95,
    rmst_reject = rmst$reject
  )
}

# ============================================================
# 8. One scenario runner
# ============================================================
run_one_scenario <- function(n_total, HR, F0, n_rep = 10000, t = 1,
                             dgm = list(type = "exp"),
                             censor = list(type = "random", censor_prob = 0),
                             chunk_size = 1000, base_seed = 1,
                             do_firth = FALSE) {
  
  truth <- A_truth(F0 = F0, HR = HR, t = t, dgm = dgm, censor = censor)
  
  chunks <- split(1:n_rep, ceiling(seq_along(1:n_rep) / chunk_size))
  res_list <- vector("list", length(chunks))
  
  for (k in seq_along(chunks)) {
    idx <- chunks[[k]]
    tmp <- vector("list", length(idx))
    
    for (j in seq_along(idx)) {
      rep_id <- idx[j]
      seed <- safe_seed(base_seed + rep_id)
      
      dat <- D_generate(n_total = n_total, truth = truth, seed = seed)
      est <- E_estimate(dat, t_eval = t, do_firth = do_firth)
      
      tmp[[j]] <- c(list(rep = rep_id), est)
    }
    
    res_list[[k]] <- rbindlist(tmp, fill = TRUE)
  }
  
  res_dt <- rbindlist(res_list, fill = TRUE)
  summ <- M_summarize(res_dt, truth)
  
  list(summary = summ, raw = res_dt)
}

# ============================================================
# 9. Scenario grid
# ============================================================
# Start smaller for pilot; then expand.
n_vec  <- c(50, 100, 150, 200, 250, 500, 750, 1000)
HR_vec <- seq(1.0, 2.0, by = 0.1)
F0_vec <- seq(0.05, 0.90, by = 0.05)

grid_base <- CJ(
  n_total = n_vec,
  HR = HR_vec,
  F0 = F0_vec
)

# DGMs:
dgm_list <- list(
  list(type = "exp"),
  list(type = "weibull", shape = 0.7),
  list(type = "piecewise_ph", tau = 0.5, r = 2),
  list(type = "delayed_effect_exp", delay = 0.5)
)

censor_list <- list(
  list(type = "random", censor_prob = 0.00),
  list(type = "random", censor_prob = 0.20),
  list(type = "random", censor_prob = 0.40)
)

expand_scenarios <- function(grid_base, dgm_list, censor_list) {
  out <- vector("list", length(dgm_list) * length(censor_list))
  idx <- 1
  
  for (d in seq_along(dgm_list)) {
    for (c in seq_along(censor_list)) {
      tmp <- copy(grid_base)
      tmp[, dgm_id := d]
      tmp[, censor_id := c]
      tmp[, dgm_type := dgm_list[[d]]$type]
      tmp[, censor_prob := censor_list[[c]]$censor_prob]
      out[[idx]] <- tmp
      idx <- idx + 1
    }
  }
  
  ans <- rbindlist(out)
  ans[, scenario_id := .I]
  ans
}

grid <- expand_scenarios(grid_base, dgm_list, censor_list)

# ============================================================
# 10. Parallel setup
# ============================================================
plan(multisession, workers = max(1, parallel::detectCores() - 1))
RNGkind("L'Ecuyer-CMRG")
set.seed(20260311)

# ============================================================
# 11. Scenario wrapper
# ============================================================
run_scenario_summary <- function(row, n_rep = 10000, chunk_size = 1000, do_firth = FALSE) {
  n_total <- row[["n_total"]]
  HR <- row[["HR"]]
  F0 <- row[["F0"]]
  sid <- row[["scenario_id"]]
  dgm <- dgm_list[[row[["dgm_id"]]]]
  censor <- censor_list[[row[["censor_id"]]]]
  
  base_seed <- safe_seed(1000000 + sid * 10000)
  
  ans <- run_one_scenario(
    n_total = n_total,
    HR = HR,
    F0 = F0,
    n_rep = n_rep,
    t = 1,
    dgm = dgm,
    censor = censor,
    chunk_size = chunk_size,
    base_seed = base_seed,
    do_firth = do_firth
  )
  
  ans$summary[, `:=`(
    n_total = n_total,
    scenario_id = sid,
    dgm_type = dgm$type,
    censor_prob = censor$censor_prob
  )]
  
  ans$summary
}

# ============================================================
# 12. Quick pilot before full run
# ============================================================
pilot <- run_one_scenario(
  n_total = 100,
  HR = 1.5,
  F0 = 0.30,
  n_rep = 100,
  chunk_size = 50,
  dgm = list(type = "exp"),
  censor = list(type = "random", censor_prob = 0.20),
  base_seed = 12345,
  do_firth = FALSE
)

print(pilot$summary)

# ============================================================
# 13. Full run
# ============================================================
# For first serious run, maybe use n_rep = 1000, then 10000 later.
summaries <- future_lapply(
  X = split(grid, by = "scenario_id", keep.by = FALSE),
  FUN = run_scenario_summary,
  n_rep = 10000,
  chunk_size = 1000,
  do_firth = FALSE,
  future.seed = TRUE
)

final_summary <- rbindlist(summaries, fill = TRUE)
print(final_summary)

# Save
fwrite(final_summary, "simulation_summary_gradlevel.csv")
saveRDS(final_summary, "simulation_summary_gradlevel.rds")

# ============================================================
# 14. Example tables
# ============================================================
final_summary <- as.data.table(final_summary)

fmt3 <- function(x) ifelse(is.na(x), NA_character_, sprintf("%.3f", x))

F0_main <- c(0.10, 0.30, 0.60)
HR_power <- 1.5

# Type I error under HR = 1
Table_type1 <- final_summary[
  HR == 1 & F0 %in% F0_main & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_reject,
    Exp = exp_reject,
    Logrank = logrank_reject,
    Logistic = logit_reject,
    RD_naive = rd_reject,
    RR_naive = rr_reject,
    KM_RD = km_rd_reject,
    KM_RR = km_rr_reject,
    KM_OR = km_or_reject,
    RMST = rmst_reject
  )
][order(censor_prob, n_total, F0)]

# Power under HR = 1.5
Table_power <- final_summary[
  HR == HR_power & F0 %in% F0_main & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_reject,
    Exp = exp_reject,
    Logrank = logrank_reject,
    Logistic = logit_reject,
    RD_naive = rd_reject,
    RR_naive = rr_reject,
    KM_RD = km_rd_reject,
    KM_RR = km_rr_reject,
    KM_OR = km_or_reject,
    RMST = rmst_reject
  )
][order(censor_prob, n_total, F0)]

# Diagnostics table
Table_diag <- final_summary[
  HR == HR_power & F0 %in% F0_main,
  .(
    n_total, F0, dgm_type, censor_prob,
    mean_status,
    mean_censor_prop,
    mean_missing_y_prop,
    mean_event_rate_arm0,
    mean_event_rate_arm1,
    mean_complete_case_n,
    logit_fail_rate,
    firth_fail_rate,
    rmst_fail_rate
  )
][order(dgm_type, censor_prob, n_total, F0)]

fwrite(Table_type1, "Table_type1.csv")
fwrite(Table_power, "Table_power.csv")
fwrite(Table_diag, "Table_diagnostics.csv")

# ============================================================
# 15. Plots
# ============================================================

# --------------------------
# Power vs F0
# --------------------------
plot_power <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_reject,
    Logrank = logrank_reject,
    Logistic = logit_reject,
    KM_RD = km_rd_reject,
    KM_RR = km_rr_reject,
    RMST = rmst_reject
  )
]

plot_power_long <- melt(
  plot_power,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Power"
)

p1 <- ggplot(plot_power_long, aes(x = F0, y = Power, color = Method)) +
  geom_line() +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Power vs Baseline Cumulative Incidence",
    subtitle = "HR = 1.5, Exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Power"
  ) +
  theme_bw()

ggsave("plot_power_vs_F0.png", p1, width = 14, height = 8, dpi = 300)

# --------------------------
# Type I error vs F0
# --------------------------
plot_type1 <- final_summary[
  HR == 1 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_reject,
    Logrank = logrank_reject,
    Logistic = logit_reject,
    KM_RD = km_rd_reject,
    KM_RR = km_rr_reject,
    RMST = rmst_reject
  )
]

plot_type1_long <- melt(
  plot_type1,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "TypeI"
)

p2 <- ggplot(plot_type1_long, aes(x = F0, y = TypeI, color = Method)) +
  geom_line() +
  geom_hline(yintercept = 0.05, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Type I Error vs Baseline Cumulative Incidence",
    subtitle = "HR = 1, Exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Type I error"
  ) +
  theme_bw()

ggsave("plot_type1_vs_F0.png", p2, width = 14, height = 8, dpi = 300)

# --------------------------
# Coverage vs F0
# --------------------------
plot_cov <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_cover95,
    Logistic = logit_cover95,
    KM_RD = km_rd_cover95,
    KM_RR = km_rr_cover95,
    RMST = rmst_cover95
  )
]

plot_cov_long <- melt(
  plot_cov,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Coverage"
)

p3 <- ggplot(plot_cov_long, aes(x = F0, y = Coverage, color = Method)) +
  geom_line() +
  geom_hline(yintercept = 0.95, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Coverage vs Baseline Cumulative Incidence",
    subtitle = "HR = 1.5, Exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "95% coverage"
  ) +
  theme_bw()

ggsave("plot_coverage_vs_F0.png", p3, width = 14, height = 8, dpi = 300)

# --------------------------
# Bias vs F0
# --------------------------
plot_bias <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_bias,
    Logistic = logit_bias,
    KM_OR = km_or_bias,
    RMST = rmst_bias
  )
]

plot_bias_long <- melt(
  plot_bias,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Bias"
)

p4 <- ggplot(plot_bias_long, aes(x = F0, y = Bias, color = Method)) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Bias vs Baseline Cumulative Incidence",
    subtitle = "HR = 1.5, Exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Bias"
  ) +
  theme_bw()

ggsave("plot_bias_vs_F0.png", p4, width = 14, height = 8, dpi = 300)

# --------------------------
# Heatmap: method advantage region
# Example = Cox power minus naive logistic power
# --------------------------
heat_dt <- final_summary[
  n_total == 250 & censor_prob == 0.20 & dgm_type == "exp",
  .(
    F0, HR,
    diff_power_cox_vs_logit = cox_reject - logit_reject,
    diff_power_cox_vs_kmrd = cox_reject - km_rd_reject
  )
]

p5 <- ggplot(heat_dt, aes(x = F0, y = HR, fill = diff_power_cox_vs_logit)) +
  geom_tile() +
  labs(
    title = "Power Advantage Heatmap",
    subtitle = "Cox power minus naive logistic power (n=250, censor=20%, exp PH)",
    x = "F0(t=1)",
    y = "Hazard ratio",
    fill = "Power diff"
  ) +
  theme_bw()

ggsave("heatmap_cox_vs_logit_power.png", p5, width = 8, height = 6, dpi = 300)

# --------------------------
# Missingness vs method performance
# --------------------------
miss_dt <- final_summary[
  dgm_type == "exp" & HR == 1.5,
  .(
    mean_missing_y_prop,
    logit_reject,
    km_rd_reject,
    cox_reject,
    n_total,
    censor_prob
  )
]

miss_long <- melt(
  miss_dt,
  id.vars = c("mean_missing_y_prop", "n_total", "censor_prob"),
  variable.name = "Method",
  value.name = "Performance"
)

p6 <- ggplot(miss_long, aes(x = mean_missing_y_prop, y = Performance, color = Method)) +
  geom_point(alpha = 0.7) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Missingness due to censoring vs method performance",
    x = "Mean proportion with missing naive binary outcome",
    y = "Rejection rate / power"
  ) +
  theme_bw()

ggsave("plot_missingness_vs_performance.png", p6, width = 14, height = 8, dpi = 300)



##### PLOT SUITE FOR POSTER + CLASS PRESENTATION##########################

library(data.table)
library(ggplot2)
library(grid)

final_summary <- as.data.table(final_summary)
# nice labels
method_map <- c(
  cox_reject      = "Cox PH",
  exp_reject      = "Exponential",
  logrank_reject  = "Log-rank",
  logit_reject    = "Naive Logistic",
  rd_reject       = "Naive RD",
  rr_reject       = "Naive RR",
  km_rd_reject    = "KM RD",
  km_rr_reject    = "KM RR",
  km_or_reject    = "KM OR",
  rmst_reject     = "RMST",
  
  cox_bias        = "Cox PH",
  exp_bias        = "Exponential",
  logit_bias      = "Naive Logistic",
  rd_bias         = "Naive RD",
  rr_bias         = "Naive RR",
  km_rd_bias      = "KM RD",
  km_rr_bias      = "KM RR",
  km_or_bias      = "KM OR",
  rmst_bias       = "RMST",
  
  cox_cover95     = "Cox PH",
  exp_cover95     = "Exponential",
  logit_cover95   = "Naive Logistic",
  rd_cover95      = "Naive RD",
  rr_cover95      = "Naive RR",
  km_rd_cover95   = "KM RD",
  km_rr_cover95   = "KM RR",
  km_or_cover95   = "KM OR",
  rmst_cover95    = "RMST"
)

# optional consistent theme
theme_set(theme_bw(base_size = 12))

## 1) CORE RESULTS

# 1A. POWER ADVANTAGE HEATMAP
# Cox power minus naive logistic power
heat_dt <- final_summary[
  n_total == 250 & dgm_type == "exp",
  .(F0, HR, censor_prob,
    diff_power_cox_vs_logit = cox_reject - logit_reject)
]

p_heat <- ggplot(heat_dt, aes(x = F0, y = HR, fill = diff_power_cox_vs_logit)) +
  geom_tile() +
  facet_wrap(~ censor_prob, labeller = label_both) +
  labs(
    title = "Power advantage heatmap",
    subtitle = "Cox PH minus naive logistic, exponential PH scenario, n = 250",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Hazard ratio",
    fill = "Power diff"
  )

ggsave("01_power_advantage_heatmap.png", p_heat, width = 12, height = 4.8, dpi = 300)


# 1B. BIAS VS BASELINE INCIDENCE
bias_dt <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    cox_bias, logit_bias, km_or_bias, rmst_bias
  )
]

bias_long <- melt(
  bias_dt,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Bias"
)

bias_long[, Method := factor(method_map[Method], levels = unique(method_map[c("cox_bias","logit_bias","km_or_bias","rmst_bias")]))]

p_bias <- ggplot(bias_long, aes(x = F0, y = Bias, color = Method)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Bias vs baseline incidence",
    subtitle = "HR = 1.5, exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Bias"
  )

ggsave("02_bias_vs_baseline_incidence.png", p_bias, width = 14, height = 8, dpi = 300)


## 1C. COVERAGE VS BASELINE INCIDENCE
cov_dt <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    cox_cover95, logit_cover95, km_rd_cover95, km_rr_cover95, rmst_cover95
  )
]

cov_long <- melt(
  cov_dt,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Coverage"
)

cov_long[, Method := factor(method_map[Method], levels = unique(method_map[c("cox_cover95","logit_cover95","km_rd_cover95","km_rr_cover95","rmst_cover95")]))]

p_cov <- ggplot(cov_long, aes(x = F0, y = Coverage, color = Method)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0.95, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Coverage vs baseline incidence",
    subtitle = "HR = 1.5, exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "95% coverage"
  )

ggsave("03_coverage_vs_baseline_incidence.png", p_cov, width = 14, height = 8, dpi = 300)


## 1D. POWER VS BASELINE INCIDENCE
power_dt <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    cox_reject, logrank_reject, logit_reject, km_rd_reject, km_rr_reject, rmst_reject
  )
]

power_long <- melt(
  power_dt,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Power"
)

power_long[, Method := factor(method_map[Method], levels = unique(method_map[c("cox_reject","logrank_reject","logit_reject","km_rd_reject","km_rr_reject","rmst_reject")]))]

p_power <- ggplot(power_long, aes(x = F0, y = Power, color = Method)) +
  geom_line(linewidth = 1) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Power vs baseline incidence",
    subtitle = "HR = 1.5, exponential PH scenario",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Power"
  )

ggsave("04_power_vs_baseline_incidence.png", p_power, width = 14, height = 8, dpi = 300)


## 1E. MISSINGNESS VS POWER

miss_dt <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    mean_missing_y_prop, n_total, censor_prob,
    cox_reject, logit_reject, km_rd_reject
  )
]

miss_long <- melt(
  miss_dt,
  id.vars = c("mean_missing_y_prop", "n_total", "censor_prob"),
  variable.name = "Method",
  value.name = "Power"
)

miss_long[, Method := factor(method_map[Method], levels = unique(method_map[c("cox_reject","logit_reject","km_rd_reject")]))]

p_miss <- ggplot(miss_long, aes(x = mean_missing_y_prop, y = Power, color = Method)) +
  geom_point(alpha = 0.75, size = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Missingness vs power",
    subtitle = "HR = 1.5, exponential PH scenario",
    x = "Mean proportion with missing naive binary outcome",
    y = "Power"
  )

ggsave("05_missingness_vs_power.png", p_miss, width = 14, height = 8, dpi = 300)


## 1F. TYPE I ERROR CURVES
type1_dt <- final_summary[
  HR == 1 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    cox_reject, logrank_reject, logit_reject, km_rd_reject, rmst_reject
  )
]

type1_long <- melt(
  type1_dt,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "TypeI"
)

type1_long[, Method := factor(method_map[Method], levels = unique(method_map[c("cox_reject","logrank_reject","logit_reject","km_rd_reject","rmst_reject")]))]

p_type1 <- ggplot(type1_long, aes(x = F0, y = TypeI, color = Method)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0.05, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Type I error curves",
    subtitle = "Null scenario: HR = 1, exponential PH setting",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Type I error"
  )

ggsave("06_type1_error_curves.png", p_type1, width = 14, height = 8, dpi = 300)

############################################################
## 2) OPTIONAL BUT EXCELLENT ADDITIONS
############################################################

# ==========================================================
# 2A. INFORMATION-LOSS SCHEMATIC
# This is a conceptual illustration, not from final_summary
# ==========================================================
info_loss_dt <- data.table(
  person = factor(c("Patient A", "Patient B", "Patient C"), levels = c("Patient A","Patient B","Patient C")),
  event_time = c(0.15, 0.85, NA_real_),
  binary_by_1 = c(1, 1, 0)
)

p_info_loss <- ggplot(info_loss_dt, aes(y = person)) +
  geom_segment(
    data = info_loss_dt[!is.na(event_time)],
    aes(x = 0, xend = event_time, yend = person),
    linewidth = 1
  ) +
  geom_point(
    data = info_loss_dt[!is.na(event_time)],
    aes(x = event_time),
    size = 3
  ) +
  geom_text(
    aes(x = 1.05, label = paste0("Binary by t=1: ", binary_by_1)),
    hjust = 0, size = 4
  ) +
  xlim(0, 1.45) +
  labs(
    title = "Information-loss schematic",
    subtitle = "Time-to-event distinguishes early vs late events; binary analysis does not",
    x = "Time",
    y = NULL
  ) +
  theme_bw(base_size = 12)

ggsave("07_information_loss_schematic.png", p_info_loss, width = 9, height = 4.5, dpi = 300)


# 2B. CENSORING -> MISSINGNESS CURVE

cens_miss_dt <- final_summary[
  dgm_type == "exp" & HR == 1.5 & F0 == 0.30,
  .(n_total, censor_prob, mean_missing_y_prop)
]

p_cens_miss <- ggplot(cens_miss_dt, aes(x = censor_prob, y = mean_missing_y_prop, group = n_total, color = factor(n_total))) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    title = "Censoring to missingness curve",
    subtitle = "Exponential PH scenario, HR = 1.5, F0 = 0.30",
    x = "Censoring proportion",
    y = "Mean proportion with missing naive binary outcome",
    color = "Sample size"
  )

ggsave("08_censoring_to_missingness_curve.png", p_cens_miss, width = 9, height = 5.5, dpi = 300)


# 2C. ESTIMAND DRIFT PLOT
# Show how the same HR maps to RD/RR/OR as baseline risk changes
# Uses truth columns in final_summary
estimand_dt <- unique(
  final_summary[
    dgm_type == "exp" & censor_prob == 0 & HR %in% c(1.2, 1.5, 2.0),
    .(F0, HR, RD, logRR, logOR)
  ]
)

estimand_long <- melt(
  estimand_dt,
  id.vars = c("F0", "HR"),
  variable.name = "Estimand",
  value.name = "TrueValue"
)

estimand_long[, Estimand := factor(Estimand, levels = c("RD", "logRR", "logOR"))]

p_estimand <- ggplot(estimand_long, aes(x = F0, y = TrueValue, color = factor(HR))) +
  geom_line(linewidth = 1) +
  facet_wrap(~ Estimand, scales = "free_y") +
  labs(
    title = "Estimand drift plot",
    subtitle = "The same hazard ratio can correspond to different fixed-time effect sizes",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "True effect size",
    color = "HR"
  )

ggsave("09_estimand_drift_plot.png", p_estimand, width = 10, height = 6, dpi = 300)


# 2D. PH vs NON-PH SCENARIO ILLUSTRATION
# Draw true survival curves from the truth formulas
t_grid <- seq(0, 1, length.out = 200)

# choose one illustrative scenario
F0_ex <- 0.30
HR_ex <- 1.5
delay_ex <- 0.5

H0_1 <- -log(1 - F0_ex)
lambda0 <- H0_1

# PH exponential
S0_exp <- exp(-lambda0 * t_grid)
S1_exp <- exp(-(HR_ex * lambda0) * t_grid)

# delayed effect non-PH
S0_del <- exp(-lambda0 * t_grid)
S1_del <- ifelse(
  t_grid <= delay_ex,
  exp(-lambda0 * t_grid),
  exp(-lambda0 * delay_ex - (HR_ex * lambda0) * (t_grid - delay_ex))
)

scen_dt <- rbind(
  data.table(time = t_grid, surv = S0_exp, arm = "Control", scenario = "PH: Exponential"),
  data.table(time = t_grid, surv = S1_exp, arm = "Treatment", scenario = "PH: Exponential"),
  data.table(time = t_grid, surv = S0_del, arm = "Control", scenario = "Non-PH: Delayed effect"),
  data.table(time = t_grid, surv = S1_del, arm = "Treatment", scenario = "Non-PH: Delayed effect")
)

p_scen <- ggplot(scen_dt, aes(x = time, y = surv, color = arm)) +
  geom_line(linewidth = 1) +
  facet_wrap(~ scenario) +
  labs(
    title = "PH vs non-PH scenario illustration",
    subtitle = "Illustrative true survival curves, F0 = 0.30, HR = 1.5",
    x = "Time",
    y = "Survival probability",
    color = NULL
  )

ggsave("10_PH_vs_nonPH_scenario_illustration.png", p_scen, width = 10, height = 5.5, dpi = 300)


# 2E. FAILURE RATE BAR PLOT
fail_dt <- final_summary[
  HR == 1.5 & F0 %in% c(0.10, 0.30, 0.60),
  .(
    n_total, F0, dgm_type, censor_prob,
    logit_fail_rate, firth_fail_rate, rmst_fail_rate, cox_fail_rate
  )
]

fail_long <- melt(
  fail_dt,
  id.vars = c("n_total", "F0", "dgm_type", "censor_prob"),
  variable.name = "Method",
  value.name = "FailRate"
)

fail_long[, Method := factor(
  Method,
  levels = c("cox_fail_rate", "logit_fail_rate", "firth_fail_rate", "rmst_fail_rate"),
  labels = c("Cox PH", "Naive Logistic", "Firth Logistic", "RMST")
)]

p_fail <- ggplot(fail_long, aes(x = Method, y = FailRate, fill = Method)) +
  geom_col() +
  facet_grid(censor_prob + dgm_type ~ n_total + F0, labeller = label_both) +
  labs(
    title = "Failure rate bar plot",
    subtitle = "Selected scenarios",
    x = NULL,
    y = "Failure rate"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

ggsave("11_failure_rate_bar_plot.png", p_fail, width = 16, height = 10, dpi = 300)

############################################################
## OPTIONAL: PRINT ALL
############################################################
print(p_heat)
print(p_bias)
print(p_cov)
print(p_power)
print(p_miss)
print(p_type1)
print(p_info_loss)
print(p_cens_miss)
print(p_estimand)
print(p_scen)
print(p_fail)


############################################################
## ADDITIONAL POSTER / PRESENTATION PLOTS

method_labels <- c(
  "Cox" = "Cox PH",
  "Naive_Logistic" = "Naive Logistic",
  "KM_RD" = "KM-based RD",
  "RMST" = "RMST"
)

# 1) FOCUSED COMPARISON:
#    Cox vs Naive Logistic vs KM-based RD
#    Power vs F0

plot_focus <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    n_total, F0, censor_prob,
    Cox = cox_reject,
    Naive_Logistic = logit_reject,
    KM_RD = km_rd_reject
  )
]

plot_focus_long <- melt(
  plot_focus,
  id.vars = c("n_total", "F0", "censor_prob"),
  variable.name = "Method",
  value.name = "Power"
)

plot_focus_long[, Method := factor(Method,
                                   levels = c("Cox", "Naive_Logistic", "KM_RD"),
                                   labels = method_labels[c("Cox", "Naive_Logistic", "KM_RD")])]

p_focus <- ggplot(plot_focus_long, aes(x = F0, y = Power, color = Method)) +
  geom_line(linewidth = 1) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Focused Comparison of Power",
    subtitle = "Exponential PH setting, HR = 1.5",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Power"
  ) +
  theme_bw(base_size = 12)

ggsave("poster_plot_1_focus_power_vs_F0.png", p_focus, width = 14, height = 8, dpi = 300)


# 2) EFFECT OF CENSORING:
#    Power vs censoring level
#    for selected F0 and HR

plot_censor <- final_summary[
  HR == 1.5 & F0 == 0.30 & dgm_type == "exp",
  .(
    n_total, censor_prob,
    Cox = cox_reject,
    Naive_Logistic = logit_reject,
    KM_RD = km_rd_reject
  )
]

plot_censor_long <- melt(
  plot_censor,
  id.vars = c("n_total", "censor_prob"),
  variable.name = "Method",
  value.name = "Power"
)

plot_censor_long[, Method := factor(Method,
                                    levels = c("Cox", "Naive_Logistic", "KM_RD"),
                                    labels = method_labels[c("Cox", "Naive_Logistic", "KM_RD")])]

p_censor <- ggplot(plot_censor_long, aes(x = factor(censor_prob), y = Power, color = Method, group = Method)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ n_total, labeller = label_both) +
  labs(
    title = "Effect of Censoring on Power",
    subtitle = "Exponential PH setting, HR = 1.5, F0 = 0.30",
    x = "Censoring proportion",
    y = "Power"
  ) +
  theme_bw(base_size = 12)

ggsave("poster_plot_2_effect_of_censoring.png", p_censor, width = 12, height = 7, dpi = 300)


# 3) PH vs NON-PH:
#    Cox vs RMST
#    Compare exponential PH vs delayed effect

plot_nonph <- final_summary[
  HR == 1.5 &
    F0 == 0.30 &
    censor_prob == 0.20 &
    dgm_type %in% c("exp", "delayed_effect_exp"),
  .(
    n_total, dgm_type,
    Cox = cox_reject,
    RMST = rmst_reject
  )
]

plot_nonph_long <- melt(
  plot_nonph,
  id.vars = c("n_total", "dgm_type"),
  variable.name = "Method",
  value.name = "Power"
)

plot_nonph_long[, Method := factor(Method,
                                   levels = c("Cox", "RMST"),
                                   labels = method_labels[c("Cox", "RMST")])]

plot_nonph_long[, dgm_type := factor(
  dgm_type,
  levels = c("exp", "delayed_effect_exp"),
  labels = c("PH: Exponential", "Non-PH: Delayed effect")
)]

p_nonph <- ggplot(plot_nonph_long, aes(x = n_total, y = Power, color = Method)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ dgm_type) +
  labs(
    title = "Power Under PH and Non-PH Settings",
    subtitle = "HR = 1.5, F0 = 0.30, censoring = 20%",
    x = "Sample size",
    y = "Power"
  ) +
  theme_bw(base_size = 12)

ggsave("poster_plot_3_PH_vs_nonPH.png", p_nonph, width = 11, height = 6, dpi = 300)


# 4) MISSINGNESS vs POWER:
#    Show how missing binary outcomes relate to performance

plot_missing <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    mean_missing_y_prop,
    n_total,
    censor_prob,
    Cox = cox_reject,
    Naive_Logistic = logit_reject,
    KM_RD = km_rd_reject
  )
]

plot_missing_long <- melt(
  plot_missing,
  id.vars = c("mean_missing_y_prop", "n_total", "censor_prob"),
  variable.name = "Method",
  value.name = "Power"
)

plot_missing_long[, Method := factor(Method,
                                     levels = c("Cox", "Naive_Logistic", "KM_RD"),
                                     labels = method_labels[c("Cox", "Naive_Logistic", "KM_RD")])]

p_missing <- ggplot(plot_missing_long, aes(x = mean_missing_y_prop, y = Power, color = Method)) +
  geom_point(alpha = 0.75, size = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Missing Binary Outcomes vs Power",
    subtitle = "Exponential PH setting, HR = 1.5",
    x = "Mean proportion with missing naive binary outcome",
    y = "Power"
  ) +
  theme_bw(base_size = 12)

ggsave("poster_plot_4_missingness_vs_power.png", p_missing, width = 14, height = 8, dpi = 300)


# 5) OPTIONAL BONUS:
#    Missingness vs Bias
#    This can be very useful for class presentation

plot_missing_bias <- final_summary[
  HR == 1.5 & dgm_type == "exp",
  .(
    mean_missing_y_prop,
    n_total,
    censor_prob,
    Naive_Logistic = logit_bias,
    KM_RD = km_rd_bias
  )
]

plot_missing_bias_long <- melt(
  plot_missing_bias,
  id.vars = c("mean_missing_y_prop", "n_total", "censor_prob"),
  variable.name = "Method",
  value.name = "Bias"
)

plot_missing_bias_long[, Method := factor(Method,
                                          levels = c("Naive_Logistic", "KM_RD"),
                                          labels = method_labels[c("Naive_Logistic", "KM_RD")])]

p_missing_bias <- ggplot(plot_missing_bias_long, aes(x = mean_missing_y_prop, y = Bias, color = Method)) +
  geom_point(alpha = 0.75, size = 2) +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_grid(censor_prob ~ n_total, labeller = label_both) +
  labs(
    title = "Missing Binary Outcomes vs Bias",
    subtitle = "Exponential PH setting, HR = 1.5",
    x = "Mean proportion with missing naive binary outcome",
    y = "Bias"
  ) +
  theme_bw(base_size = 12)

ggsave("poster_plot_5_missingness_vs_bias.png", p_missing_bias, width = 14, height = 8, dpi = 300)


# 6) OPTIONAL BONUS:
#    Heatmap of Cox advantage over Naive Logistic
#    across censoring levels

heat_dt2 <- final_summary[
  n_total == 250 & dgm_type == "exp",
  .(
    F0, HR, censor_prob,
    diff_power_cox_vs_logit = cox_reject - logit_reject
  )
]

p_heat2 <- ggplot(heat_dt2, aes(x = F0, y = HR, fill = diff_power_cox_vs_logit)) +
  geom_tile() +
  facet_wrap(~ censor_prob, labeller = label_both) +
  labs(
    title = "Power Advantage of Cox over Naive Logistic",
    subtitle = "Exponential PH setting, n = 250",
    x = "Baseline cumulative incidence F0(t=1)",
    y = "Hazard ratio",
    fill = "Power diff"
  ) +
  theme_bw(base_size = 12)

ggsave("poster_plot_6_heatmap_cox_vs_logit_by_censoring.png", p_heat2, width = 12, height = 4.5, dpi = 300)


## Print plots to screen
print(p_focus)
print(p_censor)
print(p_nonph)
print(p_missing)
print(p_missing_bias)
print(p_heat2)



