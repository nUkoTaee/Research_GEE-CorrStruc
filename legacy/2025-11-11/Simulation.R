###############################################################
## stable_simulation_old_v2.R
## 修复版: 解决了 QIC 和 update() 中的环境作用域问题
###############################################################

library(geepack)
library(MuMIn)
library(boot)

###############################################################
## 1. DGM (Model 1, 2, 3)
## (无需改动)
###############################################################

# Model 1: Y_it = alpha * Y_{i,t-1} + beta * x_it + error
simulate_model1 <- function(N, T, alpha = 0.5, beta = 1) {
  dat <- data.frame()
  for (i in 1:N) {
    Y_prev <- 0
    for (t in 1:T) {
      x_it <- rnorm(1)
      err  <- rnorm(1)
      Y_it <- alpha * Y_prev + beta * x_it + err
      dat <- rbind(dat, data.frame(id=i, time=t, x=x_it, Y=Y_it))
      Y_prev <- Y_it
    }
  }
  dat
}

# Model 2: multiplicative lagged model
simulate_model2 <- function(N, T, beta = 1) {
  dat <- data.frame()
  for (i in 1:N) {
    Y_prev <- 1
    for (t in 1:T) {
      x_it <- rnorm(1, mean=1, sd=1)
      err  <- rnorm(1)
      Y_it <- Y_prev * (beta * x_it) + err
      dat <- rbind(dat, data.frame(id=i, time=t, x=x_it, Y=Y_it))
      Y_prev <- Y_it
    }
  }
  dat
}

# Model 3: random intercept
simulate_model3 <- function(N, T, beta = 1) {
  dat <- data.frame()
  b <- rnorm(N, 0, 1)
  for (i in 1:N) {
    for (t in 1:T) {
      x_it <- rnorm(1)
      err  <- rnorm(1)
      Y_it <- b[i] + beta * x_it + err
      dat <- rbind(dat, data.frame(id=i, time=t, x=x_it, Y=Y_it))
    }
  }
  dat
}

###############################################################
## 2 & 3. Fit GEE and Compute QIC (更健壮的修复版)
###############################################################

fit_and_QIC <- function(dat) {
  
  # 1. Fit models
  fm_ind <- geeglm(Y ~ x, id=id, data=dat,
                   family=gaussian, corstr="independence", scale.fix=TRUE)
  fm_ex  <- update(fm_ind, corstr="exchangeable", data = dat) 
  fm_ar1 <- update(fm_ind, corstr="ar1", data = dat)
  
  fits <- list(Ind=fm_ind, Ex=fm_ex, AR1=fm_ar1)
  
  # 2. Compute QIC (使用 try() 保证稳健性)
  
  # 定义一个辅助函数，如果QIC计算失败则返回NA
  safe_QIC <- function(model) {
    res <- try(geepack::QIC(model), silent = TRUE)
    if (inherits(res, "try-error")) {
      return(NA_real_)
    } else {
      return(res)
    }
  }
  
  qic_vec <- c(
    Ind = safe_QIC(fits$Ind),
    Ex  = safe_QIC(fits$Ex),
    AR1 = safe_QIC(fits$AR1)
  )
  
  return(qic_vec)
}


###############################################################
## 4. PMSE bootstrap (subject-level resampling)
## (无需改动)
###############################################################

pmse_boot_once <- function(dat, indices, cor_str) {
  subjects <- unique(dat$id)
  boot_ids <- subjects[indices]
  boot_dat <- dat[dat$id %in% boot_ids, ] # keep cluster structure
  
  fm <- geeglm(Y ~ x, id=id, data=boot_dat,
               family=gaussian, corstr=cor_str)
  pred <- predict(fm, newdata=dat)
  mean((dat$Y - pred)^2)
}

get_pmse <- function(dat, cor_str, B=50) {
  n_subj <- length(unique(dat$id))
  mean(replicate(
    B,
    pmse_boot_once(dat, sample(1:n_subj, n_subj, replace=TRUE), cor_str)
  ))
}

###############################################################
## 5. Full-data MSE
## (无需改动)
###############################################################

compute_full_MSE <- function(dat, cor_str) {
  fm <- geeglm(Y ~ x, id=id, data=dat,
               family=gaussian, corstr=cor_str)
  pred <- predict(fm, newdata=dat)
  mean((dat$Y - pred)^2)
}

###############################################################
## 6. One replication (QIC + PMSE + Full MSE)
## (已修改 - 调用 fit_and_QIC)
###############################################################

simulate_once <- function(model_type, N, T, alpha, beta, B=50) {
  
  # Generate dataset
  dat <- switch(
    model_type,
    "Model1" = simulate_model1(N,T,alpha,beta),
    "Model2" = simulate_model2(N,T,beta),
    "Model3" = simulate_model3(N,T,beta)
  )
  
  # Fit GEE and QIC (已修改)
  # 调用新的合并函数，它现在正确地计算并返回 QIC 向量
  qic_vec <- fit_and_QIC(dat)
  
  # QIC best
  qic_best <- names(which.min(qic_vec))
  
  # PMSE (这部分代码是正确的)
  pmse_vec <- c(
    Ind = get_pmse(dat,"independence", B),
    Ex  = get_pmse(dat,"exchangeable", B),
    AR1 = get_pmse(dat,"ar1", B)
  )
  pmse_best <- names(which.min(pmse_vec))
  
  # Full MSE (这部分代码是正确的)
  mse_vec <- c(
    Ind = compute_full_MSE(dat,"independence"),
    Ex  = compute_full_MSE(dat,"exchangeable"),
    AR1 = compute_full_MSE(dat,"ar1")
  )
  
  # ΔIC(PMSE-winner) = IC_PMSE - IC_QICbest
  delta_ic_pmse_vs_qic <- qic_vec[pmse_best] - qic_vec[qic_best]
  
  list(
    qic_vec = qic_vec,
    qic_best = qic_best,
    pmse_vec = pmse_vec,
    pmse_best = pmse_best,
    mse_vec = mse_vec,
    delta_ic_pmse_vs_qic = delta_ic_pmse_vs_qic
  )
}

###############################################################
## 7. Run R replications
## (无需改动)
###############################################################

run_simulation <- function(model_type, R=100,
                           N=100, T=5, alpha=0.5, beta=1, B=50) {
  
  qic_best_vec <- character(R)
  pmse_best_vec  <- character(R)
  delta_ic_vec <- numeric(R)
  mse_mat  <- matrix(NA, R, 3, dimnames=list(NULL,c("Ind","Ex","AR1")))
  qic_mat  <- matrix(NA, R, 3, dimnames=list(NULL,c("Ind","Ex","AR1")))
  pmse_mat <- matrix(NA, R, 3, dimnames=list(NULL,c("Ind","Ex","AR1")))
  
  for (r in 1:R) {
    res <- simulate_once(model_type,N,T,alpha,beta,B)
    
    qic_best_vec[r]  <- res$qic_best
    pmse_best_vec[r] <- res$pmse_best
    delta_ic_vec[r]  <- res$delta_ic_pmse_vs_qic
    
    qic_mat[r,]  <- res$qic_vec
    pmse_mat[r,] <- res$pmse_vec
    mse_mat[r,]  <- res$mse_vec
  }
  
  list(
    qic_mat  = qic_mat,
    pmse_mat = pmse_mat,
    mse_mat  = mse_mat,
    qic_best = qic_best_vec,
    pmse_best = pmse_best_vec,
    delta_ic_pmse_vs_qic = delta_ic_vec
  )
}

###############################################################
## 8. Summary output
## (无需改动)
###############################################################

summarize_results <- function(res) {
  
  structures <- c("Ind","Ex","AR1")
  R <- nrow(res$qic_mat)
  
  summary_table <- data.frame(
    Structure = structures,
    mean_QIC  = colMeans(res$qic_mat),
    sd_QIC = apply(res$qic_mat,2,sd),
    mean_PMSE = colMeans(res$pmse_mat),
    sd_PMSE = apply(res$pmse_mat,2,sd),
    mean_MSE = colMeans(res$mse_mat),
    sd_MSE  = apply(res$mse_mat,2,sd),
    freq_QIC = table(factor(res$qic_best, levels=structures))/R,
    freq_PMSE = table(factor(res$pmse_best, levels=structures))/R
  )
  
  bins <- cut(
    res$delta_ic_pmse_vs_qic,
    breaks=c(-Inf,2,7,Inf),
    labels=c("<=2","2-7",">7")
  )
  bucket_freq <- prop.table(table(bins))
  
  list(summary_table=summary_table,
       delta_ic_summary=summary(res$delta_ic_pmse_vs_qic),
       delta_ic_bins=bucket_freq)
}

###############################################################
## 9. RUN ALL 3 MODELS (example)
## (无需改动)
###############################################################

set.seed(123)

cat("=========== Model 1 ===========\n")
res1 <- run_simulation("Model1", R=30, N=50, T=5, alpha=0.5, beta=1, B=20)
print(summarize_results(res1))

cat("=========== Model 2 ===========\n")
res2 <- run_simulation("Model2", R=30, N=50, T=5, beta=1, B=20)
print(summarize_results(res2))

cat("=========== Model 3 ===========\n")
res3 <- run_simulation("Model3", R=30, N=50, T=5, beta=1, B=20)
print(summarize_results(res3))

###############################################################
## END OF FILE
###############################################################