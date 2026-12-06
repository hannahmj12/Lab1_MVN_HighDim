###############################################################################
# Lab1_MVN_HighDim.R
# High-Dimensional Estimation under MVN: the "Financial Crisis" Portfolio
# STA504B-8 | p = 50 ETFs, n = 40 months
# Estimators: (i) classical MLE  (ii) Ledoit-Wolf shrinkage  (iii) Graphical lasso
# All plots are displayed in R (no files are saved).
###############################################################################

# ---- Packages ----------------------------------------------------------------
suppressPackageStartupMessages(library(MASS))          # ships with R
if (!requireNamespace("glasso", quietly = TRUE)) install.packages("glasso")
library(glasso)

set.seed(504)

p <- 50      # number of ETFs
n <- 40      # months of history
B <- 100     # Monte-Carlo replications (use 30 for a quick test)

#------------------------------------------------------------------------------
# 0. HELPER FUNCTIONS
#------------------------------------------------------------------------------
fro2 <- function(A) sum(A^2)                            # squared Frobenius norm

mle_cov <- function(X) {                                # classical MLE (divisor n)
  Xc <- sweep(X, 2, colMeans(X))
  crossprod(Xc) / nrow(X)
}

gmv_weights <- function(Sigma) {                        # Markowitz global-min-variance
  w <- solve(Sigma, rep(1, ncol(Sigma)))
  w / sum(w)
}

gmv_pinv <- function(Sigma) {                           # same, using pseudo-inverse
  w <- ginv(Sigma) %*% rep(1, ncol(Sigma))
  as.numeric(w / sum(w))
}

# Ledoit-Wolf (2004) linear shrinkage toward m*I with analytic optimal intensity
lw_shrink <- function(X) {
  n <- nrow(X); p <- ncol(X)
  Xc <- sweep(X, 2, colMeans(X))
  S  <- crossprod(Xc) / n
  m  <- sum(diag(S)) / p
  d2 <- sum((S - m * diag(p))^2) / p
  b2 <- 0
  for (i in 1:n) b2 <- b2 + sum((tcrossprod(Xc[i, ]) - S)^2) / p
  b2 <- min(b2 / n^2, d2)
  alpha <- b2 / d2
  list(Sigma = alpha * m * diag(p) + (1 - alpha) * S, alpha = alpha)
}

# Graphical lasso (L1-penalised MVN likelihood); rho chosen by 5-fold CV
glasso_cv <- function(X,
                      rho_grid = c(0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.80),
                      K = 5) {
  n <- nrow(X); p <- ncol(X)
  Z   <- scale(X)
  sds <- attr(Z, "scaled:scale")
  folds <- sample(rep(1:K, length.out = n))
  cv <- sapply(rho_grid, function(rho) {
    mean(sapply(1:K, function(k) {
      tr <- Z[folds != k, , drop = FALSE]
      va <- Z[folds == k, , drop = FALSE]
      Str <- crossprod(sweep(tr, 2, colMeans(tr))) / nrow(tr)
      fit <- tryCatch(glasso(Str, rho = rho, penalize.diagonal = FALSE),
                      error = function(e) NULL)
      if (is.null(fit)) return(-Inf)
      Th <- fit$wi
      as.numeric(determinant(Th, logarithm = TRUE)$modulus) -
        sum((crossprod(va) / nrow(va)) * Th)           # held-out Gaussian log-lik
    }))
  })
  rho_best <- rho_grid[which.max(cv)]
  fit <- glasso(crossprod(Z) / n, rho = rho_best, penalize.diagonal = FALSE)
  D <- diag(sds, p)
  W <- D %*% fit$w %*% D                               # back to covariance scale
  list(Sigma = (W + t(W)) / 2, rho = rho_best)
}

#------------------------------------------------------------------------------
# 1. SIMULATE THE RETURN MATRIX (MVN)
#    n = 40 months x p = 50 ETFs  (the 50 x 40 matrix is its transpose)
#    True Sigma: 5 sectors x 10 ETFs, within-sector corr 0.55, between 0.25,
#    monthly volatilities between 3% and 7%
#------------------------------------------------------------------------------
sector <- rep(1:5, each = p / 5)
R_true <- outer(sector, sector, function(a, b) ifelse(a == b, 0.55, 0.25))
diag(R_true) <- 1
vol <- runif(p, 0.03, 0.07)
Sigma_true <- diag(vol) %*% R_true %*% diag(vol)
Sigma_true <- (Sigma_true + t(Sigma_true)) / 2
mu_true <- rnorm(p, 0.006, 0.004)

X <- mvrnorm(n, mu_true, Sigma_true)
cat("Return matrix dimension (months x ETFs):", dim(X), "\n")
cat("Transposed (ETFs x months):", dim(t(X)), "\n")

#------------------------------------------------------------------------------
# 2. CLASSICAL MLE AND MARKOWITZ: SHOW THAT IT FAILS
#------------------------------------------------------------------------------
S_mle  <- mle_cov(X)
ev_mle <- eigen(S_mle, symmetric = TRUE, only.values = TRUE)$values
tol    <- 1e-10 * max(ev_mle)
rank_S <- sum(ev_mle > tol)

cat("\n================ CLASSICAL MLE DIAGNOSTICS ================\n")
cat("p =", p, "| n =", n, "| numerical rank of MLE =", rank_S,
    "(theory: <= n-1 =", n - 1, ")\n")
cat("Number of (near-)zero eigenvalues:", sum(ev_mle <= tol), "\n")
cat("Smallest |eigenvalue|:", format(min(abs(ev_mle)), digits = 3), "\n")
cat("Condition number (max/min|eig|):",
    format(max(ev_mle) / min(abs(ev_mle)), digits = 3), "\n")
cat("det(MLE) =", format(prod(ev_mle), digits = 3),
    " -> singular; likelihood unbounded\n")

cat("\nAttempt 1: solve(S_mle) for Markowitz weights ...\n")
res1 <- tryCatch(gmv_weights(S_mle), error = function(e) e)
if (inherits(res1, "error")) {
  cat("  FAILED as predicted ->", conditionMessage(res1), "\n")
} else {
  cat("  Returned numbers, but they are numerical noise.\n")
  cat("  Gross leverage sum|w| =", format(sum(abs(res1)), digits = 3),
      "| max|w| =", format(max(abs(res1)), digits = 3), "\n")
}

cat("\nAttempt 2: tiny ridge jitter (1e-12 * I) to force an inverse\n")
w_jit <- gmv_weights(S_mle + 1e-12 * diag(p))
cat("  Gross leverage sum|w| =", format(sum(abs(w_jit)), digits = 3),
    "| max|w| =", format(max(abs(w_jit)), digits = 3), "\n")

cat("\nAttempt 3: Moore-Penrose pseudo-inverse\n")
w_pinv <- gmv_pinv(S_mle)
cat("  Gross leverage sum|w| =", format(sum(abs(w_pinv)), digits = 3), "\n")

w_pinv_2 <- gmv_pinv(mle_cov(X[-1, ]))      # drop ONE month and re-estimate
cat("  Corr(weights: full sample vs. sample minus 1 month) =",
    round(cor(w_pinv, w_pinv_2), 3),
    " -> weights are unstable (should be near 1 if stable)\n")

#------------------------------------------------------------------------------
# 3. REGULARISED COVARIANCE ESTIMATORS (main sample)
#------------------------------------------------------------------------------
lw <- lw_shrink(X);  S_lw <- lw$Sigma
gl <- glasso_cv(X);  S_gl <- gl$Sigma

cat("\n================ REGULARISED ESTIMATORS ================\n")
cat("Ledoit-Wolf shrinkage intensity alpha* =", round(lw$alpha, 4), "\n")
cat("Graphical lasso CV-selected rho        =", gl$rho, "\n")

ev_lw <- eigen(S_lw, symmetric = TRUE, only.values = TRUE)$values
ev_gl <- eigen(S_gl, symmetric = TRUE, only.values = TRUE)$values
ev_tr <- eigen(Sigma_true, symmetric = TRUE, only.values = TRUE)$values

cond <- c(True   = max(ev_tr) / min(ev_tr),
          MLE    = max(ev_mle) / min(abs(ev_mle)),
          LW     = max(ev_lw) / min(ev_lw),
          GLASSO = max(ev_gl) / min(ev_gl))
cat("\nCondition numbers:\n"); print(format(cond, digits = 3, scientific = TRUE))

w_true <- gmv_weights(Sigma_true)
w_lw   <- gmv_weights(S_lw)
w_gl   <- gmv_weights(S_gl)
true_var <- function(w) as.numeric(t(w) %*% Sigma_true %*% w)

cat("\nTrue portfolio variance of the GMV weights built from each estimator:\n")
print(signif(c(Oracle = true_var(w_true), MLE_pinv = true_var(w_pinv),
               LW = true_var(w_lw), GLASSO = true_var(w_gl)), 4))

#------------------------------------------------------------------------------
# 4. MONTE-CARLO EVALUATION
#    In-sample  : error measured against the TRAINING sample covariance S
#    Out-of-sample: error measured against the TRUE Sigma
#    MSE = mean ||Sigma_hat - target||_F^2 ; Bias^2 = ||mean(Sigma_hat) - target||_F^2
#    Variance = mean ||Sigma_hat - mean(Sigma_hat)||_F^2  (MSE = Bias^2 + Var)
#------------------------------------------------------------------------------
cat("\nRunning Monte-Carlo (B =", B, ") ... please wait\n")
est <- list(MLE = vector("list", B), LW = vector("list", B), GLASSO = vector("list", B))
S_train <- vector("list", B)
lev  <- list(MLE = numeric(B), LW = numeric(B), GLASSO = numeric(B))
rvar <- list(MLE = numeric(B), LW = numeric(B), GLASSO = numeric(B))

for (b in 1:B) {
  Xb <- mvrnorm(n, mu_true, Sigma_true)
  Sb <- mle_cov(Xb)
  S_train[[b]]    <- Sb
  est$MLE[[b]]    <- Sb
  est$LW[[b]]     <- lw_shrink(Xb)$Sigma
  est$GLASSO[[b]] <- glasso_cv(Xb)$Sigma
  wb <- list(MLE    = gmv_pinv(Sb),
             LW     = gmv_weights(est$LW[[b]]),
             GLASSO = gmv_weights(est$GLASSO[[b]]))
  for (k in names(wb)) {
    lev[[k]][b]  <- sum(abs(wb[[k]]))
    rvar[[k]][b] <- true_var(wb[[k]])
  }
  if (b %% 10 == 0) cat("  replication", b, "of", B, "\n")
}

metrics <- function(Sh, Str, Sigma) {
  Bn   <- length(Sh)
  Sbar <- Reduce("+", Sh) / Bn
  # out-of-sample (target = true Sigma)
  mse_o  <- mean(sapply(Sh, function(M) fro2(M - Sigma)))
  bias_o <- fro2(Sbar - Sigma)
  var_o  <- mean(sapply(Sh, function(M) fro2(M - Sbar)))
  # in-sample (target = training sample covariance)
  Dl   <- Map(function(M, S) M - S, Sh, Str)
  Dbar <- Reduce("+", Dl) / Bn
  mse_i  <- mean(sapply(Dl, fro2))
  bias_i <- fro2(Dbar)
  var_i  <- mean(sapply(Dl, function(M) fro2(M - Dbar)))
  c(InSample_MSE = mse_i, InSample_Bias2 = bias_i, InSample_Var = var_i,
    OutSample_MSE = mse_o, OutSample_Bias2 = bias_o, OutSample_Var = var_o,
    OutSample_RelErr = mse_o / fro2(Sigma))
}

results <- t(sapply(est, metrics, Str = S_train, Sigma = Sigma_true))
results <- data.frame(Estimator = rownames(results), results, row.names = NULL)

cat("\n=========== FROBENIUS ERROR DECOMPOSITION (squared Frobenius norm) ===========\n")
print(results, digits = 4)
cat("\nCheck MSE - (Bias^2 + Var), out-of-sample (should be ~0):\n")
print(with(results, signif(OutSample_MSE - (OutSample_Bias2 + OutSample_Var), 3)))

port <- data.frame(Estimator          = names(rvar),
                   Mean_GrossLeverage = sapply(lev, mean),
                   Mean_TrueVariance  = sapply(rvar, mean),
                   Oracle_Variance    = true_var(w_true))
cat("\n=========== PORTFOLIO-LEVEL RESULTS (averaged over Monte-Carlo) ===========\n")
print(port, digits = 4)

#------------------------------------------------------------------------------
# 5. PLOTS (all shown in the R graphics window / RStudio Plots pane)
#------------------------------------------------------------------------------
floor_ev <- function(e) pmax(abs(e), 1e-18)       # lets exact zeros show on log axis

# ---- PLOT 1: SCREE PLOT (condition-number explosion) ----
ylim <- range(floor_ev(ev_mle), ev_lw, ev_gl, ev_tr)
plot(1:p, floor_ev(ev_mle), type = "b", pch = 16, col = "red", log = "y", ylim = ylim,
     xlab = "Eigenvalue index (largest to smallest)",
     ylab = "Eigenvalue (log scale)",
     main = "Scree Plot: MLE Collapse vs Regularised Estimators (p = 50, n = 40)")
lines(1:p, ev_tr, type = "b", pch = 17, col = "black")
lines(1:p, ev_lw, type = "b", pch = 15, col = "blue")
lines(1:p, ev_gl, type = "b", pch = 18, col = "darkgreen")
abline(v = n - 1, lty = 2, col = "grey40")
text(n - 1, ylim[2] / 5, "rank limit n-1 = 39", pos = 2, cex = 0.8, col = "grey30")
legend("bottomleft", cex = 0.8, bty = "n",
       legend = c(sprintf("MLE (cond ~ %.1e, singular)", cond["MLE"]),
                  sprintf("True Sigma (cond = %.1f)", cond["True"]),
                  sprintf("Ledoit-Wolf (cond = %.1f)", cond["LW"]),
                  sprintf("Graphical lasso (cond = %.1f)", cond["GLASSO"])),
       col = c("red", "black", "blue", "darkgreen"),
       pch = c(16, 17, 15, 18), lty = 1)

# ---- PLOT 2: Markowitz weight instability (gross leverage across resamples) ----
boxplot(lev, log = "y", col = c("tomato", "lightblue", "lightgreen"),
        ylab = "Gross leverage  sum|w|  (log scale)",
        main = paste("Markowitz Weight Instability across", B, "Resampled Histories"))
abline(h = sum(abs(w_true)), lty = 2)
legend("topright", legend = "Oracle (true Sigma)", lty = 2, bty = "n")

# ---- PLOT 3: Out-of-sample Bias^2 + Variance ----
bv <- rbind(Bias2 = results$OutSample_Bias2, Variance = results$OutSample_Var)
colnames(bv) <- results$Estimator
barplot(bv, col = c("steelblue", "orange"), legend.text = TRUE,
        ylab = "Squared Frobenius error vs true Sigma",
        main = "Out-of-Sample Error: Bias^2 + Variance")

# ---- PLOT 4: In-sample vs Out-of-sample MSE side by side ----
mse_mat <- rbind(`In-sample` = results$InSample_MSE,
                 `Out-of-sample` = results$OutSample_MSE)
colnames(mse_mat) <- results$Estimator
barplot(mse_mat, beside = TRUE, col = c("grey70", "firebrick"), legend.text = TRUE,
        args.legend = list(x = "topright", bty = "n"),
        ylab = "Frobenius MSE",
        main = "In-Sample vs Out-of-Sample Frobenius MSE")

# ---- PLOT 5: One-page dashboard (all four panels together) ----
op <- par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
plot(1:p, floor_ev(ev_mle), type = "b", pch = 16, col = "red", log = "y", ylim = ylim,
     xlab = "Index", ylab = "Eigenvalue (log)", main = "Scree Plot")
lines(1:p, ev_tr, type = "b", pch = 17, col = "black")
lines(1:p, ev_lw, type = "b", pch = 15, col = "blue")
lines(1:p, ev_gl, type = "b", pch = 18, col = "darkgreen")
abline(v = n - 1, lty = 2, col = "grey40")
legend("bottomleft", cex = 0.6, bty = "n",
       legend = c("MLE", "True", "Ledoit-Wolf", "Glasso"),
       col = c("red", "black", "blue", "darkgreen"), pch = c(16, 17, 15, 18), lty = 1)
boxplot(lev, log = "y", col = c("tomato", "lightblue", "lightgreen"),
        ylab = "Gross leverage (log)", main = "Weight Instability")
barplot(bv, col = c("steelblue", "orange"), main = "OOS Bias^2 + Variance",
        ylab = "Squared Frobenius error")
barplot(mse_mat, beside = TRUE, col = c("grey70", "firebrick"),
        main = "In- vs Out-of-Sample MSE", ylab = "Frobenius MSE")
par(op)

cat("\nDone. Use the arrows in the Plots pane to view all 5 plots.\n")

