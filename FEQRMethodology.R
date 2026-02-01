##############################################################################
# Functions for  FE-QR project
##############################################################################

# --- Dependencies
if (!requireNamespace("quantreg", quietly = TRUE)) {
  install.packages("quantreg")
}
library(quantreg)
library(ggplot2)

# Function to simulate from location-scale DGP
simulate_loc_scale <- function(n = 25, T = 5, gamma = 0.5, error = "normal") {
  eta <- runif(n, 0, 1)
  x <- matrix(0, n, T)
  y <- matrix(0, n, T)
  
  for (i in 1:n) {
    z_it <- rchisq(T, df = 3)
    x[i, ] <- 0.3 * eta[i] + z_it
    
    if(error == "normal") eps_it <- rnorm(T)
    if(error == "cauchy") eps_it <- rcauchy(T)
    if(error == "chisq3") eps_it <- rchisq(T, df = 3)  # centered χ² (optional)
    
    y[i, ] <- eta[i] + x[i, ] + (1 + gamma * x[i, ]) * eps_it
  }
  
  list(y = y, x = x, eta = eta)
}

##############################################################################
# Standard FE-QR
##############################################################################

# FE-QR optimization function 
fe_qr_formula <- function(y, X, id, tau = 0.5, method = "sfn") {
  # Input: y is NTx1 vector
  #.       X is NTxp matrix          
  df <- data.frame(y = y, id = factor(id), X)
  # build a formula: y ~ X1 + X2 + ... + factor(id) - 1
  # factor(id) - 1 builds indicators for every unit
  x_terms <- paste(colnames(X), collapse = " + ")
  fml <- as.formula(paste("y ~", x_terms, "+ factor(id) - 1"))
  fit <- rq(fml, tau = tau, data = df, method = method)
  
  p <- ncol(X)
  coefs <- coef(fit)
  beta_hat  <- unname(coefs[seq_len(p)])
  alpha_hat <- unname(coefs[-seq_len(p)])   # one per id (same order as levels(df$id))
  list(beta = beta_hat, alpha = alpha_hat, fit = fit)
}

##############################################################################
# Kernels for smoothing 
##############################################################################

# ---- Galvão & Kato (2016) kernel (fourth order) and its survival G ----
# K(u) = 105/64 * (1 - 5u^2 + 7u^4 - 3u^6) * 1{|u|<=1}
K_gk <- function(u) {
  shp <- dim(u)
  v   <- as.vector(u)
  z   <- numeric(length(v))
  inside <- abs(v) <= 1
  vv  <- v[inside]
  z[inside] <- (105/64) * (1 - 5*vv^2 + 7*vv^4 - 3*vv^6)
  if (!is.null(shp)) dim(z) <- shp
  z
}

# G(u) = ∫_{u}^{∞} K(v) dv = ∫_{u}^{1} K(v) dv for |u|<=1; = 1 for u<=-1; = 0 for u>=1
# Use the closed-form antiderivative of the polynomial part.
G_gk <- function(u) {
  shp <- dim(u)
  v   <- as.vector(u)
  out <- numeric(length(v))
  out[v <= -1] <- 1
  out[v >=  1] <- 0
  mid <- (v > -1) & (v < 1)
  A <- function(x) x - (5/3)*x^3 + (7/5)*x^5 - (3/7)*x^7
  out[mid] <- (105/64) * (A(1) - A(v[mid]))
  if (!is.null(shp)) dim(out) <- shp
  out
}


# Scaled versions: G_h(r) = G(r/h)
G_h  <- function(r, h) G_gk(r / h)

##############################################################################
# Visualization of different objective functions
##############################################################################

qrobj <- function(u, tau) u * (tau - (u <= 0))
# For visualization purpose, we set h = 2
sqrobj <- function(u, tau, h = 2) u * (tau - G_h(u, 2))

x_seq <- seq(-2, 2, by = 0.01)
G_seq <- G_h(x_seq, 1)
qr_seq <- qrobj(x_seq, 0.75)
sqr_seq <- sqrobj(x_seq, 0.75)

ggplot() + geom_line(aes(x = x_seq, y = sqr_seq)) +
  geom_line(aes(x = x_seq, y = qr_seq)) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") + 
  geom_hline(yintercept = 1, color = "red", linetype = "dashed") +
  geom_vline(xintercept = 0, color = "blue", linetype = "dotted")
# Note the non-convexity of the SQR objective function

# Scaled versions:
K_h <- function(r, h) (1/h) * K_gk(r / h)

##############################################################################
# Smoothed FE-QR
##############################################################################

# ---- FE–SQR objective and gradient (their eq. (3) and scores) ----
# Objective: (1/(nT)) sum r_it * (tau - G_h(r_it)),  r_it = y_it - alpha_i - x_it' beta
# Gradient uses the smoothed scores (H(1), H(2)): grad = -H (sign carefully)
fe_sqr_objective <- function(theta, y, X, id, tau, h) {
  n  <- max(id)
  p  <- ncol(X)
  alpha <- theta[seq_len(n)]
  beta  <- theta[(n+1):(n+p)]
  r <- y - alpha[id] - as.numeric(X %*% beta)
  obj <- mean( r * (tau - G_h(r, h)) )
  # gradient
  # dL/d alpha_i = - mean_{t in i}[(tau - G_h(r)) + r*K_h(r)]
  # dL/d beta    = - mean[ ((tau - G_h(r)) + r*K_h(r)) * x ]
  s_term <- (tau - G_h(r, h)) + r * K_h(r, h)
  # alpha gradient
  grad_alpha <- numeric(n)
  # average over each i
  for (i in 1:n) {
    idx <- (id == i)
    grad_alpha[i] <- - mean( s_term[idx] )
  }
  # beta gradient
  grad_beta <- -colMeans( s_term * X )
  list(value = obj, grad = c(grad_alpha, grad_beta))
}

# Function to optimize FE-SQR using BFGS
fe_sqr_fit <- function(y, X, id, tau = 0.5, c1 = 1.0) {
  stopifnot(length(y) == nrow(X), length(y) == length(id))
  n <- max(id); Tbar <- length(y) / n; p <- ncol(X)
  
  # 1) Starting values: standard FE-QR (Koenker-Bassett with unit dummies)
  qr_fnc_fit <- fe_qr_formula(y, X, id, tau)
  
  beta0  <- qr_fnc_fit$beta
  alpha0 <- qr_fnc_fit$alpha
  # residuals for bandwidth sd s:
  r0 <- y - alpha0[id] - as.numeric(X %*% beta0)
  s1 <- sd(r0)
  
  # 2) Bandwidth (Galvão-Kato rule for FE-SQR objective): h = c1 * s * (nT)^(-1/7)
  h <- c1 * s1 * (n * Tbar)^(-1/7)
  
  # 3) Optimize smoothed objective with analytic gradient
  theta0 <- c(alpha0, beta0)
  
  obj_grad <- function(th) fe_sqr_objective(th, y, X, id, tau, h)
  fn  <- function(th) obj_grad(th)$value
  gr  <- function(th) obj_grad(th)$grad
  
  opt <- optim(
    par = theta0, fn = fn, gr = gr,
    method = "BFGS",
    control = list(maxit = 500, reltol = 1e-9)
  )
  
  theta_hat <- opt$par
  list(
    beta  = theta_hat[(n+1):(n+p)],
    alpha = theta_hat[seq_len(n)],
    bandwidth = h,
    value = opt$value,
    convergence = opt$convergence,
    message = opt$message
  )
}


# Derivative of K_gk (analytically computed)
K_gk_prime <- function(u) {
  shp <- dim(u)
  v   <- as.vector(u)
  z   <- numeric(length(v))
  inside <- abs(v) <= 1
  vv  <- v[inside]
  z[inside] <- (105/64) * (-10*vv + 28*vv^3 - 18*vv^5)
  if (!is.null(shp)) dim(z) <- shp
  z
}

##############################################################################
# Bias-corrected SFE-QR
##############################################################################

# Bias-corrected FE–SQR for p = 1, X and y are N x T matrices
# id and tau are accepted for API-compatibility but not used here.
fe_sqr_bias_corrected <- function(y, X, id = NULL, alpha_hat, beta_hat, tau = NULL, c2 = 2, kappa_n = 0.01) {
  stopifnot(is.matrix(X), is.matrix(y), all(dim(X) == dim(y)))
  
  n   <- nrow(X)
  Tn  <- ncol(X)
  
  # Residuals u_it = y_it - alpha_i - x_it * beta
  u <- y - matrix(alpha_hat, n, Tn, byrow = FALSE) - X * as.numeric(beta_hat)
  
  s2 <- sd(u)
  
  # 2) Bandwidth (Galvão-Kato rule for FE-SQR objective): h = c2 * s * (nT)^(-1/5)
  h <- c2 * s2 * (Tn)^(-1/5)
  
  # scaled derivative of K: d/dr K_h(r,h) = (1/h^2) * K_gk_prime(r/h)
  Kprime_h <- function(r, h) (1 / h^2) * K_gk_prime(r / h)
  
  
  # Kernel weights (N x T)
  Kh  <- K_h(u, h)
  f_hat <- rowMeans(Kh)
  s_hat <- ifelse(f_hat > kappa_n, 1 / f_hat, NA_real_)
  
  # gamma_i and nu_i (both length n), vectorized
  # gamma_i = s_i * mean_t[ K_h(u_it,h) * X_it ]
  mKX   <- rowMeans(Kh * X)
  gamma <- s_hat * mKX
  
  # nu_i = (1/T) * sum_t Kprime_h(u_it,h) * (X_it - gamma_i)
  Kph    <- Kprime_h(u, h)
  Xc     <- X - matrix(gamma, n, Tn, byrow = FALSE)  # row-wise recycle
  nu     <- rowSums(Kph * Xc) / Tn
  
  # Trimming
  keep   <- which(!is.na(s_hat))
  n_eff  <- length(keep)
  if (n_eff == 0L) stop("All observations trimmed (increase kappa_n or adjust h).")
  
  # Γ_n (scalar): (1/(n_eff*T)) * sum_{i,t} K_h(u_it,h) * X_it * (X_it - gamma_i)
  Gamma_hat <- sum((Kh * X * Xc)[keep, , drop = FALSE]) / (n_eff * Tn)
  
  # Bias estimate (scalar): [ (1/n_eff) * sum_i s_i * (s_i * nu_i / 2) ] / Γ_n
  bias_est <- (mean(s_hat[keep] * (tau * (1 - tau) * s_hat[keep] * nu[keep] / 2))) / Gamma_hat
  
  # Bias-corrected beta
  beta_bc <- as.numeric(beta_hat) - bias_est / Tn
  
  list(
    beta_hat = as.numeric(beta_hat),
    beta_bc  = beta_bc,
    bias_est = bias_est,
    Gamma_hat = Gamma_hat,
    keep = keep,
    n_eff = n_eff
  )
}

##############################################################################
# Half-Panel Jackknife FE-SQR
##############################################################################

# Half-Panel Jackknife for FE–SQR (p = 1)
# y, X: N x T matrices (balanced). Uses your fe_sqr_fit().
# If T is odd, the middle period is dropped so halves have equal length.
fe_sqr_hpj <- function(y, X, tau = 0.5, c1 = 1.0) {
  stopifnot(is.matrix(y), is.matrix(X), all(dim(y) == dim(X)))
  N  <- nrow(y)
  Tn <- ncol(y)
  if (Tn < 2L) stop("Need at least T >= 2 for HPJ.")
  
  # split time into two equal halves (drop the middle if T is odd)
  if (Tn %% 2L == 1L) {
    mid  <- (Tn + 1L) %/% 2L
    idx1 <- 1:(mid - 1L)
    idx2 <- (mid + 1L):Tn
  } else {
    idx1 <- 1:(Tn/2L)
    idx2 <- (Tn/2L + 1L):Tn
  }
  
  # helper to go to long format consistent with your fe_sqr_fit() usage
  to_long <- function(YY, XX) {
    yv <- as.vector(t(YY))               # stack by rows (i fixed, then over t)
    Xv <- cbind(x = as.vector(t(XX)))    # p = 1
    id <- rep(seq_len(nrow(YY)), each = ncol(YY))
    list(y = yv, X = Xv, id = id)
  }
  
  # full sample
  full <- to_long(y, X)
  fit_full <- fe_sqr_fit(full$y, full$X, full$id, tau = tau, c1 = c1)
  
  # first half
  h1 <- to_long(y[, idx1, drop = FALSE], X[, idx1, drop = FALSE])
  fit_1 <- fe_sqr_fit(h1$y, h1$X, h1$id, tau = tau, c1 = c1)
  
  # second half
  h2 <- to_long(y[, idx2, drop = FALSE], X[, idx2, drop = FALSE])
  fit_2 <- fe_sqr_fit(h2$y, h2$X, h2$id, tau = tau, c1 = c1)
  
  # HPJ estimator: 2*full - 0.5*(half1 + half2)
  beta_full <- as.numeric(fit_full$beta)
  beta1     <- as.numeric(fit_1$beta)
  beta2     <- as.numeric(fit_2$beta)
  beta_hpj  <- 2 * beta_full - 0.5 * (beta1 + beta2)
  
  list(
    beta_hpj = beta_hpj,
    beta_full = beta_full,
    beta_half1 = beta1,
    beta_half2 = beta2,
    T_used = c(T_full = Tn, T_half = length(idx1))
  )
}

colVars <- function(x) {
  apply(x, 2, var)
}

# Column RMSE (relative to true parameter b0)
colRMSE <- function(x, b0) {
  sqrt( colMeans( (x - b0)^2 ) )
}



fe_qr_mm <- function(y, X, id, tau = 0.5,
                     smoothed = TRUE, h = NULL,
                     fe_method = "sfn", inf = FALSE) {
  stopifnot(length(y) == nrow(X), length(y) == length(id))
  n  <- max(id)
  p  <- ncol(X)
  NT <- length(y)
  
  # 1) Fixed effects by FE-QR
  fe <- fe_qr_formula(y, X, id, tau = tau, method = fe_method)
  alpha_hat <- fe$alpha
  beta0     <- fe$beta
  
  # residuals function at beta
  resid_at <- function(beta) y - alpha_hat[id] - as.numeric(X %*% beta)
  
  # 2) Bandwidth for smoothed moments (if requested)
  if (smoothed) {
    if (is.null(h)) {
      r0 <- resid_at(beta0)
      s1 <- sd(r0)
      # default: slightly undersmoothed, works well for score-based moments
      h  <- 1.0 * s1 * (NT)^(-1/7)
    }
  }
  
  # 3) Moment function g(beta) = mean( score(beta) * x )
  g_fun <- function(beta) {
    r <- resid_at(beta)
    s <- if (smoothed) (tau - G_h(r, h)) else (tau - as.numeric(r <= 0))
    drop(colMeans(X * s))
  }
  
  # 4) Solve for beta: minimize ||g(beta)||^2 (works for any p)
  obj <- function(b) {
    g <- g_fun(b)
    sum(g * g)
  }
  opt <- optim(par = beta0, fn = obj, method = "BFGS",
               control = list(reltol = 1e-10, maxit = 1000))
  
  beta_hat <- opt$par
  
  se <- NA; Jhat <- NA
  # 5) (Optional) sandwich s.e. using smoothed Jacobian
  if (inf == TRUE) {
    se <- rep(NA_real_, p)
    Jhat <- NA
    if (smoothed) {
      r <- resid_at(beta_hat)
      # score_i = (tau - G_h(r_i)) x_i
      s  <- (tau - G_h(r, h))
      psi <- X * s                      # NT x p
      ghat <- colMeans(psi)
      
      # Jacobian J = -E[ K_h(r) x x' ]  (using your kernel scaling)
      Kh <- K_h(r, h)
      # Form X' diag(K_h) X / NT
      Jhat <- crossprod(X * as.numeric(Kh), X) / NT
      # Bread = solve(J)
      # Meat  = Var(psi_i) = (1/NT) sum (psi_i - ghat)(.)'
      psi_c <- scale(psi, center = TRUE, scale = FALSE)
      Meat  <- crossprod(psi_c) / NT
      # Var(beta) ~ (J^{-1} Meat J^{-1}') / NT
      bread <- tryCatch(solve(Jhat), error = function(e) NULL)
      if (!is.null(bread)) {
        V <- (bread %*% Meat %*% t(bread)) / NT
        se <- sqrt(diag(V))
      }
    }
  }
  
  list(
    beta   = beta_hat,
    alpha  = alpha_hat,
    se     = se,
    converged = (opt$convergence == 0),
    value  = opt$value,
    h_used = if (smoothed) h else NA_real_,
    smoothed = smoothed,
    J = Jhat
  )
}


# ---- Assumes you already have G_h(), K_h(), and K_gk_prime() defined ----
Kprime_h <- function(r, h) (1 / h^2) * K_gk_prime(r / h)

Gp_h <- function(r, h) -1 * K_h(r, h)
Gpp_h <- function(r, h) -1 * Kprime_h(r, h)

h <- 0.1
xseq <- seq(-1, 1, by = 0.01)
lx <- length(xseq)
gv <- rep(0, lx)
for (idx in 1:lx) {
  gv[idx] <- Gpp_h(xseq[idx], h)
}
plot(xseq, gv, type = "l")

# Compute the sample orthogonal moment g_n(beta)
moment_beta_orth <- function(beta, y, x, id, alpha_hat, tau, h, betah, ridge = 1e-8, std = FALSE) {
  # residuals
  r  <- y - alpha_hat[id] - x * beta
  rh <- y - alpha_hat[id] - x * betah
  
  # components of the smoothed score
  hs <- 0.1
  Sh  <- (tau - G_h(r, hs)) * x     # S(r) = (tau - G_h) + r K_h
  Gph <- Gp_h(r, h)                        # derivative of K_h
  Gpph <- Gpp_h(r, h)
  
  Shhat  <- (tau - G_h(rh, hs)) * x     # S(r) = (tau - G_h) + r K_h
  Gphhat <- Gp_h(rh, h)                        # derivative of K_h
  Gpphhat <- Gpp_h(rh, h)
  
  n <- max(id)
  mu <- numeric(n)                             # orthogonalization term μ_i
  dnm <- numeric(n)
  scorealpha <- numeric(n)
  
  xvec <- as.vector(x)
  
  # compute μ_i for each unit i
  for (i in 1:n) {
    idx <- (id == i)
    num <- mean(Gpphhat[idx,] * xvec[idx])                   # weights = r * K_h'(r)
    denom <- mean(Gpphhat[idx] * xvec[idx]^2)
    dnm[i] <- denom
    mu[i] <- num / denom
    scorealpha[i] <- mean(Gph[idx] * xvec[idx])
  }
  
  # sample moment for β
  
  if (std == FALSE) {
    keep <- (!is.nan(mu) & scorealpha != 0)
    g <- sum(Sh[keep] - mu[keep] * scorealpha[keep])
  } else {
    g <- sum(Sh)
  }
  # g_n(β)
  return(g)
}





############################ Simulation ######################################

# Panel size and DGP parameters
n_values <- c(100)  # Different values of n
T_values <- c(10)        # Different values of T
gamma <- 0.5
beta0 <- 1
tau <- 0.75  # Set tau to 0.75

M <- 10  # Number of repetitions

# Matrix to store estimates
betaest <- matrix(0, M, 6)

# Loop over different values of n and T
for (n in n_values) {
  for (T in T_values) {
    # Run the simulation M times
    for (m in 1:M) {
      # Simulate data (assuming simulate_loc_scale is defined elsewhere)
      out <- simulate_loc_scale(n = n, T = T, gamma = gamma, error = "chisq3")
      x <- out$x
      y <- out$y
      id <- rep(seq_len(n), each = T)
      yv <- as.vector(t(y))
      Xv <- cbind(x = as.vector(t(x))) 
      
      # Fit the models (assuming fit functions are defined elsewhere)
      fitA <- fe_qr_formula(yv, Xv, id, tau = tau)
      fit_sqr <- fe_sqr_fit(yv, Xv, id, tau = tau, c1 = 1.0)  # c1=1 as in the paper
      fit_bc <- fe_sqr_bias_corrected(y, x, id, tau = tau, 
                                      alpha_hat = fit_sqr$alpha,
                                      beta_hat = fit_sqr$beta)
      fit_hpj <- fe_sqr_hpj(y, x, tau = tau)
      fit_umm <- fe_qr_mm(yv, Xv, id, tau = tau, smoothed = FALSE)
      u <- yv - fit_sqr$alpha[id] - Xv * fit_sqr$beta
      fit_smm <- fe_qr_mm(yv, Xv, id, tau = tau, smoothed = TRUE, h = sd(u) * n^(-3/8) * T^(-1/8))
      
      # Store the estimates
      betaest[m, 1] <- fitA$beta
      betaest[m, 2] <- fit_sqr$beta
      betaest[m, 3] <- fit_bc$beta_bc
      betaest[m, 4] <- fit_hpj$beta_hpj
      betaest[m, 5] <- fit_umm$beta
      betaest[m, 6] <- fit_smm$beta
    }
    
    # Calculate the true value of the quantile regression coefficient
    betatrue <- beta0 + gamma * qchisq(tau, 3)
    
    # Calculate the mean bias for the two methods
    bias <- colMeans(betaest) - betatrue
    #print(paste("n =", n, "T =", T, "Bias for FE-QR:", bias[1], "Bias for SFE-QR:", bias[2], 
    #            "Bias for BC:", bias[3], "Bias for HPJ:", bias[4], "Bias UMM:", bias[5], 
    #            "Bias SMM:", bias[6], "Bias NE", bias[7], "Bias DML", bias[8]))
    print(paste("n =", n, "T =", T, "Bias for FE-QR:", bias[1], "Bias for SFE-QR:", bias[2], 
                "Bias for BC:", bias[3], "Bias for HPJ:", bias[4], "Bias UMM:", bias[5], 
                "Bias SMM:", bias[6]))
  }
}

colRMSE(betaest, betatrue)
colMeans(betaest) - betatrue
colVars(betaest)

