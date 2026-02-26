##############################################################################
# Functions for  FE-QR project
##############################################################################

# --- Dependencies
if (!requireNamespace("quantreg", quietly = TRUE)) {
  install.packages("quantreg")
}
library(quantreg)
library(ggplot2)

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

# Scaled versions:
K_h <- function(r, h) (1/h) * K_gk(r / h)

Kprime_h <- function(r, h) (1 / h^2) * K_gk_prime(r / h)

Gp_h <- function(r, h) -1 * K_h(r, h)
Gpp_h <- function(r, h) -1 * Kprime_h(r, h)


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


##############################################################################
# Bias-corrected SFE-QR
##############################################################################

# Bias-corrected FE–SQR for p = 1, X and y are N x T matrices
# id and tau are accepted for API-compatibility but not used here.
fe_sqr_bias_corrected <- function(y, X, id = NULL, alpha_hat, beta_hat, 
                                  tau = NULL, c2 = 2, kappa_n = 0.01) {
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

##############################################################################
# Method-of-moments FE-QR
##############################################################################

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

##############################################################################
# Orthogonal moment FE-QR
##############################################################################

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


# Compute the sample orthogonal moment g_n(beta)
moment_beta_orthNEW <- function(beta, y, x, id, alpha_hat, betah, tau, h, ridge = 1e-8, std = FALSE,
                                decomp = FALSE) {
  # residuals
  r  <- y - alpha_hat[id] - x * beta
  rh <- y - alpha_hat[id] - x * betah
  
  # components of the smoothed score
  hs <- 0.1
  Shx  <- (tau - G_h(r, h)) * x     # S(r) = (tau - G_h) + r K_h
  Sh <- (tau - G_h(r, h))
  Gph <- Gp_h(r, h)                        # derivative of K_h
  Gpph <- Gpp_h(r, h)
  
  Shxhat  <- (tau - G_h(rh, h)) * x     # S(r) = (tau - G_h) + r K_h
  Shhat <- (tau - G_h(rh, h))
  Gphhat <- Gp_h(rh, h)                        # derivative of K_h
  Gpphhat <- Gpp_h(rh, h)
  
  n <- max(id)
  mu <- numeric(n)                             # orthogonalization term μ_i
  # For scalar beta, mu is a vector of length n. We find it by it taking 
  # product of cross-derivative (which is also Nx1) and inverse of Hessian wrt
  # alpha which is diagonal so inverting is easy. 
  dnm <- numeric(n)
  scorealpha <- numeric(n)
  
  xvec <- as.vector(x)
  
  # compute μ_i for each unit i
  for (i in 1:n) {
    idx <- (id == i)
    num <- mean(Gpphhat[idx,] * xvec[idx] * rh[idx, ] + 2 * Gphhat[idx,] * xvec[idx])                   
    # Num takes cross-derivative and average over T observations
    denom <- mean(2 * Gphhat[idx, ] + rh[idx] * Gpphhat[idx,])
    # denom take second derivative wrt alpha_i and average over T observations
    dnm[i] <- denom
    mu[i] <- num / denom
    scorealpha[i] <- mean(Sh[idx,] - Gph[idx,] * r[idx,]) / n
    # Also divide by n so we have 1/nT in front
  }
  
  # sample moment for β
  
  if (std == FALSE) {
    keep <- (!is.nan(mu) & scorealpha != 0)
    scorebeta <- -Gph * x * r + Shx
    keepbeta <- rep(keep, each = T)
    #g <- sum(scorebeta[keep] - mu[keep] * scorealpha[keep])
    g1 <- mean(scorebeta[keepbeta])
    g2 <- sum(mu[keep] * scorealpha[keep])
    
    g <- g1 - g2 
  } else {
    g <- sum(Sh)
  }
  # g_n(β)
  if (decomp == FALSE) {
    return(g)
  } else {
    return(list(g = g, g1 = g1, g2 = g2))
  }

}




# Gaussian kernel for conquer moments
# Standard Gaussian kernel (pdf)
Kgauss <- function(u) dnorm(u)  # = (1/sqrt(2*pi)) * exp(-u^2/2)

# Its CDF
cKgauss <- function(u) pnorm(u)

# Bandwidth-scaled versions: K_h(v) = (1/h) K(v/h),  G_h(v) = G(v/h)
K_hgauss <- function(v, h) dnorm(v / h) / h
cK_hgauss <- function(v, h) pnorm(v / h)


# Compute the sample orthogonal moment g_n(beta)
moment_beta_orthCONQ <- function(beta, y, x, id, alpha_hat, betah, tau, h, ridge = 1e-8, std = FALSE) {
  # residuals
  r  <- y - alpha_hat[id] - x * beta
  rh <- y - alpha_hat[id] - x * betah
  
  # components of the smoothed score
  hs <- 0.1
  cKh <- cK_hgauss(-r, h)                        # derivative of K_h
  Kh <- K_hgauss(-r, h)
  
  cKhhat <- cK_hgauss(-rh, h)                        # derivative of K_h
  Khhat <- K_hgauss(-rh, h)
  
  n <- max(id)
  mu <- numeric(n)                             # orthogonalization term μ_i
  dnm <- numeric(n)
  scorealpha <- numeric(n)
  
  xvec <- as.vector(x)
  
  # compute μ_i for each unit i
  for (i in 1:n) {
    idx <- (id == i)
    num <- -mean(xvec[idx] * Khhat[idx,])
    dnm[i] <- -mean(Khhat[idx,])
    mu[i] <- num / dnm[i]
    scorealpha[i] <- mean(tau - cKh[idx,]) / n
  }
  
  # sample moment for β
  
  if (std == FALSE) {
    keep <- (!is.nan(mu) & scorealpha != 0)
    scorebeta <- x * (tau - cKh)
    keepbeta <- rep(keep, each = T)
    #g <- sum(scorebeta[keep] - mu[keep] * scorealpha[keep])
    g <- mean(scorebeta[keepbeta]) - sum(mu[keep] * scorealpha[keep])
  } else {
    g <- sum(Sh)
  }
  # g_n(β)
  return(g)
}


##############################################################################
# Safe root finding function
##############################################################################

safe_root <- function(f,
                      left  = 0,
                      right = 8,
                      max_expand = 20,
                      fallback = c("optimize", "NA")) {
  
  fallback <- match.arg(fallback)
  
  # 1. Try to find a sign-change bracket by expanding ±1 each step
  for (k in 0:max_expand) {
    a <- left  - k
    b <- right + k
    
    fa <- suppressWarnings(f(a))
    fb <- suppressWarnings(f(b))
    
    if (is.finite(fa) && is.finite(fb) && sign(fa) != sign(fb)) {
      # We have a sign change: use uniroot
      out <- tryCatch(uniroot(f, c(a, b)),
                      error = function(e) NULL)
      if (!is.null(out)) return(out$root)
    }
  }
  
  # 2. No sign change found: handle the “jump” case
  if (fallback == "NA") {
    return(NA_real_)
  } else {
    # Find b that makes |f(b)| as small as possible on the expanded range
    a <- left  - max_expand
    b <- right + max_expand
    opt <- optimize(function(z) abs(f(z)), interval = c(a, b))
    return(opt$minimum)
  }
}

fe_ne_mom <- function(y, x, id, alpha_hat, beta_hat, tau, h, conq = FALSE) {
  if (conq == FALSE) {
    f <- function(b) moment_beta_orthNEW(b, y, x, id, alpha_hat, beta_hat, tau, h)
  } else {
    f <- function(b) moment_beta_orthCONQ(b, y, x, id, alpha_hat, beta_hat, tau, h)
  }
  
  safe_root(f,
            left  = 1,
            right = 5,
            max_expand = 5,
            fallback = "optimize")  # or "NA" if you prefer to drop these cases
}

##############################################################################
# Functions involving cross-fitting
##############################################################################

moment_beta_orth_fold <- function(beta, y, x, id, alpha_hat, tau, h, ridge = 1e-8) {
  r   <- y - alpha_hat[id] - x * beta
  
  Sh  <- (tau - G_h(r, h)) * x            # matches your code: Sh = (tau - G_h) * x
  Gph <- Gp_h(r, h)                        # = -K_h
  Gpph <- Gpp_h(r, h)                      # = -K'_h
  
  n <- max(id)
  mu <- numeric(n)
  scorealpha <- numeric(n)
  
  xvec <- as.vector(x)
  
  for (i in 1:n) {
    idx <- (id == i)
    # μ_i = E[G''(r) x] / E[G''(r) x^2]   (per your code)
    num   <- mean(Gpph[idx] * xvec[idx])
    denom <- mean(Gpph[idx] * xvec[idx]^2)
    if (!is.finite(denom) || abs(denom) < ridge) {
      # safe fallback if denominator is tiny in a held-out fold
      mu[i] <- mean(xvec[idx])
    } else {
      mu[i] <- num / denom
    }
    # scorealpha_i = E[G'(r) x]
    scorealpha[i] <- mean(Gph[idx] * xvec[idx])
  }
  
  keep <- is.finite(mu) & is.finite(scorealpha) & (scorealpha != 0)
  if (!any(keep)) return(NA_real_)
  
  # fold's moment (average over units kept)
  g_fold <- mean( Sh[keep] - mu[keep] * scorealpha[keep] )
  g_fold
}

moment_beta_orth_foldNEW <- function(beta, y, x, id, alpha_hat, betah, tau, h, 
                                     ridge = 1e-8, std = FALSE) {
  r   <- y - alpha_hat[id] - x * beta
  rh <- y - alpha_hat[id] - x * betah
  
  Shx  <- (tau - G_h(r, h)) * x     # S(r) = (tau - G_h) + r K_h
  Sh <- (tau - G_h(r, h))
  Gph <- Gp_h(r, h)                        # derivative of K_h
  Gpph <- Gpp_h(r, h)
  
  Shxhat  <- (tau - G_h(rh, h)) * x     # S(r) = (tau - G_h) + r K_h
  Shhat <- (tau - G_h(rh, h))
  Gphhat <- Gp_h(rh, h)                        # derivative of K_h
  Gpphhat <- Gpp_h(rh, h)
  
  n <- max(id)
  mu <- numeric(n)
  dnm <- numeric(n)
  scorealpha <- numeric(n)
  
  xvec <- as.vector(x)
  
  for (i in 1:n) {
    idx <- (id == i)
    
    num <- mean(Gpphhat[idx] * xvec[idx] * rh[idx] + 2 * Gphhat[idx] * xvec[idx])                   # weights = r * K_h'(r)
    denom <- mean(2 * Gphhat[idx] + rh[idx] * Gpphhat[idx])
    dnm[i] <- denom
    mu[i] <- num / denom
    # scorealpha_i = E[G'(r) x]
    scorealpha[i] <- mean(Sh[idx] - Gph[idx] * r[idx])
  }
  
  
  if (std == FALSE) {
    keep <- (!is.nan(mu) & scorealpha != 0) 
    # vector of length N that is TRUE for all values not NaN and nonzero score
    if (!any(keep)) return(NA_real_)
    scorebeta <- -Gph * x * r + Shx
    g <- sum(scorebeta[keep] - mu[keep] * scorealpha[keep])
  } else {
    g <- sum(Sh)
  }
  # g_n(β)
  return(g)
}

# Build 5 (approximately) equal time folds for a balanced panel
.make_time_folds <- function(T, K = 5) {
  # Split 1:T into K contiguous chunks as equal as possible
  sizes <- rep(floor(T / K), K)
  sizes[seq_len(T %% K)] <- sizes[seq_len(T %% K)] + 1L
  ends  <- cumsum(sizes)
  starts <- c(1L, head(ends, -1L) + 1L)
  Map(seq, starts, ends)
}

# Main: 5-fold sample-splitting Neyman-orthogonal estimator (p = 1, long format)
fe_ne_mom_split5 <- function(y, x, id, tau, h,
                             ridge = 1e-8,
                             search = c(-2, 8)) {
  stopifnot(length(y) == length(x), length(id) == length(y))
  n  <- max(id)
  NT <- length(y)
  T  <- NT / n
  if (abs(T - round(T)) > .Machine$double.eps^0.5)
    stop("Balanced panel required: NT must be divisible by n.")
  T <- as.integer(round(T))
  
  # Build time folds
  folds_t <- .make_time_folds(T, K = 5)
  
  # Helper: indices for a set of time points across all units
  time_block_idx <- function(tset) {
    # Long format layout: for i = 1..n, t = 1..T in order (as in as.vector(t(y)))
    # id is already provided; we can just pick where ( (position within unit) in tset )
    # Compute position within unit for each obs:
    pos_within_unit <- ave(seq_len(NT), id, FUN = seq_along)
    which(pos_within_unit %in% tset)
  }
  
  # Fold-wise moment function g_s(beta): estimate FE-QR on TRAIN (complement),
  # then evaluate orthogonal moment on TEST (held-out)
  g_fold <- function(beta, t_hold) {
    idx_test  <- time_block_idx(t_hold)
    idx_train <- setdiff(seq_len(NT), idx_test)
    
    # FE-QR on training sample
    y_tr  <- y[idx_train]
    x_tr  <- x[idx_train]
    id_tr <- id[idx_train]
    fit_fe <- fe_qr_formula(y_tr, cbind(x = x_tr), id_tr, tau = tau)  # returns alpha for units 1..n
    
    # Evaluate moment on held-out sample with these alphas
    y_te  <- y[idx_test]
    x_te  <- x[idx_test]
    id_te <- id[idx_test]
    moment_beta_orth_foldNEW(beta, y_te, x_te, id_te, alpha_hat = fit_fe$alpha,
                             betah = fit_fe$beta, tau = tau, h = h, ridge = ridge)
  }
  
  # Cross-fitted (averaged) moment across 5 folds
  gbar <- function(beta) {
    vals <- vapply(folds_t, function(tset) g_fold(beta, tset), numeric(1))
    # Average the fold moments, ignoring NAs if any
    mean(vals, na.rm = TRUE)
  }
  
  # Robust root solve: try to bracket a sign change; else minimize squared moment
  grid <- seq(search[1], search[2], length.out = 61)
  vals <- sapply(grid, gbar)
  ok   <- is.finite(vals)
  grid <- grid[ok]; vals <- vals[ok]
  
  if (length(vals) >= 2 && any(diff(sign(vals)) != 0)) {
    k <- which(diff(sign(vals)) != 0)[1]
    a <- grid[k]; b <- grid[k + 1]
    beta_hat <- uniroot(function(b) gbar(b), interval = c(a, b))$root
  } else {
    obj <- function(b) {
      v <- gbar(b)
      if (!is.finite(v)) 1e9 else v * v
    }
    beta_hat <- optimize(obj, interval = search)$minimum
  }
  
  list(beta = beta_hat)
}



