

# Pre-processing
##########

# Load relevant libraries
library(tidyverse) # for data manipulation and visualization
library(rstan) # for Bayesian modeling
library(this.path) # here() gives paths relative to this script's folder, wherever the repository is unzipped

# Set seed for reproducibility
global_seed <- 214214; set.seed(global_seed)

# Helpers
logit <- function(p) log(p/(1 - p))
inv_logit <- function(x) 1/(1 + exp(-x))

# ACT Case study data
y0 <- 4; n0 <- 35; y1 <- 0; n1 <- 35

##########



# Logistic model functions
##########

# The ACT is that of a two-arm logistic model with the treatment covariate. With priors as N(0, 2.5^2)

# Log generative function ln p(theta,y)
log_gen <- function(y0, n0, y1, n1, theta) {
  # Calculate the log-likelihood for the two-arm logistic model
  # theta[1] and theta[2] represent beta_0 and beta_1
  p0 <- inv_logit(theta[1])
  p1 <- inv_logit(theta[1] + theta[2])
  log_likelihood <- y0*log(p0) + (n0 - y0)*log(1 - p0) + y1*log(p1) + (n1 - y1)*log(1 - p1)
  
  # Calculate the log-prior for theta, independent N(0, 2.5^2) priors
  log_prior <- sum(dnorm(theta, mean = 0, sd = 2.5, log = TRUE))
  
  # Return the sum of log-likelihood and log-prior
  return(log_likelihood + log_prior)
}

# Score function of likelihood
score <- function(y0, n0, y1, n1, theta) {
  # Calculate the score function (gradient of the log-likelihood) for the two-arm logistic model
  p0 <- inv_logit(theta[1])
  p1 <- inv_logit(theta[1] + theta[2])
  
  score_beta0 <- y0 - n0*p0 + y1 - n1*p1
  score_beta1 <- y1 - n1*p1
  
  return(c(score_beta0, score_beta1))
}


# Laplace fit, the posterior mode via BFGS, with the inverse of the negative Hessian there as the covariance 
laplace_fit <- function(y0, n0, y1, n1) {
  # score() is of the likelihood only, so the prior's -theta/2.5^2 is added to give the gradient of log p(theta, y)
  opt <- optim(c(0, 0), function(theta) -log_gen(y0, n0, y1, n1, theta), function(theta) -(score(y0, n0, y1, n1, theta) - theta/2.5^2),
               method = "BFGS", hessian = TRUE)
  return(list(mode = opt$par, cov = solve(opt$hessian)))
}


##########



# Exact posterior
##########

# Quadrature is used to numerically approximate the normalising function of the posterior. Through quadrature, a quick and accurate approximation may be made, however at higher dimensions this would quickly become infeasible.

# To do this, we construct a grid of points representing the parameter space of beta_0 (control log-odds) and beta_1 (treatment effect log-odds). Across this grid, we use the trapezoid rule across both parameters to approximate the normalising constant of the posterior. This is done through calculating the densities at each point within this two-dimensional grid and then constructing trapezoid weights across these parameter points. 

# With this normalising constant one can then compute expectations and moments such as the mean, variance, probability of efficacy and marginal densities. This calculation requires the log generative function (numerator of the posterior), trapezoidal weights and construct of the numerical integral to be used as an 'exact' posterior calculation.


# Log generative function of the two-arm logistic posterior up to binomial coefficients. Outputting the log generative function at each node of the grid, rows as beta0 nodes and columns as beta1 nodes
log_gen_grid <- function(y0, n0, y1, n1, b0, b1) {
  # beta_0 and beta_1 at each node of the grid
  B0 <- matrix(b0, nrow = length(b0), ncol = length(b1))
  B1 <- matrix(b1, nrow = length(b0), ncol = length(b1), byrow = TRUE)

  # Calculate the log-likelihood for the two-arm logistic model at every node
  p0 <- inv_logit(B0)
  p1 <- inv_logit(B0 + B1)
  log_likelihood <- y0*log(p0) + (n0 - y0)*log(1 - p0) + y1*log(p1) + (n1 - y1)*log(1 - p1)

  # Calculate the log-prior at every node, independent N(0, 2.5^2) priors
  log_prior <- dnorm(B0, mean = 0, sd = 2.5, log = TRUE) + dnorm(B1, mean = 0, sd = 2.5, log = TRUE)

  # Return the sum of log-likelihood and log-prior
  return(log_likelihood + log_prior)
}


# Trapezoid weights along an evenly spaced line: the spacing h at interior nodes, h/2 at the two ends
trap <- function(x) { 
  h <- x[2] - x[1] # Difference in two points
  c(h/2, rep(h, length(x) - 2), h/2)  # Trapezoid weights: h/2 at the ends, h in the middle
}


# Construct of the grid posterior. First normalisation of the log density then summarising the beta_1 marginal density. This is with log_dens as a matrix of log density values at grid nodes, which in the case of the exact posterior is the log generative function, equivalent to the log posterior up to additive constants.
grid_post <- function(log_dens, b0, b1) {
  # Trapezoid weights along each parameter's line
  w0 <- trap(b0)
  w1 <- trap(b1)

  # Normalising constant: the trapezoid rule over both parameters
  # Subtract the peak before exponentiating, so nothing overflows or underflows, then add it back on the log scale
  max_dens <- max(log_dens)
  P <- exp(log_dens - max_dens)
  # Log normalisation, integration over beta_0 (weights w0), then over beta_1 (weights w1)
  log_norm <- max_dens + log(sum(w1 * as.vector(w0 %*% P)))

  # Normalised posterior density at every node
  post <- exp(log_dens - log_norm)

  # Marginal densities: integrate out the other parameter
  f1 <- as.vector(w0 %*% post)  # beta_1's marginal, beta_0 integrated out
  f0 <- as.vector(post %*% w1)  # beta_0's marginal, beta_1 integrated out (for Figure 2)

  # CDF of beta_1, adding up trapezoids from the left edge
  F1 <- c(0, cumsum((f1[-1] + f1[-length(f1)])/2 * diff(b1)))

  # Mean, sd and skewness of beta_1
  mean1 <- sum(w1 * b1 * f1)
  sd1 <- sqrt(sum(w1 * (b1 - mean1)^2 * f1))
  skew1 <- sum(w1 * ((b1 - mean1)/sd1)^3 * f1)

  # 2.5th percentile and P^E = Pr(beta_1 < 0), read off the CDF by linear interpolation
  q025 <- approx(F1, b1, 0.025, ties = "ordered")$y
  p_eff <- approx(b1, F1, 0)$y

  # Largest density on the grid's edges relative to the peak: near 0 means the grid holds all of the posterior
  edge <- max(P[1, ], P[nrow(P), ], P[, 1], P[, ncol(P)])

  # Return the log normalising constant, the two marginals and the summaries of beta_1
  summ <- tibble(mean = mean1, sd = sd1, skew = skew1, q025 = q025, p_eff = p_eff, edge = edge)
  return(list(log_norm = log_norm, marginal = tibble(beta_1 = b1, f = f1, F = F1), marginal0 = tibble(beta_0 = b0, f = f0), summ = summ))
}

##########



# Gaussian VB
##########

# Function for constructing 'k' Gauss-Hermite nodes per direction, with their location and weights as numerically done per the Golub-Welsch eigenvalue method. These nodes are symmetric with weights adding to 1.
gh_nodes <- function(k) {
  # Jacobi matrix of the (probabilists') Hermite polynomials: 0 on the diagonal, sqrt(1), ..., sqrt(k - 1) either side of it
  J <- matrix(0, nrow = k, ncol = k) # Null matrix
  for (i in 1:(k - 1)) {
    J[i, i + 1] <- sqrt(i)
    J[i + 1, i] <- sqrt(i)
  }

  # Golub-Welsch method, nodes are the eigenvalues of J, and each weight is the squared first entry of its eigenvector
  # eigen() returns the eigenvalues largest first, so reverse them to run from smallest to largest
  e <- eigen(J, symmetric = TRUE)
  x <- rev(e$values)
  w <- rev(e$vectors[1, ]^2)

  # Remove the rounding error: nodes exactly symmetric about 0 (x[i] = -x[k + 1 - i]) and mirrored nodes given equal weights
  x <- (x - rev(x))/2
  w <- (w + rev(w))/2

  # Weights summing to 1
  w <- w/sum(w)

  # Product rule in 2-D: every pair of nodes, the first coordinate running fastest, with weight the product of the pair's two weights
  z <- cbind(rep(x, times = k), rep(x, each = k))
  W <- rep(w, times = k) * rep(w, each = k)

  # Return the nodes (one row per node) and their weights
  return(list(z = z, W = W))
}
gh40 <- gh_nodes(40) # In our case, using a 40x40 grid of Gauss-Hermite nodes


# Gaussian VB using both Gauss-Hermite nodes for draws, and with a natural parameterisation as the key contrasts to the manuscript's Algorithm 1 (for STS-VB).

# This algorithm uses the inputs of events and number of participants in each arm, as well as the number of nodes within the Gauss-Hermite quadrature, step size, tolerance and number of iterations. Runs for a maximum of T iterations with a damped step size such that if the difference between the current and previous iteration is less than the tolerance, the algorithm will stop.
gauss_vb <- function(y0, n0, y1, n1, mu, L, nodes = gh40, iters = 200, tol = 1e-6, rho = 0.5) {
  # Gauss-Hermite node locations and their corresponding weights
  z <- nodes$z
  W <- nodes$W

  # Precision matrix constructed with Cholesky factor of covariance
  P <- solve(L %*% t(L))

  for (t in 1:iters) {
    # Cholesky factor of the current covariance, Sigma = L L^T
    Sigma <- solve(P)
    L <- t(chol(Sigma))

    # beta_0 and beta_1 at every node, theta = mu + L z (L is lower triangular), the key reparameterisation
    beta0 <- mu[1] + L[1, 1]*z[, 1]
    beta1 <- mu[2] + L[2, 1]*z[, 1] + L[2, 2]*z[, 2]

    # Score of log p(theta, y) at every node: score() of the likelihood, plus the prior's -theta/2.5^2
    p0 <- inv_logit(beta0)
    p1 <- inv_logit(beta0 + beta1)
    score_beta0 <- y0 - n0*p0 + y1 - n1*p1 - beta0/2.5^2
    score_beta1 <- y1 - n1*p1 - beta1/2.5^2
    s <- matrix(c(score_beta0, score_beta1), ncol = 2)

    # Expected score as a weighted sum, used as gradient for mu's update
    g_mu <- colSums(W*s)

    # Expected negative Hessian by Stein's lemma, E[-Hessian] = -L^{-T} E[z s^T], symmetrised
    E_zs <- t(z) %*% (W*s)
    A <- solve(t(L), E_zs)
    H_hat <- -(A + t(A))/2

    # Damped steps: P moves a fraction rho of the way to H_hat, and mu takes a fraction rho of the Newton step under the new P
    P_new <- (1 - rho)*P + rho*H_hat
    step <- rho*as.vector(solve(P_new, g_mu))

    # Update, keeping the change in P for the stopping rule
    dP <- P_new - P
    P <- P_new
    mu <- mu + step

    # Stop once mu moved by less than tol of its sd and P by less than tol of its diagonal, both under the new P
    mu_change <- max(abs(step)/sqrt(diag(solve(P))))
    P_change <- max(abs(dP)/sqrt(outer(diag(P), diag(P))))
    if (mu_change < tol && P_change < tol) break
  }

  # Return the mean, the Cholesky factor and covariance, and the number of steps taken
  Sigma <- solve(P)
  return(list(mu = mu, L = t(chol(Sigma)), Sigma = Sigma, iters = t))
}


# Post-hoc skew correction on the logarithmic scale. Constructing w(theta) = p(theta, y) / {p(theta, y) + p(2 theta* - theta, y)} via the log scale version log w = log sigma(log p(theta, y) - log p(2 mu - theta, y))
log_skew <- function(y0, n0, y1, n1, theta, mu, L) {
  # Log density of qbar = N(mu, L L^T) at theta (d = 2), through z = L^{-1}(theta - mu), with log det(L) = sum(log(diag(L)))
  z <- forwardsolve(L, theta - mu)
  log_qbar <- -log(2*pi) - sum(log(diag(L))) - sum(z^2)/2

  # Log generative function at theta and at its reflection 2 mu - theta
  log_p <- log_gen(y0, n0, y1, n1, theta)
  log_p_reflect <- log_gen(y0, n0, y1, n1, 2*mu - theta)

  # Log skewing factor, log w = log sigma(log_p - log_p_reflect)
  log_w <- plogis(log_p - log_p_reflect, log.p = TRUE)

  # Return the log density of q = 2 qbar w
  return(log(2) + log_qbar + log_w)
}


# Post-hoc skew correction based on the grid. Constructs matrix of centred log densities for both beta0 and beta1, with a total log density of the approximate density at each node (beta0, beta1). Constructs the log generative function at each node and the reflection of each node to build the skewing factor.
log_skew_grid <- function(y0, n0, y1, n1, b0, b1, mu, Sigma) {
  # beta_0 - mu_1 and beta_1 - mu_2 at each node of the grid
  D0 <- matrix(b0 - mu[1], nrow = length(b0), ncol = length(b1))
  D1 <- matrix(b1 - mu[2], nrow = length(b0), ncol = length(b1), byrow = TRUE)

  # Log density of qbar at every node, through the quadratic form (theta - mu)^T Sigma^{-1} (theta - mu)
  P <- solve(Sigma)
  Q <- P[1, 1]*D0^2 + 2*P[1, 2]*D0*D1 + P[2, 2]*D1^2
  log_qbar <- -log(2*pi) - log(det(Sigma))/2 - Q/2

  # Log generative function at every node, and at every node's reflection
  log_p <- log_gen_grid(y0, n0, y1, n1, b0, b1)
  log_p_reflect <- log_gen_grid(y0, n0, y1, n1, 2*mu[1] - b0, 2*mu[2] - b1)

  # Log skewing factor at every node, log w = log sigma(log_p - log_p_reflect)
  log_w <- plogis(log_p - log_p_reflect, log.p = TRUE)

  # Return the log density of q = 2 qbar w at every node
  return(log(2) + log_qbar + log_w)
}

##########



# STS-VB
##########


# Symmetrised target skew variational Bayes (STS-VB) built on the ACT model. This is a general version of the algorithm taking any Renyi order in (0,1] and using Gauss-Hermite nodes for construction of the score and gradients upon using the natural gradient for descent. 

# Through this approach, this algorithm inputs the data from the model, alongside the optimal parameters from base VB models (if alpha=1, takes mu and Sigma from standard full-rank Gaussian VB, if alpha<1, takes mu and Sigma from alpha=1 STS-VB). Allows input of max iterations and tolerance for tuning of variational parameter, alongside curvature parameter. Outputs the optimal symmetric full-rank distribution against the symmetrised posterior alongside skewing factor.
# From the initial values from base VB algorithms, the log generative function and score are constructed, with the parameters beta_0 and beta_1 constructed from the node reparameterisation decomposition. These are used to create the weighted score (for alpha<1) at each node and its reflection alongside the skewing factor and log ratio of symmetrised target and Gaussian base. The target values for the precision are then constructed, being used for the expected Hessian which is then key for the Newton update steps for both mu and the precision P.
sts_vb <- function(y0, n0, y1, n1, mu, Sigma, alpha = 1, nodes = gh40, iters = 200, tol = 1e-6, c_min = 0.01) {
  # Gauss-Hermite node locations and their corresponding weights (as calculated in gh_nodes through gh40)
  z <- nodes$z
  W <- nodes$W

  # Row order that reflects each node: row K + 1 - r of z is -z_r 
  reflect <- nrow(z):1

  # The fit is carried as its point of symmetry mu (= theta*) and its precision P = Sigma^{-1}
  P <- solve(Sigma)

  for (t in 1:iters) {
    # Extract Cholesky from precision matrix, by creating Sigma = L*L^T covariance matrix first
    Sigma <- solve(P)
    L <- t(chol(Sigma))

    # beta_0 and beta_1 at every node, theta = mu + L*z (L is lower triangular Cholesky in this case)
    beta0 <- mu[1] + L[1, 1]*z[, 1]
    beta1 <- mu[2] + L[2, 1]*z[, 1] + L[2, 2]*z[, 2]

    # Log generative function at every node, as in log_gen up to a constant (cancels in w and in the Renyi weights)
    # log(p) and log(1 - p) are taken as plogis(+/- eta, log.p = TRUE), these remain finite on the outer nodes where p rounds to 0 or 1
    log_likelihood <- y0*plogis(beta0, log.p = TRUE) + (n0 - y0)*plogis(-beta0, log.p = TRUE) +
      y1*plogis(beta0 + beta1, log.p = TRUE) + (n1 - y1)*plogis(-(beta0 + beta1), log.p = TRUE)
    log_prior <- -(beta0^2 + beta1^2)/(2*2.5^2)
    log_p <- log_likelihood + log_prior

    # Score of log p(theta, y) at every node, as in gauss_vb
    p0 <- inv_logit(beta0)
    p1 <- inv_logit(beta0 + beta1)
    score_beta0 <- y0 - n0*p0 + y1 - n1*p1 - beta0/2.5^2
    score_beta1 <- y1 - n1*p1 - beta1/2.5^2
    s <- matrix(c(score_beta0, score_beta1), ncol = 2)

    # The same at every node's reflection 2 mu - theta = mu - L*z, which is the node -z, so the rows reversed
    log_p_r <- log_p[reflect]
    s_r <- s[reflect, ]

    # Skewing factor at each node, w = p(theta, y) / {p(theta, y) + p(2 mu - theta, y)}
    w <- plogis(log_p - log_p_r)

    # Construction of weighted score at a given node and the reflection
    s_node <- w*s
    s_refl <- (1 - w)*s_r

    # Weights for the expectations, for the alpha=1 (reverse-KL) and alpha<1 (Renyi) cases
    if (alpha == 1) {
      # For the reverse KL, no extra weighting of the log-ratio is needed, the weights remain the same.
      v <- W
    } else {
      # At alpha < 1, Renyi bound's self-normalised weights, proportional to (pbar/qbar)^(1 - alpha)
      log_w <- plogis(log_p - log_p_r, log.p = TRUE)
      log_v <- (1 - alpha)*(log_p - log_w + rowSums(z^2)/2)
      v <- W*exp(log_v - max(log_v)) # Construct Renyi weight via multiplying by log ratio
      v <- v/sum(v) # Normalise the weights
    }

    # Precision target
    E_zs <- t(z) %*% (v*(s_node - s_refl))

    # Expected Hessian calculation constructed from scores, with symmetrised Hessian built from this 
    E_H <- solve(t(L), E_zs)
    H_P <- -(E_H + t(E_H))/2

    # Gradient for mu, sum of weighted scores and reflected scores
    g_mu <- colSums(v*(s_node + s_refl))

    # Curvature in mu: H_P plus 2 E[s_node s_refl^T + s_refl s_node^T], and at alpha < 1 the Renyi bound's g_mu g_mu^T term
    Curv_mu <- t(v*s_node) %*% s_refl
    H_mu <- alpha*(H_P + 2*(Curv_mu + t(Curv_mu))) + (1 - alpha)*outer(g_mu, g_mu) # Hessian for mu


    # Newton step within updating mu
    # Newton step for mu, H_mu^{-1} g_mu, with H_mu's eigenvalues measured relative to H_P and floored at c_min
    # With Lp Lp^T = H_P^{-1}, H_mu^{-1} = Lp M^{-1} Lp^T for M = Lp^T H_mu Lp, whose eigenvalues are H_mu's curvature in units of H_P's
    Lp <- t(chol(solve(H_P))) # Lower cholesky factor of inverse Hessian
    M <- t(Lp) %*% H_mu %*% Lp
    e <- eigen(M, symmetric = TRUE) # Eigenvalues of expected Hessian
    V <- e$vectors # Eigenvectors
    lambda <- pmax(e$values, c_min) # Maximum between eigenvalues and minimum amount of curvature specified
    M_inv <- V %*% diag(1/lambda) %*% t(V)
    step <- as.vector(Lp %*% M_inv %*% t(Lp) %*% g_mu)

    # Full steps: P straight to H_P (the fixed-point step of Opper and Archambeau 2009), and mu by the step, keeping the change in P for the stopping rule
    dP <- H_P - P # Difference in precision
    P <- H_P # Update to expected Hessian
    mu <- mu + step # Update by Newton step

    # Stop once mu moved by less than tol of its sd and P by less than tol of its diagonal, both under the new P
    mu_change <- max(abs(step)/sqrt(diag(solve(P))))
    P_change <- max(abs(dP)/sqrt(outer(diag(P), diag(P))))
    if (mu_change < tol && P_change < tol) break
  }

  # Return the point of symmetry, the Cholesky factor and covariance, and the number of steps taken
  Sigma <- solve(P)
  return(list(mu = mu, L = t(chol(Sigma)), Sigma = Sigma, iters = t))
}

##########



# Stan (HMC+ADVI)
##########

# Compile the model once (stan() would also sample, and needs data)
stan_mod <- stan_model(here("logistic.stan"))

# Data in the form of logistic.stan's data block
stan_data <- function(y0, n0, y1, n1) list(n0 = n0, n1 = n1, y0 = y0, y1 = y1)

##########



# Case Study
##########

# Grids of beta_0 and beta_1 by quadrature. Defining 'exact' posteriors
b0_grid <- seq(-8, 3, by = 0.02); b1_grid <- seq(-20, 8, by = 0.02)
exact_fit <- grid_post(log_gen_grid(y0, n0, y1, n1, b0_grid, b1_grid), b0_grid, b1_grid)
exact_fit$log_norm; exact_fit$summ

# Laplace fit, used to initialise (or 'warm start') the variational algorithms
lap_fit <- laplace_fit(y0, n0, y1, n1)

# Gaussian VB fit using Gauss-Hermite nodes, beginning from a Laplace fit as initialisation
vb_fit <- gauss_vb(y0, n0, y1, n1, lap_fit$mode, t(chol(lap_fit$cov)))

# Gaussian VB + skew needs no fit of its own: its density 2 qbar w, on vb_fit, is read on the exact posterior's grid in the Results table section


# STS-VB (alpha=1) fit with Gaussian VB initialisation on Gauss-Hermite nodes
sts_vb_fit <- sts_vb(y0, n0, y1, n1, vb_fit$mu, vb_fit$Sigma)

# STS-VB (alpha=0.5) fit with STS-VB (alpha=1) initialisation on Gauss-Hermite nodes
renyi_fit <- sts_vb(y0, n0, y1, n1, sts_vb_fit$mu, sts_vb_fit$Sigma, alpha = 0.5)


# Stan (NUTS) fit: four chains of 1000 warm-up iterations then 3000 draws
fit_nuts <- sampling(stan_mod, data = stan_data(y0, n0, y1, n1), chains = 4, iter = 4000, warmup = 1000, seed = global_seed)

# ADVI with the settings of the manuscript's simulation study, since under vb()'s defaults it stops early on ACT (Pareto k above 1)
advi_fit <- function(alg, ...) vb(stan_mod, data = stan_data(y0, n0, y1, n1), algorithm = alg, output_samples = 20000, eta = 0.1, adapt_engaged = TRUE,
                                  iter = 1e5, grad_samples = 100, elbo_samples = 1e4, eval_elbo = 1000, tol_rel_obj = 0.005, ...)

# Stan (ADVI, full-rank) fit
fit_advi_full <- advi_fit("fullrank", seed = global_seed)

# Stan (ADVI, mean-field) fit
fit_advi_mean <- advi_fit("meanfield", seed = global_seed)

##########



# Results table 
##########

# Table 1 of the manuscript

# Table 1
# Posterior summaries of the treatment effect beta_1, as in the manuscript: tail is the mass below the exact posterior's 2.5th percentile, and each variational row's seconds carry the fits it starts from
q_ref <- exact_fit$summ$q025; q_ref

# Summaries of beta_1 from the grid_post fit, the Gaussian VB fit or posterior draws
summ_grid <- function(fit, q) mutate(select(fit$summ, mean, sd, skew, q025), tail = approx(fit$marginal$beta_1, fit$marginal$F, q)$y)
summ_gauss <- function(m, s, q) tibble(mean = m, sd = s, skew = 0, q025 = qnorm(0.025, m, s), tail = pnorm(q, m, s))
summ_draws <- function(d, q) tibble(mean = mean(d), sd = sd(d), skew = mean((d - mean(d))^3)/sd(d)^3, q025 = unname(quantile(d, 0.025)), tail = mean(d < q))

# The three skew-symmetric fits on the exact posterior's grid; every log_norm should be 0
vb_skew_post <- grid_post(log_skew_grid(y0, n0, y1, n1, b0_grid, b1_grid, vb_fit$mu, vb_fit$Sigma), b0_grid, b1_grid)
sts_post <- grid_post(log_skew_grid(y0, n0, y1, n1, b0_grid, b1_grid, sts_vb_fit$mu, sts_vb_fit$Sigma), b0_grid, b1_grid)
renyi_post <- grid_post(log_skew_grid(y0, n0, y1, n1, b0_grid, b1_grid, renyi_fit$mu, renyi_fit$Sigma), b0_grid, b1_grid)
c(vb_skew_post$log_norm, sts_post$log_norm, renyi_post$log_norm)

# Draws of beta_1 and beta_0 from the Stan fits, ADVI read as the Gaussian its draws describe
b1_nuts <- rstan::extract(fit_nuts, "beta_1")[[1]]
b1_full <- rstan::extract(fit_advi_full, "beta_1")[[1]]
b1_mean <- rstan::extract(fit_advi_mean, "beta_1")[[1]]
b0_nuts <- rstan::extract(fit_nuts, "beta_0")[[1]]
b0_full <- rstan::extract(fit_advi_full, "beta_0")[[1]]
b0_mean <- rstan::extract(fit_advi_mean, "beta_0")[[1]]


# Median second time per fit over multiple fits of each method (20 repeats for approximate methods aside from Stan, 5 fits for Stan methods)
# Timed with Sys.time, since system.time's clock on Windows ticks every 10-20 ms, longer than a VB fit
med_secs <- function(f, reps) median(replicate(reps, { t0 <- Sys.time(); f(); as.numeric(difftime(Sys.time(), t0, units = "secs")) }))
secs_lap <- med_secs(function() laplace_fit(y0, n0, y1, n1), 20)
secs_vb <- med_secs(function() gauss_vb(y0, n0, y1, n1, lap_fit$mode, t(chol(lap_fit$cov))), 20)
secs_sts <- med_secs(function() sts_vb(y0, n0, y1, n1, vb_fit$mu, vb_fit$Sigma), 20)
secs_renyi <- med_secs(function() sts_vb(y0, n0, y1, n1, sts_vb_fit$mu, sts_vb_fit$Sigma, alpha = 0.5), 20)
secs_nuts <- med_secs(function() sampling(stan_mod, data = stan_data(y0, n0, y1, n1), chains = 4, iter = 4000, warmup = 1000, refresh = 0), 5)
secs_full <- med_secs(function() advi_fit("fullrank", refresh = 0), 5)
secs_mean <- med_secs(function() advi_fit("meanfield", refresh = 0), 5)


# Table 1
tab1 <- bind_rows("Exact (quadrature)" = summ_grid(exact_fit, q_ref),
                  "HMC (NUTS)" = summ_draws(b1_nuts, q_ref),
                  "VB (reverse KL)" = summ_gauss(vb_fit$mu[2], sqrt(vb_fit$Sigma[2, 2]), q_ref),
                  "VB + skew" = summ_grid(vb_skew_post, q_ref),
                  "STS-VB (a = 1)" = summ_grid(sts_post, q_ref),
                  "STS-VB (a = 0.5)" = summ_grid(renyi_post, q_ref),
                  "ADVI (full-rank)" = summ_gauss(mean(b1_full), sd(b1_full), q_ref),
                  "ADVI (mean-field)" = summ_gauss(mean(b1_mean), sd(b1_mean), q_ref), .id = "method") %>%
  mutate(secs = c(NA, secs_nuts, secs_lap + secs_vb, secs_lap + secs_vb, secs_lap + secs_vb + secs_sts, secs_lap + secs_vb + secs_sts + secs_renyi, secs_full, secs_mean))
tab1 %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% as.data.frame() # as a data frame, since a tibble prints only 3 significant figures


# Supporting Information table: the same summaries for the control log odds beta_0, with the tail below the exact posterior's 2.5th percentile of beta_0
# Summaries of beta_0 from a grid_post fit, its CDF by the cumulative trapezoid rule as for beta_1 in grid_post
summ_grid0 <- function(fit, q) {
  m <- fit$marginal0; w <- trap(m$beta_0); F0 <- c(0, cumsum((m$f[-1] + m$f[-nrow(m)])/2*diff(m$beta_0)))
  mean0 <- sum(w*m$beta_0*m$f); sd0 <- sqrt(sum(w*(m$beta_0 - mean0)^2*m$f))
  tibble(mean = mean0, sd = sd0, skew = sum(w*((m$beta_0 - mean0)/sd0)^3*m$f), q025 = approx(F0, m$beta_0, 0.025, ties = "ordered")$y,
         tail = approx(m$beta_0, F0, q)$y)
}
q_ref0 <- summ_grid0(exact_fit, NA)$q025; q_ref0

tab_si <- bind_rows("Exact (quadrature)" = summ_grid0(exact_fit, q_ref0),
                    "HMC (NUTS)" = summ_draws(b0_nuts, q_ref0),
                    "VB (reverse KL)" = summ_gauss(vb_fit$mu[1], sqrt(vb_fit$Sigma[1, 1]), q_ref0),
                    "VB + skew" = summ_grid0(vb_skew_post, q_ref0),
                    "STS-VB (a = 1)" = summ_grid0(sts_post, q_ref0),
                    "STS-VB (a = 0.5)" = summ_grid0(renyi_post, q_ref0),
                    "ADVI (full-rank)" = summ_gauss(mean(b0_full), sd(b0_full), q_ref0),
                    "ADVI (mean-field)" = summ_gauss(mean(b0_mean), sd(b0_mean), q_ref0), .id = "method")
tab_si %>% mutate(across(where(is.double), ~ round(.x, 3))) %>% as.data.frame()

##########



# Figure 2 
##########

# Figure 2 of the manuscript
# Marginal densities of beta_0 and beta_1 from multiple estimation methods

# Kernel density estimate of posterior draws function
kde <- function(d, x) { k <- density(d, n = 1024); approx(k$x, k$y, x, rule = 2)$y }

# Each method's density of beta_1 on b1_grid and of beta_0 on b0_grid. Exact grid are the grid_post marginals, Gaussian fits drawn within closed form, HMC method uses kernel density estimates from HMC draws to give a smooth plot, ADVI methods draw a Gaussian based on the estimated mean and standard deviation around the mean, STS-VB produces marginals within the function
curves <- list("Exact (quadrature)" = list(exact_fit$marginal$f, exact_fit$marginal0$f),
               "HMC (NUTS)" = list(kde(b1_nuts, b1_grid), kde(b0_nuts, b0_grid)),
               "VB (reverse KL)" = list(dnorm(b1_grid, vb_fit$mu[2], sqrt(vb_fit$Sigma[2, 2])), dnorm(b0_grid, vb_fit$mu[1], sqrt(vb_fit$Sigma[1, 1]))),
               "VB + skew" = list(vb_skew_post$marginal$f, vb_skew_post$marginal0$f),
               "STS-VB (a = 1)" = list(sts_post$marginal$f, sts_post$marginal0$f),
               "STS-VB (a = 0.5)" = list(renyi_post$marginal$f, renyi_post$marginal0$f),
               "ADVI (full-rank)" = list(dnorm(b1_grid, mean(b1_full), sd(b1_full)), dnorm(b0_grid, mean(b0_full), sd(b0_full))),
               "ADVI (mean-field)" = list(dnorm(b1_grid, mean(b1_mean), sd(b1_mean)), dnorm(b0_grid, mean(b0_mean), sd(b0_mean))))

# Labels as the figure prints them
lab <- c("exact (quadrature)", "HMC (NUTS)", "VB (reverse KL)", "VB + skew", "STS-VB (α = 1)", "STS-VB (α = 0.5)", "ADVI (full-rank)", "ADVI (mean-field)")
par_lab <- c("beta[1]~(treatment~log~odds~ratio)", "beta[0]~(control~log~odds)")
d_fig <- imap_dfr(curves, ~ bind_rows(tibble(method = .y, parameter = par_lab[1], x = b1_grid, y = .x[[1]]),
                                      tibble(method = .y, parameter = par_lab[2], x = b0_grid, y = .x[[2]]))) %>%
  filter((parameter == par_lab[1] & x >= -7.5 & x <= 1.5) | (parameter == par_lab[2] & x >= -4 & x <= -1)) %>%
  mutate(method = factor(method, levels = names(curves), labels = lab), parameter = factor(parameter, levels = par_lab))
p_marg <- ggplot(d_fig, aes(x, y, colour = method, linetype = method, linewidth = method)) +
  geom_line() +
  facet_wrap(~ parameter, scales = "free", labeller = label_parsed) +
  scale_colour_manual(values = setNames(c("#262626", "#0072B2", "#D55E00", "#D55E00", "#009E73", "#009E73", "#E69F00", "#E69F00"), lab), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "solid", "solid", "22", "solid", "22", "solid", "22"), lab), name = NULL) +
  scale_linewidth_manual(values = setNames(c(1.1, rep(0.55, 7)), lab), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = NULL, y = "density") +
  theme_bw() +
  theme(legend.position = "bottom", legend.key.width = unit(1.4, "lines"), panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"))
p_marg
ggsave(here("act-marginal.png"), p_marg, width = 7, height = 4, dpi = 300)

##########


