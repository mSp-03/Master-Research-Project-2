# CONFIGURATION
N_SEEDS          <- 10   # For JIVE / MOFA / DIABLO / JointNMF
N_SEEDS_ICLUSTER <- 5    # Reduced budget for iCluster+
N_PERM           <- 99   # Permutations for RV2 null p-value (min p = 0.01)
USE_COPULA       <- FALSE  # TRUE -> block-diagonal within-view noise correlation
USE_MOFA2        <- FALSE  # TRUE -> full MOFA2 + mofapy2 Python backend

# Three noise scenarios
SCENARIOS <- list(
  Friendly = list(
    noise_sd         = 1.0,   # Gaussian noise amplitude
    hard             = FALSE, # simulation hard-variant switch
    shared_strength  = 2.0,   # signal amplitude
    factor_overlap   = 0.0,   # inter-factor overlap
    specific_strength = 0.0,  # individual-component amplitude
    noise_level      = 0.5    # Poisson noise lambda (NMF world)
  ),
  Intermediate = list(
    noise_sd         = 1.8,
    hard             = FALSE,
    shared_strength  = 1.0,
    factor_overlap   = 0.3,
    specific_strength = 0.5,
    noise_level      = 2.0
  ),
  Challenging = list(
    noise_sd         = 2.5,
    hard             = TRUE,
    shared_strength  = 0.5,
    factor_overlap   = 0.4,
    specific_strength = 1.5,
    noise_level      = 6.0
  )
)

# INSTALL
# if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# BiocManager::install(c("mixOmics", "iClusterPlus"))
# install.packages(c("r.jive", "MatrixCorrelation", "mclust", "aricode",
#                    "ggplot2", "reshape2", "dplyr", "tidyr", "openxlsx"))
# MOFA2 (optional, requires Python):
#   BiocManager::install("MOFA2")
#   reticulate::py_install("mofapy2", pip=TRUE)

suppressPackageStartupMessages({
  library(r.jive)
  library(mixOmics)
  library(iClusterPlus)
  library(MatrixCorrelation)
  library(mclust)
  library(aricode)
  library(ggplot2)
  library(reshape2)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

if (USE_MOFA2) {
  if (requireNamespace("MOFA2", quietly=TRUE)) {
    library(MOFA2); cat("[MOFA2] Full package loaded.\n")
  } else {
    USE_MOFA2 <- FALSE
    warning("MOFA2 not found; falling back to run_mofa_approx().\n")
  }
}

cat("\n╔══════════════════════════════════════════════════════╗\n")
cat("  Benchmark — Final Unified Codebase\n")
cat(sprintf("  Scenarios  : %s\n", paste(names(SCENARIOS), collapse=" / ")))
cat(sprintf("  Seeds      : %d  (iCluster: %d)\n", N_SEEDS, N_SEEDS_ICLUSTER))
cat(sprintf("  Permutations: %d\n", N_PERM))
cat(sprintf("  Copula noise: %s  |  Full MOFA2: %s\n", USE_COPULA, USE_MOFA2))
cat("╚══════════════════════════════════════════════════════╝\n\n")


# HELPERS

# RV2
# The classic RV inflates toward 1 when p >> n
# RV2 from MatrixCorrelation is unbiased and recommended when n_features > n
rv2_coef <- function(A, B) {
  tryCatch(
    as.numeric(MatrixCorrelation::RV2(A, B)),
    error = function(e) {
      A <- scale(A, center=TRUE, scale=FALSE)
      B <- scale(B, center=TRUE, scale=FALSE)
      AA <- A %*% t(A); BB <- B %*% t(B)
      num <- sum(diag(AA %*% BB))
      den <- sqrt(sum(diag(AA %*% AA)) * sum(diag(BB %*% BB)))
      if (is.na(den) || den == 0) return(0)
      num / den
    })
}

# Permutation p-value for RV2 
# Shuffle Z_gt rows to build null distribution
perm_pval <- function(Z_hat, Z_gt, n_perm=N_PERM) {
  obs  <- rv2_coef(Z_hat, Z_gt)
  null <- replicate(n_perm,
    rv2_coef(Z_hat, Z_gt[sample(nrow(Z_gt)), , drop=FALSE]))
  mean(null >= obs)
}

#  ARI from a continuous latent matrix
# Converts Z_hat -> cluster labels via k-means, then computes ARI against true_labels.
# For iCluster+ the discrete fit$clusters vector is used directly instead.
ari_from_Z <- function(Z_hat, true_labels, n_clusters=NULL) {
  if (is.null(true_labels) || is.null(Z_hat)) return(NA)
  if (nrow(Z_hat) != length(true_labels))      return(NA)
  k    <- if (!is.null(n_clusters)) n_clusters else
            length(unique(true_labels))
  km   <- tryCatch(kmeans(Z_hat, centers=k, nstart=10, iter.max=50),
                   error=function(e) NULL)
  pred <- if (!is.null(km)) km$cluster else max.col(abs(Z_hat))
  mclust::adjustedRandIndex(as.integer(pred), as.integer(true_labels))
}

# NMI from a continuous latent matrix
# Same k-means conversion as ARI_from_Z.
nmi_from_Z <- function(Z_hat, true_labels, n_clusters=NULL) {
  if (is.null(true_labels) || is.null(Z_hat)) return(NA)
  if (nrow(Z_hat) != length(true_labels))      return(NA)
  k    <- if (!is.null(n_clusters)) n_clusters else
            length(unique(true_labels))
  km   <- tryCatch(kmeans(Z_hat, centers=k, nstart=10, iter.max=50),
                   error=function(e) NULL)
  pred <- if (!is.null(km)) km$cluster else max.col(abs(Z_hat))
  tryCatch(aricode::NMI(as.integer(pred), as.integer(true_labels)),
           error=function(e) NA)
}

# Gaussian copula noise 
# Block-diagonal Toeplitz covariance adds realistic
# co-expression-like within-view feature correlation.
# Only active when USE_COPULA = TRUE.
make_correlated_noise <- function(N, p, sd=1, rho=0.3, block_size=20) {
  nb    <- ceiling(p / block_size)
  blk   <- rho * matrix(1, block_size, block_size); diag(blk) <- 1
  Sigma <- matrix(0, nb*block_size, nb*block_size)
  for (b in seq_len(nb)) {
    idx <- ((b-1)*block_size+1):(b*block_size)
    Sigma[idx, idx] <- blk
  }
  Sigma <- Sigma[1:p, 1:p]
  L     <- chol(Sigma + diag(1e-6, p))
  matrix(rnorm(N*p), N, p) %*% L * sd
}

make_noise <- function(N, p, sd=1) {
  if (USE_COPULA) make_correlated_noise(N, p, sd)
  else            matrix(rnorm(N*p, sd=sd), N, p)
}

# Orthonormal loading matrix
make_loadings <- function(p, k) { qr.Q(qr(matrix(rnorm(p*k), p, k))) }


# ALGORITHM FITTERS

# MOFA: variational Bayes approximation
# Y^m = Z W^m^T + E^m,  W^m_k ~ N(0, alpha_mk^{-1})  (ARD prior)
# Used when USE_MOFA2 = FALSE
run_mofa_approx <- function(Y_list, n_factors=3, max_iter=200, tol=1e-4) {
  M  <- length(Y_list); N <- nrow(Y_list[[1]]); Ds <- sapply(Y_list, ncol); K <- n_factors
  Y_list <- lapply(Y_list, function(Y) scale(Y, center=TRUE, scale=FALSE))
  Z     <- matrix(rnorm(N*K), N, K)
  W     <- lapply(seq_len(M), function(m) matrix(rnorm(Ds[m]*K, 0, 0.1), Ds[m], K))
  tau   <- rep(1, M)
  alpha <- lapply(seq_len(M), function(m) rep(1, K))
  elbo_prev <- -Inf
  for (iter in seq_len(max_iter)) {
    Lambda_Z <- diag(K); Eta_Z <- matrix(0, N, K)
    for (m in seq_len(M)) {
      Lambda_Z <- Lambda_Z + tau[m] * (t(W[[m]]) %*% W[[m]])
      Eta_Z    <- Eta_Z    + tau[m] * (Y_list[[m]] %*% W[[m]])
    }
    SigZ <- solve(Lambda_Z); Z <- Eta_Z %*% SigZ; ZtZ <- t(Z) %*% Z
    for (m in seq_len(M)) {
      SigW_m <- solve(tau[m]*ZtZ + diag(alpha[[m]]))
      W[[m]] <- tau[m] * (t(Y_list[[m]]) %*% Z) %*% SigW_m
    }
    for (m in seq_len(M)) for (k in seq_len(K))
      alpha[[m]][k] <- Ds[m] / (sum(W[[m]][,k]^2) + 1e-8)
    for (m in seq_len(M)) {
      Resid  <- Y_list[[m]] - Z %*% t(W[[m]])
      tau[m] <- (N*Ds[m]) / (sum(Resid^2) + 1e-8)
    }
    elbo <- -sum(sapply(seq_len(M), function(m) sum((Y_list[[m]] - Z %*% t(W[[m]]))^2)))
    if (abs(elbo - elbo_prev) < tol) break
    elbo_prev <- elbo
  }
  list(Z=Z, W=W, tau=tau, alpha=alpha, n_iter=iter)
}

# MOFA2:
# Used when USE_MOFA2 = TRUE.
run_mofa2_full <- function(Y_list, n_factors=3) {
  views  <- setNames(lapply(Y_list, t), paste0("view", seq_along(Y_list)))
  mo     <- MOFA2::create_mofa(views)
  m_opts <- MOFA2::get_default_model_options(mo); m_opts$num_factors <- n_factors
  t_opts <- MOFA2::get_default_training_options(mo); t_opts$verbose <- FALSE
  mo     <- MOFA2::prepare_mofa(mo,
              data_options=MOFA2::get_default_data_options(mo),
              model_options=m_opts, training_options=t_opts)
  mo     <- MOFA2::run_mofa(mo, use_basilisk=TRUE)
  list(Z=MOFA2::get_factors(mo)[[1]])
}

# JointNMF: multiplicative update, per-view W, shared H
# X^m ≈ H W^m^T,  H ≥ 0,  W^m ≥ 0
run_jnmf <- function(X_list, J=2, max_iter=150, eps=1e-9) {
  M <- length(X_list); N <- nrow(X_list[[1]])
  H      <- matrix(runif(N*J, 0.1, 2.0), N, J)
  W_list <- lapply(X_list, function(X) matrix(runif(ncol(X)*J, 0.1, 2.0), ncol(X), J))
  for (iter in seq_len(max_iter)) {
    for (m in seq_len(M))
      W_list[[m]] <- W_list[[m]] *
        (t(X_list[[m]]) %*% H) / (W_list[[m]] %*% (t(H) %*% H) + eps)
    num_H <- Reduce("+", lapply(seq_len(M), function(m) X_list[[m]] %*% W_list[[m]]))
    den_H <- Reduce("+", lapply(seq_len(M), function(m) H %*% (t(W_list[[m]]) %*% W_list[[m]])))
    H <- H * (num_H / (den_H + eps))
  }
  list(H=H, W_list=W_list)
}

# Canonical fit_algorithm() dispatcher
fit_algorithm <- function(alg, X_list, rJ, Y_factor=NULL) {

  # JIVE
  # r.jive::jive() expects features × samples
  if (alg == "JIVE") {
    X_t <- lapply(X_list, t)
    fit <- tryCatch(
      jive(X_t, rankJ=rJ, rankA=rep(1, length(X_list)),
           method="given", conv="default", maxiter=100, showProgress=FALSE),
      error=function(e) NULL)
    if (is.null(fit)) return(NULL)
    stacked <- do.call(rbind, fit$joint)
    svd_j   <- tryCatch(svd(stacked, nu=0, nv=rJ), error=function(e) NULL)
    if (is.null(svd_j)) return(NULL)
    return(svd_j$v[, seq_len(rJ), drop=FALSE])
  }

  # MOFA
  # ARD prior drives view-specific sparsity and Z captures shared variation.
  if (alg == "MOFA") {
    fit <- if (USE_MOFA2) run_mofa2_full(X_list, n_factors=rJ)
            else          run_mofa_approx(X_list, n_factors=rJ)
    Z   <- fit$Z
    return(Z[, seq_len(min(rJ, ncol(Z))), drop=FALSE])
  }

  # DIABLO
  # Y_factor supplied -> block.splsda() [supervised, home-turf only].
  # Y_factor is NULL  -> block.pls()   [unsupervised,].
  # Consensus latent score = mean of per-view variates
  if (alg == "DIABLO") {
    X_d <- setNames(X_list, paste0("view", seq_along(X_list)))
    if (!is.null(Y_factor)) {
      fit <- tryCatch(
        block.splsda(X=X_d, Y=Y_factor, ncomp=2,
                     keepX=lapply(X_d, function(x) rep(min(50, ncol(x)), 2)),
                     design="full"),
        error=function(e) NULL)
    } else {
      fit <- tryCatch(
        block.pls(X=X_d, indY=1, ncomp=2, scale=TRUE),
        error=function(e) NULL)
    }
    if (is.null(fit)) return(NULL)
    n_views <- length(X_list)
    scores  <- simplify2array(fit$variates[seq_len(n_views)])
    return(apply(scores, c(1, 2), mean))
  }

  # JointNMF
  # Shift data to non-negative
  # Returns shared H (N × K)
  if (alg == "JointNMF") {
    X_pos <- lapply(X_list, function(m) if (min(m) < 0) m - min(m) else m)
    fit   <- run_jnmf(X_pos, J=rJ)
    return(fit$H[, seq_len(min(rJ, ncol(fit$H))), drop=FALSE])
  }

  # iCluster+
  # MCMC: n.burnin=500, n.draw=1000, maxiter=50
  # Returns posterior mean latent matrix fit$meanZ (N × K)
  if (alg == "iCluster") {
    fit <- tryCatch({
      args <- list(type=rep("gaussian", length(X_list)),
                   K=rJ, lambda=rep(0.03, length(X_list)),
                   n.burnin=500, n.draw=1000, maxiter=50)
      for (i in seq_along(X_list)) args[[paste0("dt", i)]] <- X_list[[i]]
      do.call(iClusterPlus, args)
    }, error=function(e) NULL)
    if (is.null(fit) || is.null(fit$meanZ) || any(is.na(fit$meanZ))) return(NULL)
    return(fit$meanZ)
  }
  NULL
}


# DATASET GENERATORS

# World 1: JIVE
# X_i = J_i + A_i + E_i,  col(J_i) ⊥ col(A_i)  
# Joint component J_i is class-structured (Gaussian class centroids in shared
# latent space).  Individual component A_i is drawn from the orthogonal
# complement of J_i. 
# Challenging violation: 45° rotation of individual scores partially into the
# joint subspace, breaking the orthogonality assumption.
generate_jive_data <- function(N=80, p1=200, p2=150, n_joint=2, n_indiv=1,
                                params=SCENARIOS$Friendly, seed=1) {
  set.seed(seed)
  hard     <- params$hard
  noise_sd <- params$noise_sd

  # Class-structured joint scores (one centroid per class)
  n_classes <- n_joint   # number of classes = latent dimensionality
  spf       <- N %/% n_classes
  true_labels <- rep(seq_len(n_classes), each=spf)
  if (length(true_labels) < N)
    true_labels <- c(true_labels, rep(n_classes, N - length(true_labels)))

  centroids <- matrix(rnorm(n_classes * n_joint, sd=params$shared_strength * 2),
                      n_classes, n_joint)
  Z_joint   <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
    n_k <- sum(true_labels == k)
    matrix(rep(centroids[k,], n_k), nrow=n_k, byrow=TRUE) +
      matrix(rnorm(n_k * n_joint, sd=0.5), n_k, n_joint)
  }))

  # Orthogonal complement
  Z_orth <- qr.Q(qr(Z_joint), complete=TRUE)[,
              (n_joint+1):min(n_joint+n_indiv, N), drop=FALSE]

  if (hard) {
    # 45° rotation (equal mix of orthogonal and joint directions)
    theta <- pi / 4
    Z_jn  <- Z_joint[,1,drop=FALSE] / sqrt(rowSums(Z_joint^2) + 1e-8)
    Z_i1  <- (cos(theta)*Z_orth + sin(theta)*Z_jn) *
                matrix(rnorm(N*n_indiv, sd=4), N, n_indiv)
    Z_i2  <- (cos(theta)*Z_orth + sin(theta)*Z_jn) *
                matrix(rnorm(N*n_indiv, sd=4), N, n_indiv)
  } else {
    Z_i1 <- Z_orth * matrix(rnorm(N*n_indiv, sd=params$specific_strength + 2), N, n_indiv)
    Z_i2 <- Z_orth * matrix(rnorm(N*n_indiv, sd=params$specific_strength + 2), N, n_indiv)
  }

  W_j1 <- make_loadings(p1, n_joint)*3; W_j2 <- make_loadings(p2, n_joint)*3
  W_i1 <- make_loadings(p1, n_indiv)*2; W_i2 <- make_loadings(p2, n_indiv)*2

  # Gaussian observations
  X1 <- Z_joint %*% t(W_j1) + Z_i1 %*% t(W_i1) + make_noise(N, p1, noise_sd)
  X2 <- Z_joint %*% t(W_j2) + Z_i2 %*% t(W_i2) + make_noise(N, p2, noise_sd)

  list(X           = list(view1=X1, view2=X2),
       Z_true      = Z_joint,
       true_labels = true_labels,
       Y           = NULL)
}

# World 2: MOFA
# Y^m = Z_shared W^m^T + Z_spec^m V^m^T + E^m 
# Weights are sparse and noise variances differ across views.
# Challenging violation: 3% active features + 50% factor leakage across views.
generate_mofa_data <- function(N=80, p1=300, p2=200, p3=100,
                                n_shared=2, n_specific=1,
                                params=SCENARIOS$Friendly, seed=1) {
  set.seed(seed)
  hard <- params$hard
  frac <- if (hard) 0.03 else 0.10
  noise_sds <- if (hard) c(2.0, 5.0, 10.0) else
                          c(0.5, 1.5, 3.0) * (params$noise_sd / 1.0)

  Z_sh <- matrix(rnorm(N*n_shared), N, n_shared)
  Z_sp <- lapply(seq_len(3), function(i) matrix(rnorm(N*n_specific), N, n_specific))

  sparse_load <- function(p, k) {
    W  <- matrix(0, p, k)
    na <- max(1, round(p*frac))
    for (j in seq_len(k)) { idx <- sample(p, na); W[idx,j] <- rnorm(na, sd=2) }
    W
  }
  ps <- c(p1, p2, p3)
  Ws <- lapply(ps, sparse_load, k=n_shared)
  Wv <- lapply(ps, sparse_load, k=n_specific)

  X <- lapply(seq_len(3), function(m) {
    sig <- Z_sh %*% t(Ws[[m]]) + Z_sp[[m]] %*% t(Wv[[m]])
    if (hard && m == 1)
      sig <- sig + 0.5 * Z_sp[[2]] %*% t(Wv[[1]])  # 50% factor leakage
    sig + make_noise(N, ps[m], noise_sds[m])
  })

  true_labels <- max.col(abs(Z_sh))
  names(X) <- paste0("view", seq_along(X))

  list(X           = X,
       Z_true      = Z_sh,
       true_labels = true_labels,
       Y           = NULL)
}

# World 3: DIABL
# X_i = Z W_i^T + E_i,  Z driven by class membership Y 
# Class centroids placed on a unit circle in 2D latent space.
# Challenging violation: centroids closer together + noisy uninformative features.
generate_diablo_data <- function(N=90, p1=200, p2=150, n_classes=3,
                                  params=SCENARIOS$Friendly, seed=1) {
  set.seed(seed)
  stopifnot(N %% n_classes == 0)
  hard      <- params$hard
  noise_sd  <- params$noise_sd
  within_sd <- if (hard) 1.2 else 0.5
  npc       <- N / n_classes

  Y <- factor(rep(paste0("class", seq_len(n_classes)), each=npc))

  # Evenly spaced centroids on a circle scaled by shared_strength
  lat_dim   <- n_classes
  centroids <- matrix(0, n_classes, lat_dim)
  for (k in seq_len(n_classes)) {
    angle         <- 2*pi*(k-1)/n_classes
    centroids[k,1] <- cos(angle) * params$shared_strength * 2
    centroids[k,2] <- sin(angle) * params$shared_strength * 2
    if (lat_dim > 2)
      centroids[k, 3:lat_dim] <- rnorm(lat_dim-2, sd=params$shared_strength*0.3)
  }

  Z <- do.call(rbind, lapply(seq_len(n_classes), function(k) {
    n_k <- sum(as.integer(Y) == k)
    matrix(rep(centroids[k,], n_k), nrow=n_k, byrow=TRUE) +
      matrix(rnorm(n_k*lat_dim, sd=within_sd), n_k, lat_dim)
  }))

  W1 <- matrix(rnorm(p1*lat_dim, sd=1.5), p1, lat_dim)
  W2 <- matrix(rnorm(p2*lat_dim, sd=1.5), p2, lat_dim)
  X1 <- Z %*% t(W1) + make_noise(N, p1, noise_sd)
  X2 <- Z %*% t(W2) + make_noise(N, p2, noise_sd)

  if (hard) {
    # Replace 20% of features with pure high-variance noise
    p1n <- round(p1*0.2); p2n <- round(p2*0.2)
    X1[, seq_len(p1n)] <- make_noise(N, p1n, noise_sd*2)
    X2[, seq_len(p2n)] <- make_noise(N, p2n, noise_sd*2)
  }

  list(X           = list(view1=X1, view2=X2),
       Z_true      = Z,
       true_labels = as.integer(Y),
       Y           = Y)
}

# World 4: JointNMF
# X^m ≈ H W^m^T,  H ≥ 0,  W^m ≥ 0 
# H is block-structured: each sample group dominates one factor.
# Challenging violation: high Poisson noise + batch effect in 30% of samples
# that breaks the shared-H assumption.
generate_nmf_data <- function(N=80, p1=150, p2=100, K=3,
                               params=SCENARIOS$Friendly, seed=1) {
  set.seed(seed)
  hard      <- params$hard
  noise_lam <- params$noise_level
  sparsity  <- if (hard) 0.5 else 0.3

  # Block-structured H: each sample group dominates one factor
  spf         <- N %/% K
  true_labels <- rep(seq_len(K), each=spf)
  if (length(true_labels) < N)
    true_labels <- c(true_labels, rep(K, N-length(true_labels)))

  H <- matrix(0.01, N, K)
  for (i in seq_len(N)) {
    g      <- true_labels[i]
    H[i,g] <- rgamma(1, shape=3, scale=params$shared_strength)
    others <- setdiff(seq_len(K), g)
    if (params$factor_overlap > 0)
      H[i, others] <- rgamma(length(others), shape=1, scale=params$factor_overlap*0.5)
  }

  make_W <- function(p) {
    W <- matrix(0, K, p)
    n_nz <- round(p*sparsity)
    for (f in seq_len(K)) {
      idx <- sample(p, n_nz)
      W[f, idx] <- rgamma(n_nz, shape=1, scale=1.0)
    }
    W
  }
  W1 <- make_W(p1); W2 <- make_W(p2)

  X1 <- H %*% W1 * params$shared_strength + matrix(rpois(N*p1, noise_lam), N, p1)
  X2 <- H %*% W2 * params$shared_strength + matrix(rpois(N*p2, noise_lam), N, p2)

  if (hard) {
    # Batch effect in 30% of samples (view 1 only) —> breaks shared-H assumption
    batch_idx <- sample(N, round(N*0.30))
    X1[batch_idx,] <- X1[batch_idx,] +
      matrix(rpois(length(batch_idx)*p1, 8), length(batch_idx), p1)
  }

  list(X           = list(view1=pmax(X1,0), view2=pmax(X2,0)),
       Z_true      = H,
       true_labels = true_labels,
       Y           = NULL)
}

# World 5: iCluster+
# X_i = Z W_i^T + E_i;  L1 on W;  cluster via K-means on Z 
# Z has discrete cluster structure with Gaussian within-cluster variation.
# Challenging violation: heavy cluster overlap + very few informative features.
generate_icluster_data <- function(N=80, p1=200, p2=150, K_clust=4,
                                    params=SCENARIOS$Friendly, seed=1) {
  set.seed(seed)
  stopifnot(N %% K_clust == 0)
  hard      <- params$hard
  noise_sd  <- params$noise_sd
  within_sd <- if (hard) 2.0 else 0.5
  npc       <- N / K_clust

  # Cluster centroids: diagonal structure (one dominant dimension per cluster)
  centroids <- matrix(0, K_clust, K_clust)
  for (k in seq_len(K_clust))
    centroids[k, k] <- params$shared_strength * (if (hard) 0.8 else 2.0)

  Z <- do.call(rbind, lapply(seq_len(K_clust), function(k) {
    matrix(rep(centroids[k,], npc), nrow=npc, byrow=TRUE) +
      matrix(rnorm(npc*K_clust, sd=within_sd), npc, K_clust)
  }))
  true_labels <- rep(seq_len(K_clust), each=npc)

  # Sparse loadings
  n_inf1 <- if (hard) 10 else 40
  n_inf2 <- if (hard)  8 else 30
  W1 <- matrix(0, p1, K_clust); W2 <- matrix(0, p2, K_clust)
  W1[sample(p1, n_inf1),] <- rnorm(n_inf1*K_clust, sd=1.5)
  W2[sample(p2, n_inf2),] <- rnorm(n_inf2*K_clust, sd=1.5)

  X1 <- Z %*% t(W1) + make_noise(N, p1, noise_sd)
  X2 <- Z %*% t(W2) + make_noise(N, p2, noise_sd)

  list(X           = list(view1=X1, view2=X2),
       Z_true      = Z,
       true_labels = true_labels,
       Y           = NULL)
}


# PER-SEED EVALUATION
# Computes RV2, permutation p-value, ARI, NMI for one (alg, dataset,
# seed) combination.
evaluate_one_seed <- function(X_list, Z_gt, true_labels, alg,
                               Y_factor=NULL, n_clusters=NULL) {
  rJ    <- ncol(Z_gt)
  Z_hat <- fit_algorithm(alg, X_list, rJ, Y_factor)
  if (is.null(Z_hat)) return(list(rv2=NA, pval=NA, ari=NA, nmi=NA))

  rv2_val <- rv2_coef(Z_hat, Z_gt)
  null_rv2 <- replicate(N_PERM,
    rv2_coef(Z_hat, Z_gt[sample(nrow(Z_gt)),,drop=FALSE]))
  pval    <- mean(null_rv2 >= rv2_val)
  k_use   <- if (!is.null(n_clusters)) n_clusters else length(unique(true_labels))
  ari_val <- ari_from_Z(Z_hat, true_labels, n_clusters=k_use)
  nmi_val <- nmi_from_Z(Z_hat, true_labels, n_clusters=k_use)

  # iCluster+: use discrete fit$clusters when available 
  if (alg == "iCluster") {
    args <- list(type=rep("gaussian", length(X_list)),
                 K=rJ, lambda=rep(0.03, length(X_list)),
                 n.burnin=500, n.draw=1000, maxiter=50)
    for (i in seq_along(X_list)) args[[paste0("dt", i)]] <- X_list[[i]]
    fit_ic <- tryCatch(do.call(iClusterPlus, args), error=function(e) NULL)
    if (!is.null(fit_ic) && !is.null(fit_ic$clusters)) {
      ari_val <- mclust::adjustedRandIndex(
        as.integer(fit_ic$clusters), as.integer(true_labels))
      nmi_val <- tryCatch(
        aricode::NMI(as.integer(fit_ic$clusters), as.integer(true_labels)),
        error=function(e) NA)
    }
  }

  list(rv2=rv2_val, pval=pval, ari=ari_val, nmi=nmi_val)
}


# MULTI-SEED WRAPPER

evaluate_multi_seed <- function(X_list, Z_gt, true_labels, alg,
                                 Y_factor=NULL, base_seed=2024) {
  n_seeds <- if (alg == "iCluster") N_SEEDS_ICLUSTER else N_SEEDS
  k_use   <- length(unique(true_labels))

  results <- lapply(seq_len(n_seeds), function(s) {
    set.seed(base_seed + s)
    evaluate_one_seed(X_list, Z_gt, true_labels, alg, Y_factor, n_clusters=k_use)
  })

  pull <- function(field) sapply(results, function(r) r[[field]])
  list(rv2_mean = mean(pull("rv2"),  na.rm=TRUE),
       rv2_sd   = sd(pull("rv2"),    na.rm=TRUE),
       pval_med = median(pull("pval"), na.rm=TRUE),
       ari_mean = mean(pull("ari"),  na.rm=TRUE),
       ari_sd   = sd(pull("ari"),    na.rm=TRUE),
       nmi_mean = mean(pull("nmi"),  na.rm=TRUE),
       nmi_sd   = sd(pull("nmi"),    na.rm=TRUE),
       n_seeds  = n_seeds)
}


# BENCHMARK RUNNER
# Iterates: scenario -> dataset -> algorithm.
run_benchmark <- function() {
  dnames <- c("JIVE","MOFA","DIABLO","JointNMF","iCluster")
  algs   <- c("JIVE","MOFA","DIABLO","JointNMF","iCluster")
  scens  <- names(SCENARIOS)
  nd <- length(dnames); na_ <- length(algs); ns <- length(scens)

  # Result arrays: [dataset, algorithm, scenario]
  mk_arr <- function() array(NA_real_, dim=c(nd, na_, ns),
    dimnames=list(Dataset=dnames, Algorithm=algs, Scenario=scens))
  rv2_mean <- mk_arr(); rv2_sd  <- mk_arr()
  pval_mat <- mk_arr()
  ari_mean <- mk_arr(); ari_sd  <- mk_arr()
  nmi_mean <- mk_arr(); nmi_sd  <- mk_arr()

  raw_rows <- list() 

  for (si in seq_along(scens)) {
    scen   <- scens[si]
    params <- SCENARIOS[[scen]]
    cat(sprintf("\nScenario: %-14s\n", scen))

    # Generate all five datasets once per scenario (fixed seed for reproducibility)
    set.seed(2024)
    datasets <- list(
      JIVE     = generate_jive_data(params=params,    seed=2024),
      MOFA     = generate_mofa_data(params=params,    seed=2024),
      DIABLO   = generate_diablo_data(params=params,  seed=2024),
      JointNMF = generate_nmf_data(params=params,     seed=2024),
      iCluster = generate_icluster_data(params=params, seed=2024)
    )

    for (di in seq_len(nd)) {
      dd  <- datasets[[dnames[di]]]
      cat(sprintf("  Dataset %-10s K=%-2d labels=%d clusters\n",
                  dnames[di], ncol(dd$Z_true), length(unique(dd$true_labels))))

      for (ai in seq_len(na_)) {
        alg <- algs[ai]
        cat(sprintf("    %-12s", alg))

        # DIABLO supervised only on its own home-turf dataset
        Y_pass <- if (alg == "DIABLO" && !is.null(dd$Y)) dd$Y else NULL

        res <- evaluate_multi_seed(
          X_list      = dd$X,
          Z_gt        = dd$Z_true,
          true_labels = dd$true_labels,
          alg         = alg,
          Y_factor    = Y_pass
        )

        rv2_mean[di,ai,si] <- res$rv2_mean; rv2_sd[di,ai,si] <- res$rv2_sd
        pval_mat[di,ai,si] <- res$pval_med
        ari_mean[di,ai,si] <- res$ari_mean; ari_sd[di,ai,si] <- res$ari_sd
        nmi_mean[di,ai,si] <- res$nmi_mean; nmi_sd[di,ai,si] <- res$nmi_sd

        sig <- ifelse(!is.na(res$pval_med) && res$pval_med<0.01, "**",
                ifelse(!is.na(res$pval_med) && res$pval_med<0.05, "*", "ns"))
        cat(sprintf("RV2=%+.3f±%.3f  ARI=%+.3f±%.3f  NMI=%.3f  p=%s  (n=%d)\n",
                    res$rv2_mean, res$rv2_sd,
                    res$ari_mean, res$ari_sd,
                    res$nmi_mean, sig, res$n_seeds))

        raw_rows[[length(raw_rows)+1L]] <- data.frame(
          Scenario=scen, Dataset=dnames[di], Algorithm=alg,
          RV2_mean=res$rv2_mean, RV2_sd=res$rv2_sd,
          ARI_mean=res$ari_mean, ARI_sd=res$ari_sd,
          NMI_mean=res$nmi_mean, NMI_sd=res$nmi_sd,
          pval=res$pval_med, n_seeds=res$n_seeds,
          HomeTurf=(dnames[di]==alg), stringsAsFactors=FALSE)
      }
    }
  }

  list(rv2_mean=rv2_mean, rv2_sd=rv2_sd, pval_mat=pval_mat,
       ari_mean=ari_mean, ari_sd=ari_sd,
       nmi_mean=nmi_mean, nmi_sd=nmi_sd,
       raw=do.call(rbind, raw_rows))
}


# RUN
results <- run_benchmark()


# SUMMARY
print_matrix_3d <- function(arr, sd_arr, pval_arr, metric_name) {
  scens <- dimnames(arr)$Scenario
  dsets <- dimnames(arr)$Dataset
  algs  <- dimnames(arr)$Algorithm
  for (scen in scens) {
    cat(sprintf("\n  %s — %s\n", metric_name, scen))
    cat(sprintf("  %-12s", ""))
    for (a in algs) cat(sprintf("  %-14s", a)); cat("\n")
    cat(strrep("-", 12 + length(algs)*16), "\n")
    for (d in dsets) {
      cat(sprintf("  %-12s", d))
      for (a in algs) {
        m <- arr[d,a,scen]; s <- sd_arr[d,a,scen]; p <- pval_arr[d,a,scen]
        sig  <- if (!is.na(p) && p<0.01) "**" else if (!is.na(p) && p<0.05) "*" else ""
        home <- (d == a)
        str  <- if (is.na(m)) "NA" else
                  sprintf("%s%+.3f±%.3f%s%s",
                          if(home)">" else " ", m, s, sig, if(home)"<" else " ")
        cat(sprintf("  %-14s", str))
      }; cat("\n")
    }
  }
}


cat(" \n RV2 RESULTS (> < home-turf diagonal)\n")
print_matrix_3d(results$rv2_mean, results$rv2_sd, results$pval_mat, "RV2")

cat(" \n ARI RESULTS\n")
print_matrix_3d(results$ari_mean, results$ari_sd, results$pval_mat, "ARI")

cat(" \n NMI RESULTS\n")
print_matrix_3d(results$nmi_mean, results$nmi_sd, results$pval_mat, "NMI")


# VISUALISATIONS
raw <- results$raw |>
  mutate(
    Scenario  = factor(Scenario, levels=names(SCENARIOS)),
    Dataset   = factor(Dataset,  levels=c("JIVE","MOFA","DIABLO","JointNMF","iCluster")),
    Algorithm = factor(Algorithm,levels=c("JIVE","MOFA","DIABLO","JointNMF","iCluster")),
    HomeTurf  = (as.character(Dataset) == as.character(Algorithm)),
    RV2_label = sprintf("%.2f%s", RV2_mean,
                        ifelse(!is.na(pval) & pval<0.01,"**",
                               ifelse(!is.na(pval) & pval<0.05,"*",""))),
    RV2_label = ifelse(HomeTurf, paste0("[",RV2_label,"]"), RV2_label),
    ARI_label = sprintf("%.2f\n±%.2f", ARI_mean, ARI_sd),
    ARI_label = ifelse(HomeTurf, paste0("[",ARI_label,"]"), ARI_label),
    NMI_label = sprintf("%.2f\n±%.2f", NMI_mean, NMI_sd),
    NMI_label = ifelse(HomeTurf, paste0("[",NMI_label,"]"), NMI_label)
  )

border_lw <- ifelse(raw$HomeTurf, 1.6, 0.4)

# Plot 1: RV2 heatmap
p_rv2 <- ggplot(raw, aes(x=Algorithm, y=Dataset, fill=RV2_mean)) +
  geom_tile(aes(colour=HomeTurf), linewidth=border_lw) +
  scale_colour_manual(values=c("TRUE"="black","FALSE"="white"), guide="none") +
  geom_text(aes(label=RV2_label, fontface=ifelse(HomeTurf,"bold","plain")),
            size=2.8) +
  scale_fill_gradient2(low="#d73027", mid="#ffffbf", high="#1a9850",
                       midpoint=0.5, limits=c(-0.1,1), na.value="grey80",
                       name="RV2") +
  facet_wrap(~Scenario, ncol=3) +
  labs(title="Unified Benchmark (RV2 Coefficient)",
       subtitle=paste0("mean ± SD | [val] = home-turf | ** p<0.01 | * p<0.05 | ",
                       N_SEEDS, " seeds (iCluster: ", N_SEEDS_ICLUSTER, ")"),
       x="Algorithm", y="Dataset World") +
  theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold",size=12), strip.text=element_text(face="bold"),
        panel.grid=element_blank(), axis.text.x=element_text(angle=30,hjust=1))

# Plot 2: ARI heatmap
p_ari <- ggplot(raw, aes(x=Algorithm, y=Dataset, fill=ARI_mean)) +
  geom_tile(aes(colour=HomeTurf), linewidth=border_lw) +
  scale_colour_manual(values=c("TRUE"="black","FALSE"="white"), guide="none") +
  geom_text(aes(label=ARI_label, fontface=ifelse(HomeTurf,"bold","plain")),
            size=2.6, lineheight=0.85) +
  scale_fill_gradient2(low="#d73027", mid="#ffffbf", high="#1a9850",
                       midpoint=0.4, limits=c(-0.15,1), na.value="grey80",
                       name="ARI") +
  facet_wrap(~Scenario, ncol=3) +
  labs(title="Unified Benchmark (Adjusted Rand Index)",
       subtitle="mean ± SD | [val] = home-turf | ARI=1 perfect, ARI=0 random",
       x="Algorithm", y="Dataset World") +
  theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold",size=12), strip.text=element_text(face="bold"),
        panel.grid=element_blank(), axis.text.x=element_text(angle=30,hjust=1))

# Plot 3: NMI heatmap
p_nmi <- ggplot(raw, aes(x=Algorithm, y=Dataset, fill=NMI_mean)) +
  geom_tile(aes(colour=HomeTurf), linewidth=border_lw) +
  scale_colour_manual(values=c("TRUE"="black","FALSE"="white"), guide="none") +
  geom_text(aes(label=NMI_label, fontface=ifelse(HomeTurf,"bold","plain")),
            size=2.6, lineheight=0.85) +
  scale_fill_gradient2(low="#d73027", mid="#ffffbf", high="#1a9850",
                       midpoint=0.4, limits=c(0,1), na.value="grey80",
                       name="NMI") +
  facet_wrap(~Scenario, ncol=3) +
  labs(title="Unified Benchmark (Normalised Mutual Information)",
       subtitle="mean ± SD | [val] = home-turf | NMI=1 perfect, NMI=0 independent",
       x="Algorithm", y="Dataset World") +
  theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold",size=12), strip.text=element_text(face="bold"),
        panel.grid=element_blank(), axis.text.x=element_text(angle=30,hjust=1))

# Plot 4: Home-turf advantage
adv_df <- raw |>
  group_by(Scenario, Dataset) |>
  summarise(
    home_RV2 = RV2_mean[HomeTurf],
    best_RV2 = max(RV2_mean[!HomeTurf], na.rm=TRUE),
    home_ARI = ARI_mean[HomeTurf],
    best_ARI = max(ARI_mean[!HomeTurf], na.rm=TRUE),
    home_NMI = NMI_mean[HomeTurf],
    best_NMI = max(NMI_mean[!HomeTurf], na.rm=TRUE),
    .groups="drop"
  ) |>
  mutate(adv_RV2=home_RV2-best_RV2, adv_ARI=home_ARI-best_ARI,
         adv_NMI=home_NMI-best_NMI) |>
  pivot_longer(cols=starts_with("adv_"), names_to="Metric",
               names_prefix="adv_", values_to="Advantage")

p_adv <- ggplot(adv_df, aes(x=Dataset, y=Advantage, fill=Scenario)) +
  geom_col(position=position_dodge(0.75), width=0.68) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey30", linewidth=0.8) +
  scale_fill_manual(values=c("#4393c3","#f4a582","#d6604d"), name="Scenario") +
  facet_wrap(~Metric, ncol=3) +
  labs(title="Home-turf Advantage: Diagonal minus Best Off-diagonal (per metric)",
       subtitle="Positive = home-turf algorithm leads | Negative = another method wins",
       x="Dataset World", y="Advantage (home − best other)") +
  theme_bw(base_size=11) +
  theme(plot.title=element_text(face="bold"),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.text=element_text(face="bold"))

# Plot 5: Per-seed ARI boxplots (shows method stability)
p_box <- ggplot(raw, aes(x=Algorithm, y=ARI_mean, fill=Algorithm)) +
  geom_col(width=0.65) +
  geom_errorbar(aes(ymin=ARI_mean-ARI_sd, ymax=ARI_mean+ARI_sd),
                width=0.3, linewidth=0.6) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey40") +
  scale_fill_manual(values=c("#66c2a5","#fc8d62","#8da0cb","#e78ac3","#a6d854"),
                    guide="none") +
  facet_grid(Dataset ~ Scenario) +
  labs(title="ARI Mean ± SD per Cell",
       subtitle="Error bars = ±1 SD across seeds",
       x="Algorithm", y="ARI") +
  theme_bw(base_size=9) +
  theme(plot.title=element_text(face="bold"),
        axis.text.x=element_text(angle=35,hjust=1),
        strip.text.y=element_text(size=7))

# Save plots
plot_files <- list(
  list(file="benchmark_final_rv2_heatmap.png",    plot=p_rv2,  w=16, h=6),
  list(file="benchmark_final_ari_heatmap.png",    plot=p_ari,  w=16, h=6),
  list(file="benchmark_final_nmi_heatmap.png",    plot=p_nmi,  w=16, h=6),
  list(file="benchmark_final_home_advantage.png", plot=p_adv,  w=14, h=5),
  list(file="benchmark_final_stability.png",      plot=p_box,  w=14, h=12)
)
for (pf in plot_files)
  ggsave(pf$file, pf$plot, width=pf$w, height=pf$h, dpi=180)
cat("\nPlots saved:\n")
for (pf in plot_files) cat("  ", pf$file, "\n")


# EXPORT (CSV + Excel workbook)

make_wide <- function(col_mean, col_sd) {
  results$raw |>
    mutate(val = sprintf("%.3f ± %.3f", .data[[col_mean]], .data[[col_sd]])) |>
    select(Scenario, Dataset, Algorithm, val) |>
    pivot_wider(names_from=Algorithm, values_from=val)
}

rv2_wide <- make_wide("RV2_mean","RV2_sd")
ari_wide <- make_wide("ARI_mean","ARI_sd")
nmi_wide <- make_wide("NMI_mean","NMI_sd")

write.csv(results$raw, "benchmark_final_full_results.csv", row.names=FALSE)
write.csv(rv2_wide,    "benchmark_final_rv2_summary.csv",  row.names=FALSE)
write.csv(ari_wide,    "benchmark_final_ari_summary.csv",  row.names=FALSE)
write.csv(nmi_wide,    "benchmark_final_nmi_summary.csv",  row.names=FALSE)

wb <- createWorkbook()
sheets <- list(
  list(name="RV2 Summary",   data=rv2_wide),
  list(name="ARI Summary",   data=ari_wide),
  list(name="NMI Summary",   data=nmi_wide),
  list(name="Full Results",  data=results$raw)
)
for (s in sheets) {
  addWorksheet(wb, s$name)
  writeData(wb, s$name, s$data)
  setColWidths(wb, s$name, cols=seq_len(ncol(s$data)), widths="auto")
}
for (pf in plot_files) {
  sheet_name <- gsub("benchmark_final_|\\.png","", pf$file)
  sheet_name <- gsub("_"," ", sheet_name)
  addWorksheet(wb, sheet_name)
  if (file.exists(pf$file))
    insertImage(wb, sheet_name, pf$file,
                startRow=2, startCol=2,
                width=min(pf$w, 14), height=min(pf$h, 10), units="in")
}
saveWorkbook(wb, "Master_Final_Benchmark.xlsx", overwrite=TRUE)
cat("  benchmark_final_full_results.csv\n  benchmark_final_rv2_summary.csv\n")
cat("  benchmark_final_ari_summary.csv\n  benchmark_final_nmi_summary.csv\n")
cat("  Final_Benchmark.xlsx\n")


# SESSION INFO
cat("\nSession info \n")
sessionInfo()
