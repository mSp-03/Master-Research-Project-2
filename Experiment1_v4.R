# CONFIGURATION 
N_SEEDS     <- 10      # Number of random seeds per cell
N_PERM      <- 99      # Permutations for null p-value (99 → min p = 0.01)
USE_COPULA  <- FALSE   # Set TRUE to add within-view correlation structure
USE_MOFA2   <- FALSE   # Set TRUE if MOFA2 + mofapy2 are installed

# PACKAGES
# Install once (uncomment):
# if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# BiocManager::install(c("mixOmics", "iClusterPlus"))
# install.packages(c("r.jive", "MatrixCorrelation", "mclust",
#                    "ggplot2", "reshape2", "dplyr"))
# For R4 (full MOFA2):
#   BiocManager::install("MOFA2")
#   reticulate::py_install("mofapy2", pip=TRUE)

suppressPackageStartupMessages({
  library(r.jive)
  library(mixOmics)
  library(iClusterPlus)
  library(MatrixCorrelation)   # RV2()
  library(mclust)              # adjustedRandIndex()
  library(ggplot2)
  library(reshape2)
  library(dplyr)
})

# Optional MOFA2
if (USE_MOFA2) {
  if (requireNamespace("MOFA2", quietly=TRUE)) {
    library(MOFA2)
    cat("MOFA2 package loaded: full model will be used.\n")
  } else {
    USE_MOFA2 <- FALSE
    warning("[MOFA2 not found: falling back to run_mofa_approx().\n")
  }
}


cat(" Multi-Omics Benchmark v3\n")
cat(sprintf(" Seeds: %d | Permutations: %d\n", N_SEEDS, N_PERM))
cat(sprintf(" Copula noise: %s | Full MOFA2: %s\n",
            USE_COPULA, USE_MOFA2))



# RV2 (bias-corrected)
# The classic RV inflates toward 1 when p >> n.
# RV2() from MatrixCorrelation corrects for this.
rv2_coef <- function(A, B) {
  tryCatch(
    as.numeric(MatrixCorrelation::RV2(A, B)),
    error = function(e) {
      # Fallback to classic RV if RV2 fails 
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
# Shuffle rows of Z_gt to build null distribution.
perm_pval <- function(Z_hat, Z_gt, n_perm = N_PERM) {
  obs <- rv2_coef(Z_hat, Z_gt)
  null_dist <- replicate(n_perm, rv2_coef(Z_hat, Z_gt[sample(nrow(Z_gt)), , drop=FALSE]))
  mean(null_dist >= obs)  # proportion of nulls as extreme as observed
}

# Gaussian copula noise
# Adds block-Toeplitz correlation to noise matrix.
# rho = within-block correlation; block_size = genes per co-expression block.
make_correlated_noise <- function(N, p, sd = 1, rho = 0.3, block_size = 20) {
  n_blocks   <- ceiling(p / block_size)
  # Build block-diagonal covariance matrix
  block      <- rho * matrix(1, block_size, block_size)
  diag(block) <- 1
  Sigma_list  <- rep(list(block), n_blocks)
  # Full (p × p) block-diagonal Sigma
  Sigma_full  <- matrix(0, n_blocks * block_size, n_blocks * block_size)
  for (b in seq_len(n_blocks)) {
    idx <- ((b-1)*block_size + 1):(b*block_size)
    Sigma_full[idx, idx] <- block
  }
  Sigma_full <- Sigma_full[1:p, 1:p]
  # Cholesky-based multivariate normal draw (N samples × p features)
  L  <- chol(Sigma_full + diag(1e-6, p))
  E  <- matrix(rnorm(N * p), N, p) %*% L * sd
  E
}

# Standard independent noise (used when USE_COPULA = FALSE)
make_noise <- function(N, p, sd = 1, use_copula = USE_COPULA,
                       rho = 0.3, block_size = 20) {
  if (use_copula)
    make_correlated_noise(N, p, sd, rho, block_size)
  else
    matrix(rnorm(N * p, sd = sd), N, p)
}

# MOFA variational Bayes approximation 
# Used when USE_MOFA2 = FALSE. Pure-R VB factor analysis with ARD priors.
# Y^m = Z W^m^T + E^m; W^m ~ ARD-Normal.
run_mofa_approx <- function(Y_list, n_factors = 3, max_iter = 200, tol = 1e-4) {
  M  <- length(Y_list); N <- nrow(Y_list[[1]]); Ds <- sapply(Y_list, ncol); K <- n_factors
  Y_list <- lapply(Y_list, function(Y) scale(Y, center=TRUE, scale=FALSE))
  Z    <- matrix(rnorm(N*K), N, K)
  W    <- lapply(seq_len(M), function(m) matrix(rnorm(Ds[m]*K, 0, 0.1), Ds[m], K))
  tau  <- rep(1, M)
  alpha <- lapply(seq_len(M), function(m) rep(1, K))
  elbo_prev <- -Inf
  for (iter in seq_len(max_iter)) {
    Lambda_Z <- diag(K); Eta_Z <- matrix(0, N, K)
    for (m in seq_len(M)) {
      Lambda_Z <- Lambda_Z + tau[m] * (t(W[[m]]) %*% W[[m]])
      Eta_Z    <- Eta_Z + tau[m] * (Y_list[[m]] %*% W[[m]])
    }
    SigZ <- solve(Lambda_Z); Z <- Eta_Z %*% SigZ
    ZtZ  <- t(Z) %*% Z
    for (m in seq_len(M)) {
      SigW_m <- solve(tau[m] * ZtZ + diag(alpha[[m]]))
      W[[m]] <- tau[m] * (t(Y_list[[m]]) %*% Z) %*% SigW_m
    }
    for (m in seq_len(M)) for (k in seq_len(K))
      alpha[[m]][k] <- Ds[m] / (sum(W[[m]][,k]^2) + 1e-8)
    for (m in seq_len(M)) {
      Resid  <- Y_list[[m]] - Z %*% t(W[[m]])
      tau[m] <- (N * Ds[m]) / (sum(Resid^2) + 1e-8)
    }
    elbo <- -sum(sapply(seq_len(M), function(m) sum((Y_list[[m]] - Z %*% t(W[[m]]))^2)))
    if (abs(elbo - elbo_prev) < tol) break
    elbo_prev <- elbo
  }
  list(Z=Z, W=W, tau=tau, alpha=alpha, n_iter=iter)
}

# Full MOFA2 wrapper
# Used when USE_MOFA2 = TRUE.  Wraps the MOFA2 API to return Z in the
# same format as run_mofa_approx().
run_mofa2_full <- function(Y_list, n_factors = 3) {
  views <- setNames(lapply(Y_list, t), paste0("view", seq_along(Y_list)))
  mo    <- MOFA2::create_mofa(views)
  data_opts <- MOFA2::get_default_data_options(mo)
  model_opts <- MOFA2::get_default_model_options(mo)
  model_opts$num_factors <- n_factors
  train_opts <- MOFA2::get_default_training_options(mo)
  train_opts$verbose <- FALSE
  mo <- MOFA2::prepare_mofa(mo, data_options=data_opts,
                            model_options=model_opts,
                            training_options=train_opts)
  mo <- MOFA2::run_mofa(mo, use_basilisk=TRUE)
  Z  <- MOFA2::get_factors(mo)[[1]]   # samples × factors
  list(Z=Z)
}

# Joint NMF (multiplicative update, shared H)
run_jnmf_pure <- function(X_list, J = 2, max_iter = 150, eps = 1e-9) {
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
  list(W=H, H_loadings=W_list)
}

# Orthonormal loading matrix 
make_loadings <- function(p, k) { qr.Q(qr(matrix(rnorm(p*k), p, k))) }


# SIMULATION FUNCTIONS 

# Dataset 1: JIVE home turf
# Easy:  exact orthogonality, balanced noise (original design).
# Hard:  joint and individual subspaces are 15° mis-aligned (not exactly
#        orthogonal), noise_sd raised to 1.8, individual signal strengthened.
#        JIVE's orthogonality assumption is only approximate -> this tests
#        whether JIVE's advantage persists under mild violation.
simulate_jive_data <- function(N=80, p1=200, p2=150,
                               n_joint=2, n_indiv=1,
                               noise_sd=1.0, hard=FALSE) {
  Z_joint <- matrix(rnorm(N * n_joint), N, n_joint)
  
  if (hard) {
    # Partial orthogonality violation: rotate individual scores 15° away
    # from the orthogonal complement, so they have a small projection onto
    # the joint subspace (angle ~ 15 degrees → cos(15°) ≈ 0.97 alignment).
    noise_sd  <- 1.8   # weaker SNR
    theta     <- pi / 12  # 15 degrees
    Z_orth    <- qr.Q(qr(Z_joint), complete=TRUE)[, (n_joint+1):(n_joint+n_indiv), drop=FALSE]
    Z_joint_n <- Z_joint[, 1, drop=FALSE] / sqrt(rowSums(Z_joint^2) + 1e-8)
    Z_indiv1  <- (cos(theta) * Z_orth + sin(theta) * Z_joint_n) * matrix(rnorm(N*n_indiv, sd=3), N, n_indiv)
    Z_indiv2  <- (cos(theta) * Z_orth + sin(theta) * Z_joint_n) * matrix(rnorm(N*n_indiv, sd=3), N, n_indiv)
  } else {
    Z_orth   <- qr.Q(qr(Z_joint), complete=TRUE)[, (n_joint+1):(n_joint+n_indiv), drop=FALSE]
    Z_indiv1 <- Z_orth * matrix(rnorm(N*n_indiv, sd=2), N, n_indiv)
    Z_indiv2 <- Z_orth * matrix(rnorm(N*n_indiv, sd=2), N, n_indiv)
  }
  
  W_j1 <- make_loadings(p1, n_joint)*3; W_j2 <- make_loadings(p2, n_joint)*3
  W_i1 <- make_loadings(p1, n_indiv)*2; W_i2 <- make_loadings(p2, n_indiv)*2
  
  X1 <- Z_joint %*% t(W_j1) + Z_indiv1 %*% t(W_i1) + make_noise(N, p1, noise_sd)
  X2 <- Z_joint %*% t(W_j2) + Z_indiv2 %*% t(W_i2) + make_noise(N, p2, noise_sd)
  
  list(X=list(X1, X2), Z_joint=Z_joint, Z_indiv=list(Z_indiv1, Z_indiv2),
       variant=ifelse(hard,"hard","easy"),
       truth="JIVE: orthogonal (easy) or ~15° mis-aligned (hard) joint+individual structure")
}

# Dataset 2: MOFA home turf
# Easy:  sparse weights, heterogeneous noise, view-specific factors.
# Hard:  noise_sds raised to (1.0, 3.0, 6.0), only 5% active features,
#        one of the "view-specific" factors leaks slightly into the other views
#        (partial violation of the strict view-specificity assumption).
simulate_mofa_data <- function(N=80, p1=300, p2=200, p3=100,
                               n_shared=2, n_specific=1,
                               noise_sds=c(0.5, 1.5, 3.0), hard=FALSE) {
  if (hard) noise_sds <- c(1.0, 3.0, 6.0)
  frac <- if (hard) 0.05 else 0.10
  
  Z_sh <- matrix(rnorm(N*n_shared), N, n_shared)
  Z_sp <- lapply(seq_len(3), function(i) matrix(rnorm(N*n_specific), N, n_specific))
  
  sparse_load <- function(p, k) {
    W <- matrix(0, p, k); na <- round(p*frac)
    for (j in seq_len(k)) { idx <- sample(p, na); W[idx,j] <- rnorm(na, sd=2) }; W
  }
  Ws <- lapply(c(p1,p2,p3), sparse_load, k=n_shared)
  Wv <- lapply(c(p1,p2,p3), sparse_load, k=n_specific)
  ps <- c(p1,p2,p3)
  
  X <- lapply(seq_len(3), function(m) {
    signal <- Z_sh %*% t(Ws[[m]]) + Z_sp[[m]] %*% t(Wv[[m]])
    if (hard && m == 1) {
      # Leak 20% of view-2 specific factor into view 1 —> partial violation
      # of the strict view-specificity assumed by MOFA's ARD prior.
      signal <- signal + 0.2 * Z_sp[[2]] %*% t(Wv[[1]])
    }
    signal + make_noise(N, ps[m], noise_sds[m])
  })
  
  list(X=X, Z_shared=Z_sh, Z_specific=Z_sp,
       variant=ifelse(hard,"hard","easy"),
       truth="MOFA: sparse view-specific factors, heterogeneous noise per view")
}

# Dataset 3: DIABLO home turf 
# Easy:  strong well-separated classes, low within-class variance.
# Hard:  class separation halved (signal_sd=1.5), within-class sd raised to
#        1.2, 20% of features in each view are class-irrelevant pure noise
#        blocks —> harder discrimination task.
simulate_diablo_data <- function(N=90, p1=200, p2=150, n_classes=3,
                                 signal_sd=3.0, noise_sd=1.0, hard=FALSE) {
  stopifnot(N %% n_classes == 0)
  npc <- N / n_classes
  if (hard) { signal_sd <- 1.5; noise_sd <- 1.5 }
  
  Y       <- factor(rep(paste0("class", seq_len(n_classes)), each=npc))
  Z_means <- matrix(rnorm(n_classes*2, sd=signal_sd), n_classes, 2)
  Z       <- do.call(rbind, lapply(seq_len(n_classes), function(k)
    matrix(rep(Z_means[k,], npc), nrow=npc, byrow=TRUE) +
      matrix(rnorm(npc*2, sd=if(hard) 1.2 else 0.5), npc, 2)))
  
  W1 <- make_loadings(p1, 2)*2; W2 <- make_loadings(p2, 2)*2
  X1 <- Z %*% t(W1) + make_noise(N, p1, noise_sd)
  X2 <- Z %*% t(W2) + make_noise(N, p2, noise_sd)
  
  if (hard) {
    # Replace 20% of features with pure noise 
    p1_noise <- round(p1 * 0.2)
    p2_noise <- round(p2 * 0.2)
    X1[, seq_len(p1_noise)] <- make_noise(N, p1_noise, noise_sd * 2)
    X2[, seq_len(p2_noise)] <- make_noise(N, p2_noise, noise_sd * 2)
  }
  
  list(X=list(X1, X2), Y=Y, Z_true=Z,
       variant=ifelse(hard,"hard","easy"),
       truth="DIABLO: supervised class structure, well-separated (easy) or overlapping (hard)")
}

# Dataset 4: JointNMF home turf
# Easy:  Gamma scores, sparse non-negative loadings, Poisson noise.
# Hard:  Poisson noise lambda raised to 2.0 (noisier counts), loadings are
#        denser (50% non-zero), and 15% of samples have a "batch effect" added
#        as an additive non-negative offset. This partially violates the shared-H
#        assumption for those samples.
simulate_jointnmf_data <- function(N=80, p1=150, p2=100, K=3,
                                   noise_lam=0.5, hard=FALSE) {
  if (hard) noise_lam <- 2.0
  sparsity <- if (hard) 0.5 else 0.3
  
  H  <- matrix(rgamma(N*K, shape=2, rate=1), N, K)
  W1 <- matrix(rgamma(p1*K,1,1) * rbinom(p1*K, 1, sparsity), p1, K)
  W2 <- matrix(rgamma(p2*K,1,1) * rbinom(p2*K, 1, sparsity), p2, K)
  
  X1 <- H %*% t(W1) + matrix(rpois(N*p1, noise_lam), N, p1)
  X2 <- H %*% t(W2) + matrix(rpois(N*p2, noise_lam), N, p2)
  
  if (hard) {
    # 15% of samples get a positive offset in view 1 only
    # this breaks the shared-H assumption for those samples.
    batch_idx <- sample(N, round(N*0.15))
    X1[batch_idx, ] <- X1[batch_idx, ] + matrix(rpois(length(batch_idx)*p1, 3), length(batch_idx), p1)
  }
  
  list(X=list(pmax(X1,0), pmax(X2,0)), H_true=H, W=list(W1,W2),
       variant=ifelse(hard,"hard","easy"),
       truth="JointNMF: non-negative Gamma-Poisson data with shared parts-based factors")
}

# Dataset 5: iCluster home turf
# Easy:  four tight Gaussian clusters, sparse informative features.
# Hard:  clusters are more overlapping (within_sd=1.2), 60% of features are
#        pure noise (non-informative), and two clusters are merged so only
#        30 informative features distinguish them —> harder for lasso selection.
simulate_icluster_data <- function(N=80, p1=200, p2=150, K_clust=4,
                                   between_sd=3.0, within_sd=0.5,
                                   noise_sd=1.0, hard=FALSE) {
  stopifnot(N %% K_clust == 0)
  npc <- N / K_clust
  if (hard) { within_sd <- 1.2; noise_sd <- 1.5 }
  
  centroids <- matrix(c(3,3,-3,3,3,-3,-3,-3)[seq_len(2*K_clust)], K_clust, 2) * between_sd/3
  if (hard) centroids <- centroids * 0.6  
  
  Z <- do.call(rbind, lapply(seq_len(K_clust), function(k)
    matrix(rep(centroids[k,], npc), nrow=npc, byrow=TRUE) +
      matrix(rnorm(npc*2, sd=within_sd), npc, 2)))
  true_clusters <- rep(seq_len(K_clust), each=npc)
  
  n_inf1 <- if(hard) 20 else 40
  n_inf2 <- if(hard) 15 else 30
  W1 <- matrix(0, p1, 2); W2 <- matrix(0, p2, 2)
  W1[sample(p1, n_inf1), ] <- rnorm(n_inf1*2, sd=1.5)
  W2[sample(p2, n_inf2), ] <- rnorm(n_inf2*2, sd=1.5)
  
  X1 <- Z %*% t(W1) + make_noise(N, p1, noise_sd)
  X2 <- Z %*% t(W2) + make_noise(N, p2, noise_sd)
  
  list(X=list(X1, X2), Z_true=Z, true_clusters=true_clusters,
       variant=ifelse(hard,"hard","easy"),
       truth="iCluster: Gaussian clusters (easy: tight+sparse; hard: overlapping+noisy)")
}


# CORE EVALUATION

# Fit one algorithm and return its Z_hat
fit_algorithm <- function(alg, X_list, rJ, Y_factor=NULL) {
  
  if (alg == "JIVE") {
    X_t <- lapply(X_list, t)
    fit <- tryCatch(
      jive(X_t, rankJ=rJ, rankA=rep(1, length(X_list)),
           method="given", conv="default", maxiter=80, showProgress=FALSE),
      error=function(e) NULL)
    if (is.null(fit)) return(NULL)
    jive_stacked <- do.call(rbind, fit$joint)
    return(svd(jive_stacked)$v[, seq_len(rJ), drop=FALSE])
  }
  
  if (alg == "MOFA") {
    fit <- if (USE_MOFA2) run_mofa2_full(X_list, n_factors=rJ)
    else          run_mofa_approx(X_list, n_factors=rJ)
    Z   <- fit$Z
    return(Z[, seq_len(min(rJ, ncol(Z))), drop=FALSE])
  }
  
  if (alg == "DIABLO") {
    X_d   <- setNames(X_list, paste0("view", seq_along(X_list)))
    Y_d   <- if (!is.null(Y_factor)) Y_factor else
      factor(sample(seq_len(3), nrow(X_list[[1]]), replace=TRUE))
    fit   <- block.plsda(X_d, Y_d, ncomp=2, design="full")
    scores <- simplify2array(fit$variates[-length(fit$variates)])
    return(apply(scores, c(1,2), mean))
  }
  
  if (alg == "JointNMF") {
    X_pos <- lapply(X_list, function(m) if (min(m) < 0) m - min(m) else m)
    fit   <- run_jnmf_pure(X_pos, J=rJ)
    return(fit$W[, seq_len(min(rJ, ncol(fit$W))), drop=FALSE])
  }
  
  if (alg == "iCluster") {
    fit <- tryCatch({
      if (length(X_list) == 2)
        iClusterPlus(dt1=X_list[[1]], dt2=X_list[[2]],
                     type=c("gaussian","gaussian"),
                     K=rJ, lambda=rep(0.03, 2),
                     n.burnin=100, n.draw=200, maxiter=20)
      else if (length(X_list) == 3)
        iClusterPlus(dt1=X_list[[1]], dt2=X_list[[2]], dt3=X_list[[3]],
                     type=rep("gaussian", 3),
                     K=rJ, lambda=rep(0.03, 3),
                     n.burnin=100, n.draw=200, maxiter=20)
      else NULL
    }, error=function(e) NULL)
    if (is.null(fit) || is.null(fit$meanZ)) return(NULL)
    return(fit$meanZ)
  }
  NULL
}

# Single-seed evaluation returning RV2, permutation p-value, and ARI
evaluate_one_seed <- function(X_list, Z_gt, dataset_name, alg, Y_factor=NULL,
                              true_clusters=NULL) {
  rJ     <- ncol(Z_gt)
  Z_hat  <- fit_algorithm(alg, X_list, rJ, Y_factor)
  
  if (is.null(Z_hat)) return(list(rv2=NA, pval=NA, ari=NA))
  
  # RV2
  rv2_val <- rv2_coef(Z_hat, Z_gt)
  
  # Permutation p-value
  null_rv2 <- replicate(N_PERM,
                        rv2_coef(Z_hat, Z_gt[sample(nrow(Z_gt)), , drop=FALSE]))
  pval <- mean(null_rv2 >= rv2_val)
  
  # ARI — only for iCluster (or whenever true_clusters available)
  ari_val <- NA
  if (!is.null(true_clusters) && alg == "iCluster") {
    # Get cluster assignments from iCluster+
    fit_ic <- tryCatch({
      if (length(X_list) == 2)
        iClusterPlus(dt1=X_list[[1]], dt2=X_list[[2]],
                     type=c("gaussian","gaussian"),
                     K=rJ, lambda=rep(0.03, 2),
                     n.burnin=100, n.draw=200, maxiter=20)
      else NULL
    }, error=function(e) NULL)
    if (!is.null(fit_ic) && !is.null(fit_ic$clusters))
      ari_val <- mclust::adjustedRandIndex(fit_ic$clusters, true_clusters)
  }
  
  list(rv2=rv2_val, pval=pval, ari=ari_val)
}

# Multi-seed wrapper 
evaluate_multi_seed <- function(X_list, Z_gt, dataset_name, alg,
                                Y_factor=NULL, true_clusters=NULL,
                                n_seeds=N_SEEDS, base_seed=2024) {
  results <- lapply(seq_len(n_seeds), function(s) {
    set.seed(base_seed + s)
    evaluate_one_seed(X_list, Z_gt, dataset_name, alg, Y_factor, true_clusters)
  })
  rv2_vals <- sapply(results, function(r) r$rv2)
  pval_vals <- sapply(results, function(r) r$pval)
  ari_vals  <- sapply(results, function(r) r$ari)
  
  list(
    rv2_mean  = mean(rv2_vals, na.rm=TRUE),
    rv2_sd    = sd(rv2_vals,   na.rm=TRUE),
    pval_med  = median(pval_vals, na.rm=TRUE),   # median p across seeds
    ari_mean  = mean(ari_vals,  na.rm=TRUE),
    ari_sd    = sd(ari_vals,    na.rm=TRUE),
    rv2_all   = rv2_vals
  )
}


# EXPERIMENT RUNNER

run_benchmark <- function(variant = "easy") {
  hard <- (variant == "hard")
  cat(sprintf(" Running benchmark: %s variant\n", toupper(variant)))
  
  # Simulate with fixed seed for reproducible dataset generation
  set.seed(2024)
  d_jive   <- simulate_jive_data(hard=hard)
  d_mofa   <- simulate_mofa_data(hard=hard)
  d_diablo <- simulate_diablo_data(hard=hard)
  d_nmf    <- simulate_jointnmf_data(hard=hard)
  d_iclust <- simulate_icluster_data(hard=hard)
  
  datasets   <- c("JIVE","MOFA","DIABLO","JointNMF","iCluster")
  algorithms <- c("JIVE","MOFA","DIABLO","JointNMF","iCluster")
  
  # Storage: mean RV2, SD, median p-value
  rv2_mean  <- matrix(NA, 5, 5, dimnames=list(Dataset=datasets, Algorithm=algorithms))
  rv2_sd    <- matrix(NA, 5, 5, dimnames=list(Dataset=datasets, Algorithm=algorithms))
  pval_mat  <- matrix(NA, 5, 5, dimnames=list(Dataset=datasets, Algorithm=algorithms))
  ari_mean  <- rep(NA, 5); names(ari_mean) <- datasets   # ARI only for iCluster col
  
  # Dataset list: X, Z_gt, name, Y_factor, true_clusters
  dataset_list <- list(
    list(X=d_jive$X,   Z=d_jive$Z_joint,  name="JIVE",     Y=NULL,         cl=NULL),
    list(X=d_mofa$X,   Z=d_mofa$Z_shared, name="MOFA",     Y=NULL,         cl=NULL),
    list(X=d_diablo$X, Z=d_diablo$Z_true, name="DIABLO",   Y=d_diablo$Y,   cl=NULL),
    list(X=d_nmf$X,    Z=d_nmf$H_true,    name="JointNMF", Y=NULL,         cl=NULL),
    list(X=d_iclust$X, Z=d_iclust$Z_true, name="iCluster", Y=NULL,         cl=d_iclust$true_clusters)
  )
  
  for (di in seq_along(dataset_list)) {
    dd <- dataset_list[[di]]
    cat(sprintf("\n  Dataset: %-12s | K=%d\n", dd$name, ncol(dd$Z)))
    
    for (ai in seq_along(algorithms)) {
      alg <- algorithms[ai]
      cat(sprintf("    %-10s ", alg))
      
      res <- evaluate_multi_seed(
        X_list       = dd$X,
        Z_gt         = dd$Z,
        dataset_name = dd$name,
        alg          = alg,
        Y_factor     = dd$Y,
        true_clusters = dd$cl
      )
      
      rv2_mean[di, ai] <- res$rv2_mean
      rv2_sd  [di, ai] <- res$rv2_sd
      pval_mat[di, ai] <- res$pval_med
      
      # ARI (only iCluster algorithm on iCluster dataset)
      if (alg == "iCluster" && !is.na(res$ari_mean))
        ari_mean[di] <- res$ari_mean
      
      sig <- ifelse(res$pval_med < 0.01, "**",
                    ifelse(res$pval_med < 0.05, "*", "ns"))
      cat(sprintf("RV2=%.3f ± %.3f  p=%s\n",
                  res$rv2_mean, res$rv2_sd, sig))
    }
  }
  
  list(rv2_mean=rv2_mean, rv2_sd=rv2_sd, pval_mat=pval_mat,
       ari_mean=ari_mean, variant=variant)
}


# RUN BOTH VARIANTS
results_easy <- run_benchmark("easy")
results_hard <- run_benchmark("hard")


# DISPLAY RESULTS
print_matrix <- function(res, label) {
  cat(sprintf("\n╔══════════════════════════════════════════════════════════════╗\n"))
  cat(sprintf("║  RV2 Coefficient Matrix — %s variant                       \n", toupper(label)))
  cat(sprintf("║  Format: mean ± SD  (** p<0.01, * p<0.05, ns not sig.)     \n"))
  cat(sprintf("║  Bold diagonal = home-turf                                 \n"))
  cat(sprintf("╚══════════════════════════════════════════════════════════════╝\n"))
  
  algs <- colnames(res$rv2_mean)
  dsets <- rownames(res$rv2_mean)
  
  # Header
  cat(sprintf("%-14s", ""))
  for (a in algs) cat(sprintf("  %-13s", a))
  cat("\n")
  cat(strrep("-", 14 + length(algs)*15), "\n")
  
  for (i in seq_along(dsets)) {
    cat(sprintf("%-14s", dsets[i]))
    for (j in seq_along(algs)) {
      m  <- res$rv2_mean[i,j]; s <- res$rv2_sd[i,j]
      p  <- res$pval_mat[i,j]
      sig <- ifelse(!is.na(p) && p < 0.01, "**",
                    ifelse(!is.na(p) && p < 0.05, "*", ""))
      home <- (dsets[i] == algs[j])
      val_str <- if (is.na(m)) "  NA          "
      else sprintf("%s%.3f±%.3f%s%s",
                   if(home) ">" else " ",
                   m, s, sig,
                   if(home) "<" else " ")
      cat(sprintf("  %-13s", val_str))
    }
    cat("\n")
  }
  
  # ARI row for iCluster
  cat(strrep("-", 14 + length(algs)*15), "\n")
  cat(sprintf("%-14s", "ARI(iClust)"))
  for (i in seq_along(dsets)) {
    v <- res$ari_mean[i]
    cat(sprintf("  %-13s", if(is.na(v)) "  -  " else sprintf("%.3f", v)))
  }
  cat("\n  (ARI reported per dataset row, for iCluster column only)\n")
}

print_matrix(results_easy, "easy")
print_matrix(results_hard, "hard")


# VISUALISATION
build_plot_df <- function(res) {
  df <- melt(res$rv2_mean, varnames=c("Dataset","Algorithm"), value.name="RV2_mean")
  sd_df <- melt(res$rv2_sd, varnames=c("Dataset","Algorithm"), value.name="RV2_sd")
  p_df  <- melt(res$pval_mat, varnames=c("Dataset","Algorithm"), value.name="pval")
  df <- df |> left_join(sd_df, by=c("Dataset","Algorithm")) |>
    left_join(p_df,  by=c("Dataset","Algorithm"))
  df$HomeTurf <- as.character(df$Dataset) == as.character(df$Algorithm)
  df$sig_label <- ifelse(df$HomeTurf, sprintf("%.2f\n(home)", round(df$RV2_mean,2)),
                         sprintf("%.2f", round(df$RV2_mean,2)))
  df$variant <- res$variant
  df
}

df_easy <- build_plot_df(results_easy)
df_hard <- build_plot_df(results_hard)
df_all  <- bind_rows(df_easy, df_hard) |>
  mutate(variant = factor(variant, levels=c("easy","hard"),
                          labels=c("Easy (weak assumption violation)",
                                   "Hard (strong assumption violation)")))

# Plot 1: side-by-side heatmaps easy vs hard
p_heatmap <- ggplot(df_all, aes(x=Algorithm, y=Dataset, fill=RV2_mean)) +
  geom_tile(color="white", linewidth=0.6) +
  geom_text(aes(label=sig_label,
                fontface=ifelse(HomeTurf,"bold","plain")), size=3.2) +
  scale_fill_gradient2(low="#d73027", mid="#ffffbf", high="#1a9850",
                       midpoint=0.5, limits=c(0,1), na.value="grey70",
                       name="RV2") +
  facet_wrap(~variant, ncol=2) +
  labs(title="Multi-Omics Benchmark v3: RV2 Coefficient (mean over seeds)",
       subtitle=paste0("N_SEEDS=", N_SEEDS, " | >value< = home-turf diagonal | ** p<0.01 | * p<0.05"),
       x="Algorithm applied", y="Simulated dataset") +
  theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold", size=13),
        strip.text=element_text(face="bold"),
        panel.grid=element_blank(),
        axis.text.x=element_text(angle=20, hjust=1))

# Plot 2: bar chart for diagonal (home-turf) vs best off-diagonal per row, both variants
diag_df <- df_all |>
  group_by(variant, Dataset) |>
  summarise(
    home_rv2  = RV2_mean[HomeTurf],
    home_sd   = RV2_sd[HomeTurf],
    best_off  = max(RV2_mean[!HomeTurf], na.rm=TRUE),
    .groups="drop"
  ) |>
  mutate(advantage = home_rv2 - best_off)

p_bar <- ggplot(diag_df, aes(x=Dataset, y=advantage, fill=variant)) +
  geom_col(position=position_dodge(0.7), width=0.6) +
  geom_hline(yintercept=0, linetype="dashed", color="grey40") +
  scale_fill_manual(values=c("#2166ac","#d6604d"), name="Variant") +
  labs(title="Home-turf Advantage: Diagonal RV2 minus Best Off-diagonal RV2",
       subtitle="Positive = home-turf algorithm wins; negative = another algorithm wins",
       x="Dataset", y="RV2 advantage (home − best other)") +
  theme_bw(base_size=11) +
  theme(plot.title=element_text(face="bold"),
        axis.text.x=element_text(angle=20, hjust=1))

# Plot 3: ARI for iCluster across both variants
ari_df <- bind_rows(
  data.frame(Dataset=names(results_easy$ari_mean),
             ARI=results_easy$ari_mean, variant="Easy"),
  data.frame(Dataset=names(results_hard$ari_mean),
             ARI=results_hard$ari_mean, variant="Hard")
) |> filter(!is.na(ARI))

if (nrow(ari_df) > 0) {
  p_ari <- ggplot(ari_df, aes(x=Dataset, y=ARI, fill=variant)) +
    geom_col(position=position_dodge(0.7), width=0.6) +
    scale_fill_manual(values=c("#2166ac","#d6604d")) +
    labs(title="iCluster: Adjusted Rand Index (ARI) per Dataset",
         subtitle="ARI=1 perfect clustering; ARI=0 random; negative = worse than chance",
         y="ARI", x="Dataset (iCluster applied)") +
    theme_bw(base_size=11) +
    theme(plot.title=element_text(face="bold"),
          axis.text.x=element_text(angle=20, hjust=1))
  ggsave("ari_icluster_v3.png", p_ari, width=7, height=5, dpi=150)
  cat("\nPlot saved: ari_icluster_v3.png\n")
}

ggsave("rv2_heatmap_v3.png",   p_heatmap, width=14, height=6, dpi=150)
ggsave("home_advantage_v3.png", p_bar,    width=8,  height=5, dpi=150)
cat("Plots saved: rv2_heatmap_v3.png, home_advantage_v3.png\n")


# SESSION INFO
cat("\nSession Info\n")
sessionInfo()

