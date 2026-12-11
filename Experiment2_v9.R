# CONFIGURATION 
N_SAMPLES        <- 120
N_FEATURES       <- c(500, 400, 200)
N_FACTORS        <- 3          # number of latent factors / classes
N_SEEDS          <- 15         # seeds for JIVE, NMF, DIABLO
N_SEEDS_ICLUSTER <- 5          # reduced budget for iCluster (MCMC cost)

RUN_NMF      <- TRUE
RUN_DIABLO   <- TRUE
RUN_JIVE     <- TRUE
RUN_ICLUSTER <- TRUE

# Three noise scenarios
SCENARIOS <- list(
  Friendly = list(
    shared_strength  = 2.0, factor_overlap   = 0.0,
    specific_strength = 0.0, noise_level      = 0.5
  ),
  Intermediate = list(
    shared_strength  = 1.0, factor_overlap   = 0.3,
    specific_strength = 0.5, noise_level      = 2.0
  ),
  Challenging = list(
    shared_strength  = 0.5, factor_overlap   = 0.4,
    specific_strength = 1.5, noise_level      = 3.0
  )
)

DATA_TYPES <- c("JIVE_data", "DIABLO_data", "JointNMF_data", "iCluster_data")


# PACKAGES
# Install once (uncomment):
# if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
# BiocManager::install(c("mixOmics", "iClusterPlus"))
# install.packages(c("r.jive", "mclust", "aricode",
#                    "ggplot2", "dplyr", "tidyr", "reshape2", "openxlsx"))

suppressPackageStartupMessages({
  library(r.jive)        # JIVE implementation
  library(mixOmics)      # DIABLO / block.pls / block.splsda
  library(iClusterPlus)  # iCluster+
  library(mclust)        # adjustedRandIndex()
  library(aricode)       # NMI()
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(reshape2)
  library(openxlsx)
})

cat("  Multi-Omics Cross-Grid Benchmark v9 (Final)\n")
cat(sprintf("  Seeds (general): %d  |  Seeds (iCluster): %d\n",
            N_SEEDS, N_SEEDS_ICLUSTER))


# DATA GENERATION 

# World 1: JIVE
# X_k = J_k + A_k + E_k,  col(J_k) ⊥ col(A_k)
# Joint component J_k is class-structured: each class has a distinct centroid
# in the shared latent space.  Individual component A_k is orthogonal to J_k.

generate_jive_data <- function(n_samples, n_features, n_factors, params, seed) {
  set.seed(seed)
  spf    <- n_samples %/% n_factors
  labels <- rep(seq_len(n_factors), each=spf)
  if (length(labels) < n_samples)
    labels <- c(labels, rep(n_factors, n_samples - length(labels)))
  
  # Class centroids in latent space, separated by shared_strength
  centroids <- matrix(rnorm(n_factors * n_factors, sd=params$shared_strength * 2),
                      n_factors, n_factors)
  
  # Joint scores: each sample drawn from its class centroid
  U_j <- do.call(rbind, lapply(seq_len(n_factors), function(k) {
    n_k <- sum(labels == k)
    matrix(rep(centroids[k, ], n_k), nrow=n_k, byrow=TRUE) +
      matrix(rnorm(n_k * n_factors, sd=0.5), n_k, n_factors)
  }))
  
  # Orthogonal complement for individual scores
  U_j_orth <- qr.Q(qr(U_j), complete=TRUE)[, (n_factors+1):min(2*n_factors, n_samples),
                                           drop=FALSE]
  
  datasets <- setNames(vector("list", length(n_features)), paste0("view", seq_along(n_features)))
  for (k in seq_along(n_features)) {
    p_k <- n_features[k]
    # Joint component
    V_k <- matrix(rnorm(p_k * n_factors), p_k, n_factors)
    J_k <- U_j %*% t(V_k) * params$shared_strength
    
    # Individual component (orthogonal to joint)
    n_ind <- ncol(U_j_orth)
    V_a   <- matrix(rnorm(p_k * n_ind), p_k, n_ind)
    A_k   <- U_j_orth %*% t(V_a) * params$specific_strength
    
    # Gaussian noise
    E_k   <- matrix(rnorm(n_samples * p_k, sd=params$noise_level), n_samples, p_k)
    X_k   <- J_k + A_k + E_k
    
    rownames(X_k) <- paste0("Sample_", seq_len(n_samples))
    colnames(X_k) <- paste0("JIVE_V", k, "_F", seq_len(p_k))
    datasets[[k]] <- X_k
  }
  list(datasets=datasets, labels=labels)
}

# World 2: DIABLO
# X_k = Z W_k^T + E_k,  Z driven by class membership Y.
# Class-specific Gaussian latent scores are projected through dense loadings.
# This matches DIABLO's assumption that supervised cross-view covariance is
# driven by the outcome variable Y.

generate_diablo_data <- function(n_samples, n_features, n_factors, params, seed) {
  set.seed(seed)
  spf    <- n_samples %/% n_factors
  labels <- rep(seq_len(n_factors), each=spf)
  if (length(labels) < n_samples)
    labels <- c(labels, rep(n_factors, n_samples - length(labels)))
  
  # Class centroids
  lat_dim  <- n_factors
  centroids <- matrix(0, n_factors, lat_dim)
  for (k in seq_len(n_factors)) {
    angle <- 2 * pi * (k-1) / n_factors
    centroids[k, 1] <- cos(angle) * params$shared_strength * 2
    centroids[k, 2] <- sin(angle) * params$shared_strength * 2
    if (lat_dim > 2)
      centroids[k, 3:lat_dim] <- rnorm(lat_dim-2, sd=params$shared_strength * 0.3)
  }
  
  # Latent scores drawn from class-specific Gaussians
  within_sd <- max(0.3, 1.0 - params$shared_strength * 0.2)
  Z <- do.call(rbind, lapply(seq_len(n_factors), function(k) {
    n_k <- sum(labels == k)
    matrix(rep(centroids[k, ], n_k), nrow=n_k, byrow=TRUE) +
      matrix(rnorm(n_k * lat_dim, sd=within_sd), n_k, lat_dim)
  }))
  
  datasets <- setNames(vector("list", length(n_features)), paste0("view", seq_along(n_features)))
  for (k in seq_along(n_features)) {
    p_k <- n_features[k]
    # Dense loadings
    W_k    <- matrix(rnorm(p_k * lat_dim, sd=1.5), p_k, lat_dim)
    signal <- Z %*% t(W_k)
    # View-specific noise
    noise  <- matrix(rnorm(n_samples * p_k, sd=params$noise_level), n_samples, p_k)
    X_k    <- signal + noise
    
    rownames(X_k) <- paste0("Sample_", seq_len(n_samples))
    colnames(X_k) <- paste0("DIABLO_V", k, "_F", seq_len(p_k))
    datasets[[k]] <- X_k
  }
  list(datasets=datasets, labels=labels)
}

# World 3: JointNMF
# X^m ≈ H W^m^T,  H ≥ 0, W^m ≥ 0
# H is block-structured: each sample group dominates one factor.
# This gives the data genuine parts-based cluster structure so that NMF
# (and k-means on H) recovers the correct labels.

generate_nmf_data <- function(n_samples, n_features, n_factors, params, seed) {
  set.seed(seed)
  spf    <- n_samples %/% n_factors
  labels <- rep(seq_len(n_factors), each=spf)
  if (length(labels) < n_samples)
    labels <- c(labels, rep(n_factors, n_samples - length(labels)))
  
  # Block-structured H: dominant factor score for each class
  # Each sample has a large Gamma draw on its own factor and near-zero on others
  H <- matrix(0.01, n_samples, n_factors)
  for (i in seq_len(n_samples)) {
    g     <- labels[i]
    H[i, g] <- rgamma(1, shape=3, scale=params$shared_strength)
    # Overlap between factors controlled by factor_overlap
    others <- setdiff(seq_len(n_factors), g)
    if (params$factor_overlap > 0)
      H[i, others] <- rgamma(length(others), shape=1, scale=params$factor_overlap * 0.5)
  }
  
  datasets <- setNames(vector("list", length(n_features)), paste0("view", seq_along(n_features)))
  for (k in seq_along(n_features)) {
    p_k <- n_features[k]
    # Sparse non-negative loadings (30% non-zero)
    W_k   <- matrix(0, n_factors, p_k)
    n_nz  <- round(p_k * 0.30)
    for (f in seq_len(n_factors)) {
      idx <- sample(p_k, n_nz)
      W_k[f, idx] <- rgamma(n_nz, shape=1, scale=1.0)
    }
    signal <- H %*% W_k * params$shared_strength
    noise  <- matrix(rpois(n_samples * p_k, lambda=max(0.1, params$noise_level * 0.5)),
                     n_samples, p_k)
    X_k    <- pmax(signal + noise, 0)
    
    rownames(X_k) <- paste0("Sample_", seq_len(n_samples))
    colnames(X_k) <- paste0("NMF_V", k, "_F", seq_len(p_k))
    datasets[[k]] <- X_k
  }
  list(datasets=datasets, labels=labels, H_true=H)
}

# World 4: iCluster+
# X_i = Z W_i^T + E_i,  E_i ~ N(0, Psi_i)
# Z has discrete cluster structure: class-specific Gaussian centroids in
# K-dimensional latent space, projected through sparse loadings.

generate_icluster_data <- function(n_samples, n_features, n_factors, params, seed) {
  set.seed(seed)
  spf    <- n_samples %/% n_factors
  labels <- rep(seq_len(n_factors), each=spf)
  if (length(labels) < n_samples)
    labels <- c(labels, rep(n_factors, n_samples - length(labels)))
  
  # Cluster centroids in latent space
  centroids <- matrix(0, n_factors, n_factors)
  for (k in seq_len(n_factors)) {
    centroids[k, k] <- params$shared_strength * 2  # one dominant dimension per cluster
  }
  
  # Latent scores Z with cluster structure
  Z <- do.call(rbind, lapply(seq_len(n_factors), function(k) {
    n_k <- sum(labels == k)
    matrix(rep(centroids[k, ], n_k), nrow=n_k, byrow=TRUE) +
      matrix(rnorm(n_k * n_factors, sd=0.5), n_k, n_factors)
  }))
  
  datasets <- setNames(vector("list", length(n_features)), paste0("view", seq_along(n_features)))
  for (k in seq_along(n_features)) {
    p_k <- n_features[k]
    # Sparse loadings matching iCluster's lasso assumption (50% non-zero)
    B_k       <- matrix(0, n_factors, p_k)
    n_nz      <- round(p_k * 0.50)
    for (f in seq_len(n_factors)) {
      idx <- sample(p_k, n_nz)
      B_k[f, idx] <- rnorm(n_nz, sd=params$shared_strength)
    }
    signal <- Z %*% B_k
    noise  <- matrix(rnorm(n_samples * p_k, sd=params$noise_level), n_samples, p_k)
    X_k    <- signal + noise   
    
    rownames(X_k) <- paste0("Sample_", seq_len(n_samples))
    colnames(X_k) <- paste0("iCLUST_V", k, "_F", seq_len(p_k))
    datasets[[k]] <- X_k
  }
  list(datasets=datasets, labels=labels, Z_true=Z)
}


# ALGORITHM WRAPPERS

# Joint NMF 
# Per-view W matrices sharing a single H via multiplicative updates.
# Cluster labels derived from H by k-means 
fit_joint_nmf <- function(datasets, n_factors, seed) {
  set.seed(seed)
  eps <- 1e-10
  
  # Shift each view to non-negative
  X_list <- lapply(datasets, function(X) {
    m <- min(X)
    if (m < 0) X - m else X
  })
  
  M <- length(X_list)
  N <- nrow(X_list[[1]])
  
  H      <- matrix(runif(N * n_factors, 0.1, 1.0), N, n_factors)
  W_list <- lapply(X_list, function(X)
    matrix(runif(ncol(X) * n_factors, 0.1, 1.0), ncol(X), n_factors))
  
  for (iter in seq_len(150)) {
    for (m in seq_len(M)) {
      num_W <- t(X_list[[m]]) %*% H
      den_W <- W_list[[m]] %*% (t(H) %*% H) + eps
      W_list[[m]] <- W_list[[m]] * (num_W / den_W)
    }
    num_H <- Reduce("+", lapply(seq_len(M), function(m) X_list[[m]] %*% W_list[[m]]))
    den_H <- Reduce("+", lapply(seq_len(M), function(m)
      H %*% (t(W_list[[m]]) %*% W_list[[m]]))) + eps
    H <- H * (num_H / den_H)
  }
  
  km <- tryCatch(kmeans(H, centers=n_factors, nstart=10, iter.max=50),
                 error=function(e) NULL)
  pred <- if (!is.null(km)) km$cluster else max.col(H)
  list(pred_labels=as.integer(pred))
}

# DIABLO
# supervised (block.splsda) only when is_home_turf=TRUE;
# unsupervised (block.pls) otherwise —> fair comparison with other methods.
#
# Supervised path: maximises cross-view covariance with Y -> class centroids
#   in variate space -> nearest-centroid label assignment.
# Unsupervised path: block.pls variates -> k-means label assignment.
fit_diablo <- function(datasets, n_factors, seed, labels=NULL, is_home_turf=FALSE) {
  set.seed(seed)
  n_blocks <- length(datasets)
  
  if (is_home_turf && !is.null(labels)) {
    # Supervised path: DIABLO's intended use on its own data world
    Y      <- factor(labels)
    design <- matrix(1, n_blocks, n_blocks,
                     dimnames=list(names(datasets), names(datasets)))
    diag(design) <- 0
    keepX  <- lapply(datasets, function(X) rep(min(50, ncol(X)), 2))
    
    model <- tryCatch(
      block.splsda(X=datasets, Y=Y, ncomp=2, keepX=keepX, design=design),
      error=function(e) NULL)
    if (is.null(model)) return(NULL)
    
    avg_var  <- Reduce("+", model$variates[seq_len(n_blocks)]) / n_blocks

    classes  <- levels(Y)
    centroids <- t(sapply(classes, function(cl)
      colMeans(avg_var[Y == cl, , drop=FALSE])))
    dists <- matrix(NA_real_, nrow(avg_var), length(classes))
    for (k in seq_along(classes)) {
      d <- sweep(avg_var, 2, centroids[k, ], "-")
      dists[, k] <- sqrt(rowSums(d^2))
    }
    pred <- as.integer(classes)[apply(dists, 1, which.min)]
    
  } else {
    # Unsupervised path: block.pls
    model <- tryCatch(
      block.pls(X=datasets, indY=1, ncomp=2, scale=TRUE),
      error=function(e) NULL)
    if (is.null(model)) return(NULL)
    
    avg_var <- Reduce("+", model$variates[seq_len(n_blocks)]) / n_blocks
    km      <- tryCatch(kmeans(avg_var, centers=n_factors, nstart=10, iter.max=50),
                        error=function(e) NULL)
    pred    <- if (!is.null(km)) as.integer(km$cluster) else
      as.integer(max.col(avg_var))
  }
  list(pred_labels=pred)
}

# JIVE
# Joint signal recovered as right singular vectors of the stacked joint
# reconstruction.  K-means on those vectors gives cluster assignments.
fit_jive <- function(datasets, n_factors, seed) {
  set.seed(seed)
  X_t <- lapply(datasets, t)
  
  fit <- tryCatch(
    jive(X_t, rankJ=n_factors, rankA=rep(1, length(datasets)),
         method="given", conv="default", maxiter=100, showProgress=FALSE),
    error=function(e) NULL)
  if (is.null(fit)) return(NULL)
  

  stacked  <- do.call(rbind, fit$joint)
  svd_j    <- tryCatch(svd(stacked, nu=0, nv=n_factors), error=function(e) NULL)
  if (is.null(svd_j)) return(NULL)
  
  scores <- svd_j$v[, seq_len(n_factors), drop=FALSE]
  km     <- tryCatch(kmeans(scores, centers=n_factors, nstart=10, iter.max=50),
                     error=function(e) NULL)
  pred   <- if (!is.null(km)) as.integer(km$cluster) else
    as.integer(max.col(abs(scores)))
  list(pred_labels=pred)
}

# iCluster+
# MCMC settings: n.burnin=500, n.draw=1000, maxiter=50.
fit_icluster <- function(datasets, n_factors, seed) {
  set.seed(seed)
  fit <- tryCatch({
    if (length(datasets) == 3)
      iClusterPlus(dt1=datasets[[1]], dt2=datasets[[2]], dt3=datasets[[3]],
                   type=c("gaussian","gaussian","gaussian"),
                   K=n_factors,
                   lambda=rep(0.04, 3),
                   n.burnin=500, n.draw=1000, maxiter=50)
    else if (length(datasets) == 2)
      iClusterPlus(dt1=datasets[[1]], dt2=datasets[[2]],
                   type=c("gaussian","gaussian"),
                   K=n_factors,
                   lambda=rep(0.04, 2),
                   n.burnin=500, n.draw=1000, maxiter=50)
    else NULL
  }, error=function(e) NULL)
  
  if (is.null(fit) || is.null(fit$meanZ) || any(is.na(fit$meanZ)))
    return(NULL)
  
  # Use iCluster+'s own cluster assignments when available
  pred <- if (!is.null(fit$clusters)) as.integer(fit$clusters)
  else as.integer(max.col(abs(fit$meanZ)))
  list(pred_labels=pred)
}


# MAIN CROSS-GRID LOOP
grid_results <- list()

cat(sprintf("Starting Cross-Grid Benchmark v9 (%d data worlds × 3 scenarios)\n\n",
            length(DATA_TYPES)))

for (scen_name in names(SCENARIOS)) {
  params <- SCENARIOS[[scen_name]]
  cat(sprintf("Scenario: %-15s\n", scen_name))
  
  for (data_type in DATA_TYPES) {
    cat(sprintf("   World: %-20s\n", data_type))
    
    # Determine per-method seed budgets
    methods_seeds <- list(
      "Joint NMF" = if (RUN_NMF)      N_SEEDS          else 0,
      "DIABLO"    = if (RUN_DIABLO)   N_SEEDS          else 0,
      "JIVE"      = if (RUN_JIVE)     N_SEEDS          else 0,
      "iCluster"  = if (RUN_ICLUSTER) N_SEEDS_ICLUSTER else 0
    )
    
    max_seeds <- max(unlist(methods_seeds))
    
    for (seed in seq_len(max_seeds)) {
      
      # Generate dataset for this world / scenario / seed
      sim <- switch(data_type,
                    "JIVE_data"     = generate_jive_data(N_SAMPLES, N_FEATURES, N_FACTORS, params, seed),
                    "DIABLO_data"   = generate_diablo_data(N_SAMPLES, N_FEATURES, N_FACTORS, params, seed),
                    "JointNMF_data" = generate_nmf_data(N_SAMPLES, N_FEATURES, N_FACTORS, params, seed),
                    "iCluster_data" = generate_icluster_data(N_SAMPLES, N_FEATURES, N_FACTORS, params, seed)
      )
      true_labels <- sim$labels
      
      record <- function(method, pred) {
        if (is.null(pred)) return()
        pl <- pred$pred_labels
        if (length(pl) != length(true_labels)) return()
        pl <- as.integer(pl); tl <- as.integer(true_labels)
        ari_val <- tryCatch(mclust::adjustedRandIndex(tl, pl), error=function(e) NA)
        nmi_val <- tryCatch(aricode::NMI(tl, pl),              error=function(e) NA)
        grid_results[[length(grid_results)+1L]] <<- data.frame(
          scenario   = scen_name,
          data_world = data_type,
          seed       = seed,
          method     = method,
          ARI        = ari_val,
          NMI        = nmi_val,
          stringsAsFactors = FALSE
        )
      }
      
      # is_home_turf flag: DIABLO supervised only on its own data world
      diablo_home <- (data_type == "DIABLO_data")
      
      if (seed <= methods_seeds[["Joint NMF"]])
        record("Joint NMF",
               tryCatch(fit_joint_nmf(sim$datasets, N_FACTORS, seed),
                        error=function(e) NULL))
      
      if (seed <= methods_seeds[["DIABLO"]])
        record("DIABLO",
               suppressMessages(suppressWarnings(
                 tryCatch(fit_diablo(sim$datasets, N_FACTORS, seed,
                                     labels=true_labels, is_home_turf=diablo_home),
                          error=function(e) NULL))))
      
      if (seed <= methods_seeds[["JIVE"]])
        record("JIVE",
               tryCatch(fit_jive(sim$datasets, N_FACTORS, seed),
                        error=function(e) NULL))
      
      if (seed <= methods_seeds[["iCluster"]])
        record("iCluster",
               tryCatch(fit_icluster(sim$datasets, N_FACTORS, seed),
                        error=function(e) NULL))
    }
  }
}


# RESULTS PROCESSING
grid_df <- do.call(rbind, grid_results)

grid_df$scenario   <- factor(grid_df$scenario,
                             levels=c("Friendly","Intermediate","Challenging"))
grid_df$data_world <- factor(grid_df$data_world, levels=DATA_TYPES)
grid_df$method     <- factor(grid_df$method,
                             levels=c("Joint NMF","DIABLO","JIVE","iCluster"))

# Aggregate mean ± SD per (scenario × data_world × method)
agg_grid <- grid_df |>
  group_by(scenario, data_world, method) |>
  summarise(
    mean_ARI = mean(ARI, na.rm=TRUE),
    sd_ARI   = sd(ARI,   na.rm=TRUE),
    mean_NMI = mean(NMI, na.rm=TRUE),
    sd_NMI   = sd(NMI,   na.rm=TRUE),
    n_seeds  = sum(!is.na(ARI)),
    .groups  = "drop"
  ) |>
  mutate(
    # Mark diagonal (home-turf) cells
    home_turf = (
      (data_world == "JIVE_data"     & method == "JIVE")     |
        (data_world == "DIABLO_data"   & method == "DIABLO")   |
        (data_world == "JointNMF_data" & method == "Joint NMF")|
        (data_world == "iCluster_data" & method == "iCluster")
    ),
    ARI_label = sprintf("%.2f\n±%.2f", mean_ARI, sd_ARI)
  )

# Console summary
cat("  CROSS-GRID ARI RESULTS (mean ± SD)\n")
cat("  Diagonal = home-turf  |  * = home-turf cell\n")
for (scen in levels(agg_grid$scenario)) {
  cat(sprintf("\n  %s\n", scen))
  sub <- agg_grid |> filter(scenario == scen) |>
    select(data_world, method, mean_ARI, sd_ARI, home_turf) |>
    mutate(val = sprintf("%s%.3f±%.3f",
                         ifelse(home_turf,"*"," "), mean_ARI, sd_ARI))
  wide <- sub |> select(data_world, method, val) |>
    pivot_wider(names_from=method, values_from=val)
  print(as.data.frame(wide), row.names=FALSE)
}


# VISUALISATIONS

# Plot 1: ARI heatmap
p_ari <- ggplot(agg_grid, aes(x=method, y=data_world, fill=mean_ARI)) +
  geom_tile(aes(colour=home_turf),
            linewidth=ifelse(agg_grid$home_turf, 1.6, 0.4)) +
  scale_colour_manual(values=c("TRUE"="black","FALSE"="white"), guide="none") +
  geom_text(aes(label=ARI_label,
                fontface=ifelse(home_turf,"bold","plain")),
            size=3.0, lineheight=0.85) +
  facet_wrap(~scenario, ncol=3) +
  scale_fill_gradient2(low="#d73027", mid="#ffffbf", high="#1a9850",
                       midpoint=0.5, limits=c(-0.1, 1), na.value="grey80",
                       name="Mean ARI") +
  labs(title="Cross-Grid Benchmark v9 (Adjusted Rand Index)",
       subtitle=sprintf(
         "mean ± SD | [bold border] = home-turf diagonal | %d seeds (iCluster: %d)",
         N_SEEDS, N_SEEDS_ICLUSTER),
       x="Algorithm", y="Generative Data World") +
  theme_minimal(base_size=11) +
  theme(plot.title    = element_text(face="bold", size=13),
        strip.text    = element_text(face="bold", size=11),
        panel.grid    = element_blank(),
        axis.text.x   = element_text(angle=30, hjust=1))

# Plot 2: NMI heatmap
agg_grid <- agg_grid |>
  mutate(NMI_label = sprintf("%.2f\n±%.2f", mean_NMI, sd_NMI))

p_nmi <- ggplot(agg_grid, aes(x=method, y=data_world, fill=mean_NMI)) +
  geom_tile(aes(colour=home_turf),
            linewidth=ifelse(agg_grid$home_turf, 1.6, 0.4)) +
  scale_colour_manual(values=c("TRUE"="black","FALSE"="white"), guide="none") +
  geom_text(aes(label=NMI_label,
                fontface=ifelse(home_turf,"bold","plain")),
            size=3.0, lineheight=0.85) +
  facet_wrap(~scenario, ncol=3) +
  scale_fill_gradient2(low="#d73027", mid="#ffffbf", high="#1a9850",
                       midpoint=0.5, limits=c(0, 1), na.value="grey80",
                       name="Mean NMI") +
  labs(title="Cross-Grid Benchmark v9 (Normalised Mutual Information)",
       subtitle=sprintf(
         "mean ± SD | [bold border] = home-turf diagonal | %d seeds (iCluster: %d)",
         N_SEEDS, N_SEEDS_ICLUSTER),
       x="Algorithm", y="Generative Data World") +
  theme_minimal(base_size=11) +
  theme(plot.title    = element_text(face="bold", size=13),
        strip.text    = element_text(face="bold", size=11),
        panel.grid    = element_blank(),
        axis.text.x   = element_text(angle=30, hjust=1))

# Plot 3: Home-turf advantage bar chart
# Shows diagonal ARI minus best off-diagonal ARI per
adv_df <- agg_grid |>
  group_by(scenario, data_world) |>
  summarise(
    home_ARI = mean_ARI[home_turf],
    best_off = max(mean_ARI[!home_turf], na.rm=TRUE),
    .groups  = "drop"
  ) |>
  mutate(advantage = home_ARI - best_off)

p_adv <- ggplot(adv_df, aes(x=data_world, y=advantage, fill=scenario)) +
  geom_col(position=position_dodge(0.75), width=0.68) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey30", linewidth=0.8) +
  scale_fill_manual(values=c("#4393c3","#f4a582","#d6604d"), name="Scenario") +
  labs(title="Home-turf Advantage: Diagonal ARI minus Best Off-diagonal ARI",
       subtitle="Positive = home-turf algorithm leads | 0 = no advantage | negative = another method wins",
       x="Data World", y=expression(Delta*ARI~(home - best~other))) +
  theme_bw(base_size=11) +
  theme(plot.title  = element_text(face="bold"),
        axis.text.x = element_text(angle=25, hjust=1))

# Plot 4: Per-seed boxplots (stochastic variance)
p_box <- ggplot(grid_df, aes(x=method, y=ARI, fill=method)) +
  geom_boxplot(outlier.size=0.8, linewidth=0.5) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey40") +
  facet_grid(data_world ~ scenario) +
  scale_fill_manual(values=c("#66c2a5","#fc8d62","#8da0cb","#e78ac3"),
                    guide="none") +
  labs(title="Per-seed ARI Distribution",
       subtitle="Each box = distribution over seeds; shows method stability",
       x="Algorithm", y="ARI") +
  theme_bw(base_size=10) +
  theme(plot.title   = element_text(face="bold"),
        axis.text.x  = element_text(angle=35, hjust=1),
        strip.text.y = element_text(size=8))

# Save plots
ggsave("benchmark_v9_ari_heatmap.png",    p_ari, width=14, height=6,  dpi=180)
ggsave("benchmark_v9_nmi_heatmap.png",    p_nmi, width=14, height=6,  dpi=180)
ggsave("benchmark_v9_home_advantage.png", p_adv, width=9,  height=5,  dpi=180)
ggsave("benchmark_v9_boxplots.png",       p_box, width=14, height=10, dpi=150)
cat("\nPlots saved:\n  benchmark_v9_ari_heatmap.png\n  benchmark_v9_nmi_heatmap.png\n")
cat("  benchmark_v9_home_advantage.png\n  benchmark_v9_boxplots.png\n")


# EXPORT (CSV + XLSX)
summary_wide <- agg_grid |>
  mutate(ARI_str = sprintf("%.3f ± %.3f", mean_ARI, sd_ARI),
         NMI_str = sprintf("%.3f ± %.3f", mean_NMI, sd_NMI)) |>
  select(scenario, data_world, method, ARI_str, NMI_str, n_seeds, home_turf)

# Wide ARI table for thesis
ari_wide <- agg_grid |>
  mutate(val = sprintf("%.3f ± %.3f", mean_ARI, sd_ARI)) |>
  select(scenario, data_world, method, val) |>
  pivot_wider(names_from=method, values_from=val)

nmi_wide <- agg_grid |>
  mutate(val = sprintf("%.3f ± %.3f", mean_NMI, sd_NMI)) |>
  select(scenario, data_world, method, val) |>
  pivot_wider(names_from=method, values_from=val)

write.csv(grid_df,      "benchmark_v9_raw.csv",     row.names=FALSE)
write.csv(ari_wide,     "benchmark_v9_ari_summary.csv", row.names=FALSE)
write.csv(nmi_wide,     "benchmark_v9_nmi_summary.csv", row.names=FALSE)

# Excel workbook
wb <- createWorkbook()

addWorksheet(wb, "ARI Summary")
writeData(wb, "ARI Summary", ari_wide)
setColWidths(wb, "ARI Summary", cols=1:ncol(ari_wide), widths="auto")

addWorksheet(wb, "NMI Summary")
writeData(wb, "NMI Summary", nmi_wide)
setColWidths(wb, "NMI Summary", cols=1:ncol(nmi_wide), widths="auto")

addWorksheet(wb, "Raw Results")
writeData(wb, "Raw Results", grid_df)
setColWidths(wb, "Raw Results", cols=1:ncol(grid_df), widths="auto")

# Embed plots
plot_specs <- list(
  list(sheet="ARI Heatmap",   file="benchmark_v9_ari_heatmap.png",    w=14, h=6),
  list(sheet="NMI Heatmap",   file="benchmark_v9_nmi_heatmap.png",    w=14, h=6),
  list(sheet="Home Advantage",file="benchmark_v9_home_advantage.png", w=9,  h=5),
  list(sheet="Boxplots",      file="benchmark_v9_boxplots.png",       w=14, h=10)
)
for (ps in plot_specs) {
  addWorksheet(wb, ps$sheet)
  if (file.exists(ps$file))
    insertImage(wb, ps$sheet, ps$file, startRow=2, startCol=2,
                width=ps$w, height=ps$h, units="in")
}

saveWorkbook(wb, "v9_Cross_Grid_Benchmark.xlsx", overwrite=TRUE)
cat("  benchmark_v9_raw.csv\n  benchmark_v9_ari_summary.csv\n")
cat("  benchmark_v9_nmi_summary.csv\n  v9_Cross_Grid_Benchmark.xlsx\n")


# SESSION INFO
cat("\nSession info \n")
sessionInfo()
