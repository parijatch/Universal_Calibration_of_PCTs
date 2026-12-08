# ===================================================================
# Required libraries
# =====================================================================
required_packages <- c("matrixStats", "parallel", "doSNOW", "foreach", "lattice","latticeExtra")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
  library(pkg, character.only = TRUE)
}
source("signal_power_and_ratio_plots.R")
# ==========================================================
# Parameters
# ==========================================================
d        <- 50000                 # Dimension
N        <- 10000                  # Number of Monte Carlo samples
alpha    <- 0.05                  # Significance level
nus      <- c(0.5,10)             # Degrees of freedom for t-copula
betas    <- seq(0.1, 0.9, by=0.1) # Sparsity parameters
r_res    <- 10                    # Resolution of the r grid per beta
types    <- c("Laplace", "Cauchy")# Signal distributions: among "Laplace" and "Cauchy"
SEED     <- 20260902
# Covariance Structure Parameters
cov_type <- "autoregressive"      # Options: "identity", "exchangeable", "autoregressive"
rho      <- 0.5               # Correlation parameter (ignored if identity)

# Internal memory chunking
chunk_size <- 1000  
n_chunks   <- N / chunk_size 

# =====================================================================
# Null Data generation function (t-Copula -> Normal Margins)
# =====================================================================
generate_null_chunk <- function(n_samples, d_dims, nu, cov_type, rho) {
  if (cov_type == "identity") {
    Z <- matrix(rnorm(n_samples * d_dims), nrow = n_samples)
  } else if (cov_type == "exchangeable") {
    U <- rnorm(n_samples)
    V <- matrix(rnorm(n_samples * d_dims), nrow = n_samples)
    Z <- sqrt(rho) * U + sqrt(1 - rho) * V
  } else if (cov_type == "autoregressive") {
    V <- matrix(rnorm(n_samples * d_dims), nrow = n_samples)
    V[, 1] <- V[, 1]
    V[, -1] <- V[, -1] * sqrt(1 - rho^2)
    Z <- t(stats::filter(t(V), filter = rho, method = "recursive"))
  }
  
  W <- rchisq(n_samples, df = nu)
  T_mat <- Z / sqrt(W / nu)
  
  X_null <- qnorm(pt(T_mat, df = nu))
  return(X_null)
}

# ==================================================
# Calibration thresholds
# ==================================================
cat("Calibrating thresholds for all nu values...\n")
thresholds <- list()  
## Current code for using thresholds from independent null in this case of dependent null;
## comment out lines 62-75 (before the nu loop) for using exact threshold from
## dependent null
set.seed(SEED)
null_max <- numeric(N)
null_sum <- numeric(N)

for (chk in 1:n_chunks) {
  idx <- ((chk - 1) * chunk_size + 1):(chk * chunk_size)
  X_chunk <- matrix(rnorm(chunk_size * d), nrow = chunk_size)

  null_max[idx] <- rowMaxs(abs(X_chunk))
  #null_max[idx] <- rowMaxs(X_chunk)      #for 1-sided test
  null_sum[idx] <- rowMeans(1 / (2 * pnorm(abs(X_chunk), lower.tail = FALSE)))
  #null_sum[idx] <- rowMeans(1 / (pnorm(X_chunk, lower.tail = FALSE)))    #for 1-sided test
  m_alpha = quantile(null_max, 1 - alpha). #quantile calculations kept inside loop if exact thresholds were to be used
  t_alpha = quantile(null_sum, 1 - alpha)
  }
for (nu_val in nus) {
  # uncomment the following (lines 78-89) for using exact threshold from dependent case
  # null_max <- numeric(N)
  # null_sum <- numeric(N)

  # for (chk in 1:n_chunks) {
  #   idx <- ((chk - 1) * chunk_size + 1):(chk * chunk_size)
  #   X_chunk <- generate_null_chunk(chunk_size, d, nu_val, cov_type, rho)
  # 
  #   null_max[idx] <- rowMaxs(abs(X_chunk))
  #   #null_max[idx] <- rowMaxs(X_chunk)    #for 1-sided test
  #   null_sum[idx] <- rowMeans(1 / (2 * pnorm(abs(X_chunk), lower.tail = FALSE)))
  #   #null_sum[idx] <- rowMeans(1 / (pnorm(X_chunk, lower.tail = FALSE)))   #for 1-sided test
  # }
  
  # For using threshold from independent null
  thresholds[[as.character(nu_val)]] <- list(
    m_alpha = m_alpha,
    t_alpha = t_alpha
  )
}

# For using exact threshold from dependent null
#   thresholds[[as.character(nu_val)]] <- list(
#     m_alpha = quantile(null_max, 1 - alpha),
#     t_alpha = quantile(null_sum, 1 - alpha)
#   )
# }

# =====================================================================
# Parallel setup & alternative simulation
# =====================================================================
cores_to_use <- max(min(parallel::detectCores() - 2, 40), 1)
cl <- parallel::makeCluster(cores_to_use, type = "PSOCK") 
registerDoSNOW(cl)
cat("Running alternative simulation on", cores_to_use, "cores...\n")

# Grid over Nu, Type, and Beta
param_grid <- expand.grid(beta = betas, type = types, nu = nus, stringsAsFactors = FALSE)

pb <- txtProgressBar(max = nrow(param_grid), style = 3)
opts <- list(progress = function(n) setTxtProgressBar(pb, n))

results <- foreach(idx = 1:nrow(param_grid), .combine = rbind, 
                   .packages = c("matrixStats"), 
                   .options.snow = opts) %dopar% {
                     set.seed(SEED + idx)
                     b         <- param_grid$beta[idx]
                     dist_type <- param_grid$type[idx]
                     nu_val    <- param_grid$nu[idx]
                     
                     m_alpha <- thresholds[[as.character(nu_val)]]$m_alpha
                     t_alpha <- thresholds[[as.character(nu_val)]]$t_alpha
                     
                     d1 <- floor(d^(1 - b))
                     S_beta <- sample(1:d, d1)
                     
                     k <- round(b / 0.1)
                     r_max <- if (k <= 5) 1 + (k - 1) * 0.25 else 2.0 + (k - 5) * 0.5
                     rs_beta <- seq(0, r_max, length.out = r_res)
                     
                     rej_max <- numeric(r_res)
                     rej_sum <- numeric(r_res)
                     
                     for (chk in 1:n_chunks) {
                       X_null <- generate_null_chunk(chunk_size, d, nu_val, cov_type, rho)
                       
                       for (j in seq_along(rs_beta)) {
                         r_val <- rs_beta[j]
                         
                         if (r_val == 0) {
                           X_alt <- X_null
                         } else {
                           # Generate Signal
                           if (dist_type == "Laplace") {
                             u <- matrix(runif(chunk_size * d1, -0.5, 0.5), nrow = chunk_size)
                             mu <- -r_val * sign(u) * log(1 - 2 * abs(u))
                             #mu <- abs(-r_val * sign(u) * log(1 - 2 * abs(u)))
                           } else {
                             scale_cauchy <- (r_val * sqrt(2 * log(d))) / (d^(1 - b))
                             mu <- matrix(rcauchy(chunk_size * d1, location = 0, scale = scale_cauchy), nrow = chunk_size)
                             #mu <- abs(matrix(rcauchy(chunk_size * d1, location = 0, scale = scale_cauchy), nrow = chunk_size))
                           }
                           
                           # Inject Signal
                           X_alt <- X_null
                           X_alt[, S_beta] <- X_alt[, S_beta] + mu
                         }
                         
                         # Calculate Stats
                         chk_max <- rowMaxs(abs(X_alt))
                         #chk_max <- rowMaxs(X_alt)
                         chk_sum <- rowMeans(1 / (2 * pnorm(abs(X_alt), lower.tail = FALSE)))
                         #chk_sum <- rowMeans(1 / (pnorm(X_alt, lower.tail = FALSE)))
                         
                         rej_max[j] <- rej_max[j] + sum(chk_max > m_alpha)
                         rej_sum[j] <- rej_sum[j] + sum(chk_sum > t_alpha)
                       }
                     }
                     
                     data.frame(
                       nu = nu_val,
                       type = dist_type,
                       beta = b,
                       r = rs_beta,
                       Power_Max = rej_max / N,
                       Power_Sum = rej_sum / N
                     )
                   }

close(pb)
stopCluster(cl)

figures_by_nu <- setNames(
  vector("list", length(nus)),
  as.character(nus)
)

for (n_val in nus) {
  figures_by_nu[[as.character(n_val)]] <- plot_signal_power(
    results[results$nu == n_val, , drop = FALSE],
    case_label = sprintf("Nu: %s | Cov: %s", n_val, cov_type)
  )
}