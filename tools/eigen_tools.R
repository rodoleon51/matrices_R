###############################################################################
# eigen_tools.R
# Clean, reusable toolbox for eigenvalues, eigenvectors, diagonalization, and
# diagnostics (compatible with pander + matrix_tools suite).
###############################################################################

# Dependencies (no heavy packages)
library(MASS)   # for fractions()

# ---------------------------------------------------------------------------
# Utility: round matrix with threshold for small values
# ---------------------------------------------------------------------------
round_mat <- function(M, digits = 6) {
  M <- as.matrix(M)
  apply(M, c(1, 2), function(x) {
    if (is.na(x)) return(NA_real_)
    if (abs(x) < 10^(-digits)) return(0)
    round(x, digits)
  })
}

# ---------------------------------------------------------------------------
# Utility: convert matrix to fraction strings
# ---------------------------------------------------------------------------
frac_mat <- function(M) {
  M <- as.matrix(M)
  apply(M, c(1, 2), function(x) as.character(fractions(x)))
}

# ---------------------------------------------------------------------------
# Utility: clean pretty-print (requires pander)
# ---------------------------------------------------------------------------
print_matrix_clean <- function(M, digits = 6,
                               as_fractions = FALSE,
                               caption = NULL) {
  M_use <- if (as_fractions) frac_mat(M) else round_mat(M, digits)
  pander::pander(M_use, caption = caption)
}

# ---------------------------------------------------------------------------
# Compute eigenvalues and eigenvectors
# diag_mode = "auto" | "symmetric" | "general"
# ---------------------------------------------------------------------------
compute_eigen <- function(A, diag_mode = "auto", normalize = TRUE) {
  
  if (!is.matrix(A)) stop("A must be a matrix.")
  
  # Auto-detect correct mode
  if (diag_mode == "auto") {
    diag_mode <- if (isSymmetric(A)) "symmetric" else "general"
  }
  
  # Base R eigen()
  eig <- eigen(A)
  
  # Normalization control
  if (normalize) {
    for (i in seq_len(ncol(eig$vectors))) {
      v <- eig$vectors[, i]
      eig$vectors[, i] <- v / sqrt(sum(v^2))
    }
  }
  
  return(list(values = eig$values,
              vectors = eig$vectors,
              mode = diag_mode))
}

# ---------------------------------------------------------------------------
# Normalize eigenvectors to "nice" integer/fraction forms
# Useful for textbook-style results (Schaum’s)
# ---------------------------------------------------------------------------
normalize_eigenvectors_int <- function(V) {
  Vnew <- V
  for (i in 1:ncol(V)) {
    v <- V[, i]
    # scale so largest magnitude element becomes 1
    k <- which.max(abs(v))
    Vnew[, i] <- v / v[k]
  }
  return(Vnew)
}

# ---------------------------------------------------------------------------
# Check geometric multiplicity (dimension of eigenspace)
# ---------------------------------------------------------------------------
geometric_multiplicity <- function(A, lambda, tol = 1e-7) {
  M <- A - lambda * diag(nrow(A))
  rankM <- qr(M, tol = tol)$rank
  return(nrow(A) - rankM)
}

# ---------------------------------------------------------------------------
# Check diagonalizability
# A is diagonalizable iff sum(geom mult = algebraic mult)
# ---------------------------------------------------------------------------
is_diagonalizable <- function(A, eig = NULL, tol = 1e-7) {
  
  if (is.null(eig)) eig <- compute_eigen(A, normalize = FALSE)
  
  λ <- eig$values
  uniq <- unique(round(λ, 6))
  
  total_geom <- 0
  total_alg  <- 0
  
  for (v in uniq) {
    alg_mult <- sum(abs(λ - v) < tol)
    geom_mult <- geometric_multiplicity(A, v, tol)
    total_alg  <- total_alg + alg_mult
    total_geom <- total_geom + geom_mult
  }
  
  return(total_geom == total_alg)
}

# ---------------------------------------------------------------------------
# Diagonalization A = P D P^{-1}
# Returns: P, D, Pinv, reconstructed A
# ---------------------------------------------------------------------------
diagonalize_matrix <- function(A, eigen_result = NULL, digits = 6) {
  
  if (is.null(eigen_result)) eigen_result <- compute_eigen(A)
  
  λ <- eigen_result$values
  V <- eigen_result$vectors
  
  P <- V
  D <- diag(λ)
  
  Pinv <- tryCatch(
    solve(P),
    error = function(e) { stop("Matrix of eigenvectors not invertible.") }
  )
  
  A_rec <- P %*% D %*% Pinv
  
  return(list(
    P = P,
    D = D,
    Pinv = Pinv,
    A_rec = round_mat(A_rec, digits)
  ))
}

# ---------------------------------------------------------------------------
# Verify eigenpair accuracy: A v = λ v
# ---------------------------------------------------------------------------
verify_eigenpairs <- function(A, eigen_result, digits = 6) {
  
  λ <- eigen_result$values
  V <- eigen_result$vectors
  
  for (i in seq_len(length(λ))) {
    
    v  <- V[, i, drop = FALSE]
    Av <- A %*% v
    lv <- λ[i] * v
    
    cat("\n=== Eigenpair", i, "===\n")
    cat("λ =", λ[i], "\n\n")
    
    print_matrix_clean(Av, digits, caption = "A v_i")
    print_matrix_clean(lv, digits, caption = "lambda_i * v_i")
    print_matrix_clean(Av - lv, digits, caption = "Difference A v_i - λ v_i")
  }
}

# ---------------------------------------------------------------------------
# Spectral decomposition for symmetric matrices
# A = V D V^T   (orthonormal eigenvectors)
# ---------------------------------------------------------------------------
spectral_decomposition <- function(A, eigen_result = NULL, digits = 6) {
  
  if (!isSymmetric(A)) {
    stop("A must be symmetric for spectral decomposition.")
  }
  
  if (is.null(eigen_result)) eigen_result <- compute_eigen(A)
  
  V <- eigen_result$vectors
  λ <- eigen_result$values
  D <- diag(λ)
  
  A_spec <- V %*% D %*% t(V)
  
  return(list(
    V = V,
    D = D,
    A_spec = round_mat(A_spec, digits)
  ))
}

# ================================================================
# eigen_diagnostics(): reports algebraic & geometric multiplicities,
# condition numbers, symmetry, and diagonalizability.
# ================================================================

eigen_diagnostics <- function(A, tol = 1e-7) {
  
  eig <- compute_eigen(A, normalize = FALSE)
  λ <- eig$values
  
  cat("====================================================\n")
  cat("Eigenvalue Diagnostics\n")
  cat("====================================================\n")
  
  # Symmetry check
  cat("Symmetric? ", isSymmetric(A), "\n\n")
  
  uniq_λ <- unique(round(λ, 6))
  
  for (v in uniq_λ) {
    alg_mult  <- sum(abs(λ - v) < tol)
    geom_mult <- geometric_multiplicity(A, v, tol)
    
    cat("Eigenvalue:", v, "\n")
    cat("  Algebraic multiplicity :", alg_mult, "\n")
    cat("  Geometric multiplicity :", geom_mult, "\n")
    
    if (geom_mult < alg_mult) {
      cat("  **WARNING: defective eigenvalue (not enough eigenvectors)\n")
    }
    
    cat("\n")
  }
  
  # Condition number
  condA <- kappa(A)
  cat("Condition number (kappa):", round(condA, 3), "\n")
  if (condA > 1e6)
    cat("  **WARNING: matrix is ill-conditioned\n")
  
  # Diagonalizability
  diag_status <- is_diagonalizable(A, eig)
  cat("\nDiagonalizable? ", diag_status, "\n")
  
  if (!diag_status) {
    cat("  **Matrix is NOT diagonalizable\n")
  }
  
  cat("====================================================\n")
}

# ================================================================
# Side-by-side eigenvector comparison (normalized vs integer-normalized)
# ================================================================

eigA <- compute_eigen(A)

# Normalized eigenvectors
V_norm <- eigA$vectors

# Integer-friendly eigenvectors
V_int  <- normalize_eigenvectors_int(V_norm)

cat("\n=== Eigenvector Comparison ===\n")

df <- data.frame(
  Normalized = apply(V_norm, 2,
                     function(v) paste(round(v, 6), collapse = ", ")),
  Integer_Normalized = apply(V_int, 2,
                             function(v) paste(fractions(v), collapse = ", "))
)

pander::pander(df, caption = "Eigenvectors: Normalized vs Integer-Scaled")


# ================================================================
# QR Algorithm (Unshifted)
# Computes eigenvalues via repeated QR factorizations
# ================================================================

qr_algorithm <- function(A, max_iter = 1000, tol = 1e-10,
                         return_sequence = FALSE, verbose = FALSE) {
  
  if (!is.matrix(A)) stop("A must be a matrix.")
  n <- nrow(A)
  Ak <- A
  seq_list <- list()
  
  for (k in 1:max_iter) {
    
    # QR decomposition
    qrA <- qr(Ak)
    Q <- qr.Q(qrA)
    R <- qr.R(qrA)
    
    # Update step
    Ak <- R %*% Q
    
    if (return_sequence) seq_list[[k]] <- Ak
    
    # Convergence check (off-diagonal norm)
    off_diag <- Ak - diag(diag(Ak))
    if (sqrt(sum(off_diag^2)) < tol) {
      if (verbose) cat("Converged in", k, "iterations.\n")
      return(list(
        eigenvalues = diag(Ak),
        iterations  = k,
        sequence    = seq_list,
        final_A     = Ak
      ))
    }
  }
  
  if (verbose) cat("Did not converge.\n")
  return(list(
    eigenvalues = diag(Ak),
    iterations  = max_iter,
    sequence    = seq_list,
    final_A     = Ak
  ))
}

# ================================================================
# QR Algorithm with Simple Shifts
# Faster and more stable convergence
# ================================================================

qr_algorithm_shifted <- function(A, max_iter = 1000, tol = 1e-10,
                                 return_sequence = FALSE, verbose = FALSE) {
  
  if (!is.matrix(A)) stop("A must be a matrix.")
  n <- nrow(A)
  Ak <- A
  seq_list <- list()
  
  for (k in 1:max_iter) {
    
    # Shift: last diagonal entry
    mu <- Ak[n, n]
    
    # Shifted QR
    qrA <- qr(Ak - mu * diag(n))
    Q <- qr.Q(qrA)
    R <- qr.R(qrA)
    
    Ak <- R %*% Q + mu * diag(n)
    
    if (return_sequence) seq_list[[k]] <- Ak
    
    # Convergence check
    off_diag <- Ak - diag(diag(Ak))
    if (sqrt(sum(off_diag^2)) < tol) {
      if (verbose) cat("Converged in", k, "iterations.\n")
      return(list(
        eigenvalues = diag(Ak),
        iterations  = k,
        sequence    = seq_list,
        final_A     = Ak
      ))
    }
  }
  
  if (verbose) cat("Did not converge.\n")
  return(list(
    eigenvalues = diag(Ak),
    iterations  = max_iter,
    sequence    = seq_list,
    final_A     = Ak
  ))
}

# ================================================================
# Graphical Eigenvalue Plots
# ================================================================

# ================================================================
# 1. Real-Line Eigenvalue Plot
# ================================================================
library(ggplot2)

plot_eigenvalues_real <- function(A) {
  eig <- eigen(A, only.values = TRUE)$values
  df <- data.frame(lambda = Re(eig))
  
  ggplot(df, aes(x = lambda, y = 0)) +
    geom_point(linewidth = 4) +
    geom_text(aes(label = round(lambda,4)), vjust = -1.2) +
    theme_minimal() +
    labs(title = "Eigenvalues on the Real Line",
         x = "Eigenvalue", y = "") +
    theme(axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
}

# ================================================================
# 2. Complex Plane Plot (Argand Diagram)
# ================================================================
plot_eigenvalues_complex <- function(A) {
  eig <- eigen(A, only.values = TRUE)$values
  df <- data.frame(
    real = Re(eig),
    imag = Im(eig),
    label = round(eig, 4)
  )
  
  ggplot(df, aes(x = real, y = imag)) +
    geom_point(linewidth = 4, color = "blue") +
    geom_text(aes(label = label), vjust = -1) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    theme_minimal() +
    labs(title = "Eigenvalues in the Complex Plane",
         x = "Real part",
         y = "Imaginary part")
}

# ================================================================
# 3. QR Iteration Convergence Plot
# ================================================================
plot_qr_convergence <- function(qr_result) {
  
  seq_list <- qr_result$sequence
  if (length(seq_list) == 0) stop("qr_result must be run with return_sequence=TRUE")
  
  df <- do.call(rbind, lapply(seq_along(seq_list), function(k) {
    diag_vals <- diag(seq_list[[k]])
    data.frame(iter = k, value = diag_vals, index = seq_along(diag_vals))
  }))
  
  ggplot(df, aes(x = iter, y = value, color = factor(index))) +
    geom_line(linewidth = 1) +
    theme_minimal() +
    labs(title = "QR Algorithm Convergence",
         x = "Iteration",
         y = "Diagonal entries",
         color = "Diagonal\nIndex")
}

# ================================================================
# 4. Eigenvalue Multiplicity Plot
# ================================================================

plot_eigenvalue_multiplicity <- function(A) {
  eig <- eigen(A, only.values = TRUE)$values
  df <- as.data.frame(table(round(eig, 6)))
  colnames(df) <- c("lambda", "count")
  
  ggplot(df, aes(x = lambda, y = count)) +
    geom_col(fill = "steelblue") +
    theme_minimal() +
    labs(title = "Eigenvalue Multiplicity",
         x = "Eigenvalue",
         y = "Multiplicity")
}
# ================================================================


# Usage
# plot_eigenvalues_real(A)
# plot_eigenvalues_complex(A)

# qrshift <- qr_algorithm_shifted(A, return_sequence = TRUE)
# plot_qr_convergence(qrshift)

# plot_eigenvalue_multiplicity(A)



###############################################################################
# End of eigen_tools.R
###############################################################################
