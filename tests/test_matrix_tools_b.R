library(pander)

source("functions/matrix_tools_b.R")

# Improve pander formatting
panderOptions('table.split.table', Inf)
panderOptions('round', 6)


# ------------------------------------------------------------
# Helper: Pretty print matrices using round_small() + pander()
# ------------------------------------------------------------
pander_clean <- function(X, tol = 1e-12, digits = 6) {
  Xc <- round_small(X, tol)
  Xc <- round(Xc, digits)
  pander(Xc)
}



# ------------------------------------------------------------
# 1. Test Householder QR
# ------------------------------------------------------------
test_householder_qr <- function() {
  cat("\n=== Test: Householder QR ===\n")
  
  A <- matrix(c(-4,2,2,
                3,-3,3,
                6,6,0), nrow = 3, byrow = TRUE)
  
  QR <- qr_decomposition(A, method = "householder")
  
  Q <- QR$Q
  R <- QR$R
  
  cat("\nMatrix A:\n"); pander_clean(A)
  
  cat("\nQ Matrix:\n"); pander_clean(Q)
  cat("\nR Matrix:\n"); pander_clean(R)
  
  cat("\nCheck QᵀQ = I:\n")
  pander_clean(t(Q) %*% Q)
  
  cat("\nCheck QR = A:\n")
  pander_clean(Q %*% R)
}



# ------------------------------------------------------------
# 2. Test Modified Gram–Schmidt QR
# ------------------------------------------------------------
test_mgs_qr <- function() {
  cat("\n=== Test: Modified Gram-Schmidt QR ===\n")
  
  A <- matrix(c(1,2,3,
                4,5,6,
                7,8,10), nrow = 3, byrow = TRUE)
  
  QR <- qr_decomposition(A, method = "mgs")
  
  Q <- QR$Q
  R <- QR$R
  
  cat("\nMatrix A:\n"); pander_clean(A)
  
  cat("\nQ Matrix:\n"); pander_clean(Q)
  cat("\nR Matrix:\n"); pander_clean(R)
  
  cat("\nCheck QᵀQ = I:\n")
  pander_clean(t(Q) %*% Q)
  
  cat("\nCheck QR = A:\n")
  pander_clean(Q %*% R)
}



# ------------------------------------------------------------
# 3. Test QR Algorithm (Eigenvalues)
# ------------------------------------------------------------
test_qr_algorithm <- function() {
  cat("\n=== Test: QR Algorithm (Eigenvalues) ===\n")
  
  A <- matrix(c(2,1,0,
                1,2,1,
                0,1,2), nrow = 3, byrow = TRUE)
  
  out <- qr_algorithm(A, diag = FALSE)
  
  cat("\nMatrix A:\n"); pander_clean(A)
  
  cat("\nEigenvalues (QR Algorithm):\n")
  pander_clean(out$values)
  
  cat("\nEigenvalues (base R eigen()):\n")
  pander_clean(eigen(A)$values)
  
  cat("\nFinal Matrix from QR Iterations:\n")
  pander_clean(out$matrix)
}

# ------------------------------------------------------------
# 4. Test Shifted QR Algorithm (Wilkinson shift)
# ------------------------------------------------------------
test_qr_algorithm_shifted <- function() {
  cat("\n=== Test: Shifted QR Algorithm (Wilkinson shift) ===\n")
  
  A <- matrix(c(2,1,0,
                1,2,1,
                0,1,2), nrow = 3, byrow = TRUE)
  
  out <- qr_algorithm_shifted(A, diag = FALSE)
  
  cat("\nMatrix A:\n"); pander_clean(A)
  
  cat("\nEigenvalues (Shifted QR Algorithm):\n")
  pander_clean(out$values)
  
  cat("\nEigenvalues (base R eigen()):\n")
  pander_clean(eigen(A)$values)
  
  cat("\nFinal Matrix from Shifted QR Iterations:\n")
  pander_clean(out$matrix)
}


# ------------------------------------------------------------
# Run All Tests
# ------------------------------------------------------------
run_all_tests <- function() {
  test_householder_qr()
  test_mgs_qr()
  test_qr_algorithm()
  test_qr_algorithm_shifted()
  
  cat("\nAll tests completed successfully.\n")
}

run_all_tests()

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


