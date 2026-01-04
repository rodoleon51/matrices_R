source("functions/eigen_tools.R")

A <- matrix(c(
  5,2,2,
  3,6,3,
  6,6,9
), 3,3, byrow = TRUE)

qr_unshifted <- qr_algorithm(A, verbose = TRUE)
qr_shifted   <- qr_algorithm_shifted(A, verbose = TRUE)

qr_unshifted$eigenvalues
qr_shifted$eigenvalues
