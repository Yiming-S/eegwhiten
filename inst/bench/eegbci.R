# Called by eegbci.py for each participant. Read and write column-major doubles.
library(eegwhiten)
args <- commandArgs(trailingOnly = TRUE)
folder <- args[[1]]
dims <- as.integer(args[2:4])
train <- seq_len(as.integer(args[5]))
test <- setdiff(seq_len(dims[1]), train)
X <- array(readBin(file.path(folder, "epochs"), "double", prod(dims),
                   size = 8L, endian = "little"), dims)
write_array <- function(x, name) {
  writeBin(as.double(x), file.path(folder, name), size = 8L, endian = "little")
}

C <- epoch_covariances(X, convention = "pyriemann")
space <- fit_cov_subspace(C[train])
stopifnot(space$rank == dims[2] - 1L)
P <- predict(space, C)
Z <- tangent_space(P[train], mean_method = "euclid", convention = "pyriemann")
held <- tangent_space(P[test], ref = attr(Z, "reference"), convention = "pyriemann")
restored <- lift_cov_subspace(space, untangent_space(held))
error <- max(mapply(function(A, B) norm(A - B, "F") / norm(B, "F"), restored, C[test]))
stopifnot(is.finite(error), error < 1e-7)

write_array(space$basis, "basis")
write_array(simplify2array(C), "covs")
write_array(rbind(Z, held), "features")
