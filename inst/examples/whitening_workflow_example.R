
############################################################
# Example: Whitening simulated EEG epochs (trials x channels)
############################################################

# This script demonstrates how to:
#  1) Simulate correlated EEG-like data (trials x channels)
#  2) Fit a whitening model on training data
#  3) Apply whitening to train/test
#  4) Check whitening quality
#  5) Invert the transform (unwhiten) for interpretation

set.seed(123)

# ----------------------------------------------------------
# Simulate EEG-like data: 64 channels, AR(1)-like covariance
# ----------------------------------------------------------
n_train <- 200L   # number of training trials/epochs
n_test  <- 50L    # number of test trials
n_chan  <- 64L    # number of EEG channels

# Spatial covariance: channels with stronger correlation to neighbors
rho    <- 0.8
Sigma  <- stats::toeplitz(rho ^ (0:(n_chan - 1L)))  # 64 x 64
chol_S <- chol(Sigma)

# R returns an upper triangular factor with t(chol_S) %*% chol_S = Sigma.
# Trials are rows, so multiplying on the right by chol_S gives covariance Sigma.
Z_train <- matrix(stats::rnorm(n_train * n_chan), n_train, n_chan)
Z_test  <- matrix(stats::rnorm(n_test  * n_chan), n_test,  n_chan)

X_train <- Z_train %*% chol_S  # training EEG features (trials x channels)
X_test  <- Z_test  %*% chol_S  # test EEG features

colnames(X_train) <- paste0("Ch", seq_len(n_chan))
colnames(X_test)  <- colnames(X_train)

# ----------------------------------------------------------
# Fit whitening on training data and apply to train/test
# ----------------------------------------------------------
# Use the empirical covariance without shrinkage for this full-rank example.
wmod <- eegwhiten::whiten_model(X_train, center = TRUE, method = "ZCA", lambda = 0)

Xw_train <- stats::predict(wmod, X_train)  # whitened training data
Xw_test  <- stats::predict(wmod, X_test)   # whitened test data

# ----------------------------------------------------------
# Check whitening quality on training data
# ----------------------------------------------------------
diag_res <- eegwhiten::check_whitening(Xw_train)
diag_res$diag_range    # both endpoints should be near 1
diag_res$offdiag_frob  # should be near 0
# The held-out sample uses the training transform. Its covariance can differ.

# ----------------------------------------------------------
# Optional: invert the transform (unwhiten)
# ----------------------------------------------------------
X_train_recon <- eegwhiten::unwhiten(wmod, Xw_train)

# Mean squared reconstruction error per channel
mse <- colMeans((X_train_recon - X_train) ^ 2)
summary(mse)

# If whitening model is numerically stable and invertible,
# MSE should be close to zero (up to floating-point precision).
