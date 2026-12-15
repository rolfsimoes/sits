# ---- VICReg self-supervised learning helpers ----

#' @title Split samples into train/val for VICReg pre-training
#' @name .vicreg_data_split
#' @keywords internal
#' @noRd
#' @author Gilberto Camara, \email{gilberto.camara@@inpe.br}
#'
#' @description
#' Normalises \code{samples} and performs a train/validation split of sample
#' indices. No pre-computed pairs are built because VICReg creates
#' views on-the-fly via time-warping augmentation.
#'
#' @param samples          \code{sits} tibble of time-series samples.
#' @param validation_split Numeric in (0, 1). Fraction held out for
#'   validation.
#'
#' @return A named list with elements \code{train} and \code{val}. Each
#'   element is itself a list with components:
#'   \describe{
#'     \item{\code{feats}}{Numeric matrix of shape
#'       \code{[n_split, n_times * n_bands]} — normalized features.}
#'   }
#'
.vicreg_data_split <- function(samples, validation_split) {
    # Compute normalization statistics and build normalized feature matrix
    ml_stats <- .samples_stats(samples)
    preds    <- .predictors(samples)
    # [n, n_times*n_bands]
    feats    <- .pred_features_normalize(preds, stats = ml_stats)

    n_samples <- nrow(feats)

    # Train / validation split
    idx   <- sample.int(n_samples)
    n_val <- floor(length(idx) * validation_split)
    if (n_val > 0L) {
        val_idx   <- idx[seq_len(n_val)]
        train_idx <- idx[-seq_len(n_val)]
    } else {
        val_idx   <- integer(0L)
        train_idx <- idx
    }

    list(
        train = list(feats = feats[train_idx, , drop = FALSE]),
        val   = list(feats = feats[val_idx,   , drop = FALSE])
    )
}

#' @title Extract off-diagonal elements of a square tensor
#' @name .vicreg_off_diagonal
#' @keywords internal
#' @noRd
#'
#' @description
#' Returns a 1-D tensor containing every element of the square matrix
#' \code{x} that is \emph{not} on the main diagonal.  Used by the VICReg
#' covariance regularization term.
#'
#' The implementation mirrors the reference \code{off_diagonal()} function
#' from the Facebook Research VICReg codebase: flatten, drop the last
#' element, reshape to \code{(n-1, n+1)}, take columns \code{2:(n+1)},
#' and flatten again.
#'
#' @param x A square \code{torch_tensor} of shape \code{[n, n]}.
#'
#' @return A 1-D \code{torch_tensor} of length \code{n*(n-1)}.
#'
.vicreg_off_diagonal <- function(x) {
    n <- x$size(1)
    x$flatten()[1:(n * n - 1)]$view(c(n - 1L, n + 1L))[, 2:(n + 1)]$flatten()
}
