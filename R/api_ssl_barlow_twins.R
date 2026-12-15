# ---- Barlow Twins self-supervised learning helpers ----

#' @title Split samples into train/val for self-supervised Barlow Twins
#' @name .ssl_barlow_twins_data_split
#' @keywords internal
#' @noRd
#' @author Gilberto Camara, \email{gilberto.camara@@inpe.br}
#'
#' @description
#' Normalises \code{samples} and performs a train/validation split of sample
#' indices. No pre-computed pairs are built because the self-supervised
#' Barlow Twins method creates views on-the-fly via resampling augmentation.
#'
#' @param samples          \code{sits} tibble of time-series samples.
#' @param validation_split Numeric in (0, 1). Fraction held out for
#'   validation.
#'
#' @return A named list with elements \code{train} and \code{val}. Each
#'   element is itself a list with component \code{feats} (a numeric matrix
#'   of shape \code{[n_split, n_times * n_bands]} — normalized features).
#'
.ssl_barlow_twins_data_split <- function(samples, validation_split) {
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
