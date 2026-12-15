#' @title Shared helpers for self-supervised (SSL) pre-training
#' @name api_ssl
#' @keywords internal
#' @noRd
#' @description
#' Internal helpers shared by the self-supervised pre-training methods
#' (`sits_ssl_lejepa`, `sits_ssl_vicreg`, `sits_barlow_twins`,
#' `sits_contrastive_learning`, `sits_ssl_mae`). They consolidate the
#' boilerplate that surrounds each method's unique dataset, model and loss:
#' the projector head, the luz stub used to expose the encoder to
#' `sits_encode()`, and the training callbacks.
NULL

#' @title Build a projector head for joint-embedding SSL methods
#' @name .ssl_projector_head
#' @keywords internal
#' @noRd
#' @description Builds the 3-layer MLP projector head (Linear + BatchNorm +
#' ReLU, twice, then a final bias-free Linear) shared by LeJEPA, VICReg and
#' Barlow Twins. The final layer has no activation.
#' @param embedding_dim Encoder embedding dimension (projector input).
#' @param proj_dim      Projector hidden/output dimension.
#' @return A `torch::nn_sequential` module.
.ssl_projector_head <- function(embedding_dim, proj_dim) {
    torch::nn_sequential(
        torch::nn_linear(embedding_dim, proj_dim, bias = FALSE),
        torch::nn_batch_norm1d(proj_dim),
        torch::nn_relu(),
        torch::nn_linear(proj_dim, proj_dim, bias = FALSE),
        torch::nn_batch_norm1d(proj_dim),
        torch::nn_relu(),
        torch::nn_linear(proj_dim, proj_dim, bias = FALSE)
    )
}

#' @title Build the luz callback list for SSL training
#' @name .ssl_callbacks
#' @keywords internal
#' @noRd
#' @description Builds the callback list for SSL training: a learning-rate
#' scheduler is always included, and early stopping is added only when
#' validation data is available.
#' @param patience         Early-stopping patience.
#' @param min_delta        Early-stopping minimum delta.
#' @param lr_decay_epochs  Step size for the LR scheduler.
#' @param lr_decay_rate    Gamma for the LR scheduler.
#' @param has_validation   Whether validation data is available.
#' @return A list of `luz` callbacks.
.ssl_callbacks <- function(patience, min_delta, lr_decay_epochs,
                           lr_decay_rate, has_validation) {
    callbacks <- list(
        luz::luz_callback_lr_scheduler(
            torch::lr_step,
            step_size = lr_decay_epochs,
            gamma     = lr_decay_rate
        )
    )
    if (has_validation) {
        callbacks <- c(
            list(luz::luz_callback_early_stopping(
                monitor   = "valid_loss",
                mode      = "min",
                patience  = patience,
                min_delta = min_delta
            )),
            callbacks
        )
    }
    callbacks
}

#' @title Create dummy data to register a luz module structure
#' @name .ssl_stub_data
#' @keywords internal
#' @noRd
#' @description Builds a tiny (<= 10 rows) normalized snapshot of the samples,
#' used only to register a module structure via `luz::fit(..., epochs = 0L)`
#' when wrapping a trained encoder for `sits_encode()`.
#' @param samples  Training samples.
#' @param ml_stats Normalization statistics.
#' @param n_times  Number of time steps.
#' @param n_bands  Number of bands.
#' @return A list with `train_x` (3D array) and `train_y` (numeric labels).
.ssl_stub_data <- function(samples, ml_stats, n_times, n_bands) {
    labels <- .samples_labels(samples)
    code_labels <- seq_along(labels)
    names(code_labels) <- labels
    stub_samples <- samples[seq_len(min(10L, nrow(samples))), ]
    train_samples    <- .predictors(stub_samples)
    feats    <- .pred_features_normalize(
        pred  = train_samples,
        stats = ml_stats
    )
    .pred_features(train_samples) <- feats
    list(
        train_x = array(
            data = as.matrix(.pred_features(train_samples)),
            dim  = c(nrow(train_samples), n_times, n_bands)
        ),
        train_y = unname(code_labels[.pred_references(train_samples)])
    )
}

#' @title Wrap a trained SSL encoder in a luz stub for `sits_encode()`
#' @name .ssl_wrap_encoder
#' @keywords internal
#' @noRd
#' @description Extracts the trained encoder from an SSL model, registers it in
#' a minimal luz module (via a zero-epoch fit) so it is compatible with
#' `sits_encode()`, injects the trained weights and preserves the training
#' records. The projector/head is discarded.
#' @param model      Trained SSL luz model (with `$model$encoder`).
#' @param optimizer  Torch optimizer function.
#' @param n_bands    Number of bands.
#' @param n_labels   Number of labels.
#' @param timeline   Sample timeline.
#' @param stub_data  Stub data from `.ssl_stub_data()`.
#' @return A luz model wrapping the encoder, with training records preserved.
.ssl_wrap_encoder <- function(model, optimizer, n_bands, n_labels, timeline,
                              stub_data) {
    # Avoid a global binding note for the torch-provided 'self'
    self <- NULL
    # Move the trained encoder to CPU
    cpu_mod <- model$model$encoder$to(device = "cpu")
    # Minimal module that just forwards through the encoder
    stub_module <- torch::nn_module(
        "StubModule",
        initialize = function(n_bands, n_labels, timeline, ...) {
            self$model <- cpu_mod
        },
        forward = function(x) {
            self$model(x)
        }
    )
    # Zero-epoch fit just registers the module structure
    torch_model <- luz::setup(
        module    = stub_module,
        loss      = torch::nn_cross_entropy_loss(),
        optimizer = optimizer
    ) |>
        luz::set_hparams(
            n_bands  = n_bands,
            n_labels = n_labels,
            timeline = timeline
        ) |>
        luz::fit(
            data    = list(stub_data[["train_x"]], stub_data[["train_y"]]),
            epochs  = 0L,
            verbose = FALSE
        )
    # Inject trained weights (add "model." prefix to match StubModule)
    cpu_sd <- cpu_mod$state_dict()
    names(cpu_sd) <- paste0("model.", names(cpu_sd))
    torch_model[["model"]]$load_state_dict(cpu_sd)
    # Preserve training records for plot.torch_model
    torch_model[["records"]] <- model[["records"]]
    torch_model
}

#' @title Draw the two index sets of the resampling augmentation
#' @name .ssl_resampling_draw
#' @keywords internal
#' @noRd
#' @author Gilberto Camara, \email{gilberto.camara@@inpe.br}
#' @description
#' Draws two disjoint quarter-balanced index sets of `T / 2` steps each over
#' an upsampled series of `2 * T` steps (Saget et al., 2025). The sequence of
#' random draws is the one of sits 2.0.0, so a seed gives the same views.
#' @param n_times Integer. Number of time steps `T` of the series.
#' @return A list with `idx1` and `idx2`, sorted integer vectors.
.ssl_resampling_draw <- function(n_times) {
    t_up         <- 2L * n_times
    t_sub        <- as.integer(n_times %/% 2)
    per_quarter  <- as.integer(t_sub %/% 4)
    quarter_size <- as.integer(t_up %/% 4)

    quarters <- purrr::map(0:3, function(j) {
        start <- j * quarter_size + 1L
        end   <- min((j + 1L) * quarter_size, t_up)
        seq.int(start, end)
    })

    # One sel1 draw, then one sel2 draw, per quarter in order
    sels <- purrr::map(quarters, function(q) {
        sel1 <- sort(sample(q, per_quarter))
        remain <- setdiff(q, sel1)
        sel2 <- sort(sample(remain, per_quarter))
        list(sel1 = sel1, sel2 = sel2)
    })
    idx1 <- as.integer(unlist(purrr::map(sels, function(s) s$sel1)))
    idx2 <- as.integer(unlist(purrr::map(sels, function(s) s$sel2)))

    # Fill remaining slots from leftover indices
    used     <- union(idx1, idx2)
    leftover <- setdiff(seq_len(t_up), used)
    need1    <- t_sub - length(idx1)
    need2    <- t_sub - length(idx2)
    if (need1 + need2 > 0L && length(leftover) > 0L) {
        extra <- sample(leftover, min(need1 + need2, length(leftover)))
        if (need1 > 0L) {
            n_take <- min(need1, length(extra))
            idx1   <- sort(c(idx1, extra[seq_len(n_take)]))
            extra  <- extra[-seq_len(n_take)]
        }
        if (need2 > 0L && length(extra) > 0L) {
            n_take <- min(need2, length(extra))
            idx2   <- sort(c(idx2, extra[seq_len(n_take)]))
        }
    }
    list(idx1 = idx1, idx2 = idx2)
}

#' @title Row-wise linear interpolation, equal to `stats::approx()`
#' @name .ssl_interp_rows
#' @keywords internal
#' @noRd
#' @author Rolf Simoes, \email{rolfsimoes@@gmail.com}
#' @description
#' Interpolates many series at once with the arithmetic of
#' `stats::approx(x, y, xout = v, rule = 2)` for strictly increasing `x`, so
#' the values are identical in double precision where R is built without
#' fused multiply-add, as on x86-64.
#' @param x Numeric matrix `[n_rows, n]`, one increasing knot vector per row.
#' @param v Numeric matrix `[n_rows, m]`, the points to interpolate at.
#' @param y List of numeric matrices `[n_rows, n]`, one per band.
#' @return A list of numeric matrices `[n_rows, m]`, one per band.
.ssl_interp_rows <- function(x, v, y) {
    n      <- ncol(x)
    n_rows <- nrow(x)
    # Knots <= v give the bracket that the bisection of approx() finds
    n_below <- purrr::reduce(
        purrr::map(seq_len(n), function(j) x[, j] <= v),
        `+`
    )
    lo <- as.vector(pmax(pmin(n_below, n - 1L), 1L))
    rows  <- rep(seq_len(n_rows), times = ncol(v))
    at_lo <- cbind(rows, lo)
    at_hi <- cbind(rows, lo + 1L)
    pick  <- function(mat, at) matrix(mat[at], nrow = n_rows)
    x_lo  <- pick(x, at_lo)
    x_hi  <- pick(x, at_hi)
    below <- v < x[, 1L]
    above <- v > x[, n]
    purrr::map(y, function(y_k) {
        y_lo <- pick(y_k, at_lo)
        y_hi <- pick(y_k, at_hi)
        # Parentheses fix the order of the floating point operations
        out <- y_lo + (y_hi - y_lo) * ((v - x_lo) / (x_hi - x_lo))
        out <- ifelse(v == x_lo, y_lo, out)
        out <- ifelse(v == x_hi, y_hi, out)
        out <- ifelse(below, y_k[, 1L], out)
        ifelse(above, y_k[, n], out)
    })
}

#' @title Torch Dataset with resampling augmentation for joint-embedding SSL
#' @name .ssl_resampling_dataset
#' @keywords internal
#' @noRd
#' @author Gilberto Camara, \email{gilberto.camara@@inpe.br}
#' @author Rolf Simoes, \email{rolfsimoes@@gmail.com}
#'
#' @description
#' A \code{torch::dataset} shared by the Barlow Twins, VICReg and LeJEPA
#' pre-training methods. A batch holds two views of each series, made with
#' the resampling strategy of Saget et al. (2025): the series is upsampled to
#' `2 * T` steps, two disjoint quarter-balanced subsequences of `T / 2` steps
#' are drawn, and each is resampled back to `T` steps. The views of the whole
#' batch are computed on arrays. For the same random state they equal, in
#' float32, the views that sits 2.0.0 built one series at a time.
#'
#' A batch is a list with:
#' \describe{
#'   \item{\code{x}}{A \code{float} tensor of shape
#'     \code{[batch, 2, n_times, n_bands]}.}
#'   \item{\code{y}}{A zero tensor of shape \code{[batch, 1]} (dummy target;
#'     the losses ignore it).}
#' }
#'
#' @param split   List with element \code{feats}, a numeric matrix of shape
#'   \code{[n_samples, n_times * n_bands]}.
#' @param n_times Integer. Number of time steps in the time series.
#'
#' @return A \code{torch::dataset} object compatible with
#'   \code{torch::dataloader}.
#' @references
#' Saget, A., Lafabregue, B., Cornuejols, A., & Gancarski, P. (2025).
#' Resampling Augmentation for Time Series Contrastive Learning: Application to
#' Remote Sensing. arXiv:2506.18587.
.ssl_resampling_dataset <- torch::dataset(
    name = ".SSLResamplingDataset",

    initialize = function(split, n_times) {
        self$feats   <- split[["feats"]]
        self$n_times <- as.integer(n_times)
        self$n_bands <- as.integer(ncol(split[["feats"]]) / n_times)
    },

    .getbatch = function(i) {
        nt     <- self$n_times
        nb     <- self$n_bands
        n_rows <- length(i)
        t_up   <- 2L * nt

        # Column t + (k - 1) * nt of a row is time t of band k
        bands <- purrr::map(seq_len(nb), function(k) {
            self$feats[i, (k - 1L) * nt + seq_len(nt), drop = FALSE]
        })

        # Step 1: upsample to 2T steps; same knots and points in every row
        up_idx <- seq(1, nt, length.out = t_up)
        up <- .ssl_interp_rows(
            x = matrix(rep(seq_len(nt), each = n_rows), nrow = n_rows),
            v = matrix(rep(up_idx, each = n_rows), nrow = n_rows),
            y = bands
        )

        # Step 2: draw the indices series by series, in the order of i
        draws <- purrr::map(seq_len(n_rows), function(b) {
            .ssl_resampling_draw(nt)
        })
        target <- matrix(rep(seq_len(nt), each = n_rows), nrow = n_rows)

        # Step 3: resample each subsequence back to T steps
        view_of <- function(which_idx) {
            # Every draw holds T %/% 2 indices, so the rows do not recycle
            sub_idx <- matrix(
                unlist(purrr::map(draws, function(d) d[[which_idx]])),
                nrow = n_rows, byrow = TRUE
            )
            # Indices are sorted, so the first and last are min and max
            first <- sub_idx[, 1L]
            rng   <- sub_idx[, ncol(sub_idx)] - first
            rng[rng == 0] <- 1
            rescaled <- (sub_idx - first) / rng * (nt - 1) + 1
            rows <- rep(seq_len(n_rows), times = ncol(sub_idx))
            at   <- cbind(rows, as.vector(sub_idx))
            sub  <- purrr::map(up, function(up_k) {
                matrix(up_k[at], nrow = n_rows)
            })
            out <- .ssl_interp_rows(x = rescaled, v = target, y = sub)
            torch::torch_tensor(
                array(unlist(out), dim = c(n_rows, nt, nb)),
                dtype = torch::torch_float()
            )
        }

        list(
            x = torch::torch_stack(
                list(view_of("idx1"), view_of("idx2")),
                dim = 2L
            ),
            y = torch::torch_zeros(c(n_rows, 1L), dtype = torch::torch_float())
        )
    },

    .getitem = function(i) {
        # An item has no batch dimension, as torch datasets expect
        batch <- self$.getbatch(i)
        list(x = batch[["x"]][1L, , , ], y = batch[["y"]][1L, ])
    },

    .length = function() {
        nrow(self$feats)
    }
)
