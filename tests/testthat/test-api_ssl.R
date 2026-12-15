# The two index sets of one series as sits 2.0.0 draws them with sample()
.test_api_ssl_draws <- function(n_times) {
    t_up <- 2L * n_times
    t_sub <- as.integer(n_times %/% 2)
    per_quarter <- as.integer(t_sub %/% 4)
    quarter_size <- as.integer(t_up %/% 4)
    quarters <- purrr::map(0:3, function(j) {
        start <- j * quarter_size + 1L
        end <- min((j + 1L) * quarter_size, t_up)
        seq.int(start, end)
    })
    idx1 <- integer(0)
    idx2 <- integer(0)
    for (q in quarters) {
        sel1 <- sort(sample(q, per_quarter))
        remain <- setdiff(q, sel1)
        sel2 <- sort(sample(remain, per_quarter))
        idx1 <- c(idx1, sel1)
        idx2 <- c(idx2, sel2)
    }
    used <- union(idx1, idx2)
    leftover <- setdiff(seq_len(t_up), used)
    need1 <- t_sub - length(idx1)
    need2 <- t_sub - length(idx2)
    if (need1 + need2 > 0L && length(leftover) > 0L) {
        extra <- sample(leftover, min(need1 + need2, length(leftover)))
        if (need1 > 0L) {
            n_take <- min(need1, length(extra))
            idx1 <- sort(c(idx1, extra[seq_len(n_take)]))
            extra <- extra[-seq_len(n_take)]
        }
        if (need2 > 0L && length(extra) > 0L) {
            n_take <- min(need2, length(extra))
            idx2 <- sort(c(idx2, extra[seq_len(n_take)]))
        }
    }
    list(idx1 = as.integer(idx1), idx2 = as.integer(idx2))
}

test_that("SSL resampling - a batch holds the views of 2.0.0", {
    # The views of one series as sits 2.0.0 draws them, one at a time
    .test_api_ssl_views <- function(ts_mat) {
        n_times <- nrow(ts_mat)
        n_bands <- ncol(ts_mat)
        t_up <- 2L * n_times
        orig_idx <- seq_len(n_times)
        up_idx <- seq(1, n_times, length.out = t_up)
        up_mat <- matrix(0, nrow = t_up, ncol = n_bands)
        purrr::walk(seq_len(n_bands), function(b) {
            up_mat[, b] <<- stats::approx(
                orig_idx, ts_mat[, b], xout = up_idx, rule = 2
            )$y
        })
        draws <- .test_api_ssl_draws(n_times)
        resample_to_t <- function(sub_idx) {
            sub_mat <- up_mat[sub_idx, , drop = FALSE]
            rng <- max(sub_idx) - min(sub_idx)
            if (rng == 0) rng <- 1
            rescaled <- (sub_idx - min(sub_idx)) / rng * (n_times - 1) + 1
            out <- matrix(0, nrow = n_times, ncol = n_bands)
            purrr::walk(seq_len(n_bands), function(b) {
                out[, b] <<- stats::approx(
                    rescaled, sub_mat[, b], xout = seq_len(n_times), rule = 2
                )$y
            })
            out
        }
        list(
            view1 = resample_to_t(draws$idx1),
            view2 = resample_to_t(draws$idx2)
        )
    }
    # T = 23 fills leftover slots; T = 8 fills none
    purrr::walk(c(23L, 8L), function(n_times) {
        n_bands <- 2L
        set.seed(1L)
        feats <- matrix(stats::rnorm(7L * n_times * n_bands), nrow = 7L)
        idx <- c(5L, 2L, 7L, 1L)
        set.seed(1022017L)
        views <- purrr::map(idx, function(i) {
            .test_api_ssl_views(
                matrix(feats[i, ], nrow = n_times, ncol = n_bands)
            )
        })
        seed_views <- get(".Random.seed", envir = globalenv())

        ds <- .ssl_resampling_dataset(
            split = list(feats = feats),
            n_times = n_times
        )
        expect_equal(ds$.length(), 7L)
        set.seed(1022017L)
        batch <- ds$.getbatch(idx)
        # The batch draws as many numbers as the views, in the same order
        expect_identical(get(".Random.seed", envir = globalenv()), seed_views)

        x <- torch::as_array(batch$x)
        expect_identical(dim(x), c(4L, 2L, n_times, n_bands))
        purrr::iwalk(views, function(v, k) {
            # The values of 2.0.0 as the float32 tensor of its items held
            expect_identical(x[k, 1L, , ], torch::as_array(
                torch::torch_tensor(v$view1, dtype = torch::torch_float())
            ))
            expect_identical(x[k, 2L, , ], torch::as_array(
                torch::torch_tensor(v$view2, dtype = torch::torch_float())
            ))
        })
        y <- torch::as_array(batch$y)
        expect_identical(dim(y), c(4L, 1L))
        expect_true(all(y == 0))
    })
})

test_that("SSL resampling - a dataloader gives two-view batches", {
    set.seed(1L)
    feats <- matrix(stats::rnorm(7L * 23L * 2L), nrow = 7L)
    ds <- .ssl_resampling_dataset(split = list(feats = feats), n_times = 23L)
    dl <- torch::dataloader(ds, batch_size = 3L, shuffle = TRUE)
    iter <- torch::dataloader_make_iter(dl)
    batches <- purrr::map(seq_len(length(dl)), function(k) {
        torch::dataloader_next(iter)
    })
    expect_identical(
        purrr::map(batches, function(b) as.integer(b$x$shape)),
        list(c(3L, 2L, 23L, 2L), c(3L, 2L, 23L, 2L), c(1L, 2L, 23L, 2L))
    )
    expect_identical(
        purrr::map(batches, function(b) as.integer(b$y$shape)),
        list(c(3L, 1L), c(3L, 1L), c(1L, 1L))
    )
})

test_that("SSL resampling - the C++ draws of a batch are those of 2.0.0", {
    # T = 3, 5 and 23 fill leftover slots; T = 8 and T = 24 fill none
    purrr::walk(c(3L, 5L, 8L, 23L, 24L), function(n_times) {
        purrr::walk(seq_len(50L), function(seed) {
            set.seed(seed)
            draws <- purrr::map(seq_len(5L), function(k) {
                .test_api_ssl_draws(n_times)
            })
            seed_r <- get(".Random.seed", envir = globalenv())
            set.seed(seed)
            batch <- C_ssl_resampling_draws(5L, n_times)
            # The batch draws as many numbers as the series, in the same order
            expect_identical(get(".Random.seed", envir = globalenv()), seed_r)
            expect_identical(
                batch$idx1, do.call(rbind, purrr::map(draws, "idx1"))
            )
            expect_identical(
                batch$idx2, do.call(rbind, purrr::map(draws, "idx2"))
            )
        })
    })
})
