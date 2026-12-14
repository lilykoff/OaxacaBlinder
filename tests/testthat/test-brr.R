# Small simulated survey design: `n_strata` strata, `psu_per` PSUs in each
# (PSU labels repeat across strata, as in NHANES), `m` rows per PSU.
make_brr_data <- function(n_strata = 15, psu_per = 2, m = 30, seed = 1) {
  set.seed(seed)
  d <- expand.grid(psu = seq_len(psu_per), strata = seq_len(n_strata))
  d <- d[rep(seq_len(nrow(d)), each = m), ]
  rownames(d) <- NULL
  n <- nrow(d)
  d$id <- seq_len(n)
  d$g <- rbinom(n, 1, 0.5)
  d$x1 <- rnorm(n) + 0.4 * d$g
  d$x2 <- rnorm(n)
  d$y <- 2 + d$x1 + 0.5 * d$x2 + d$g + rnorm(n)
  d$weight <- exp(rnorm(n, 0, 0.3))
  d
}

test_that("hadamard_matrix() builds Hadamard matrices", {
  for (n in c(4, 8, 12, 16, 20, 24, 32)) {
    H <- hadamard_matrix(n)
    expect_equal(dim(H), c(n, n))
    expect_true(all(H %in% c(-1, 1)))
    expect_equal(H %*% t(H), n * diag(n), ignore_attr = TRUE)
  }
})

test_that("hadamard_matrix() rejects unsupported orders", {
  expect_error(hadamard_matrix(6), "multiple of 4")
  expect_error(hadamard_matrix(28), "No Hadamard construction")
})

test_that("hadamard_for_strata() returns a usable matrix", {
  expect_equal(nrow(hadamard_for_strata(3)), 4)
  expect_equal(nrow(hadamard_for_strata(15)), 16)
  expect_equal(nrow(hadamard_for_strata(16)), 20)  # needs n_strata + 1 columns
  expect_equal(nrow(hadamard_for_strata(27)), 32)  # 28 has no construction here

  for (h in c(3, 10, 15, 16, 27)) {
    H <- hadamard_for_strata(h)
    expect_gte(ncol(H), h + 1)
    expect_equal(H %*% t(H), nrow(H) * diag(nrow(H)), ignore_attr = TRUE)
  }
})

test_that("Hadamard BRR replicates are balanced", {
  d <- make_brr_data()
  draw <- make_bootstrap_sampler(d, "brr_hadamard", "weight", "strata", "psu")
  R <- attr(draw, "n_replicates")
  expect_equal(R, 16)

  reps <- lapply(seq_len(R), function(i) draw())

  for (rp in reps) {
    # exactly one PSU kept in every stratum
    kept_psus <- unique(rp[c("strata", "psu")])
    expect_equal(nrow(kept_psus), 15)
    expect_true(all(table(kept_psus$strata) == 1))
    # kept PSUs get doubled weights
    expect_equal(rp$weight, 2 * d$weight[match(rp$id, d$id)])
  }

  # R x n indicator of whether each row is in each replicate
  kept <- t(vapply(reps, function(rp) d$id %in% rp$id, logical(nrow(d))))

  # every PSU is kept in exactly half of the replicates
  expect_true(all(colSums(kept) == R / 2))

  # so the average replicate weight of every row equals its original weight
  w_rep <- kept * matrix(2 * d$weight, nrow = R, ncol = nrow(d), byrow = TRUE)
  expect_equal(colMeans(w_rep), d$weight)

  # choices across strata are orthogonal (+/- 1 coding of the PSU kept)
  first_psu_rows <- which(d$psu == 1 & !duplicated(d$strata))
  choice <- kept[, first_psu_rows] * 2 - 1
  expect_equal(colSums(choice), rep(0, 15), ignore_attr = TRUE)
  expect_equal(crossprod(choice), R * diag(15), ignore_attr = TRUE)
})

test_that("Hadamard BRR sampler is deterministic and cycles", {
  d <- make_brr_data()
  draw <- make_bootstrap_sampler(d, "brr_hadamard", "weight", "strata", "psu")
  R <- attr(draw, "n_replicates")
  first <- draw()
  for (i in seq_len(R - 1)) draw()
  again <- draw() # replicate R + 1 is replicate 1 again
  expect_equal(again$id, first$id)
  expect_equal(again$weight, first$weight)

  draw2 <- make_bootstrap_sampler(d, "brr_hadamard", "weight", "strata", "psu")
  expect_equal(draw2()$id, first$id)
})

test_that("random BRR keeps one PSU per stratum with scaled weights", {
  d <- make_brr_data()
  set.seed(10)
  draw <- make_bootstrap_sampler(d, "brr_random", "weight", "strata", "psu")
  for (i in 1:5) {
    rp <- draw()
    kept_psus <- unique(rp[c("strata", "psu")])
    expect_equal(nrow(kept_psus), 15)
    expect_true(all(table(kept_psus$strata) == 1))
    expect_equal(rp$weight, 2 * d$weight[match(rp$id, d$id)])
  }

  # reproducible given the seed
  set.seed(10)
  a <- make_bootstrap_sampler(d, "brr_random", "weight", "strata", "psu")()
  set.seed(10)
  b <- make_bootstrap_sampler(d, "brr_random", "weight", "strata", "psu")()
  expect_equal(a$id, b$id)
})

test_that("BRR samplers handle strata without exactly 2 PSUs", {
  d3 <- make_brr_data(psu_per = 3)
  expect_warning(
    draw <- make_bootstrap_sampler(d3, "brr_random", "weight", "strata", "psu"),
    "exactly 2 PSUs"
  )
  rp <- draw()
  expect_equal(nrow(unique(rp[c("strata", "psu")])), 15)
  expect_equal(rp$weight, 3 * d3$weight[match(rp$id, d3$id)])

  expect_error(
    make_bootstrap_sampler(d3, "brr_hadamard", "weight", "strata", "psu"),
    "exactly 2 PSUs"
  )
})

test_that("the resample sampler resamples rows", {
  d <- make_brr_data()
  set.seed(1)
  rp <- make_bootstrap_sampler(d, "resample")()
  expect_equal(nrow(rp), nrow(d))
  expect_equal(names(rp), names(d))
  expect_true(all(rp$id %in% d$id))
})

test_that("OaxacaBlinderDecomp runs Hadamard BRR deterministically", {
  d <- make_brr_data()
  run <- function(...) {
    OaxacaBlinderDecomp(
      y ~ x1 + x2 | g, d,
      type = "threefold", weights = "weight",
      bootstrap_method = "brr_hadamard", strata = "strata", psu = "psu",
      ...
    )
  }
  a <- run()
  b <- run()

  expect_equal(nrow(a$bootstraps$dists$overall[[1]]), 16)
  expect_equal(a$bootstraps$overall, b$bootstraps$overall)
  expect_equal(a$bootstraps$varlevel, b$bootstraps$varlevel)
  expect_equal(a$meta$bootstrap_method, "brr_hadamard")

  # the bootstrap method does not change the point estimates
  plain <- OaxacaBlinderDecomp(
    y ~ x1 + x2 | g, d, type = "threefold", weights = "weight"
  )
  expect_equal(a$overall, plain$overall)
  expect_equal(a$varlevel, plain$varlevel)

  # n_bootstraps is ignored, with a message
  expect_message(run(n_bootstraps = 50), "ignored")
})

test_that("OaxacaBlinderDecomp runs random BRR reproducibly", {
  d <- make_brr_data()
  run <- function() {
    set.seed(99)
    OaxacaBlinderDecomp(
      y ~ x1 + x2 | g, d,
      type = "threefold", weights = "weight",
      bootstrap_method = "brr_random", strata = "strata", psu = "psu",
      n_bootstraps = 20
    )
  }
  a <- run()
  b <- run()
  expect_equal(nrow(a$bootstraps$dists$overall[[1]]), 20)
  expect_equal(a$bootstraps$overall, b$bootstraps$overall)
})

test_that("BRR options are validated", {
  d <- make_brr_data()
  fml <- y ~ x1 + x2 | g

  expect_error(
    OaxacaBlinderDecomp(
      fml, d, bootstrap_method = "brr_hadamard", strata = "strata", psu = "psu"
    ),
    "requires `weights`", fixed = TRUE
  )
  expect_error(
    OaxacaBlinderDecomp(
      fml, d, weights = "weight", bootstrap_method = "brr_hadamard",
      strata = "nope", psu = "psu"
    ),
    "`strata`", fixed = TRUE
  )
  expect_error(
    OaxacaBlinderDecomp(
      fml, d, weights = "weight", bootstrap_method = "brr_random",
      strata = "strata"
    ),
    "`psu`", fixed = TRUE
  )

  d_na <- d
  d_na$psu[1] <- NA
  expect_error(
    OaxacaBlinderDecomp(
      fml, d_na, weights = "weight", bootstrap_method = "brr_hadamard",
      strata = "strata", psu = "psu"
    ),
    "missing values"
  )

  expect_error(
    OaxacaBlinderDecomp(fml, d, bootstrap_method = "not_a_method")
  )
})

test_that("print shows the bootstrap type only for non-default methods", {
  d <- make_brr_data()

  fit_had <- OaxacaBlinderDecomp(
    y ~ x1 + x2 | g, d,
    type = "threefold", weights = "weight",
    bootstrap_method = "brr_hadamard", strata = "strata", psu = "psu"
  )
  expect_output(print(fit_had), "Bootstrap Type: brr_hadamard", fixed = TRUE)

  set.seed(1)
  fit_default <- OaxacaBlinderDecomp(
    y ~ x1 + x2 | g, d,
    type = "threefold", n_bootstraps = 5
  )
  expect_false(any(grepl("Bootstrap Type", capture.output(print(fit_default)))))

  fit_none <- OaxacaBlinderDecomp(y ~ x1 + x2 | g, d, type = "threefold")
  expect_false(any(grepl("Bootstrap Type", capture.output(print(fit_none)))))
})

test_that("print output for Hadamard BRR hasn't changed", {
  # Hadamard BRR is deterministic, and print() contains no numbers,
  # so this snapshot is stable across platforms
  d <- make_brr_data()
  fit <- OaxacaBlinderDecomp(
    y ~ x1 + x2 | g, d,
    type = "threefold", weights = "weight",
    bootstrap_method = "brr_hadamard", strata = "strata", psu = "psu"
  )
  expect_snapshot(print(fit))
})
