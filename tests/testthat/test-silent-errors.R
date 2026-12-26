library(fdid)

# Estimates that used to be off with no warning (issue #4)

# Small panel: X1 is skewed and in large units, and shifts the outcome trend
make_panel <- function(seed = 1, N = 200, periods = 5, ncl = 20) {
  set.seed(seed)
  cl  <- rep(seq_len(ncl), length.out = N)
  inc <- exp(rnorm(N, 10, 1) + rnorm(ncl, sd = 0.3)[cl])
  x2  <- rnorm(N)
  G   <- rbinom(N, 1, plogis(0.6 * (log(inc) - 10)))
  d   <- expand.grid(id = seq_len(N), t = seq_len(periods))
  i   <- d$id
  shock <- matrix(rnorm(ncl * periods), ncl, periods)
  d$Y  <- rnorm(N)[i] + 0.3 * d$t * (log(inc[i]) - 10) + G[i] * (d$t >= 4) +
    shock[cbind(cl[i], d$t)] + rnorm(nrow(d), sd = 0.5)
  d$X1 <- inc[i]; d$X2 <- x2[i]; d$G <- G[i]; d$CL <- paste0("c", cl[i])
  d
}
prep <- function(d, cluster = NULL, ...) {
  fdid_prepare(d, Y_label = "Y", X_labels = c("X1", "X2"), G_label = "G",
               unit_label = "id", time_label = "t", cluster_label = cluster, ...)
}
panel <- make_panel()
wide  <- prep(panel)

# ---- 1. entropy balancing ------------------------------------------------

test_that("ebal: the estimate does not depend on the units of a covariate", {
  est <- sapply(c(1e-4, 1, 1e3), function(k) {
    z <- wide; z$x1 <- z$x1 * k
    expect_no_warning(
      f <- fdid(z, tr_period = 4:5, ref_period = 3, method = "ebal", target.pop = "1"))
    f$est$event$Estimate
  })
  expect_equal(est[2], est[1], tolerance = 1e-6)
  expect_equal(est[3], est[1], tolerance = 1e-6)
})

test_that("ebal: a balance that cannot be computed stops with a clear message", {
  z <- wide
  z$x1 <- rnorm(nrow(z)) + 10 * z$G   # no overlap: no weights can balance x1
  expect_error(
    fdid(z, tr_period = 4:5, ref_period = 3, method = "ebal", target.pop = "1"),
    "Entropy balancing failed")
})

test_that("ebal: bootstrap and jackknife keep the point estimate", {
  z <- wide[1:80, ]
  z$x1 <- log(z$x1)
  run <- function(...) {
    fdid(z, tr_period = 4, ref_period = 3, entire_period = 3:4,
         method = "ebal", target.pop = "1", ...)
  }
  r <- run()
  set.seed(1)
  expect_no_warning(b <- run(vartype = "bootstrap", nsims = 20))
  expect_no_warning(j <- run(vartype = "jackknife"))
  expect_equal(b$est$event$Estimate, r$est$event$Estimate)
  expect_equal(j$est$event$Estimate, r$est$event$Estimate)
  expect_true(b$est$event$Std.Error > 0 && j$est$event$Std.Error > 0)
})
