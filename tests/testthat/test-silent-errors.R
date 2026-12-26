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

test_that("ebal: matches exact balance, not ebalance()'s loose default", {
  X  <- scale(as.matrix(wide[, c("x1", "x2")]))
  e  <- ebal::ebalance(wide$G == 1, X, constraint.tolerance = 1e-8)
  wt <- ifelse(wide$G == 1, 1, 0); wt[wide$G == 0] <- e$w
  y  <- (wide$Y_4 + wide$Y_5) / 2 - wide$Y_3
  f  <- fdid(wide, tr_period = 4:5, ref_period = 3, method = "ebal", target.pop = "1")
  expect_equal(f$est$event$Estimate, unname(coef(lm(y ~ wide$G, weights = wt))[2]),
               tolerance = 1e-6)
})

test_that("ebal: warns, naming the estimates, when exact balance is not reached", {
  # x1 can be balanced only approximately
  set.seed(11)
  z <- wide[1:60, ]
  x <- rnorm(60)
  z$G  <- rbinom(60, 1, plogis(3 * x))
  z$x1 <- exp(2 * x)
  z$x2 <- NULL
  run <- function(...) {
    fdid(z, tr_period = 4:5, ref_period = 3, method = "ebal", target.pop = "1", ...)
  }
  w <- capture_warnings(f <- run())
  expect_length(w, 1)
  expect_match(w, "did not converge")
  expect_match(w, "event, 1, 2, 4, 5, pre", fixed = TRUE)
  expect_true(is.finite(f$est$event$Estimate))

  # replicates that fail are counted, not silently used
  set.seed(1)
  w <- capture_warnings(run(vartype = "bootstrap", nsims = 10))
  expect_length(w, 2)
  expect_match(w[2], "did not converge in [0-9]+ bootstrap replicates")
})

# ---- 2. aipw: clusters and propensity scores -----------------------------

test_that("aipw: cluster_label gives grf's cluster-robust standard error", {
  wc <- prep(panel, cluster = "CL")
  y  <- (wc$Y_4 + wc$Y_5) / 2 - wc$Y_3
  set.seed(3)
  f  <- fdid(wc, tr_period = 4:5, ref_period = 3, entire_period = 3:5, method = "aipw")
  set.seed(3)
  cf <- grf::causal_forest(wc[, c("x1", "x2")], y, wc$G,
                           clusters = as.integer(factor(wc$c)))
  by_hand <- grf::average_treatment_effect(cf, target.sample = "all", method = "AIPW")
  expect_equal(f$est$event$Estimate,  by_hand[["estimate"]])
  expect_equal(f$est$event$Std.Error, by_hand[["std.err"]])
  expect_equal(f$ps, as.numeric(cf$W.hat))
})

test_that("aipw: without a cluster, ps is the forest's own propensity score", {
  y <- (wide$Y_4 + wide$Y_5) / 2 - wide$Y_3
  set.seed(3)
  f <- fdid(wide, tr_period = 4:5, ref_period = 3, entire_period = 3:5, method = "aipw")
  set.seed(3)
  cf <- grf::causal_forest(wide[, c("x1", "x2")], y, wide$G)
  by_hand <- grf::average_treatment_effect(cf, target.sample = "all", method = "AIPW")
  expect_equal(f$est$event$Estimate,  by_hand[["estimate"]])
  expect_equal(f$est$event$Std.Error, by_hand[["std.err"]])
  expect_equal(f$ps, as.numeric(cf$W.hat))
})

# ---- 3. missing_data = "available" ---------------------------------------

test_that("available: event and dynamic estimates for one year agree", {
  holes <- wide
  set.seed(5)
  holes$Y_4[sample(nrow(holes), 40)] <- NA
  used <- !is.na(holes$Y_4)
  run <- function(z, m, tp) {
    set.seed(7)
    fdid(z, tr_period = 4, ref_period = 3, entire_period = 3:4, method = m,
         target.pop = tp, missing_data = "available")
  }
  for (cfg in list(c("did", "all"), c("ols1", "all"), c("ols2", "all"), c("ols2", "1"),
                   c("ebal", "1"), c("ipw", "all"))) {
    f <- run(holes, cfg[1], cfg[2])
    expect_equal(f$est$event$Estimate, f$dynamic["4", "Estimate"],
                 label = paste(cfg, collapse = " "))
  }
  for (m in c("ipw", "aipw")) {
    f <- run(holes, m, "all")
    g <- run(holes[used, ], m, "all")
    expect_equal(f$est$event, g$est$event)
    # ps lines up with G, and is NA for the units that were not used
    expect_length(f$ps, length(f$G))
    expect_identical(is.na(f$ps), !used)
    expect_equal(f$ps[used], g$ps)
    grDevices::pdf(NULL)
    expect_invisible(plot(f, type = "overlap"))
    grDevices::dev.off()
  }
})

# ---- 4. fdid_prepare(): G or cluster that changes within a unit ----------

test_that("fdid_prepare stops and names the units when G or the cluster changes", {
  d <- panel
  d$G[d$id %in% c(7, 12) & d$t > 3] <- 1 - d$G[d$id %in% c(7, 12) & d$t > 3]
  expect_error(prep(d), "'G' must not change.*2 unit\\(s\\): 7, 12")

  d <- panel
  d$CL[d$t == 5] <- "other"
  expect_error(prep(d, cluster = "CL"), "'CL' must not change.*200 unit\\(s\\): .*\\.\\.\\.")
  expect_equal(nrow(prep(panel, cluster = "CL")), 200)
})

test_that("fdid_prepare uses the known value when G or the cluster is missing in some rows", {
  d <- panel
  d$G[d$t > 1]   <- NA
  d$CL[d$t != 2] <- NA
  expect_equal(prep(d, cluster = "CL"), prep(panel, cluster = "CL"))
  # a unit whose G is never observed stays missing, as before
  d$G[d$id == 9] <- NA
  out <- prep(d)
  expect_equal(nrow(out), 200)
  expect_identical(out$unit[is.na(out$G)], 9L)
})
