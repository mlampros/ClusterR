# predict_GMM() against plain R references: probabilities and labels on the log scale,
# determinants outside the range of a double, and invalid models

context('predict_GMM - log densities')


# log density of one component in plain R, S is a vector of variances or a covariance matrix

ref_log_density = function(x, mu, S) {

  if (!is.matrix(S)) {
    z = sweep(sweep(x, 2, mu), 2, sqrt(S), "/")
    return(-0.5 * ncol(x) * log(2 * pi) - 0.5 * sum(log(S)) - 0.5 * rowSums(z^2))
  }
  log_det = as.numeric(determinant(S, logarithm = TRUE)$modulus)
  -0.5 * ncol(x) * log(2 * pi) - 0.5 * log_det - 0.5 * stats::mahalanobis(x, mu, S, tol = 0)
}


# the complete result in plain R, from the definition of the posterior probabilities

ref_predict = function(x, mu, S, w) {

  k = length(w)
  ll = sapply(1:k, function(i) ref_log_density(x, mu[i, ], if (length(dim(S)) == 3) as.matrix(S[, , i]) else S[i, ]))
  ll = matrix(ll, nrow(x), k)
  lw = sweep(ll, 2, log(w), "+")
  proba = exp(lw - apply(lw, 1, max))
  list(log_likelihood = ll,
       cluster_proba = proba / rowSums(proba),
       cluster_labels = apply(lw, 1, which.max))
}


# diagonal covariances (rows of a matrix) as a 3-dimensional array

as_full = function(S) {
  array(apply(S, 1, function(v) diag(v, length(v))), c(ncol(S), ncol(S), nrow(S)))
}


# a random model: every third row of the data is duplicated, and the last rows equal the centroids

random_model = function(n, p, k, scale = 1) {
  mu = matrix(rnorm(k * p), k, p) * scale
  x = matrix(rnorm(n * p, sd = 1.5), n, p) * scale
  x[seq(2, n, by = 3), ] = x[seq(1, n, by = 3)[seq_along(seq(2, n, by = 3))], ]
  x = rbind(x, mu)
  w = runif(k)
  diag_cov = matrix(runif(k * p, 0.2, 3), k, p) * scale^2
  full_cov = array(0, c(p, p, k))
  for (i in 1:k) full_cov[, , i] = (crossprod(matrix(rnorm((p + 5) * p), p + 5, p)) / (p + 5) + diag(0.1, p)) * scale^2
  list(x = x, mu = mu, w = w / sum(w), diag_cov = diag_cov, full_cov = full_cov)
}


testthat::test_that("points far from all components get the label and probabilities of the nearest one", {

  mu = rbind(c(0, 0), c(6, 6))
  S = matrix(1, 2, 2)
  x = rbind(c(30, 30), c(-30, -30), c(1e6, 1e6), c(-1e6, 0))

  for (cov in list(S, as_full(S))) {
    res = predict_GMM(x, mu, cov, c(0.5, 0.5))
    testthat::expect_equal(res$cluster_labels, c(2, 1, 2, 1))
    testthat::expect_equal(res$cluster_proba, cbind(c(0, 1, 0, 1), c(1, 0, 1, 0)))
  }
})


testthat::test_that("the result equals the definition in plain R, for diagonal and full covariances", {

  set.seed(1)

  for (p in c(1, 2, 10, 40)) {
    for (k in c(1, 2, 5)) {
      m = random_model(60, p, k)
      for (cov in list(m$diag_cov, m$full_cov)) {
        res = predict_GMM(m$x, m$mu, cov, m$w)
        ref = ref_predict(m$x, m$mu, cov, m$w)
        testthat::expect_equal(res, ref, tolerance = 1e-8)
        testthat::expect_true(all(res$cluster_proba >= 0 & res$cluster_proba <= 1))
        testthat::expect_equal(rowSums(res$cluster_proba), rep(1, nrow(m$x)))
        testthat::expect_equal(res$cluster_labels, max.col(res$cluster_proba, ties.method = "first"))
      }
    }
  }
})


testthat::test_that("diagonal covariances give the same result as a matrix and as an array", {

  set.seed(2)
  m = random_model(50, 6, 3)

  testthat::expect_equal(predict_GMM(m$x, m$mu, m$diag_cov, m$w),
                         predict_GMM(m$x, m$mu, as_full(m$diag_cov), m$w))
})


testthat::test_that("a fitted model returns the log-likelihoods and probabilities of the fit", {

  data(dietary_survey_IBS, package = "ClusterR", envir = environment())
  x = center_scale(as.matrix(dietary_survey_IBS[, -ncol(dietary_survey_IBS)]))
  gmm = GMM(x, 2, "maha_dist", "random_subset", 10, 10)
  res = predict(gmm, x, type = "all")
  lw = sweep(gmm$Log_likelihood, 2, log(gmm$weights), "+")
  proba = exp(lw - apply(lw, 1, max))

  testthat::expect_equal(res$log_likelihood, gmm$Log_likelihood)
  testthat::expect_equal(res$cluster_proba, proba / rowSums(proba))
  testthat::expect_equal(res$cluster_labels, apply(lw, 1, which.max))
})


testthat::test_that("a change of units does not change the probabilities, also if the determinant is outside the range of a double", {

  set.seed(3)
  m = random_model(40, 60, 3)

  for (type in c("diag_cov", "full_cov")) {

    base = predict_GMM(m$x, m$mu, m[[type]], m$w)

    # the determinant is multiplied by scale^120: 1e-360 underflows, 1e-312 is denormal, 1e360 overflows

    for (scale in c(1e-3, 10^-2.6, 1, 1e3)) {
      res = predict_GMM(m$x * scale, m$mu * scale, m[[type]] * scale^2, m$w)
      testthat::expect_equal(res$cluster_proba, base$cluster_proba, tolerance = 1e-8)
      testthat::expect_equal(res$cluster_labels, base$cluster_labels)
      testthat::expect_equal(res$log_likelihood, base$log_likelihood - 60 * log(scale), tolerance = 1e-8)
    }
  }
})


testthat::test_that("a model that was fitted to many columns with a small variance can be used for prediction", {

  set.seed(1)
  x = matrix(rnorm(200 * 60, sd = 1e-3), 200)

  for (full in c(FALSE, TRUE)) {
    gmm = GMM(x, 2, "maha_dist", full_covariance_matrices = full)
    res = predict(gmm, x, type = "all")
    testthat::expect_equal(res$log_likelihood, gmm$Log_likelihood, tolerance = 1e-6)
    testthat::expect_equal(res$cluster_labels,
                           apply(sweep(gmm$Log_likelihood, 2, log(gmm$weights), "+"), 1, which.max))
  }
})


testthat::test_that("the smallest positive variances are valid, zero, negative and missing ones are an error", {

  mu = rbind(c(0, 0), c(0, 1))
  x = rbind(c(0, 0), c(0, 1))
  w = c(0.5, 0.5)

  for (v in c(1e-300, 1e-10, 1, 1e300)) {
    S = rbind(c(v, 1), c(v, 1))
    testthat::expect_equal(predict_GMM(x, mu, S, w), ref_predict(x, mu, S, w))
    testthat::expect_equal(predict_GMM(x, mu, as_full(S), w), ref_predict(x, mu, S, w))
  }

  for (v in c(0, -1e-10, -1, NaN)) {
    S = rbind(c(1, 1), c(v, 1))
    testthat::expect_error(predict_GMM(x, mu, S, w), "component 2 .*positive definite")
    testthat::expect_error(predict_GMM(x, mu, as_full(S), w), "component 2 .*positive definite")
  }
})


testthat::test_that("a correlation below 1 is valid, a correlation of 1 or more is an error", {

  mu = rbind(c(0, 0), c(1, 1))
  x = rbind(c(0, 0), c(1, 1), c(2, -1))
  w = c(0.3, 0.7)
  full = function(r) array(c(1, r, r, 1), c(2, 2, 2))

  for (r in c(0, 0.5, -0.5, 1 - 1e-6)) {
    testthat::expect_equal(predict_GMM(x, mu, full(r), w), ref_predict(x, mu, full(r), w), tolerance = 1e-6)
  }

  for (r in c(1, -1, 1.5)) {
    testthat::expect_error(predict_GMM(x, mu, full(r), w), "positive definite")
  }

  # two negative variances have a positive determinant

  testthat::expect_error(predict_GMM(x, mu, -full(0), w), "positive definite")
  testthat::expect_error(predict_GMM(x, mu, matrix(-1, 2, 2), w), "positive definite")
})


testthat::test_that("a component with the weight 0 gets the probability 0, invalid weights are an error", {

  mu = rbind(c(0, 0), c(5, 5))
  S = matrix(1, 2, 2)
  x = rbind(c(0, 0), c(5, 5), c(50, 50))

  for (cov in list(S, as_full(S))) {

    res = predict_GMM(x, mu, cov, c(1, 0))
    testthat::expect_equal(res$cluster_proba, cbind(rep(1, 3), rep(0, 3)))
    testthat::expect_equal(res$cluster_labels, rep(1, 3))

    res = predict_GMM(x, mu, cov, c(1e-300, 1))
    testthat::expect_equal(res, ref_predict(x, mu, S, c(1e-300, 1)))

    for (w in list(c(-0.1, 1.1), c(NaN, 1), c(Inf, 1))) {
      testthat::expect_error(predict_GMM(x, mu, cov, w), "weights")
    }
  }
})


testthat::test_that("equal densities give equal probabilities and the first label", {

  mu = rbind(c(-1, 0), c(1, 0))
  S = matrix(1, 2, 2)

  # x = 0 has the same distance to both, for 1e200 the squared distance is not finite

  for (x in list(matrix(0, 1, 2), matrix(1e200, 1, 2))) {
    for (cov in list(S, as_full(S))) {
      res = predict_GMM(x, mu, cov, c(0.5, 0.5))
      testthat::expect_equal(res$cluster_proba, matrix(0.5, 1, 2))
      testthat::expect_equal(res$cluster_labels, 1)
    }
  }
})


testthat::test_that("missing values in the centroids are an error", {

  mu = rbind(c(0, NaN), c(1, 1))
  S = matrix(1, 2, 2)

  for (cov in list(S, as_full(S))) {
    testthat::expect_error(predict_GMM(matrix(0, 3, 2), mu, cov, c(0.5, 0.5)), "not defined")
  }
})


testthat::test_that("the diagonal version takes at most 5 times as long as the same computation in plain R", {

  testthat::skip_on_cran()

  set.seed(5)
  n = 3000
  p = 80
  x = matrix(rnorm(n * p), n, p)
  mu = matrix(rnorm(3 * p), 3, p)
  S = matrix(runif(3 * p, 0.5, 2), 3, p)
  w = rep(1 / 3, 3)

  plain_r = function() sapply(1:3, function(i) rowSums(((x - rep(mu[i, ], each = n)) / rep(sqrt(S[i, ]), each = n))^2))
  best_time = function(f) min(replicate(5, system.time(f())[["elapsed"]]))

  testthat::expect_lt(best_time(function() predict_GMM(x, mu, S, w)), 5 * max(best_time(plain_r), 0.005))
})


testthat::test_that("one row gives the same result as the same row inside a larger matrix", {

  set.seed(4)
  m = random_model(30, 5, 3)

  for (cov in list(m$diag_cov, m$full_cov)) {
    all_rows = predict_GMM(m$x, m$mu, cov, m$w)
    for (i in c(1, 2, nrow(m$x))) {
      one = predict_GMM(m$x[i, , drop = FALSE], m$mu, cov, m$w)
      testthat::expect_equal(one$cluster_proba, all_rows$cluster_proba[i, , drop = FALSE])
      testthat::expect_equal(one$cluster_labels, all_rows$cluster_labels[i])
    }
  }
})
