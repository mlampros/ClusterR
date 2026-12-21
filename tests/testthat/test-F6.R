# k-means: the k-means++ and quantile_init starting centroids, and clusters that become empty

context('k-means - starting centroids and empty clusters')


# k-means in plain R: an empty cluster keeps its centroid, ties go to the first centroid

ref_kmeans = function(x, centroids, max_iters = 100, tol = 1e-4) {

  for (iter in seq_len(max_iters)) {

    d = sapply(seq_len(nrow(centroids)), function(j) rowSums(sweep(x, 2, centroids[j, ])^2))
    d = matrix(d, nrow(x))
    labels = apply(d, 1, which.min)
    new = centroids

    for (j in unique(labels)) new[j, ] = colMeans(x[labels == j, , drop = FALSE])

    change = sqrt(sum((centroids - new)^2))
    centroids = new
    if (change < tol) break
  }

  cost = d[cbind(seq_len(nrow(x)), labels)]
  list(clusters = labels,
       centroids = centroids,
       obs = tabulate(labels, nrow(centroids)),
       wcss = sapply(seq_len(nrow(centroids)), function(j) sum(cost[labels == j])),
       iterations = iter)
}

expect_same_fit = function(fit, ref) {

  testthat::expect_equal(fit$clusters, ref$clusters)
  testthat::expect_equal(unname(fit$centroids), unname(ref$centroids))
  testthat::expect_equal(as.vector(fit$obs_per_cluster), ref$obs)
  testthat::expect_equal(as.vector(fit$WCSS_per_cluster), ref$wcss)
}

# TRUE for each row of 'a' that is also a row of 'b'

is_row_of = function(a, b) apply(a, 1, function(r) any(colSums(abs(t(b) - r)) < 1e-12))

# groups with the standard deviation 0.1, the centres are at least 10 apart

separated_groups = function(k, size = 20) {
  centres = cbind(10 * seq_len(k), 10 * (seq_len(k) %% 3))
  centres[rep(seq_len(k), each = size), ] + matrix(rnorm(2 * k * size, sd = 0.1), ncol = 2)
}

same_partition = function(a, b) all(rowSums(table(a, b) > 0) == 1) && all(colSums(table(a, b) > 0) == 1)


#------------
# k-means++
#------------

testthat::test_that("the starting centroids have the probabilities of k-means++", {

  # in the first iteration the probability of a starting centroid is the highest for the row that it equals
  x = matrix(c(0, 2, 5, 9, 14), 5, 1)
  start_rows = function(...) apply(KMeans_rcpp(x, 3, max_iters = 1, fuzzy = TRUE, ...)$fuzzy_clusters, 2, which.max)
  testthat::expect_equal(start_rows(CENTROIDS = x[c(4, 1, 3), , drop = FALSE]), c(4, 1, 3))

  drawn = t(sapply(1:3000, function(s) start_rows(seed = s)))
  testthat::expect_false(any(apply(drawn, 1, duplicated)))

  # the first row is uniform, the next ones are proportional to the squared distance to the nearest centroid
  d = as.matrix(dist(x))^2
  pairs = d / rowSums(d) / 5
  third = rep(0, 5)
  for (a in 1:5) for (b in setdiff(1:5, a)) third = third + pairs[a, b] * pmin(d[a, ], d[b, ]) / sum(pmin(d[a, ], d[b, ]))
  testthat::expect_equal(c(sum(pairs), sum(third)), c(1, 1))

  counts = table(factor(drawn[, 1], levels = 1:5), factor(drawn[, 2], levels = 1:5))
  off = pairs > 0
  testthat::expect_gt(stats::chisq.test(counts[off], p = pairs[off])$p.value, 0.001)
  testthat::expect_gt(stats::chisq.test(tabulate(drawn[, 3], 5), p = third)$p.value, 0.001)
})


testthat::test_that("one start of k-means++ finds well separated groups", {

  for (k in c(3, 5, 8)) {
    set.seed(k)
    x = separated_groups(k)
    truth = rep(seq_len(k), each = 20)
    found = sapply(1:100, function(s) same_partition(KMeans_rcpp(x, k, seed = s)$clusters, truth))
    testthat::expect_gte(mean(found), 0.95)
  }
})


testthat::test_that("with few distinct rows every centroid is a data row", {

  distinct = cbind(1:3, c(2, 5, 1))
  x = distinct[rep(1:3, each = 10), ]

  # below, at and above the number of distinct rows, up to the largest number of clusters
  for (k in c(1, 2, 3, 4, 5, 27, 28)) {
    for (s in 1:10) {
      fit = KMeans_rcpp(x, k, seed = s)
      testthat::expect_true(all(is.finite(fit$centroids)))
      testthat::expect_equal(sum(fit$obs_per_cluster > 0), min(k, 3))

      if (k >= 3) {
        testthat::expect_equal(sum(fit$WCSS_per_cluster), 0)
        testthat::expect_true(all(is_row_of(fit$centroids, distinct)))
        testthat::expect_true(all(is_row_of(distinct, fit$centroids)))
      }
    }
  }

  # a single distinct row, and data that consists of zeros
  for (value in c(0, 7)) {
    fit = KMeans_rcpp(matrix(value, 10, 2), 3)
    testthat::expect_equal(unname(fit$centroids), matrix(value, 3, 2))
    testthat::expect_equal(sort(as.vector(fit$obs_per_cluster)), c(0, 0, 10))
  }
})


testthat::test_that("the mini-batch k-means starts from data rows too", {

  distinct = cbind(1:3, c(2, 5, 1))
  x = distinct[rep(1:3, each = 10), ]

  for (s in 1:30) {
    fit = MiniBatchKmeans(x, 3, batch_size = 10, seed = s)
    testthat::expect_true(all(is_row_of(fit$centroids, distinct)))
    testthat::expect_true(all(is_row_of(distinct, fit$centroids)))

    # 0.05 * 30 rows = 2 rows for 3 centroids: every centroid is a row or a mean of rows
    fit = MiniBatchKmeans(x, 3, batch_size = 10, init_fraction = 0.05, seed = s)
    testthat::expect_gte(min(fit$centroids), 1 - 1e-9)
    testthat::expect_lte(max(fit$centroids[, 1]), 3 + 1e-9)
    testthat::expect_lte(max(fit$centroids[, 2]), 5 + 1e-9)
  }
})


testthat::test_that("the starting centroids do not depend on the scale of the data", {

  set.seed(1)
  x = matrix(rnorm(400), 100)

  for (init in c("kmeans++", "quantile_init")) {
    for (s in 1:10) {
      base = suppressWarnings(KMeans_rcpp(x, 4, initializer = init, max_iters = 1, seed = s))
      for (scale in 2^c(-30, -10, 10, 30)) {
        fit = suppressWarnings(KMeans_rcpp(x * scale, 4, initializer = init, max_iters = 1, seed = s))
        testthat::expect_equal(fit$clusters, base$clusters)
      }
    }
  }
})


#----------------
# empty clusters
#----------------

testthat::test_that("an empty cluster keeps its centroid and the algorithm converges", {

  set.seed(1)
  x = rbind(matrix(rnorm(100), 50), matrix(rnorm(100, 6), 50))
  start = rbind(c(0, 0), c(6, 6), c(1000, 1000))

  out = utils::capture.output(fit <- KMeans_rcpp(x, 3, CENTROIDS = start, verbose = TRUE))
  ref = ref_kmeans(x, start)

  testthat::expect_equal(fit$centroids[3, ], c(1000, 1000))
  testthat::expect_equal(as.vector(fit$obs_per_cluster), c(50, 50, 0))
  testthat::expect_equal(fit$WCSS_per_cluster[3], 0)
  expect_same_fit(fit, ref)
  testthat::expect_equal(sum(grepl("^iteration", out)), ref$iterations)
  testthat::expect_lt(ref$iterations, 10)

  # predictions with the centroids, for 1 and several threads
  pred = predict(fit, x, fuzzy = TRUE)
  testthat::expect_true(all(is.finite(pred)) && all(pred >= 0))
  testthat::expect_equal(rowSums(pred), rep(1, 100))

  for (threads in c(1, 2, 4)) {
    testthat::expect_equal(as.vector(predict(fit, x, threads = threads)), fit$clusters)
    testthat::expect_identical(predict(fit, x, fuzzy = TRUE, threads = threads), pred)
  }

  # the probabilities of the fit
  fuzzy = KMeans_rcpp(x, 3, CENTROIDS = start, fuzzy = TRUE)$fuzzy_clusters
  testthat::expect_true(all(is.finite(fuzzy)) && all(fuzzy >= 0))
  testthat::expect_equal(rowSums(fuzzy), rep(1, 100))
})


testthat::test_that("a fit with more clusters than distinct rows can be used for predictions", {

  distinct = cbind(1:3, c(2, 5, 1))
  x = distinct[rep(1:3, each = 10), ]
  new = rbind(x, cbind(c(0, 2.5, 10), c(0, 3, -4)))

  # below, at and above the number of distinct rows, up to the largest number of clusters
  for (k in c(1, 2, 3, 4, 5, 28)) {
    for (s in 1:5) {
      fit = KMeans_rcpp(x, k, fuzzy = TRUE, seed = s)
      testthat::expect_equal(anyDuplicated(fit$centroids) > 0, k > 3)

      # no warning: the centroids are those of the fit
      testthat::expect_silent(pred <- predict(fit, x))
      testthat::expect_equal(pred, fit$clusters)
      testthat::expect_silent(prob <- predict(fit, x, fuzzy = TRUE))
      testthat::expect_equal(prob, fit$fuzzy_clusters)

      # new rows: the first of the nearest centroids
      d = sapply(seq_len(k), function(j) colSums((t(new) - fit$centroids[j, ])^2))
      ref = apply(matrix(d, nrow(new)), 1, which.min)
      prob = predict(fit, new, fuzzy = TRUE)
      testthat::expect_true(all(prob >= 0 & prob <= 1))
      testthat::expect_equal(rowSums(prob), rep(1, nrow(new)))
      testthat::expect_equal(predict(fit, new[31, , drop = FALSE]), ref[31])

      for (threads in c(1, 2, 4)) {
        testthat::expect_equal(predict(fit, new, threads = threads), ref)
        testthat::expect_identical(predict(fit, new, fuzzy = TRUE, threads = threads), prob)
      }
    }
  }
})


testthat::test_that("predict_KMeans() gives a warning for duplicated centroids", {

  x = matrix(c(0, 1, 4, 5), 4, 1)

  testthat::expect_silent(pred <- predict_KMeans(x, matrix(c(5, 0), 2, 1)))
  testthat::expect_equal(pred, c(2, 2, 1, 1))

  # equal centroids: the first one gets the observations, and the probabilities of both are the same
  equal = matrix(c(5, 0, 5), 3, 1)
  testthat::expect_warning(pred <- predict_KMeans(x, equal), "duplicated rows")
  testthat::expect_equal(pred, c(2, 2, 1, 1))
  testthat::expect_warning(prob <- predict_KMeans(x, equal, fuzzy = TRUE), "duplicated rows")
  testthat::expect_equal(prob[, 1], prob[, 3])
  testthat::expect_equal(rowSums(prob), rep(1, 4))

  # also if the centroids have the class of KMeans_arma(), where equal columns are no duplicates
  arma = structure(cbind(c(5, 0), c(5, 0)), class = "k-means clustering")
  testthat::expect_silent(pred <- predict_KMeans(cbind(x, x), arma))
  testthat::expect_equal(pred, c(2, 2, 1, 1))
  arma = structure(cbind(equal, equal), class = "k-means clustering")
  testthat::expect_warning(predict_KMeans(cbind(x, x), arma), "duplicated rows")
})


testthat::test_that("the results equal the plain R reference", {

  empty = 0

  for (s in 1:10) {

    # random data with duplicated rows, some starting centroids are far from all rows
    set.seed(s)
    x = matrix(rnorm(60), 20)
    x = rbind(x, x[1:5, ])

    for (k in c(1, 2, 5, 22, 23)) {
      start = matrix(rnorm(3 * k, sd = 3), k)
      ref = ref_kmeans(x, start)
      expect_same_fit(KMeans_rcpp(x, k, CENTROIDS = start), ref)
      empty = empty + sum(ref$obs == 0)
    }

    # one iteration with whole numbers: exact ties, duplicated rows and duplicated centroids
    x = matrix(sample(0:3, 50, TRUE), 25)
    for (k in c(1, 2, 5, 22, 23)) {
      start = x[sample(25, k), , drop = FALSE]
      expect_same_fit(KMeans_rcpp(x, k, CENTROIDS = start, max_iters = 1), ref_kmeans(x, start, 1))
    }
  }

  testthat::expect_gt(empty, 0)
})


testthat::test_that("missing and infinite values and too many clusters are an error", {

  x = matrix(rnorm(40), 20)
  for (value in c(NA, NaN, Inf, -Inf)) {
    y = x
    y[3, 1] = value
    testthat::expect_error(KMeans_rcpp(y, 2), "NaN's or")
  }
  testthat::expect_error(KMeans_rcpp(x, 19), "nrow\\(data\\) - 2")
  testthat::expect_equal(dim(KMeans_rcpp(x, 18)$centroids), c(18L, 2L))
})


#---------------
# quantile_init
#---------------

testthat::test_that("quantile_init gives distinct centroids for data between 0 and 1", {

  set.seed(1)
  x = matrix(runif(4000), 1000)

  for (s in 1:40) {
    testthat::expect_silent(fit <- KMeans_rcpp(x, 5, initializer = "quantile_init", seed = s))
    testthat::expect_true(all(fit$obs_per_cluster > 0))
    testthat::expect_true(all(is.finite(fit$centroids)))
  }

  testthat::expect_silent(MiniBatchKmeans(x, 5, initializer = "quantile_init"))
})


testthat::test_that("quantile_init uses a distance: differences of opposite sign do not cancel", {

  # shares: the sum of every row is 1
  set.seed(2)
  x = matrix(rexp(1500), 500)
  x = x / rowSums(x)

  for (s in 1:20) {
    testthat::expect_silent(fit <- KMeans_rcpp(x, 4, initializer = "quantile_init", seed = s))
    testthat::expect_true(all(fit$obs_per_cluster > 0))
  }
})


testthat::test_that("quantile_init returns all centroids below, at and above the number of sampled rows", {

  # quantile_init samples a tenth of the rows: 10 of 100
  set.seed(3)
  x = matrix(rnorm(300), 100)

  # the first row is far from all other rows: it is only a starting centroid if it was sampled
  x[1, ] = 1000

  for (k in c(1, 2, 3, 7, 9, 10)) {
    sampled = 0
    for (s in 1:30) {
      testthat::expect_silent(fit <- KMeans_rcpp(x, k, initializer = "quantile_init", max_iters = 1, seed = s))
      testthat::expect_true(all(fit$obs_per_cluster > 0))
      sampled = sampled + (k > 1 && fit$obs_per_cluster[fit$clusters[1]] == 1)
    }
    testthat::expect_lt(sampled, 10)
  }

  for (k in c(11, 98)) {
    testthat::expect_warning(fit <- KMeans_rcpp(x, k, initializer = "quantile_init"), "contains duplicates")
    testthat::expect_true(all(is.finite(fit$centroids)))
    testthat::expect_equal(sum(fit$obs_per_cluster), 100)
  }

  # identical rows
  testthat::expect_warning(fit <- KMeans_rcpp(matrix(0.5, 50, 2), 3, initializer = "quantile_init"), "contains duplicates")
  testthat::expect_equal(unname(fit$centroids), matrix(0.5, 3, 2))
})
