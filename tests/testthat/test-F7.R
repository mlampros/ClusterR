# mini-batch k-means: the counts per centroid and the 'tol' check

context('mini-batch k-means - counts per centroid and convergence')


# The published algorithm (Sculley 2010, Algorithm 1) in plain R. The counts 'v' are kept over all batches.
# A batch has all rows of the data, so the result does not depend on the random order of the rows.
# As in MiniBatchKmeans() the centroids of the iteration with the lowest cost are returned.

ref_mini_batch = function(x, centroids, max_iters, tol = 1e-4) {

  v = rep(0, nrow(centroids))
  best = Inf

  for (iter in seq_len(max_iters)) {

    d = matrix(sapply(seq_len(nrow(centroids)), function(j) colSums((t(x) - centroids[j, ])^2)), nrow(x))
    labels = apply(d, 1, which.min)
    cost = d[cbind(seq_len(nrow(x)), labels)]
    before = centroids

    for (i in seq_len(nrow(x))) {
      j = labels[i]
      v[j] = v[j] + 1
      centroids[j, ] = centroids[j, ] + (x[i, ] - centroids[j, ]) / v[j]
    }

    if (sum(cost) < best) {
      best = sum(cost)
      out = list(centroids = centroids, wcss = sapply(seq_along(v), function(j) sum(cost[labels == j])))
    }

    if (sqrt(sum((centroids - before)^2)) < tol) break
  }

  c(out, iterations = iter)
}

# total within-cluster sum of squares of all rows

total_wcss = function(x, centroids) {
  d = sapply(seq_len(nrow(centroids)), function(j) colSums((t(x) - centroids[j, ])^2))
  sum(apply(matrix(d, nrow(x)), 1, min))
}

full_batch = function(x, centroids, ...) {
  MiniBatchKmeans(x, nrow(centroids), batch_size = nrow(x), early_stop_iter = 1000, CENTROIDS = centroids, ...)
}

iris_x = unname(as.matrix(datasets::iris[, 1:4]))
faithful_x = unname(as.matrix(datasets::faithful))


#----------------------
# counts per centroid
#----------------------

testthat::test_that("the centroids equal the published algorithm in plain R", {

  for (x in list(iris_x, faithful_x)) {

    for (k in c(1, 2, 3, 5)) {

      start = x[seq_len(k), , drop = FALSE]

      for (max_iters in c(1, 2, 3, 20)) {

        ref = ref_mini_batch(x, start, max_iters)
        fit = full_batch(x, start, max_iters = max_iters)

        testthat::expect_equal(fit$centroids, ref$centroids, tolerance = 1e-8)
        testthat::expect_equal(as.vector(fit$WCSS_per_cluster), ref$wcss, tolerance = 1e-8)
        testthat::expect_equal(as.vector(fit$iters_per_initialization), ref$iterations)
      }
    }
  }
})


testthat::test_that("small batches give nearly the clustering of k-means", {

  set.seed(1)
  g = rep(1:5, each = 200)
  x = cbind(4 * g, 4 * (g %% 2)) + matrix(rnorm(2000), ncol = 2)
  start = x[match(1:5, g), ]
  best = stats::kmeans(x, start, iter.max = 100)$tot.withinss

  # limits of the mean over 10 seeds. In 20 groups of 10 seeds it was at most 0.037 (batches of 10) and 0.0085
  # (batches of 50), and at least 0.31 and 0.060 with counts that start from 0 in every batch

  limit = c('10' = 0.1, '50' = 0.02)

  for (batch_size in c(10, 50)) {

    excess = sapply(1:10, function(s) {
      fit = MiniBatchKmeans(x, 5, batch_size = batch_size, max_iters = 100, early_stop_iter = 1000, CENTROIDS = start, seed = s)
      total_wcss(x, fit$centroids) / best - 1
    })

    testthat::expect_true(all(excess > -1e-8))
    testthat::expect_lt(mean(excess), limit[[as.character(batch_size)]])
  }
})


testthat::test_that("a centroid without observations keeps its position", {

  start = rbind(faithful_x[1:2, ], c(1000, 1000))
  fit = full_batch(faithful_x, start, max_iters = 20)
  two = full_batch(faithful_x, start[1:2, ], max_iters = 20)

  testthat::expect_identical(fit$centroids[3, ], c(1000, 1000))
  testthat::expect_identical(fit$WCSS_per_cluster[3], 0)
  testthat::expect_equal(fit$centroids[1:2, ], two$centroids, tolerance = 1e-8)
})


testthat::test_that("a tie goes to the first centroid, also with duplicated rows", {

  x = matrix(c(0, 0, 1, 1, 2, 2), ncol = 1)                   # the rows with the value 1 are between the centroids
  fit = full_batch(x, matrix(c(0, 2), ncol = 1), max_iters = 1)

  testthat::expect_equal(as.vector(fit$centroids), c(0.5, 2))
  testthat::expect_equal(as.vector(fit$WCSS_per_cluster), c(2, 0))
})


testthat::test_that("the counts start from 0 in every initialization", {

  # one cluster: the first batch with all rows gives the mean, the second batch does not change it

  fit = MiniBatchKmeans(iris_x, 1, batch_size = nrow(iris_x), num_init = 4, max_iters = 20, early_stop_iter = 1000)

  testthat::expect_equal(as.vector(fit$iters_per_initialization), rep(2, 4))
  testthat::expect_equal(as.vector(fit$centroids), colMeans(iris_x))
})


#------------
# tol check
#------------

testthat::test_that("the algorithm stops when the centroids do not change any more", {

  set.seed(1)
  x = rbind(matrix(rnorm(100), 50), matrix(rnorm(100, 6), 50))
  start = x[c(1, 51), ]

  log = utils::capture.output(fit <- full_batch(x, start, max_iters = 30, verbose = TRUE))
  change = as.numeric(sub('.*squared norm: ', '', grep('squared norm', log, value = TRUE)))
  means = rbind(colMeans(x[1:50, ]), colMeans(x[51:100, ]))

  testthat::expect_equal(as.vector(fit$iters_per_initialization), 2)
  testthat::expect_equal(fit$centroids, means)
  testthat::expect_equal(change[1], sqrt(sum((means - start)^2)), tolerance = 1e-5)     # six printed digits
  testthat::expect_lt(change[2], 1e-12)
})


testthat::test_that("the algorithm stops only if the change is smaller than 'tol'", {

  # all rows are 1 and the centroid starts from 0: the change is 1 in the first iteration, then 0

  x = matrix(1, 5, 1)
  iterations = function(tol, max_iters = 10, batch_size = 1) {
    fit = MiniBatchKmeans(x, 1, batch_size = batch_size, max_iters = max_iters, early_stop_iter = 1000, CENTROIDS = matrix(0), tol = tol)
    as.vector(fit$iters_per_initialization)
  }

  testthat::expect_equal(iterations(1 + 1e-9), 1)             # change < tol
  testthat::expect_equal(iterations(1), 2)                    # change = tol
  testthat::expect_equal(iterations(1 - 1e-9), 2)             # change > tol
  testthat::expect_equal(iterations(1e-4), 2)
  testthat::expect_equal(iterations(1e-4, max_iters = 1), 1)
  testthat::expect_equal(iterations(1e-4, max_iters = 2), 2)
  testthat::expect_equal(iterations(1e-4, batch_size = 5), 2)
})


#-----------------
# limits of input
#-----------------

testthat::test_that("the results are finite and inside the data for every size of clusters and batch", {

  x = iris_x[c(1:10, 51:60, 101:110), ]                       # 30 rows
  n = nrow(x)

  for (k in c(1, 2, n - 2)) {

    for (batch_size in c(1, 2, n - 1, n)) {

      fit = MiniBatchKmeans(x, k, batch_size = batch_size, max_iters = 20, CENTROIDS = x[seq_len(k), , drop = FALSE])

      testthat::expect_true(all(is.finite(fit$centroids)))
      testthat::expect_true(all(t(fit$centroids) >= apply(x, 2, min) - 1e-12 & t(fit$centroids) <= apply(x, 2, max) + 1e-12))
      testthat::expect_true(all(is.finite(fit$WCSS_per_cluster) & fit$WCSS_per_cluster >= 0))
    }
  }

  testthat::expect_error(MiniBatchKmeans(x, n - 1, CENTROIDS = x[seq_len(n - 1), ]), 'number of clusters')

  for (bad in c(NA, NaN, Inf, -Inf)) {
    y = x
    y[3, 2] = bad
    testthat::expect_error(MiniBatchKmeans(y, 2), "NaN's or")
  }
})
