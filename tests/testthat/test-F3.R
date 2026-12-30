# Cluster_Medoids(), Clara_Medoids() and Optimal_Clusters_Medoids(): raw data is never taken for
# a dissimilarity matrix, and every number of threads gives the result of one thread

context('k-medoids - input type and threads')


# the build and swap phase in plain R, from a dissimilarity matrix

ref_medoids = function(d, k, swap = TRUE) {

  n = nrow(d)
  first = which.min(colSums(d))
  cost = d[first, ]
  label = rep(first, n)

  for (step in seq_len(k - 1)) {
    costs = sapply(1:n, function(i) if (i %in% label) sum(cost) else sum(pmin(cost, d[, i])))
    best = which.min(costs)
    if (!best %in% label) {
      label[cost > d[, best]] = best
      cost = pmin(cost, d[, best])
    }
  }

  if (swap) {
    meds = sort(unique(label))
    for (i in setdiff(1:n, meds)) {
      for (j in seq_along(meds)) {
        cand = replace(meds, j, i)
        new_cost = apply(d[, cand, drop = FALSE], 1, min)
        if (sum(new_cost) < sum(cost)) {
          meds = cand
          cost = new_cost
          label = cand[apply(d[, cand, drop = FALSE], 1, which.min)]
        }
      }
    }
  }

  medoids = sort(unique(label))
  list(medoid_indices = medoids, best_dissimilarity = sum(cost), clusters = match(label, medoids))
}


# the parts of a fit that do not depend on the input type

parts = function(fit) {
  list(medoid_indices = as.numeric(fit$medoid_indices), best_dissimilarity = fit$best_dissimilarity, clusters = as.numeric(fit$clusters))
}

full_dist = function(x, method = "euclidean") unname(as.matrix(stats::dist(x, method = method)))

two_groups = function(n, p) rbind(matrix(rnorm(n / 2 * p), n / 2), matrix(rnorm(n / 2 * p, 8), n / 2))


# run code in a new R process, because the original code can end the R session

run_in_new_r = function(code) {

  result = tempfile(fileext = ".rds")
  script = tempfile(fileext = ".R")
  path = getNamespaceInfo("ClusterR", "path")
  load_line = if (file.exists(file.path(path, "Meta", "package.rds"))) {
    sprintf("library(ClusterR, lib.loc = %s)", deparse(dirname(path)))
  } else {
    sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, compile = FALSE, helpers = FALSE))", deparse(path))
  }
  writeLines(c(sprintf(".libPaths(%s)", paste(deparse(.libPaths()), collapse = "")), load_line,
               sprintf("saveRDS({%s}, %s)", code, deparse(result))), script)
  status = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(script), stdout = FALSE, stderr = FALSE))
  list(status = status, value = if (file.exists(result)) readRDS(result) else NULL)
}


#================================================================ raw data or dissimilarity matrix


testthat::test_that("square raw data is clustered by its distances and the medoids are rows of the data", {

  set.seed(1)

  for (n in c(4, 6, 10, 20)) {

    x = two_groups(n, n)
    before = x + 0
    fit = Cluster_Medoids(x, 2)

    testthat::expect_equal(parts(fit), parts(Cluster_Medoids(full_dist(x), 2)), info = paste(n))
    testthat::expect_equal(fit$dissimilarity_matrix, full_dist(x), info = paste(n))
    testthat::expect_equal(fit$medoids, x[fit$medoid_indices, ], info = paste(n))
    testthat::expect_equal(fit$clusters, rep(1:2, each = n / 2), info = paste(n))
    testthat::expect_identical(x, before, info = paste(n))                              # the input of the user is not changed
  }
})


testthat::test_that("only a square matrix with a zero diagonal is a dissimilarity matrix", {

  set.seed(2)
  x = two_groups(10, 10)

  one_value = x
  diag(one_value) = 0
  one_value[7, 7] = 5                                                            # a single value of the diagonal is not 0

  zero_sum = x
  diag(zero_sum) = rep(c(1, -1), 5)                                              # the diagonal sums to 0

  for (m in list(one_value, zero_sum)) {
    fit = Cluster_Medoids(m, 2)
    testthat::expect_equal(fit$dissimilarity_matrix, full_dist(m))
    testthat::expect_true(is.matrix(fit$medoids))
  }

  d = full_dist(x)
  fit = Cluster_Medoids(d, 2)
  testthat::expect_identical(fit$dissimilarity_matrix, d)
  testthat::expect_identical(fit$medoids, fit$medoid_indices)
})


testthat::test_that("a dissimilarity matrix with rounding errors in the diagonal is still one", {

  set.seed(3)
  d = full_dist(two_groups(12, 3))
  d = d / max(d)                                                                 # the largest value is 1, so 1e-6 is exactly the limit

  for (rel in c(0, 1e-16, 1e-8, 0.99e-6, 1e-6)) {
    e = d
    diag(e) = rel * max(d)
    fit = Cluster_Medoids(e, 2)
    testthat::expect_identical(fit$dissimilarity_matrix, e, info = paste(rel))
  }

  for (rel in c(1.01e-6, 1e-3, 1)) {                                             # larger values are data
    e = d
    diag(e) = rel * max(d)
    testthat::expect_equal(Cluster_Medoids(e, 2)$dissimilarity_matrix, full_dist(e), info = paste(rel))
  }

  e = d                                                                          # small values in the diagonal of a matrix that is not symmetric are data
  diag(e) = 1e-10
  e[1, 2] = e[1, 2] + 1
  testthat::expect_equal(Cluster_Medoids(e, 2)$dissimilarity_matrix, full_dist(e))
})


testthat::test_that("with a diagonal that is not 0, a dissimilarity matrix can differ from its transpose only by rounding errors", {

  d = 1e5 * rbind(c(0, 6, 2, 2), c(6, 0, 1, 1), c(2, 1, 0, 3), c(2, 1, 3, 0))    # the largest row sum is 1e6, so a difference of 1 is exactly the limit
  d[4, 4] = 0.1

  for (differ in c(0, 0.5, 1)) {
    e = d
    e[4, 3] = e[4, 3] + differ
    testthat::expect_identical(Cluster_Medoids(e, 2)$dissimilarity_matrix, e, info = paste(differ))
  }

  for (differ in c(1.5, 100)) {                                                  # larger differences are data
    e = d
    e[4, 3] = e[4, 3] + differ
    testthat::expect_equal(Cluster_Medoids(e, 2)$dissimilarity_matrix, full_dist(e), info = paste(differ))
  }
})


testthat::test_that("Clara_Medoids() takes every sample as raw data, for each sample size", {

  set.seed(3)
  x = two_groups(100, 10)

  for (size in c(0.09, 0.10, 0.11, 0.5)) {                                       # 0.10: the sample has as many rows as columns

    fit = Clara_Medoids(x, 2, samples = 1, sample_size = size)
    ref = Cluster_Medoids(full_dist(x[fit$sample_indices, ]), 2)

    testthat::expect_equal(fit$medoid_indices, fit$sample_indices[ref$medoid_indices], info = paste(size))
    testthat::expect_equal(fit$dissimilarity_matrix, full_dist(x[fit$sample_indices, ]), info = paste(size))
    testthat::expect_equal(length(unique(fit$clusters[1:50])), 1, info = paste(size))
    testthat::expect_equal(length(unique(fit$clusters[51:100])), 1, info = paste(size))
  }

  idx = Clara_Medoids(x, 2, samples = 1, sample_size = 0.10)$sample_indices      # the same sample, now with a zero diagonal
  x[cbind(idx, 1:10)] = 0
  fit = Clara_Medoids(x, 2, samples = 1, sample_size = 0.10)
  testthat::expect_equal(fit$sample_indices, idx)
  testthat::expect_equal(fit$dissimilarity_matrix, full_dist(x[idx, ]))
})


testthat::test_that("Optimal_Clusters_Medoids() gives the same values for square raw data and for its distances", {

  set.seed(4)
  x = matrix(as.numeric(sample(-50:50, 400, replace = TRUE)), 20)                # whole numbers: R and C++ give exactly the same distances on every machine
  before = x + 0

  from_data = Optimal_Clusters_Medoids(x, 5, "euclidean", plot_clusters = FALSE)
  from_dist = Optimal_Clusters_Medoids(full_dist(x), 5, "euclidean", plot_clusters = FALSE)

  testthat::expect_equal(from_data, from_dist)
  testthat::expect_identical(x, before)
})


testthat::test_that("Optimal_Clusters_Medoids() accepts square raw data with samples, also if the diagonal sums to 0", {

  set.seed(5)
  x = matrix(rnorm(900), 30)
  diag(x) = rep(c(1, -1), 15)

  res = Optimal_Clusters_Medoids(x, 3, "euclidean", clara_samples = 2, clara_sample_size = 0.5, plot_clusters = FALSE)
  testthat::expect_length(res, 3)

  testthat::expect_error(Optimal_Clusters_Medoids(full_dist(x), 3, "euclidean", clara_samples = 2, clara_sample_size = 0.5, plot_clusters = FALSE),
                         "dissimilarity matrix")
})


testthat::test_that("data without rows or without columns is an error", {

  testthat::expect_error(Cluster_Medoids(matrix(0, 0, 3), 2))
  testthat::expect_error(Cluster_Medoids(matrix(0, 3, 0), 2))
})


testthat::test_that("data that is not square does not end R if its diagonal sums to 0", {

  testthat::skip_on_cran()

  res = run_in_new_r("set.seed(1); B <- matrix(rbinom(200, 1, 0.3), 40); B[cbind(1:5, 1:5)] <- 0; B[6:40, 1] <- 1;
                      f <- function(x) Cluster_Medoids(x, 2, 'jaccard_coefficient')[c('medoid_indices', 'best_dissimilarity', 'clusters')];
                      list(f(B), f(distance_matrix(B, 'jaccard_coefficient', upper = TRUE, diagonal = TRUE)))")

  testthat::expect_identical(res$status, 0L)
  testthat::expect_equal(res$value[[1]], res$value[[2]])
})


#================================================================ threads


testthat::test_that("build and swap phase equal the plain R reference for every number of threads, with ties and duplicates", {

  set.seed(6)

  for (n in c(5, 12, 30)) {

    x = matrix(sample(0:4, n * 2, replace = TRUE), n)                            # integers: ties, and sums without rounding
    x[n, ] = x[1, ]                                                              # a duplicated row
    x[2, ] = x[1, ] + 1                                                          # at least two distinct rows
    d = full_dist(x, "manhattan")

    for (k in unique(c(1, 2, 3, n - 1, n))) {
      for (swap in c(FALSE, TRUE)) {
        ref = ref_medoids(d, k, swap)
        for (threads in c(1, 2, 4)) {
          fit = Cluster_Medoids(d, k, threads = threads, swap_phase = swap)
          testthat::expect_equal(parts(fit), ref, info = paste(n, k, swap, threads))
        }
      }
    }
  }
})


testthat::test_that("the swap phase gives the result of one thread in every run", {

  set.seed(1)
  x = matrix(rnorm(1200), 300)
  one = Cluster_Medoids(x, 6)
  one$call = NULL

  for (run in 1:10) {
    several = Cluster_Medoids(x, 6, threads = 4)
    several$call = NULL
    testthat::expect_identical(several, one, info = paste(run))
  }
})


testthat::test_that("the labels are those of one thread, without the swap phase", {

  for (seed in 1:60) {
    set.seed(seed)
    x = matrix(rnorm(122), 61)
    one = Cluster_Medoids(x, 7, swap_phase = FALSE)
    several = Cluster_Medoids(x, 7, threads = 4, swap_phase = FALSE)
    testthat::expect_identical(several$clusters, one$clusters, info = paste(seed))
    testthat::expect_identical(one$clusters[one$medoid_indices], as.numeric(1:7), info = paste(seed))
  }
})


testthat::test_that("Clara_Medoids() and Optimal_Clusters_Medoids() give the result of one thread", {

  set.seed(7)
  x = matrix(rnorm(800), 200)
  clara = function(threads) Clara_Medoids(x, 5, samples = 3, sample_size = 0.5, threads = threads)[-1]
  optimal = function(threads) Optimal_Clusters_Medoids(x, 5, "euclidean", threads = threads, plot_clusters = FALSE)

  one_clara = clara(1)
  one_optimal = optimal(1)

  for (run in 1:5) {
    testthat::expect_identical(clara(4), one_clara, info = paste(run))
    testthat::expect_identical(optimal(4), one_optimal, info = paste(run))
  }
})


testthat::test_that("missing and infinite values are an error", {

  x = matrix(rnorm(40), 10)
  for (bad in c(NA, NaN, Inf, -Inf)) {
    y = x
    y[3, 2] = bad
    testthat::expect_error(Cluster_Medoids(y, 2, threads = 2), "NaN's or", info = paste(bad))
    testthat::expect_error(Clara_Medoids(y, 2, samples = 2, sample_size = 0.5), "NaN's or", info = paste(bad))
  }
})
