# distances of distance_matrix() against plain R references: missing values, rows
# without a shared observed column, shared zeros, and the mahalanobis distance

context('distance_matrix - missing values, shared zeros, mahalanobis')


num_methods = c("euclidean", "manhattan", "chebyshev", "canberra", "braycurtis", "pearson_correlation", "cosine", "minkowski")

bin_methods = c("simple_matching_coefficient", "hamming", "jaccard_coefficient", "Rao_coefficient")


# the distance of two rows in plain R, using the columns where both are finite

ref_pair = function(x, y, method, p = 3) {

  ok = is.finite(x) & is.finite(y)
  if (!any(ok)) return(NaN)
  x = x[ok]
  y = y[ok]
  n = length(x)
  ones = sum(x == 1 & y == 1)
  differ = sum((x == 1 & y == 0) | (x == 0 & y == 1))

  switch(method,
         euclidean = sqrt(sum((x - y)^2)),
         manhattan = sum(abs(x - y)),
         chebyshev = max(abs(x - y)),
         canberra = { s = abs(x) + abs(y); sum((abs(x - y) / s)[s > 0]) },
         braycurtis = sum(abs(x - y)) / sum(abs(x) + abs(y)),
         pearson_correlation = 1 - sum((x - mean(x)) * (y - mean(y))) / sqrt(sum((x - mean(x))^2) * sum((y - mean(y))^2)),
         cosine = 1 - sum(x * y) / sqrt(sum(x^2) * sum(y^2)),
         minkowski = sum(abs(x - y)^p)^(1 / p),
         simple_matching_coefficient = 1 - (ones + sum(x == 0 & y == 0)) / n,
         hamming = sum(x != y) / n,
         jaccard_coefficient = if (ones + differ > 0) differ / (ones + differ) else 0,
         Rao_coefficient = 1 - ones / n)
}

ref_matrix = function(m, method, p = 3) {

  n = nrow(m)
  out = matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) out[i, j] = ref_pair(m[i, ], m[j, ], method, p)
  out
}

dm = function(m, method, threads = 1) distance_matrix(m, method, upper = TRUE, diagonal = TRUE, minkowski_p = 3, threads = threads)

# random data with duplicated rows, ties, missing and infinite values

num_data = function(cols, rows = 12) {

  set.seed(cols)
  m = matrix(round(rnorm(rows * cols), 2), rows, cols)
  m[2, ] = m[1, ]
  m[3, 1] = NA
  m[4, cols] = Inf
  m[5, cols] = NaN
  m
}

bin_data = function(cols, rows = 12) {

  set.seed(cols)
  m = matrix(sample(0:1, rows * cols, replace = TRUE) + 0, rows, cols)
  m[2, ] = m[1, ]
  m[3, 1] = NA
  m[4, cols] = NA
  m
}


testthat::test_that("distances with missing values equal the pairwise-deletion reference for 5 to 40 columns", {

  for (cols in c(5, 15, 16, 17, 18, 40)) {

    for (method in num_methods) testthat::expect_equal(dm(num_data(cols), method), ref_matrix(num_data(cols), method), tolerance = 1e-10, info = paste(method, cols))

    for (method in bin_methods) testthat::expect_equal(dm(bin_data(cols), method), ref_matrix(bin_data(cols), method), tolerance = 1e-5, info = paste(method, cols))
  }
})


testthat::test_that("a missing value in one row does not change the distances of the other rows", {

  set.seed(1)
  m = matrix(rnorm(30 * 20), 30)
  m_na = m
  m_na[3, 2] = NA

  for (method in num_methods) testthat::expect_equal(dm(m_na, method)[-3, -3], dm(m, method)[-3, -3], tolerance = 1e-12, info = method)

  testthat::expect_equal(dm(m_na, "euclidean")[-3, -3], unname(as.matrix(dist(m[-3, ]))), tolerance = 1e-12)
})


testthat::test_that("rows without a shared observed column have an undefined distance, also with several threads", {

  m = rbind(c(1, NA, NA), c(NA, 1, 1), c(1, 1, NA), c(NA, NA, 1))          # shared columns of rows (1,2) = 0, (1,3) = 1, (1,4) = 0, (2,3) = 1, (2,4) = 1, (3,4) = 0
  undefined = matrix(FALSE, 4, 4)
  undefined[cbind(c(1, 1, 3), c(2, 4, 4))] = TRUE
  undefined = undefined | t(undefined)

  # a correlation needs two shared columns; chebyshev is tested in a separate R process below

  for (method in setdiff(c(num_methods, bin_methods), c("pearson_correlation", "chebyshev"))) {

    for (threads in 1:2) testthat::expect_identical(is.nan(dm(m, method, threads)), undefined, info = method)
  }
})


testthat::test_that("chebyshev returns NaN for rows without a shared observed column and does not end R", {

  testthat::skip_on_cran()

  pkg = getNamespaceInfo("ClusterR", "path")
  load_code = if (file.exists(file.path(pkg, "Meta", "package.rds"))) sprintf("library(ClusterR, lib.loc = %s)", deparse(dirname(pkg))) else sprintf("suppressMessages(pkgload::load_all(%s, compile = FALSE, quiet = TRUE))", deparse(pkg))
  script = tempfile(fileext = ".R")
  result = tempfile(fileext = ".rds")
  on.exit(unlink(c(script, result)))

  writeLines(c(load_code,
               "m = rbind(c(1, NA), c(NA, 2), c(3, 4))",
               sprintf("saveRDS(lapply(1:2, function(th) distance_matrix(m, 'chebyshev', upper = TRUE, diagonal = TRUE, threads = th)), %s)", deparse(result))), script)

  status = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(script), stdout = FALSE, stderr = FALSE))

  testthat::expect_identical(as.integer(status), 0L)
  testthat::expect_true(file.exists(result))

  if (file.exists(result)) {

    expected = rbind(c(0, NaN, 2), c(NaN, 0, 2), c(2, 2, 0))
    testthat::expect_equal(readRDS(result), list(expected, expected))
  }
})


testthat::test_that("canberra skips columns where both values are 0 and equals stats::dist() otherwise", {

  x = rbind(c(0, 0, 1), c(0, 0, 2), c(0, 0, 1), c(0, 0, 0), c(0, 0, 0), c(0, 1e-9, 0))
  res = dm(x, "canberra")

  testthat::expect_identical(res[1, 3], 0)                  # identical rows
  testthat::expect_identical(res[4, 5], 0)                  # identical rows of zeros
  testthat::expect_equal(res[1, 2], 1 / 3)
  testthat::expect_equal(res[1, 4], 1)
  testthat::expect_equal(res[4, 6], 1)                      # a value far below 1e-6 is still a difference
  testthat::expect_identical(res, t(res))
  testthat::expect_equal(dm(x[6:1, ], "canberra"), res[6:1, 6:1])            # the order of the rows does not matter

  # stats::dist() scales the sum by (columns / columns used); undo this before the comparison

  set.seed(2)
  m = matrix(sample(c(0, 0, 1, 2.5, -3), 20 * 18, replace = TRUE), 20)
  used = outer(1:20, 1:20, Vectorize(function(i, j) sum(m[i, ] != 0 | m[j, ] != 0)))
  testthat::expect_equal(dm(m, "canberra"), unname(as.matrix(dist(m, "canberra"))) * used / ncol(m), tolerance = 1e-12)
})


testthat::test_that("jaccard equals stats::dist(method = 'binary'), also for rows without any 1", {

  x = rbind(c(0, 0, 0), c(0, 0, 0), c(1, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 0, 1))
  testthat::expect_identical(dm(x, "jaccard_coefficient")[1, 2], 0)
  testthat::expect_identical(dm(x, "jaccard_coefficient")[3, 4], 0)
  testthat::expect_equal(dm(x, "jaccard_coefficient"), unname(as.matrix(dist(x, "binary"))), tolerance = 1e-12)

  set.seed(3)
  m = matrix(rbinom(25 * 6, 1, 0.3) + 0, 25)
  testthat::expect_equal(dm(m, "jaccard_coefficient"), unname(as.matrix(dist(m, "binary"))), tolerance = 1e-12)
  testthat::expect_true(all(dm(m, "jaccard_coefficient") >= 0 & dm(m, "jaccard_coefficient") <= 1))
})


testthat::test_that("distances are symmetric, not negative and 0 for identical rows", {

  for (cols in c(1, 3, 17)) {

    m = num_data(cols)
    for (method in c("euclidean", "manhattan", "chebyshev", "canberra", "minkowski")) {

      res = dm(if (cols == 1) m[-(3:5), , drop = FALSE] else m, method)
      testthat::expect_identical(res[1, 2], 0, info = paste(method, cols))
      testthat::expect_true(all(res >= 0), info = paste(method, cols))
      testthat::expect_identical(res, t(res), info = paste(method, cols))
    }
  }
})


testthat::test_that("one thread and several threads return identical distances", {

  for (method in c(num_methods, "mahalanobis")) {

    m = if (method == "mahalanobis") matrix(rnorm(40 * 5), 40) else num_data(18, 40)
    testthat::expect_identical(dm(m, method, 1), dm(m, method, 4), info = method)
  }

  for (method in bin_methods) testthat::expect_identical(dm(bin_data(18, 40), method, 1), dm(bin_data(18, 40), method, 4), info = method)
})


testthat::test_that("mahalanobis equals stats::mahalanobis()", {

  ref = function(m, inv_cov = solve(cov(m))) unname(sqrt(pmax(apply(m, 1, function(r) mahalanobis(m, r, inv_cov, inverted = TRUE)), 0)))

  for (cols in c(1, 2, 5, 17)) {

    set.seed(cols)
    m = matrix(rnorm(40 * cols), 40) %*% matrix(runif(cols^2), cols)
    m[2, ] = m[1, ]
    m_copy = m + 0
    res = dm(m, "mahalanobis")
    testthat::expect_equal(res, ref(m), tolerance = 1e-8, info = cols)
    testthat::expect_identical(res[1, 2], 0, info = cols)
    testthat::expect_identical(m, m_copy, info = cols)          # the input is not changed
  }

  # columns with a big offset and very different scales: the distance does not depend on either

  set.seed(4)
  m = matrix(rnorm(40 * 4), 40) %*% matrix(runif(16), 4)
  scaled = sweep(sweep(m, 2, c(1e-4, 1, 1e3, 1e6), "*"), 2, c(0, 1e5, -1e6, 1e9), "+")
  testthat::expect_equal(dm(scaled, "mahalanobis"), ref(m), tolerance = 1e-6)

  # singular covariance: one column is twice another one, one column is constant

  m = cbind(c(1, 2, 4, 7, 3), c(2, 4, 8, 14, 6), c(1, 0, 1, 2, 5), 3)
  res = suppressWarnings(dm(m, "mahalanobis"))
  testthat::expect_equal(res, ref(m[, c(1, 3)]), tolerance = 1e-6)

  testthat::expect_identical(dm(matrix(c(1, 2, 4), 1), "mahalanobis"), matrix(0))

  # two almost identical columns: the distance equals that of the data with their (rescaled) difference as a column

  set.seed(6)
  x = matrix(rnorm(90), 30)
  for (noise in c(1e-2, 1e-4, 1e-6)) {

    res = dm(cbind(x[, 1], x[, 1] + noise * x[, 2], x[, 3]), "mahalanobis")
    testthat::expect_equal(res, ref(x), tolerance = 1e-2, info = noise)
  }

  # a numerically singular covariance must not give an error

  res = suppressWarnings(dm(cbind(x[, 1], x[, 1] + 1e-9 * x[, 2], x[, 3]), "mahalanobis"))
  testthat::expect_identical(dim(res), c(30L, 30L))
  testthat::expect_identical(diag(res), rep(0, 30))
})


mahal_ref = function(m) unname(sqrt(pmax(apply(m, 1, function(r) mahalanobis(m, r, solve(cov(m)), inverted = TRUE)), 0)))


testthat::test_that("mahalanobis distances of linearly dependent columns equal those of the independent columns, and predict() gives the fitted labels", {

  # x has linearly dependent columns, and m a subset (or a rescaled version) of them with the same distances

  dependent = list(
    sum = function(a, b) list(x = cbind(a, b, a + b), m = cbind(a, b)),
    offset = function(a, b) list(x = cbind(a + 1e4, b - 1e3, a + b + 9e3), m = cbind(a, b)),
    scales = function(a, b) list(x = cbind(1e-4 * a, 1e6 * b, a + b), m = cbind(a, b)),
    one_hot = function(a, b) { g = outer(rep(1:3, length.out = length(a)), 1:3, "==") + 0; list(x = cbind(g, a), m = cbind(g[, 1:2], a)) })

  for (nam in names(dependent)) {

    for (s in 1:10) {

      set.seed(s)
      d = dependent[[nam]](rnorm(50), rnorm(50))
      x = unname(d$x)
      x_copy = x + 0

      testthat::expect_warning(res <- dm(x, "mahalanobis"), "singular")
      testthat::expect_equal(res, mahal_ref(d$m), tolerance = 1e-6, info = paste(nam, s))
      testthat::expect_identical(suppressWarnings(dm(x, "mahalanobis", 4)), res, info = paste(nam, s))
      testthat::expect_identical(x, x_copy, info = paste(nam, s))          # the input is not changed

      fit = suppressWarnings(Cluster_Medoids(x, 4, "mahalanobis"))
      testthat::expect_equal(suppressWarnings(predict(fit, x)), fit$clusters, info = paste(nam, s))
    }
  }
})


testthat::test_that("a column that is almost a copy is used above the limit of the reciprocal condition number and dropped below it", {

  # two columns with the correlation r = (1 - h) / (1 + h) have the reciprocal condition number (1 - r) / (1 + r) = h. Here h = noise^2

  set.seed(7)
  z = scale(qr.Q(qr(cbind(1, matrix(rnorm(80), 40))))[, -1])                # two uncorrelated columns with variance 1
  limit = 1e-14

  for (ratio in c(0.25, 0.5, 2, 4, 1e4, 1e8)) {

    x = cbind(z[, 1] + sqrt(ratio * limit) * z[, 2], z[, 1] - sqrt(ratio * limit) * z[, 2])
    used = ratio > 1
    testthat::expect_warning(res <- dm(x, "mahalanobis"), if (used) NA else "singular", info = paste(ratio))
    testthat::expect_equal(res, if (used) mahal_ref(z) else mahal_ref(z[, 1, drop = FALSE]), tolerance = 0.1, info = paste(ratio))

    fit = suppressWarnings(Cluster_Medoids(x, 3, "mahalanobis"))
    testthat::expect_equal(suppressWarnings(predict(fit, x)), fit$clusters, info = paste(ratio))
  }

  # at the limit rounding decides, but the result is one of the two and the warning says which one

  x = cbind(z[, 1] + sqrt(limit) * z[, 2], z[, 1] - sqrt(limit) * z[, 2])
  dropped = FALSE
  res = withCallingHandlers(dm(x, "mahalanobis"), warning = function(w) { dropped <<- TRUE; invokeRestart("muffleWarning") })
  testthat::expect_equal(res, if (dropped) mahal_ref(z[, 1, drop = FALSE]) else mahal_ref(z), tolerance = 0.1)
})


testthat::test_that("mahalanobis distances with few rows equal the reference if there are more rows than columns", {

  for (cols in c(1, 3, 8)) {

    for (rows in cols + 1:3) {

      set.seed(cols + rows)
      m = matrix(rnorm(rows * cols), rows)
      testthat::expect_equal(dm(m, "mahalanobis"), mahal_ref(m), tolerance = 1e-6, info = paste(rows, cols))

      # with one row more than columns all distances are equal, so any difference between the two calculations would change the labels

      if (cols > 1) {

        fit = Cluster_Medoids(m, 3, "mahalanobis")
        testthat::expect_equal(predict(fit, m), fit$clusters, info = paste(rows, cols))
      }
    }

    # as many rows as columns or fewer: only the shape is defined

    res = suppressWarnings(dm(matrix(rnorm(cols^2), cols), "mahalanobis"))
    testthat::expect_identical(dim(res), c(as.integer(cols), as.integer(cols)))
    testthat::expect_identical(diag(res), rep(0, cols))
  }
})


testthat::test_that("mahalanobis is not much slower than euclidean", {

  testthat::skip_on_cran()

  set.seed(5)
  m = matrix(rnorm(1500 * 20), 1500)
  best = function(method) min(replicate(3, system.time(dm(m, method))[["elapsed"]]))

  testthat::expect_lt(best("mahalanobis") / best("euclidean"), 4)
})
