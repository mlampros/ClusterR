# predict() and print() for the fits of Cluster_Medoids() and Clara_Medoids(): the fitted object
# includes everything that the two methods need

context('k-medoids - predict and print')


# distances of the rows of x to the rows of m in plain R

ref_dist = function(x, m, method, p = 1, covariance = NULL) {

  one = function(a, b) switch(method,
                              euclidean = sqrt(sum((a - b)^2)),
                              manhattan = sum(abs(a - b)),
                              chebyshev = max(abs(a - b)),
                              minkowski = sum(abs(a - b)^p)^(1 / p))

  if (method == "mahalanobis") {
    out = sapply(seq_len(nrow(m)), function(j) sqrt(stats::mahalanobis(x, m[j, ], covariance)))
  } else {
    out = sapply(seq_len(nrow(m)), function(j) sapply(seq_len(nrow(x)), function(i) one(x[i, ], m[j, ])))
  }
  matrix(out, nrow(x), nrow(m))
}

two_groups = function() rbind(matrix(rnorm(500), 50), matrix(rnorm(500, 8), 50))

printed = function(x) utils::capture.output(print(x))

numbers = function(line) as.numeric(strsplit(trimws(line), " +")[[1]][-1])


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


#================================================================ mahalanobis

testthat::test_that("a single new row can be predicted with a mahalanobis fit", {

  res = run_in_new_r('
    set.seed(1)
    x = matrix(rnorm(60), 20, 3)
    fits = list(Cluster_Medoids(x, 3, "mahalanobis"), Clara_Medoids(x, 3, 3, 0.5, "mahalanobis"))
    lapply(fits, function(fit) list(
      fitted = fit$clusters,
      predicted = sapply(1:20, function(i) predict(fit, x[i, , drop = FALSE])),
      fuzzy_all = predict(fit, x, fuzzy = TRUE),
      fuzzy_one = t(sapply(1:20, function(i) predict(fit, x[i, , drop = FALSE], fuzzy = TRUE)))))')

  testthat::expect_equal(res$status, 0)
  testthat::expect_length(res$value, 2)

  for (fit in res$value) {
    testthat::expect_equal(fit$predicted, fit$fitted)
    testthat::expect_equal(fit$fuzzy_one, fit$fuzzy_all)
  }
})


testthat::test_that("predict_Medoids() gives an error if the covariance of the new data is not defined", {

  res = run_in_new_r('
    set.seed(1)
    x = matrix(rnorm(60), 20, 3)
    message_of = function(code) tryCatch({ code; "no error" }, error = conditionMessage)
    list(one_row = message_of(predict_Medoids(x[1, , drop = FALSE], x[1:2, ], "mahalanobis")),
         one_row_threads = message_of(predict_Medoids(x[1, , drop = FALSE], x[1:2, ], "mahalanobis", threads = 2)),
         one_value = message_of(predict_Medoids(x[1, 1, drop = FALSE], x[1:2, 1, drop = FALSE], "mahalanobis")),
         clara = message_of(Clara_Medoids(x[1, , drop = FALSE], 1, 1, 1, "mahalanobis")))')

  testthat::expect_equal(res$status, 0)

  for (nam in c("one_row", "one_row_threads", "one_value", "clara")) {
    testthat::expect_match(res$value[[nam]], "covariance", info = nam)
  }

  set.seed(1)
  x = matrix(rnorm(60), 20, 3)

  testthat::expect_length(predict_Medoids(x[0, ], x[1:2, ], "mahalanobis")$clusters, 0)

  for (n in c(4, 5, 20)) {                                                          # more rows than columns
    ref = ref_dist(x[1:n, ], x[1:3, ], "mahalanobis", covariance = stats::cov(x[1:n, ]))
    testthat::expect_equal(predict_Medoids(x[1:n, ], x[1:3, ], "mahalanobis")$dissimilarity, sum(apply(ref, 1, min)), info = paste(n))
  }
})


testthat::test_that("predict_Medoids() with as many rows as columns, or fewer, uses the pseudo-inverse of the covariance", {

  # n rows of rank n - 1: the squared distance of two different rows is 2 * (n - 1). The constant columns make the covariance exactly singular

  set.seed(1)
  x = matrix(rnorm(60), 20, 3)

  for (n in 2:3) {

    y = x[1:n, ]
    y[, n:3] = 0
    testthat::expect_warning(res <- predict_Medoids(y, y[1, , drop = FALSE], "mahalanobis"), "pseudo-inverse")
    testthat::expect_equal(res$clusters, rep(1, n), info = paste(n))
    testthat::expect_equal(res$dissimilarity, (n - 1) * sqrt(2 * (n - 1)), info = paste(n))

    res = suppressWarnings(predict_Medoids(y, y, "mahalanobis", threads = 2))
    testthat::expect_equal(res$clusters, 1:n, info = paste(n))
    testthat::expect_equal(res$dissimilarity, 0, info = paste(n))
  }
})


testthat::test_that("a row is predicted from its defined mahalanobis distances, and only a row without one is an error", {

  # an invalid inverse (negative diagonal) gives NaN distances on every computer

  set.seed(2)
  x = matrix(rnorm(80), 40, 2)
  fit = Cluster_Medoids(x, 3, "mahalanobis")
  new = matrix(rnorm(400), 200, 2)

  fit$inv_cov = diag(c(1, -1))
  squared = sapply(1:3, function(j) (new[, 1] - fit$medoids[j, 1])^2 - (new[, 2] - fit$medoids[j, 2])^2)
  defined = rowSums(squared >= 0)
  testthat::expect_setequal(defined, 0:3)

  nearest = function(rows) apply(squared[rows, , drop = FALSE], 1, function(r) which.min(ifelse(r < 0, NA, r)))

  for (n_defined in 1:3) {                                                          # some, all but one, and all distances

    rows = which(defined == n_defined)
    testthat::expect_warning(pred <- predict(fit, new[rows, , drop = FALSE]), if (n_defined < 3) "some mahalanobis distances" else NA)
    testthat::expect_equal(pred, nearest(rows), info = paste(n_defined))
    testthat::expect_identical(suppressWarnings(predict(fit, new[rows, , drop = FALSE], threads = 4)), pred, info = paste(n_defined))
  }

  testthat::expect_error(predict(fit, new[which(defined == 0)[1], , drop = FALSE]), "singular")
  testthat::expect_error(predict(fit, new), "singular")                             # one such row is enough

  fit$inv_cov = -diag(2)                                                            # no row except a medoid has a defined distance
  testthat::expect_equal(suppressWarnings(predict(fit, fit$medoids)), 1:3)
  testthat::expect_error(predict(fit, new), "singular")
})


testthat::test_that("training rows get their fitted labels if the covariance of the training data is numerically singular", {

  # the fit itself can be an error for such data, or end the process, so the results are saved after each fit

  dependent = c(sum = "{ a = rnorm(50); b = rnorm(50); unname(cbind(a, b, a + b)) }",
                one_more_column = "matrix(rnorm(110), 10, 11)",
                more_columns = "matrix(rnorm(120), 10, 12)")

  for (nam in names(dependent)) {

    saved = tempfile(fileext = ".rds")

    run_in_new_r(sprintf('
      out = list()
      for (s in 1:10) {
        set.seed(s)
        x = %s
        for (f in c("Cluster_Medoids", if (s < 6) "Clara_Medoids")) {
          fit = suppressWarnings(tryCatch(
            if (f == "Cluster_Medoids") Cluster_Medoids(x, 3, "mahalanobis") else Clara_Medoids(x, 3, 1, 0.7, "mahalanobis"),
            error = function(e) NULL))
          if (is.null(fit)) next
          pred = suppressWarnings(tryCatch(predict(fit, x), error = conditionMessage))
          out[[paste(f, s)]] = list(predicted = pred, fitted = fit$clusters)
          saveRDS(out, %s)
        }
      }', dependent[[nam]], deparse(saved)))

    res = if (file.exists(saved)) readRDS(saved) else list()
    different = Filter(function(fit) !isTRUE(all.equal(fit$predicted, fit$fitted)), res)
    testthat::expect_identical(names(different), if (length(res) > 0) character(0) else NULL, info = nam)
  }
})


testthat::test_that("a mahalanobis prediction uses the covariance of the training data", {

  set.seed(3)
  x = two_groups()
  new = matrix(rnorm(400, 4, 5), 40)

  for (fit in list(Cluster_Medoids(x, 4, "mahalanobis"), Clara_Medoids(x, 4, 3, 0.5, "mahalanobis"))) {

    testthat::expect_equal(predict(fit, x), fit$clusters)

    for (n in c(2, 5, 10, 11, 12, 30, 99)) {                                        # below, at and above the number of columns
      testthat::expect_equal(suppressWarnings(tryCatch(predict(fit, x[1:n, ]), error = conditionMessage)), fit$clusters[1:n], info = paste(n))
    }

    d = ref_dist(new, x[fit$medoid_indices, ], "mahalanobis", covariance = stats::cov(x))
    testthat::expect_equal(predict(fit, new), apply(d, 1, which.min))

    inverse = 1 / (d + 1e-6)
    fuzzy = predict(fit, new, fuzzy = TRUE)
    testthat::expect_equal(fuzzy, inverse / rowSums(inverse), tolerance = 1e-6)
    testthat::expect_equal(rowSums(fuzzy), rep(1, 40))
    testthat::expect_true(all(fuzzy >= 0))
  }
})


testthat::test_that("a fit without the covariance is predicted with a warning", {

  set.seed(3)
  x = two_groups()
  fit = Cluster_Medoids(x, 4, "mahalanobis")
  old = unclass(fit)
  old = structure(old[!names(old) %in% c("inv_cov", "minkowski_p")], class = class(fit))        # as saved by an earlier version

  testthat::expect_warning(pred <- predict(old, x), "covariance")
  testthat::expect_equal(pred, fit$clusters)
})


testthat::test_that("a singular covariance of the training data is calculated without a second warning", {

  x = cbind(rep(1:4, 5), rep(1:5, each = 4), 0)

  count_warnings = function(code) {
    n = 0
    withCallingHandlers(code, warning = function(w) {
      if (grepl("singular", conditionMessage(w))) n <<- n + 1
      invokeRestart("muffleWarning")
    })
    n
  }

  testthat::expect_equal(count_warnings(fit <- Cluster_Medoids(x, 2, "mahalanobis")), 1)
  testthat::expect_equal(count_warnings(pred <- predict(fit, x[1:3, ])), 0)
  d = ref_dist(x[1:3, 1:2], x[fit$medoid_indices, 1:2], "mahalanobis", covariance = stats::cov(x[, 1:2]))
  testthat::expect_equal(d[cbind(1:3, pred)], apply(d, 1, min))
})


#================================================================ minkowski

testthat::test_that("predict() uses the minkowski parameter of the fit", {

  set.seed(3)
  x = two_groups()
  new = matrix(rnorm(400, 4, 5), 40)

  for (p in c(0.5, 1, 1.5, 2, 4)) {

    for (fit in list(Cluster_Medoids(x, 4, "minkowski", minkowski_p = p), Clara_Medoids(x, 4, 3, 0.5, "minkowski", minkowski_p = p))) {

      testthat::expect_equal(predict(fit, x), fit$clusters, info = paste(p))
      testthat::expect_equal(predict(fit, new), apply(ref_dist(new, x[fit$medoid_indices, ], "minkowski", p), 1, which.min), info = paste(p))
      testthat::expect_equal(predict(fit, new, minkowski_p = 3),                    # a value of the user is still used
                             apply(ref_dist(new, x[fit$medoid_indices, ], "minkowski", 3), 1, which.min), info = paste(p))
    }
  }

  testthat::expect_error(predict(fit, x, minkowski_p = 0))
  testthat::expect_error(predict(fit, x, not_an_argument = 1), "unused argument")

  fit$minkowski_p = NULL                                                            # a fit of an earlier version: the default of predict_Medoids()
  testthat::expect_equal(predict(fit, new), apply(ref_dist(new, x[fit$medoid_indices, ], "minkowski", 1), 1, which.min))
})


#================================================================ one cluster, one column, dissimilarity matrix

testthat::test_that("the medoids are a matrix with a row for each cluster, also for one cluster or one column", {

  set.seed(4)
  x = matrix(rnorm(60), 20, 3)
  colnames(x) = c("a", "b", "c")

  for (method in c("euclidean", "mahalanobis")) {
    for (cols in 1:3) {
      for (k in c(1, 2, 19, 20)) {

        dat = x[, seq_len(cols), drop = FALSE]
        info = paste(method, cols, k)

        fits = list(Cluster_Medoids(dat, k, method))
        if (k < 3) fits[[2]] = Clara_Medoids(dat, k, 3, 0.5, method)

        for (fit in fits) {
          testthat::expect_true(is.matrix(fit$medoids), info = info)
          testthat::expect_equal(unname(fit$medoids), unname(dat[fit$medoid_indices, , drop = FALSE]), info = info)
          testthat::expect_equal(dim(fit$medoids), c(k, cols), info = info)
          testthat::expect_equal(predict(fit, dat), fit$clusters, info = info)
          testthat::expect_equal(predict(fit, dat[1:2, , drop = FALSE]), fit$clusters[1:2], info = info)
          testthat::expect_equal(dim(predict(fit, dat, fuzzy = TRUE)), c(20, k), info = info)

          out = printed(fit)
          testthat::expect_true(any(grepl(paste0("Data cols: ", cols, " *$"), out)), info = info)
          testthat::expect_true(any(grepl(paste0("Medoids: ", k, " *$"), out)), info = info)
        }
      }
    }
  }

  testthat::expect_equal(colnames(Cluster_Medoids(x, 1)$medoids), colnames(x))

  # all rows in one sample: both functions return the same medoid
  testthat::expect_equal(unname(Cluster_Medoids(x, 1)$medoids), unname(Clara_Medoids(x, 1, 1, 1)$medoids))
})


testthat::test_that("the printed statistics of one cluster are its medoid and its size", {

  set.seed(4)
  x = matrix(rnorm(60), 20, 3)
  fit = Cluster_Medoids(x, 1)
  out = printed(fit)

  testthat::expect_null(fit$clustering_stats)
  testthat::expect_equal(numbers(grep("index", out, value = TRUE)), fit$medoid_indices)
  testthat::expect_equal(numbers(grep("number_obs", out, value = TRUE)), 20)
})


testthat::test_that("a fit of a dissimilarity matrix is printed, and a prediction is a clear error", {

  set.seed(4)
  x = matrix(rnorm(60), 20, 3)
  d = unname(as.matrix(stats::dist(x)))

  for (k in 1:3) {

    fit = Cluster_Medoids(d, k)
    out = printed(fit)

    testthat::expect_true(any(grepl(paste0("Medoids: ", k, " *$"), out)), info = paste(k))
    testthat::expect_equal(numbers(grep("index", out, value = TRUE)), fit$medoid_indices, info = paste(k))
    testthat::expect_false(any(grepl("Data cols", out)), info = paste(k))
    testthat::expect_error(predict(fit, x), "dissimilarity matrix", info = paste(k))
    testthat::expect_error(predict(fit, d), "dissimilarity matrix", info = paste(k))
    testthat::expect_error(predict_Medoids(x, fit$medoids), "MEDOIDS should be", info = paste(k))
  }

  testthat::expect_null(Cluster_Medoids(d, 2, "mahalanobis")$inv_cov)
})


#================================================================ cluster numbers and print

testthat::test_that("the statistics of Clara_Medoids() have the cluster numbers of the labels", {

  set.seed(1)
  x = matrix(rnorm(400), 200)

  for (k in 1:5) {

    fit = Clara_Medoids(x, k, 3, 0.2)
    sizes = table(fit$clusters)

    testthat::expect_equal(fit$clustering_stats$clusters, as.numeric(names(sizes)), info = paste(k))
    testthat::expect_equal(fit$clustering_stats$number_obs, as.numeric(sizes), info = paste(k))

    out = printed(fit)
    testthat::expect_equal(as.numeric(strsplit(trimws(out[grep("index", out) - 1]), " +")[[1]]), 1:k, info = paste(k))
    testthat::expect_equal(numbers(grep("number_obs", out, value = TRUE)), as.numeric(sizes), info = paste(k))
  }
})


testthat::test_that("the result of predict_Medoids() can be printed", {

  set.seed(1)
  x = matrix(rnorm(40), 20)
  fit = Cluster_Medoids(x, 3)

  for (n in c(20, 1)) {

    pred = predict_Medoids(x[seq_len(n), , drop = FALSE], fit$medoids, fuzzy = TRUE)
    sizes = table(pred$clusters)
    out = printed(pred)

    testthat::expect_s3_class(pred, "MedoidsCluster")
    testthat::expect_true(any(grepl("predict_Medoids", out)), info = paste(n))
    testthat::expect_equal(as.numeric(strsplit(trimws(out[grep("number_obs", out) - 1]), " +")[[1]]), as.numeric(names(sizes)), info = paste(n))
    testthat::expect_equal(numbers(grep("number_obs", out, value = TRUE)), as.numeric(sizes), info = paste(n))
  }

  testthat::expect_error(printed(predict_Medoids(x[0, ], fit$medoids)), NA)
})


#================================================================ reference and threads

testthat::test_that("the predictions equal the plain R reference for every number of threads, with ties and duplicates", {

  set.seed(5)
  x = matrix(sample(0:3, 90, replace = TRUE), 30, 3) * 1.0
  x[30, ] = x[1, ]

  for (method in c("euclidean", "manhattan", "chebyshev", "minkowski", "mahalanobis")) {
    for (k in c(1, 2, 29, 30)) {

      meds = x[seq_len(k), , drop = FALSE]
      info = paste(method, k)
      d = ref_dist(x, meds, method, 3, stats::cov(x))

      one = predict_Medoids(x, meds, method, fuzzy = TRUE, minkowski_p = 3)
      testthat::expect_equal(d[cbind(1:30, one$clusters)], apply(d, 1, min), info = info)
      testthat::expect_equal(one$dissimilarity, sum(apply(d, 1, min)), info = info)
      testthat::expect_equal(rowSums(one$fuzzy_clusters), rep(1, 30), info = info)

      for (threads in c(2, 4)) {
        several = predict_Medoids(x, meds, method, fuzzy = TRUE, minkowski_p = 3, threads = threads)
        testthat::expect_identical(several[c("clusters", "fuzzy_clusters", "dissimilarity")],
                                   one[c("clusters", "fuzzy_clusters", "dissimilarity")], info = info)
      }
    }
  }

  set.seed(3)
  x = two_groups()
  fit = Cluster_Medoids(x, 4, "mahalanobis")

  for (threads in c(2, 4)) {
    testthat::expect_identical(predict(fit, x[1:30, ], fuzzy = TRUE, threads = threads), predict(fit, x[1:30, ], fuzzy = TRUE))
  }

  for (value in c(NA, NaN, Inf)) {
    bad = x
    bad[2, 2] = value
    testthat::expect_error(predict(fit, bad), "NaN's or \\+/- Inf", info = paste(value))
  }
})
