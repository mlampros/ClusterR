# Optimal_Clusters_GMM() uses 'var_floor', and the plotting functions leave the open graphics device and its settings as they were

context('var_floor of Optimal_Clusters_GMM and graphics devices')


#================================================================ var_floor


set.seed(1)
gmm_dat = matrix(stats::rnorm(60), 20)

# GMM() and Optimal_Clusters_GMM() have no 'threads' parameter. The 'threads' of distance_matrix() also applies to the calls after it,
# and one thread is much faster for the many small models of this file

invisible(distance_matrix(gmm_dat, threads = 1))

# the criterion from its definition, for a model of GMM()

ref_criterion = function(data, k, criterion, full, ...) {

  fit = GMM(data, k, full_covariance_matrices = full, ...)
  lp = sweep(fit$Log_likelihood, 2, log(fit$weights), "+")
  m = apply(lp, 1, max)
  loglik = sum(m + log(rowSums(exp(lp - m))))
  d = ncol(data)
  n_par = k * d + k * (if (full) d * (d + 1) / 2 else d) + k - 1
  -2 * loglik + n_par * (if (criterion == "AIC") 2 else log(nrow(data)))
}


testthat::test_that("the criterion equals its definition for the models of GMM() with the same var_floor", {

  check = function(ks, criterion, full, var_floor) {

    res = Optimal_Clusters_GMM(gmm_dat, ks, criterion, km_iter = 10, em_iter = 5, var_floor = var_floor, plot_data = FALSE,
                               full_covariance_matrices = full)
    ref = sapply(ks, function(k) ref_criterion(gmm_dat, k, criterion, full, km_iter = 10, em_iter = 5, var_floor = var_floor))
    testthat::expect_equal(res, ref, tolerance = 1e-8, info = paste(full, criterion, var_floor))
  }

  for (full in c(FALSE, TRUE)) {

    for (var_floor in c(0, 1e-12, 1e-10, 1e-3, 0.5, 5, 1e6))                     # below, at and above the default; below and above the variances
      check(c(1, 2), "BIC", full, var_floor)

    for (var_floor in c(0, 0.5))
      check(c(5, 19, 20), "BIC", full, var_floor)                                # up to one cluster per row

    check(c(1, 2, 20), "AIC", full, 0.5)
  }
})


testthat::test_that("the criterion equals its definition for duplicated rows and every seed mode", {

  dat = rbind(gmm_dat, gmm_dat[1:5, ])

  for (seed_mode in c('static_subset', 'random_subset', 'static_spread', 'random_spread')) {
    for (dist_mode in c('eucl_dist', 'maha_dist')) {

      res = Optimal_Clusters_GMM(dat, c(2, 4), "BIC", dist_mode, seed_mode, 10, 5, var_floor = 0.5, plot_data = FALSE, seed = 3)
      ref = sapply(c(2, 4), function(k) ref_criterion(dat, k, "BIC", FALSE, dist_mode = dist_mode, seed_mode = seed_mode, km_iter = 10, em_iter = 5,
                                                  var_floor = 0.5, seed = 3))
      testthat::expect_equal(res, ref, tolerance = 1e-8, info = paste(seed_mode, dist_mode))
    }
  }
})


testthat::test_that("the default of var_floor is 1e-10 and a negative value is an error", {

  testthat::expect_identical(Optimal_Clusters_GMM(gmm_dat, 5, plot_data = FALSE), Optimal_Clusters_GMM(gmm_dat, 5, plot_data = FALSE, var_floor = 1e-10))
  testthat::expect_error(Optimal_Clusters_GMM(gmm_dat, 5, plot_data = FALSE, var_floor = -1e-10), "var_floor")
})


#================================================================ graphics devices


# run 'fun' with devices that write no files, then close the devices it opened

local_devices = function(fun) {

  old = options(device = function(...) grDevices::pdf(NULL))
  before = grDevices::dev.list()
  on.exit({
    for (d in setdiff(grDevices::dev.list(), before)) grDevices::dev.off(d)
    options(old)
  })
  fun()
}

# 9 separate groups of 4 rows, so that no cluster has only one row

set.seed(2)
x_plot = as.matrix(expand.grid(c(0, 10, 25), c(0, 12, 30)))[rep(1:9, each = 4), ] + stats::rnorm(72, sd = 0.5)
dimnames(x_plot) = NULL
fit_medoids = lapply(1:9, function(k) Cluster_Medoids(x_plot, k))

# the second plot of Optimal_Clusters_Medoids() needs an answer of the user, without it there is a warning

plot_calls = list(
  gmm = function() Optimal_Clusters_GMM(x_plot, 4, "BIC"),
  medoids_dissimilarity = function() suppressWarnings(utils::capture.output(Optimal_Clusters_Medoids(x_plot, 4, "euclidean", criterion = "dissimilarity"))),
  medoids_silhouette = function() suppressWarnings(utils::capture.output(Optimal_Clusters_Medoids(x_plot, 4, "euclidean", criterion = "silhouette"))),
  silhouette_plot = function() Silhouette_Dissimilarity_Plot(fit_medoids[[3]], TRUE),
  dissimilarity_plot = function() Silhouette_Dissimilarity_Plot(fit_medoids[[3]], FALSE),
  plot_2d = function() plot_2d(x_plot, rep(1:2, 18), x_plot[1:2, ]))


testthat::test_that("the plotting functions do not close, open or change a device if one or more are open", {

  for (n_open in 1:3) {
    for (nm in names(plot_calls)) {

      local_devices(function() {
        for (i in 1:n_open) grDevices::pdf(NULL)
        grDevices::dev.set(grDevices::dev.prev())                                # not the newest device, if there are more than one
        devices = grDevices::dev.list()
        current = grDevices::dev.cur()
        plot_calls[[nm]]()
        testthat::expect_identical(grDevices::dev.list(), devices, info = paste(nm, n_open))
        testthat::expect_identical(grDevices::dev.cur(), current, info = paste(nm, n_open))
      })
    }
  }
})


testthat::test_that("the plots are added to the open pdf file", {

  # number of pages of a file with a first plot and the plot of the function

  pages = function(fun, ...) {
    local_devices(function() {
      path = tempfile(fileext = ".pdf")
      on.exit(unlink(path))
      grDevices::pdf(path, compress = FALSE)
      device = grDevices::dev.cur()
      graphics::par(...)
      graphics::plot(1)
      fun()
      if (device %in% grDevices::dev.list()) grDevices::dev.off(device)
      sum(grepl("/Type /Page ", readLines(path, warn = FALSE), fixed = TRUE))
    })
  }

  for (nm in setdiff(names(plot_calls), "plot_2d"))
    testthat::expect_identical(pages(plot_calls[[nm]]), 2L, info = nm)

  testthat::expect_identical(pages(plot_calls$plot_2d), 1L)                      # returns a ggplot object, draws nothing

  for (nm in c("gmm", "medoids_dissimilarity", "medoids_silhouette"))            # the second panel of the user's layout
    testthat::expect_identical(pages(plot_calls[[nm]], mfrow = c(1, 2)), 1L, info = nm)
})


testthat::test_that("Silhouette_Dissimilarity_Plot() restores the graphical parameters", {

  settings = list(list(mfrow = c(1, 1)), list(mfrow = c(1, 2)), list(mfrow = c(2, 2)), list(mfrow = c(3, 2)),
                  list(cex = 1.5, mex = 1.2, mar = c(3, 3, 1, 1), oma = c(1, 0, 2, 0), mgp = c(2, 0.5, 0)))

  for (s in seq_along(settings)) {
    for (k in c(2, 3, 9)) {                                                      # R changes 'cex' for 3 or more panels, the legend changes from 8
      for (silhouette in c(TRUE, FALSE)) {

        local_devices(function() {
          grDevices::pdf(NULL, width = 12, height = 20)
          graphics::par(settings[[s]])
          graphics::plot(1)
          before = graphics::par(no.readonly = TRUE)
          testthat::expect_true(Silhouette_Dissimilarity_Plot(fit_medoids[[k]], silhouette))
          graphics::plot(1)                                                      # the next plot is drawn as the one before
          testthat::expect_equal(graphics::par(no.readonly = TRUE), before, info = paste(s, k, silhouette))
        })
      }
    }
  }
})


testthat::test_that("Silhouette_Dissimilarity_Plot() restores the graphical parameters after an error", {

  local_devices(function() {
    grDevices::pdf(NULL, width = 2, height = 2)
    nms = c("mfrow", "cex", "mex", "oma", "mar", "mgp")
    before = graphics::par(nms)
    testthat::expect_error(Silhouette_Dissimilarity_Plot(fit_medoids[[9]]), "margins")
    testthat::expect_equal(graphics::par(nms), before)
  })
})


testthat::test_that("without an open device the plots open one, and plot_2d() opens none", {

  if (is.null(grDevices::dev.list())) {                                          # another test file can leave a device open

    for (nm in names(plot_calls)) {
      local_devices(function() {
        plot_calls[[nm]]()
        testthat::expect_identical(length(grDevices::dev.list()), if (nm == "plot_2d") 0L else 1L, info = nm)
      })
    }
  }
  else testthat::skip("a graphics device is open")
})
