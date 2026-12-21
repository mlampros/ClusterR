# silhouette_of_clusters(), Cluster_Medoids(), Clara_Medoids() and Optimal_Clusters_Medoids() with a
# single distinct cluster and with clusters of a single member

context('silhouette - one cluster and single members')


full_dist = function(x) unname(as.matrix(stats::dist(x)))


# the silhouette statistics of each row in plain R, from a dissimilarity matrix and the labels 1, 2, ..

ref_silhouette = function(d, labels) {

  groups = sort(unique(labels))

  out = t(sapply(seq_along(labels), function(i) {

    same = setdiff(which(labels == labels[i]), i)
    others = setdiff(groups, labels[i])
    intra = if (length(same) == 0) 0 else mean(d[i, same])
    diameter = if (length(same) == 0) 0 else max(d[i, same])

    if (length(others) == 0) return(c(labels[i], NA, intra, NA, 0, diameter, Inf))

    outer = sapply(others, function(g) mean(d[i, labels == g]))
    b = min(outer)
    width = if (length(same) == 0 || max(intra, b) == 0) 0 else (b - intra) / max(intra, b)
    c(labels[i], others[which.min(outer)], intra, b, width, diameter, min(d[i, labels != labels[i]]))
  }))

  colnames(out) = c('clusters', 'neighbor_clusters', 'intra_clust_dissim', 'outer_clust_dissim', 'silhouette_widths', 'diameter', 'separation')
  out
}


# run code in a new R process, because the original code ends the R session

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


# one new R process for all inputs with a single distinct cluster; its results are used by the tests below

one_cluster = run_in_new_r("
  set.seed(1)
  x = matrix(rnorm(40), 20)
  same = matrix(1:3, 20, 3, byrow = TRUE)
  list(x = x,
       silhouette = silhouette_of_clusters(x, rep(1, 20)),
       other_label = silhouette_of_clusters(x, rep(7L, 20)),
       one_row = silhouette_of_clusters(x[1, , drop = FALSE], 1),
       two_rows = silhouette_of_clusters(x[1:2, ], c(1, 1)),
       medoids = lapply(c(1, 2, 4), function(th) Cluster_Medoids(same, 3, threads = th, fuzzy = TRUE)),
       medoids_two_rows = Cluster_Medoids(same[1:2, ], 2),
       no_swap = Cluster_Medoids(same, 2, swap_phase = FALSE),
       clara = Clara_Medoids(same, 2, samples = 2, sample_size = 0.5),
       optimal = Optimal_Clusters_Medoids(same, 3, 'euclidean', plot_clusters = FALSE))
")


#================================================================ a single distinct cluster


testthat::test_that("one cluster gives silhouette widths of 0 and does not end the R session", {

  testthat::expect_identical(one_cluster$status, 0L)
  res = one_cluster$value
  testthat::skip_if(is.null(res), "the R session ended")

  d = full_dist(res$x)
  intra = rowSums(d) / 19

  for (item in c("silhouette", "other_label")) {

    silh = res[[item]]
    label = if (item == "silhouette") 1 else 7

    testthat::expect_equal(unname(silh$silhouette_matrix), unname(cbind(rep(label, 20), intra, 0)), info = item)
    testthat::expect_identical(colnames(silh$silhouette_matrix), c('cluster', 'intra_cluster_dissim', 'silhouette'), info = item)
    testthat::expect_equal(unlist(silh$silhouette_summary), c(cluster = label, size = 20, avg_intra_dissim = mean(intra), avg_silhouette = 0), info = item)
    testthat::expect_identical(silh$silhouette_global_average, 0, info = item)
  }

  testthat::expect_equal(unname(res$one_row$silhouette_matrix), matrix(c(1, 0, 0), 1))
  testthat::expect_equal(unname(res$two_rows$silhouette_matrix), cbind(c(1, 1), d[1, 2], 0))
})


testthat::test_that("the k-medoids functions return the clustering of identical rows", {

  testthat::expect_identical(one_cluster$status, 0L)
  res = one_cluster$value
  testthat::skip_if(is.null(res), "the R session ended")

  for (fit in c(res$medoids, list(res$no_swap, res$medoids_two_rows, res$clara))) {

    silh = fit$silhouette_matrix

    testthat::expect_true(all(fit$clusters == 1))
    testthat::expect_length(fit$medoid_indices, 1)
    testthat::expect_identical(fit$best_dissimilarity, 0)
    testthat::expect_true(all(silh$clusters == 1))
    testthat::expect_true(all(is.na(silh$neighbor_clusters) & !is.nan(silh$neighbor_clusters)))
    testthat::expect_true(all(is.na(silh$outer_clust_dissim) & !is.nan(silh$outer_clust_dissim)))
    testthat::expect_true(all(silh$silhouette_widths == 0))
    testthat::expect_true(all(silh$intra_clust_dissim == 0))
    testthat::expect_true(all(silh$diameter == 0))
  }

  parts = c("medoid_indices", "clusters", "silhouette_matrix", "clustering_stats", "fuzzy_probs")
  testthat::expect_identical(res$medoids[[2]][parts], res$medoids[[1]][parts])
  testthat::expect_identical(res$medoids[[3]][parts], res$medoids[[1]][parts])
  testthat::expect_equal(res$medoids[[1]]$clustering_stats$number_obs, 20)

  for (k in 2:3) {
    testthat::expect_identical(res$optimal[[k]]$avg_intra_clust_dissimilarity, 0)
    testthat::expect_identical(res$optimal[[k]]$avg_width_silhouette, 0)
  }
})


#================================================================ clusters with a single member


testthat::test_that("a single member has an intra-cluster dissimilarity of 0, as two identical members have", {

  set.seed(1)
  x = matrix(rnorm(100), 50)
  single = Cluster_Medoids(rbind(x, c(500, 500)), 2)$silhouette_matrix
  twice = Cluster_Medoids(rbind(x, c(500, 500), c(500, 500)), 2)$silhouette_matrix

  testthat::expect_identical(single$intra_clust_dissim[51], 0)
  testthat::expect_identical(single$intra_clust_dissim[51], twice$intra_clust_dissim[51])
  testthat::expect_identical(single$diameter[51], 0)                                         # an average can not exceed the maximum
  testthat::expect_identical(single$silhouette_widths[51], 0)
  testthat::expect_equal(single[1:50, ], twice[1:50, ])                                      # the other rows do not depend on it

  silh_single = silhouette_of_clusters(rbind(x, c(500, 500)), c(rep(1, 50), 2))
  silh_twice = silhouette_of_clusters(rbind(x, c(500, 500), c(500, 500)), c(rep(1, 50), 2, 2))

  testthat::expect_equal(unname(silh_single$silhouette_matrix[51, ]), c(2, 0, 0))
  testthat::expect_identical(silh_single$silhouette_summary$avg_intra_dissim, silh_twice$silhouette_summary$avg_intra_dissim)
  testthat::expect_identical(silh_single$silhouette_summary$avg_silhouette[2], 0)
})


testthat::test_that("Optimal_Clusters_Medoids() returns the average dissimilarity if a cluster has one member", {

  set.seed(1)
  x = rbind(matrix(rnorm(100), 50), c(500, 500))
  d = full_dist(x)

  for (criterion in c("dissimilarity", "silhouette")) {

    opt = Optimal_Clusters_Medoids(x, 4, "euclidean", criterion = criterion, plot_clusters = FALSE)

    for (k in 2:4) {

      ref = ref_silhouette(d, Cluster_Medoids(x, k)$clusters)

      testthat::expect_true(any(ref[, 'diameter'] == 0), info = paste(criterion, k))                       # there is a single member
      testthat::expect_equal(opt[[k]]$avg_intra_clust_dissimilarity, mean(ref[, 'intra_clust_dissim']), info = paste(criterion, k))
      testthat::expect_equal(opt[[k]]$sum_intra_dissim, sum(ref[, 'intra_clust_dissim']), info = paste(criterion, k))
      testthat::expect_equal(opt[[k]]$avg_width_silhouette, mean(ref[, 'silhouette_widths']), info = paste(criterion, k))
    }
  }
})


testthat::test_that("the 'dissimilarity' criterion of Optimal_Clusters_KMeans() still leaves out single members", {

  x = rbind(matrix(c(0, 0, 0, 1, 1, 0, 1, 1), 4, byrow = TRUE), c(500, 500))
  d = full_dist(x[1:4, ])

  opt = Optimal_Clusters_KMeans(x, 2:2, criterion = "dissimilarity", num_init = 5, plot_clusters = FALSE)

  testthat::expect_equal(opt[length(opt)], mean(rowSums(d) / 3))
})


#================================================================ comparison with plain R


testthat::test_that("the silhouette matrix equals the plain R reference for k = 1 to n, with ties and duplicates", {

  for (seed in 1:4) {

    set.seed(seed)
    n = c(5, 8, 12, 15)[seed]
    x = matrix(sample(1:5, 2 * n, replace = TRUE), n)                           # many ties
    x[n, ] = x[1, ]                                                               # at least one duplicate
    distinct = nrow(unique(x))
    d = full_dist(x)

    for (k in unique(c(2, 3, distinct - 1, distinct))) {                          # more clusters than distinct rows are the topic of the first tests

      info = paste("seed", seed, "k", k)
      fit = Cluster_Medoids(x, k)
      ref = ref_silhouette(d, fit$clusters)

      testthat::expect_equal(as.matrix(fit$silhouette_matrix)[, -2], ref[, -2], info = info)

      nearest = sapply(seq_len(n), function(i) mean(d[i, fit$clusters == fit$silhouette_matrix$neighbor_clusters[i]]))
      testthat::expect_equal(nearest, unname(ref[, 'outer_clust_dissim']), info = info)          # the neighbour is a nearest cluster (ties)
      testthat::expect_true(all(abs(fit$silhouette_matrix$silhouette_widths) <= 1), info = info)
    }
  }

  set.seed(9)
  x = matrix(rnorm(20), 10)                                                       # distinct rows
  d = full_dist(x)

  for (k in c(2, 9, 10)) {

    fit = Cluster_Medoids(x, k)
    testthat::expect_equal(as.matrix(fit$silhouette_matrix), ref_silhouette(d, fit$clusters), info = paste("k", k))
  }

  testthat::expect_true(all(fit$silhouette_matrix$intra_clust_dissim == 0))       # k = n
  testthat::expect_true(all(fit$silhouette_matrix$silhouette_widths == 0))
})


testthat::test_that("silhouette_of_clusters() equals the plain R reference for 1 to n clusters", {

  set.seed(3)
  x = rbind(matrix(rnorm(20), 10), matrix(1, 2, 2))                               # two identical rows
  d = full_dist(x)
  n = nrow(x)

  for (k in c(2, 3, n - 1, n)) {

    labels = c(seq_len(k), rep(1, n - k))
    silh = silhouette_of_clusters(x, labels)
    ref = ref_silhouette(d, labels)[order(labels), c('clusters', 'intra_clust_dissim', 'silhouette_widths')]

    testthat::expect_equal(unname(silh$silhouette_matrix), unname(ref), info = paste("k", k))
    testthat::expect_equal(silh$silhouette_summary$size, as.vector(table(labels)), info = paste("k", k))
    testthat::expect_equal(silh$silhouette_summary$avg_intra_dissim, as.vector(tapply(ref[, 2], ref[, 1], mean)), info = paste("k", k))
    testthat::expect_equal(silh$silhouette_global_average, mean(ref[, 3]), info = paste("k", k))
  }
})


testthat::test_that("one thread and several threads give the same silhouette matrix, with a single member", {

  set.seed(4)
  x = rbind(matrix(rnorm(80), 40), matrix(rnorm(40, 20), 20), c(500, 500))
  x[60, ] = x[59, ]
  d = full_dist(x)
  one = Cluster_Medoids(x, 3, swap_phase = FALSE, threads = 1)

  testthat::expect_equal(as.matrix(one$silhouette_matrix), ref_silhouette(d, one$clusters))
  testthat::expect_identical(sum(one$clusters == one$clusters[61]), 1L)

  for (threads in c(2, 4)) {

    several = Cluster_Medoids(x, 3, swap_phase = FALSE, threads = threads)
    testthat::expect_identical(several$silhouette_matrix, one$silhouette_matrix, info = paste(threads))
    testthat::expect_identical(several$clustering_stats, one$clustering_stats, info = paste(threads))
  }
})


#================================================================ plots


testthat::test_that("the plots of Optimal_Clusters_Medoids() work if all dissimilarities or widths are 0", {

  old = options(device = function(...) grDevices::pdf(NULL))                      # the function opens a new device
  on.exit({ if (grDevices::dev.cur() != 1) grDevices::dev.off(); options(old) })

  x = matrix(c(1, 4, 11), 3)                                                    # 3 clusters for 3 rows: only single members

  for (criterion in c("dissimilarity", "silhouette")) {

    opt = suppressWarnings(Optimal_Clusters_Medoids(x, 3, "euclidean", criterion = criterion))
    testthat::expect_identical(opt[[3]]$avg_intra_clust_dissimilarity, 0, info = criterion)
    testthat::expect_identical(opt[[3]]$avg_width_silhouette, 0, info = criterion)
  }

  pair = matrix(c(1, 4), 2)                                                     # every value of the plot is 0

  for (criterion in c("dissimilarity", "silhouette")) {

    opt = suppressWarnings(Optimal_Clusters_Medoids(pair, 2, "euclidean", criterion = criterion))
    testthat::expect_identical(opt[[2]]$avg_intra_clust_dissimilarity, 0, info = criterion)
  }
})
