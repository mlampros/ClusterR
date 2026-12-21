# external_validation: the entropy of the clusters, partitions with one group or only single-member groups, missing labels

context('external_validation - entropy, degenerate partitions and missing labels')


all_methods = c('rand_index', 'adjusted_rand_index', 'jaccard_index', 'fowlkes_mallows_index', 'mirkin_metric',
                'purity', 'entropy', 'nmi', 'var_info', 'nvi')

# the best value of each method, the value of a partition compared with itself

best = c(rand_index = 1, adjusted_rand_index = 1, jaccard_index = 1, fowlkes_mallows_index = 1, mirkin_metric = 0,
         purity = 1, entropy = 0, nmi = 1, var_info = 0, nvi = 0)

scores = function(true_labels, clusters, methods = all_methods) {

  sapply(methods, function(m) external_validation(true_labels, clusters, method = m))
}


# the measures in plain R: the pairs of observations one by one, and the entropies from the observations of each group

ref_scores = function(true_labels, clusters) {

  n = length(true_labels)
  pairs = utils::combn(n, 2)
  same_t = true_labels[pairs[1, ]] == true_labels[pairs[2, ]]
  same_c = clusters[pairs[1, ]] == clusters[pairs[2, ]]

  a = sum(same_t & same_c)
  expected = sum(same_t) * sum(same_c) / length(same_t)

  H = function(labels) {
    p = as.vector(table(labels)) / length(labels)
    -sum(p * log2(p))
  }

  groups = split(true_labels, clusters)
  h_joint = H(paste(true_labels, clusters))
  mi = H(true_labels) + H(clusters) - h_joint

  c(rand_index = mean(same_t == same_c),
    adjusted_rand_index = (a - expected) / ((sum(same_t) + sum(same_c)) / 2 - expected),
    jaccard_index = a / sum(same_t | same_c),
    fowlkes_mallows_index = a / sqrt(sum(same_t) * sum(same_c)),
    mirkin_metric = 2 * sum(same_t != same_c),
    purity = sum(sapply(groups, function(g) max(table(g)))) / n,
    entropy = sum(sapply(groups, function(g) length(g) / n * H(g))) / log2(length(unique(true_labels))),
    nmi = 2 * mi / (H(true_labels) + H(clusters)),
    var_info = 2 * h_joint - H(true_labels) - H(clusters),
    nvi = 1 - mi / h_joint)
}


testthat::test_that("the entropy is the average entropy of the true labels within the clusters", {

  # pure clusters: 0

  testthat::expect_equal( external_validation(c(1, 1, 2, 2), 1:4, method = 'entropy'), 0 )
  testthat::expect_equal( external_validation(rep(1:3, each = 4), rep(1:6, each = 2), method = 'entropy'), 0 )

  # a single cluster with classes of the same size: 1

  testthat::expect_equal( external_validation(rep(1:3, 4), rep(1, 12), method = 'entropy'), 1 )

  # one pure cluster and one cluster with a 1 : 3 mix, by hand

  h = -(0.25 * log2(0.25) + 0.75 * log2(0.75))
  testthat::expect_equal( external_validation(c(1, 1, 1, 1, 1, 2, 2, 2), rep(1:2, each = 4), method = 'entropy'), h / 2 )
})


testthat::test_that("every method equals its definition in plain R", {

  set.seed(1)

  for (k_true in c(2, 3, 5)) {

    for (k in c(2, 3, 4, 8)) {

      true_labels = c(seq_len(k_true), sample(k_true, 40 - k_true, replace = TRUE))
      clusters = c(seq_len(k), sample(k, 40 - k, replace = TRUE))

      testthat::expect_equal( scores(true_labels, clusters), ref_scores(true_labels, clusters), info = paste(k_true, k) )
    }
  }

  # real labels

  true_labels = as.numeric(datasets::iris$Species)
  clusters = stats::cutree(stats::hclust(stats::dist(datasets::iris[, 1:4]), 'average'), 4)

  testthat::expect_equal( scores(true_labels, unname(clusters)), ref_scores(true_labels, clusters) )
})


testthat::test_that("the normalized measures are between 0 and 1", {

  set.seed(2)

  normalized = c('rand_index', 'jaccard_index', 'purity', 'entropy', 'nmi', 'nvi')

  for (n in c(2, 5, 30)) {

    for (k_true in unique(c(1, 2, n - 1, n))) {

      for (k in unique(c(1, 2, n - 1, n))) {

        true_labels = sample(rep(seq_len(k_true), length.out = n))
        clusters = sample(rep(seq_len(k), length.out = n))
        res = scores(true_labels, clusters, normalized)

        testthat::expect_true( all(is.finite(res) & res >= -1e-12 & res <= 1 + 1e-12), info = paste(n, k_true, k) )
      }
    }
  }
})


testthat::test_that("a partition compared with itself has the best value of every method, for 1 to n groups", {

  for (n in c(1, 2, 3, 10)) {

    for (k in seq_len(n)) {

      labels = rep(seq_len(k), length.out = n)

      testthat::expect_equal( scores(labels, labels), best, info = paste(n, k) )

      # the numbers of the labels do not matter

      testthat::expect_equal( scores(labels, 100 - labels), best, info = paste(n, k) )
    }
  }

  # sizes for which the number of pairs is larger than the largest integer

  n = 70000

  testthat::expect_equal( external_validation(rep(1, n), rep(2, n)), 1 )
  testthat::expect_equal( external_validation(rep(1, n), rep(2, n), method = 'nvi'), 0 )
})


testthat::test_that("only one partition with one group, or with only single-member groups, is not a perfect match", {

  one = rep(1, 6)
  two = rep(1:2, 3)
  single = 1:6

  for (x in list(list(one, two), list(two, one), list(one, single), list(single, one), list(two, single), list(single, two))) {

    testthat::expect_equal( external_validation(x[[1]], x[[2]], method = 'adjusted_rand_index'), 0 )
    testthat::expect_lt( external_validation(x[[1]], x[[2]], method = 'rand_index'), 1 )
    testthat::expect_lt( external_validation(x[[1]], x[[2]], method = 'jaccard_index'), 1 )
    testthat::expect_gt( external_validation(x[[1]], x[[2]], method = 'nvi'), 0 )
  }

  # one group less than the number of observations

  testthat::expect_equal( scores(c(1, 1:5), c(1:5, 5)), ref_scores(c(1, 1:5), c(1:5, 5)) )
})


testthat::test_that("empty vectors are not a perfect match", {

  for (m in c('rand_index', 'adjusted_rand_index', 'jaccard_index', 'fowlkes_mallows_index')) {

    testthat::expect_true( is.nan(external_validation(numeric(0), numeric(0), method = m)), info = m )
  }
})


testthat::test_that("the entropy is 0 if there is a single true class", {

  for (clusters in list(rep(1, 6), rep(1:2, 3), c(1, 1:5), 1:6)) {

    testthat::expect_identical( external_validation(rep(1, 6), clusters, method = 'entropy'), 0 )
  }
})


testthat::test_that("the summary shows the same values as the methods", {

  shown = function(true_labels, clusters) {

    out = utils::capture.output(res <- external_validation(true_labels, clusters, summary_stats = TRUE))
    out = out[grepl(':', out)]
    values = suppressWarnings(as.numeric(sub('.*:', '', out)))
    names(values) = trimws(sub(':[^:]*$', '', out))

    res_names = c(rand_index = 'accuracy OR rand-index', adjusted_rand_index = 'adjusted-rand-index',
                  jaccard_index = 'jaccard-index', fowlkes_mallows_index = 'fowlkes-mallows-index',
                  mirkin_metric = 'mirkin-metric', purity = 'purity', entropy = 'entropy',
                  nmi = 'normalized mutual information', var_info = 'variation of information',
                  nvi = 'normalized var. of information')

    stats::setNames(values[res_names], names(res_names))
  }

  testthat::expect_equal( shown(rep(1, 6), rep(1, 6)), best )
  testthat::expect_equal( shown(1:6, 6:1), best )

  true_labels = rep(1:3, c(5, 6, 7))
  clusters = rep(1:4, length.out = 18)

  testthat::expect_equal( shown(true_labels, clusters), round(ref_scores(true_labels, clusters), 4) )
})


testthat::test_that("missing labels are an error for every method", {

  labels = c(1, 1, 2, 2, 3, 3)

  for (missing_value in c(NA_real_, NaN)) {

    for (position in c(1, 6)) {

      with_na = labels
      with_na[position] = missing_value

      for (m in all_methods) {

        testthat::expect_error( external_validation(with_na, labels, method = m), 'true_labels.*missing' )
        testthat::expect_error( external_validation(labels, with_na, method = m), 'clusters.*missing' )
      }
    }
  }

  testthat::expect_error( external_validation(c(1L, NA, 2L), c(1L, 1L, 2L)), 'true_labels.*missing' )
  testthat::expect_error( external_validation(labels, rep(NA_real_, 6)), 'clusters.*missing' )
  testthat::expect_error( external_validation(labels, c(NA, labels[-1]), summary_stats = TRUE), 'clusters.*missing' )
})
