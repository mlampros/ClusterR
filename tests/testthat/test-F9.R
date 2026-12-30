# affinity propagation: sums of the similarities, (i, j, similarity) triplets and the bound of the preference range

context('affinity propagation - similarity sums, triplets and preference range')


# similarities of random points: minus the squared euclidean distances

sim_matrix = function(n, seed) {

  set.seed(seed)
  S = -as.matrix(stats::dist(matrix(stats::rnorm(2 * n), n)))^2
  dimnames(S) = NULL
  S
}

# all pairs of a matrix as triplets, the indices start from 0

as_triplets = function(S) cbind(c(row(S)) - 1, c(col(S)) - 1, c(S))

# the function prints a message for similarities of -Inf

quiet_ap = function(...) {
  utils::capture.output(res <- AP_affinity_propagation(...))
  res
}


# affinity propagation in plain R (Frey and Dueck 2007): damped responsibilities and availabilities, the exemplars are the
# points with r(k, k) + a(k, k) > 0, and the best member of each cluster becomes its exemplar

ref_ap = function(S, p, maxits = 1000, convits = 100, damp = 0.9) {

  n = nrow(S)
  diag(S) = p
  S[S == -Inf] = -.Machine$double.xmax
  R = A = matrix(0, n, n)
  history = matrix(NA, n, convits)

  for (it in 1:maxits) {

    AS = A + S
    R_new = S
    for (i in 1:n) for (k in 1:n) R_new[i, k] = S[i, k] - max(AS[i, -k])
    R = (1 - damp) * R_new + damp * R

    A_new = A
    for (k in 1:n) {
      pos = pmax(R[, k], 0)
      for (i in 1:n) {
        A_new[i, k] = if (i == k) sum(pos[-k]) else min(0, R[k, k] + sum(pos[-c(i, k)]))
      }
    }
    A = (1 - damp) * A_new + damp * A

    E = diag(A) + diag(R) > 0
    history[, (it - 1) %% convits + 1] = E
    if (it >= convits && any(E) && all(rowSums(history) %in% c(0, convits))) break
  }

  assign_points = function(I) {
    cl = I[apply(S[, I, drop = FALSE], 1, which.max)]
    cl[I] = I
    cl
  }

  I = which(E)
  cl = assign_points(I)
  I = sapply(I, function(k) { m = which(cl == k); m[which.max(colSums(S[m, m, drop = FALSE]))] })
  list(exemplars = I, clusters = assign_points(I), iterations = it)
}


# the sums that belong to the returned clusters

check_sums = function(ap, S, p) {

  n = nrow(S)
  p = rep(p, length.out = n)
  cl = ap$clusters_vectorized + 1
  others = which(cl != seq_len(n))
  dpsim = sum(S[cbind(others, cl[others])])
  expref = sum(p[ap$exemplars + 1])

  testthat::expect_equal( c(ap$dpsim, ap$expref, ap$netsim) / abs(dpsim + expref), c(dpsim, expref, dpsim + expref) / abs(dpsim + expref) )
}


# the preference range in plain R, with the similarity 0 of a point to itself

ref_range = function(S, method) {

  n = nrow(S)
  one = max(colSums(S))

  if (method == 'bound') {
    S0 = S
    diag(S0) = -Inf
    m = sort(apply(S0, 1, max))
    two = sum(m[-(1:2)])
  }
  else {
    two = max(utils::combn(n, 2, function(j) sum(pmax(S[, j[1]], S[, j[2]]))))
  }

  diag(S) = -Inf
  c(if (one == -Inf) NaN else one - two, max(S))
}


testthat::test_that("netsim, dpsim and expref are the sums of the similarities and preferences", {

  S = sim_matrix(50, 1)

  for (f in c(1e-12, 1e-3, 1, 1e3, 1e9, 1e15)) {        # below 1, around 1 and above the largest integer

    ap = AP_affinity_propagation(S * f, stats::median(S * f))
    testthat::expect_identical( ap$K, 8L )
    check_sums(ap, S * f, stats::median(S * f))
  }

  # one preference per point, and positive similarities

  p = seq(-4, -1, length.out = 50)
  check_sums(AP_affinity_propagation(S, p), S, p)
  check_sums(AP_affinity_propagation(S + 20, 18.5), S + 20, 18.5)
})


testthat::test_that("the sums are the same with details = TRUE, and the printed sums are not whole numbers", {

  S = sim_matrix(50, 1)
  out = utils::capture.output(ap <- AP_affinity_propagation(S, stats::median(S), details = TRUE))
  ref = AP_affinity_propagation(S, stats::median(S))

  testthat::expect_equal( ap[c('K', 'netsim', 'dpsim', 'expref')], ref[c('K', 'netsim', 'dpsim', 'expref')] )

  printed = function(txt) as.numeric(sub('.*: *', '', grep(txt, out, value = TRUE)))

  testthat::expect_equal( printed('Net similarity'), ref$netsim, tolerance = 1e-4 )
  testthat::expect_equal( printed('Similarities of data points'), ref$dpsim, tolerance = 1e-4 )
  testthat::expect_equal( printed('Preferences of selected'), ref$expref, tolerance = 1e-4 )
})


testthat::test_that("without exemplars the sums are 0 and the clusters are missing", {

  for (details in c(FALSE, TRUE)) {

    utils::capture.output(ap <- AP_affinity_propagation(sim_matrix(10, 1), -1000, maxits = 1, details = details))

    testthat::expect_identical( ap$K, 0L )
    testthat::expect_identical( c(ap$netsim, ap$dpsim, ap$expref), c(0, 0, 0) )
    testthat::expect_identical( ap$clusters_vectorized, rep(NA_integer_, 10) )
  }
})


testthat::test_that("the clusters equal those of the algorithm in plain R, also for incomplete similarities", {

  # not seed 1: the last bit of a number decides there between 3 and 5 clusters, so the result depends on the machine

  for (seed in 2:5) {

    S = sim_matrix(12, seed)
    p = stats::median(S)
    partial = S
    partial[S < stats::quantile(S, 0.3)] = -Inf

    for (X in list(S, partial)) {

      ref = ref_ap(X, p)
      finite = as_triplets(X)
      finite = finite[finite[, 1] != finite[, 2] & is.finite(finite[, 3]), ]

      for (data in list(X, as_triplets(X), finite, finite[rev(seq_len(nrow(finite))), ])) {
        for (nonoise in c(0, 1)) {

          ap = quiet_ap(data, p, nonoise = nonoise)

          testthat::expect_equal( ap$N, 12 )
          testthat::expect_equal( ap$exemplars + 1, ref$exemplars )
          testthat::expect_equal( ap$clusters_vectorized + 1, ref$clusters )
          testthat::expect_equal( ap$iterations, ref$iterations )
          check_sums(ap, X, p)
        }
      }
    }
  }
})


testthat::test_that("a complete list of triplets gives the result of the matrix", {

  S = sim_matrix(20, 3)
  S[2, 5] = S[2, 5] - 1                                 # not symmetric
  p = stats::median(S)

  testthat::expect_identical( AP_affinity_propagation(as_triplets(S), p), AP_affinity_propagation(S, p) )
  testthat::expect_identical( AP_affinity_propagation(as_triplets(S), rep(p, 20)), AP_affinity_propagation(S, rep(p, 20)) )

  for (method in c('bound', 'exact')) {
    testthat::expect_identical( AP_preferenceRange(as_triplets(S), method), AP_preferenceRange(S, method) )
  }

  # an integer matrix, and a pair that appears twice: the last value is used

  S_int = round(S * 10)
  tri_int = as_triplets(S_int)
  storage.mode(tri_int) = 'integer'

  testthat::expect_identical( AP_preferenceRange(tri_int), AP_preferenceRange(S_int) )
  testthat::expect_identical( AP_preferenceRange(rbind(c(0, 1, 100), as_triplets(S))), AP_preferenceRange(S) )
})


testthat::test_that("the number of data points is the largest index plus 1, or the length of p", {

  # two pairs of points, 0 and 1, 2 and 3: the points 1 and 3 are the better exemplars

  pairs = rbind(c(0, 1, -1), c(1, 0, -2), c(2, 3, -1), c(3, 2, -2))

  ap = quiet_ap(pairs, -3)
  testthat::expect_equal( c(ap$N, ap$K), c(4, 2) )
  testthat::expect_equal( ap$clusters_vectorized, c(1, 1, 3, 3) )
  testthat::expect_equal( ap$netsim, -8 )

  # p: shorter than, as long as, and longer than the number of points in the triplets

  testthat::expect_error( quiet_ap(pairs, rep(-3, 3)), 'data point index exceeds' )
  testthat::expect_error( quiet_ap(pairs, numeric(0)), 'data point index exceeds' )
  testthat::expect_identical( quiet_ap(pairs, rep(-3, 4)), ap )

  longer = quiet_ap(pairs, rep(-3, 6))                  # the points 4 and 5 have no similarities, so they are alone
  testthat::expect_equal( c(longer$N, longer$K), c(6, 4) )
  testthat::expect_equal( longer$clusters_vectorized, c(ap$clusters_vectorized, 4, 5) )
  testthat::expect_equal( longer$netsim, -14 )

  # one triplet with two points, and one point

  testthat::expect_equal( quiet_ap(rbind(c(0, 1, -1)), -3)$clusters_vectorized, c(1, 1) )
  testthat::expect_equal( quiet_ap(rbind(c(0, 0, 0)), -3)$clusters_vectorized, 0 )

  # 3 x 3 is a similarity matrix

  testthat::expect_equal( AP_affinity_propagation(sim_matrix(3, 1), -1)$N, 3 )
})


testthat::test_that("indices that are not valid give a clear error", {

  tri = as_triplets(sim_matrix(5, 1))

  with_index = function(value, column) {
    tri[7, column] = value
    tri
  }

  bad = list(-1, -0.5, 0.5, 3.999, NA, NaN, Inf, -Inf, .Machine$integer.max, 1e10)

  for (column in 1:2) {
    for (value in bad) {
      testthat::expect_error( AP_affinity_propagation(with_index(value, column), -1), 'whole numbers that start from 0' )
      testthat::expect_error( AP_preferenceRange(with_index(value, column)), 'whole numbers that start from 0' )
    }
  }

  from_1 = tri
  from_1[, 1:2] = from_1[, 1:2] + 1

  testthat::expect_error( AP_affinity_propagation(from_1, -1), 'index 0 does not appear' )
  testthat::expect_error( AP_preferenceRange(from_1), 'index 0 does not appear' )

  testthat::expect_error( AP_affinity_propagation(matrix(0, 0, 3), -1), 'at least one' )
  testthat::expect_error( AP_preferenceRange(matrix(0, 0, 3)), 'at least one' )
})


testthat::test_that("the preference range equals its definition in plain R", {

  for (seed in 1:60) {

    set.seed(seed)
    n = sample(c(2:6, 10), 1)
    S = if (seed %% 2) sim_matrix(n, seed) else -matrix(sample(0:4, n^2, replace = TRUE), n)      # every second matrix has ties and is not symmetric
    diag(S) = 0

    if (seed %% 3 == 0) S[sample(n^2, n)] = -Inf                                                  # incomplete similarities
    diag(S) = 0

    tri = as_triplets(S)
    tri = tri[tri[, 1] != tri[, 2], , drop = FALSE]

    for (method in c('bound', 'exact')) {

      ref = ref_range(S, method)
      testthat::expect_equal( AP_preferenceRange(S, method), ref, info = paste(seed, method) )

      if (nrow(tri) != 3) testthat::expect_equal( AP_preferenceRange(tri, method), ref, info = paste(seed, method) )
    }

    one_thread = AP_preferenceRange(S, 'bound', threads = 1)
    for (threads in c(2, 4)) testthat::expect_identical( AP_preferenceRange(S, 'bound', threads = threads), one_thread )
  }
})


testthat::test_that("the bound uses the two points with the smallest maximum, at every position", {

  # every point has its own largest similarity to the others; the two smallest are at the positions i and j

  for (n in c(2, 3, 5)) {
    for (i in 1:n) for (j in setdiff(1:n, i)) {

      largest = rep(-1, n)
      largest[i] = -10
      largest[j] = -5
      S = matrix(largest, n, n)
      diag(S) = 0

      # one exemplar: all except the point i; two exemplars: all except i and j

      testthat::expect_equal( AP_preferenceRange(S)[1], (-5 - (n - 2)) - (-(n - 2)) )
    }
  }
})


testthat::test_that("the bound is never above the exact value", {

  for (seed in 1:100) {

    S = sim_matrix(3 + seed %% 10, seed)
    testthat::expect_lte( AP_preferenceRange(S, 'bound')[1], AP_preferenceRange(S, 'exact')[1] + 1e-12 )
  }
})


testthat::test_that("data points without similarities to the others do not break the bound", {

  star = matrix(-Inf, 5, 5)                             # all points are only similar to the second one
  star[, 2] = -(1:5)
  diag(star) = 0

  # one exemplar: -13; two exemplars: the second point and the point 5, -8

  testthat::expect_equal( AP_preferenceRange(star, 'bound'), c(-5, -1) )
  testthat::expect_equal( AP_preferenceRange(star, 'exact'), c(-5, -1) )

  # two such points: a single cluster does not exist

  star[1, 2] = -Inf
  testthat::expect_equal( AP_preferenceRange(star, 'bound'), c(NaN, -3) )

  # a single data point, as before

  testthat::expect_equal( AP_preferenceRange(matrix(0, 1, 1)), c(NaN, -Inf) )
})
