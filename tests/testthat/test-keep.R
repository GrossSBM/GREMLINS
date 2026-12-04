context("models returned with keep = TRUE")

set.seed(1)
n <- 40; Z <- rep(1:2, c(16, 24))
blk <- (Z[row(diag(n))] - 1) * 2 + Z[col(diag(n))]
A <- matrix(rbinom(n * n, 1, c(.8, .1, .2, .6)[blk]), n)
P <- matrix(rpois(n * n, c(1, 5, 4, .5)[blk]), n)
nets <- list(defineNetwork(A, "diradj", "I", "I"), defineNetwork(P, "diradj", "I", "I"))
resKeep <- multipartiteBM(nets, v_distrib = c("bernoulli", "poisson"), keep = TRUE, verbose = FALSE, nbCores = 1)
resBest <- multipartiteBM(nets, v_distrib = c("bernoulli", "poisson"), keep = FALSE, verbose = FALSE, nbCores = 1)

test_that("keep = TRUE returns the neighbours of the selected model, one fit per number of blocks", {
  vK <- sapply(resKeep$fittedModel, function(m) m$paramEstim$v_K)
  expect_true(all(c(1, 2, 3) %in% vK))
  expect_false(any(duplicated(vK)))
  ICL <- sapply(resKeep$fittedModel, function(m) m$ICL)
  expect_false(is.unsorted(rev(ICL)))
})

test_that("keep does not change the selected model", {
  expect_equal(resKeep$fittedModel[[1]]$ICL, resBest$fittedModel[[1]]$ICL)
  expect_equal(resKeep$fittedModel[[1]]$paramEstim$Z, resBest$fittedModel[[1]]$paramEstim$Z)
  expect_length(resBest$fittedModel, 1)
})

test_that("each returned model has its clustering", {
  for (m in resKeep$fittedModel) {
    expect_equal(names(m$paramEstim$Z), "I")
    expect_equal(length(unique(m$paramEstim$Z[[1]])), unname(m$paramEstim$v_K))
  }
})
