context("Variational EM: results frozen")

## The results of varEMMBM on simulated networks, from a given initial
## clustering, are compared to values frozen with the version of 2026-12
## (before and after the speed-up of the VEM, which gave the same results).
## Any change of the VEM (optimisation, C++ version...) must give them back.

simuNet <- function(n1, n2, z1, z2, distrib, sym = FALSE) {
  m <- matrix(runif(max(z1) * max(z2)), max(z1), max(z2))
  if (sym) m <- (m + t(m)) / 2
  M <- m[z1, z2]
  X <- switch(distrib,
    bernoulli  = matrix(rbinom(length(M), 1, M), n1),
    poisson    = matrix(rpois(length(M), 5 * M), n1),
    gaussian   = matrix(rnorm(length(M), 3 * M, 1), n1),
    laplace    = matrix(abs(rnorm(length(M), 0, 1 + 2 * M)) * sample(c(-1, 1), length(M), TRUE), n1),
    ZIgaussian = matrix(rnorm(length(M), 3 * M, 1) * rbinom(length(M), 1, 1 - M / 2), n1))
  if (sym) X[lower.tri(X)] <- t(X)[lower.tri(X)]
  X
}

addNA <- function(X, p, sym = FALSE) {
  if (p == 0) return(X)
  X[matrix(runif(length(X)) < p, nrow(X))] <- NA
  if (sym) X[lower.tri(X)] <- t(X)[lower.tri(X)]
  X
}

## 3 functional groups, 5 networks: incidence (A in rows and in columns),
## undirected and directed adjacency
fitCase <- function(seed, d, pNA) {
  set.seed(seed)
  z <- list(sample(3, 30, TRUE), sample(2, 25, TRUE), sample(2, 20, TRUE))
  nets <- list(
    defineNetwork(addNA(simuNet(30, 25, z[[1]], z[[2]], d[1]), pNA), "inc", "A", "B"),
    defineNetwork(addNA(simuNet(30, 30, z[[1]], z[[1]], d[2], TRUE), pNA, TRUE), "adj", "A", "A"),
    defineNetwork(addNA(simuNet(25, 20, z[[2]], z[[3]], d[3]), pNA), "inc", "B", "C"),
    defineNetwork(addNA(simuNet(20, 20, z[[3]], z[[3]], d[4]), pNA), "diradj", "C", "C"),
    defineNetwork(addNA(simuNet(20, 30, z[[3]], z[[1]], d[5]), pNA), "inc", "C", "A"))
  dataR6 <- formattingData(nets, v_distrib = d)
  init <- list(sample(3, 30, TRUE), sample(2, 25, TRUE), sample(2, 20, TRUE))
  varEMMBM(dataR6, init)
}

D <- c("bernoulli", "poisson", "gaussian", "ZIgaussian", "laplace")
cases <- list(
  list(seed = 1, d = D, pNA = 0),
  list(seed = 2, d = D[c(3, 4, 5, 1, 2)], pNA = 0),
  list(seed = 3, d = D[c(5, 1, 2, 3, 4)], pNA = 0.1),
  list(seed = 4, d = D[c(2, 3, 4, 5, 1)], pNA = 0.1),
  list(seed = 5, d = rep("bernoulli", 5), pNA = 0.05))

summariseFit <- function(r) c(ICL = r$ICL, J = max(r$vJ), nbIter = length(r$vJ),
                              theta = sum(abs(unlist(r$paramEstim$list_theta))),
                              tau = sum(unlist(r$paramEstim$tau) * seq_along(unlist(r$paramEstim$tau))))

nmSummary <- c("ICL", "J", "nbIter", "theta", "tau")
expected <- lapply(list(
  c(-2082.0116105375496, -1954.973452620718, 27, 63.645777022890456, 7499.261472401482),
  c(-2876.8075492927774, -2362.1923479224902, 48, 67.246422057044953, 8078.1097708813568),
  c(-2551.4018644213043, -2410.3976088144182, 38, 46.462979768600476, 7455.1417211823391),
  c(-2137.3004021778547, -2007.5093621035478, 9, 43.75792472652919, 7334.9751422153586),
  c(-1582.1920385104243, -1493.1084163169994, 38, 15.973006481437643, 7947.8295705754535)),
  setNames, nmSummary)

test_that("varEMMBM gives back the frozen results, for all distributions and types of networks", {
  for (k in seq_along(cases)) {
    r <- do.call(fitCase, cases[[k]])
    expect_equal(summariseFit(r), expected[[k]], tolerance = 1e-8)
  }
})
