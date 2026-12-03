test_that("package functions never assign outside their own environments", {
  # CRAN policy: package code must not modify the global environment, either
  # with <<- or by writing to .GlobalEnv (including .Random.seed). all.names()
  # also sees functions defined inside other functions.
  ns <- asNamespace("terradish")
  funs <- Filter(is.function, mget(ls(ns, all.names = TRUE), envir = ns))
  offenders <- names(funs)[vapply(funs, function(f)
    any(c("<<-", ".GlobalEnv") %in% all.names(body(f))), logical(1))]
  expect_identical(offenders, character(0))

  # Nor may it read, save, or restore the random-number state; functions set
  # a seed only when the user supplies one. ".Random.seed" can appear as a
  # name or as a string (in get() or assign()), so search the deparsed body.
  rng_state <- names(funs)[vapply(funs, function(f)
    any(grepl(".Random.seed", deparse(body(f)), fixed = TRUE)), logical(1))]
  expect_identical(rng_state, character(0))
})

test_that("pairwise_covariates tracks site count and labels across inputs", {
  labels <- c("a", "b", "c")
  d1 <- matrix(c(0, 1, 2, 1, 0, 3, 2, 3, 0), 3, dimnames = list(labels, labels))
  d2 <- d1 * 2
  out <- pairwise_covariates(first = d1, second = d2)
  expect_equal(attr(out, "n_sites"), 3L)
  expect_identical(attr(out, "site_names"), labels)
  expect_identical(colnames(out), c("first", "second"))

  # Labels and site counts must agree across every input.
  relabeled <- d2
  dimnames(relabeled) <- list(c("a", "c", "b"), c("a", "c", "b"))
  expect_error(pairwise_covariates(first = d1, second = relabeled),
               "Site labels or their order differ")
  d4 <- matrix(1, 4, 4)
  diag(d4) <- 0
  expect_error(pairwise_covariates(first = d1, second = d4),
               "same number of sites")
})
