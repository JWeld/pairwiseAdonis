set.seed(11)
dat <- expand.grid(rep = gl(2, 1), NO3 = factor(c(0, 10, 30)), field = gl(3, 1))
dat$NO3num <- as.numeric(as.character(dat$NO3))
Y <- data.frame(A = with(dat, as.numeric(field) + as.numeric(NO3) + 2) + abs(rnorm(18)) / 2,
                B = with(dat, as.numeric(field) - as.numeric(NO3) + 6) + abs(rnorm(18)) / 2)

test_that("basic call returns parent call and one anova table per pair", {
  res <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 49)
  expect_s3_class(res, "pwadstrata")
  expect_named(res, c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
  expect_s3_class(res[["0_vs_10"]], "anova")
  expect_true(any(grepl("Number of permutations: 49", attr(res[["0_vs_10"]], "heading"))))
})

test_that("nperm is respected with and without strata", {
  res <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 29)
  expect_true(any(grepl("Number of permutations: 29", attr(res[[2]], "heading"))))
  res <- pairwise.adonis2(Y ~ NO3, data = dat, strata = "field", nperm = 29)
  expect_true(any(grepl("Number of permutations: 29", attr(res[[2]], "heading"))))
  expect_true(any(grepl("Blocks", attr(res[[2]], "heading"))))
})

test_that("results with strata equal a manual adonis2 call on the subset", {
  idx <- dat$NO3 %in% c("0", "10")
  perm <- how(nperm = 99)
  setBlocks(perm) <- dat$field[idx]
  set.seed(5); a <- pairwise.adonis2(Y ~ NO3, data = dat, strata = "field", nperm = 99,
                                     p.adjust.m = "none")[["0_vs_10"]]
  set.seed(5); b <- adonis2(Y[idx, ] ~ NO3, data = dat[idx, ], permutations = perm)
  expect_equal(as.data.frame(a), as.data.frame(b), ignore_attr = TRUE)
})

test_that("dist and symmetric matrix responses give identical results", {
  d <- vegdist(Y, "euclidean")
  set.seed(3); a <- pairwise.adonis2(d ~ NO3, data = dat, nperm = 49)
  set.seed(3); b <- pairwise.adonis2(as.matrix(d) ~ NO3, data = dat, nperm = 49)
  set.seed(3); c <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 49, method = "euclidean")
  expect_equal(as.data.frame(a[[2]]), as.data.frame(b[[2]]), ignore_attr = TRUE)
  expect_equal(as.data.frame(a[[2]]), as.data.frame(c[[2]]), ignore_attr = TRUE)
})

test_that("function calls on the right hand side are preserved", {
  res <- pairwise.adonis2(Y ~ factor(NO3num), data = dat, nperm = 19, by = "terms")
  expect_named(res, c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
  expect_equal(rownames(res[[2]])[1], "factor(NO3num)")
})

test_that("extra terms are kept and by = 'terms' is forwarded", {
  res <- pairwise.adonis2(Y ~ NO3/field, data = dat, strata = "field", nperm = 19, by = "terms")
  expect_equal(rownames(res[[2]]), c("NO3", "NO3:field", "Residual", "Total"))
})

test_that("a single numeric variable is accepted as response", {
  idx <- dat$NO3 %in% c("0", "10")
  set.seed(5); a <- pairwise.adonis2(Y$A ~ NO3, data = dat, nperm = 49, p.adjust.m = "none")[["0_vs_10"]]
  set.seed(5); b <- adonis2(Y$A[idx] ~ NO3, data = dat[idx, ], permutations = 49)
  expect_equal(as.data.frame(a), as.data.frame(b), ignore_attr = TRUE)
  expect_error(pairwise.adonis2(as.list(Y) ~ NO3, data = dat), "community matrix")
  expect_error(pairwise.adonis2(dat$nonexistent ~ NO3, data = dat), "community matrix")
})

test_that("a right hand side variable that is not a column of data gives an informative error", {
  grpvec <- dat$NO3
  expect_error(pairwise.adonis2(Y ~ grpvec, data = dat, nperm = 9), "'grpvec'.*not a column of 'data'")
  expect_error(pairwise.adonis2(Y ~ NO3 + grpvec, data = dat, nperm = 9), "'grpvec'")
  # a scalar from the environment is fine (defined in the global environment,
  # where adonis2() of every vegan version finds it)
  assign("cutoff", 1.5, envir = globalenv())
  on.exit(rm("cutoff", envir = globalenv()))
  expect_named(pairwise.adonis2(Y ~ NO3 + I(as.numeric(rep) > cutoff), data = dat, nperm = 9),
               c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
})

test_that("input checks give informative errors", {
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat[1:17, ]), "same number of rows")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, nperm = how(nperm = 9)), "single number")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, nperm = c(9, 99)), "single number")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, strata = "nope"), "column of 'data'")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, permutations = 9), "nperm")
  datNA <- dat; datNA$NO3[1] <- NA
  expect_error(pairwise.adonis2(Y ~ NO3, data = datNA), "missing values in the grouping")
  expect_error(pairwise.adonis2(Y[dat$NO3 == "0", ] ~ NO3, data = dat[dat$NO3 == "0", ]), "at least two levels")
  expect_error(pairwise.adonis2("Y ~ NO3", data = dat), "model formula")
  expect_error(pairwise.adonis2(~ NO3, data = dat), "model formula")
  expect_error(pairwise.adonis2(Y ~ NO3, data = as.list(dat)), "data frame")
  expect_error(pairwise.adonis2(Y ~ 1, data = dat), "grouping variable")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, p.adjust.m = "nope"), "should be one of")
})

test_that("a numeric grouping variable gives a warning; pairs follow factor levels", {
  # numeric group codes: warned, same results as with factor()
  set.seed(1)
  expect_warning(a <- pairwise.adonis2(Y ~ NO3num, data = dat, nperm = 49),
                 "3 distinct values are compared pairwise \\(3 comparisons\\).*factor\\(NO3num\\)")
  set.seed(1)
  b <- pairwise.adonis2(Y ~ factor(NO3num), data = dat, nperm = 49)
  expect_named(a, names(b))
  expect_equal(as.data.frame(a[[2]]), as.data.frame(b[[2]]), ignore_attr = TRUE)
  expect_error(pairwise.adonis2(Y ~ poly(NO3num, 2), data = dat), "not a matrix")
  expect_named(pairwise.adonis2(Y ~ I(NO3 == "0"), data = dat, nperm = 9),
               c("parent_call", "FALSE_vs_TRUE"))
  dat5 <- dat
  dat5$NO3 <- factor(dat5$NO3, levels = c("30", "0", "10"))
  expect_named(pairwise.adonis2(Y ~ NO3, data = dat5, nperm = 9),
               c("parent_call", "30_vs_0", "30_vs_10", "0_vs_10"))
  dat5$NO3 <- as.character(dat5$NO3)
  expect_named(pairwise.adonis2(Y ~ NO3, data = dat5, nperm = 9),
               c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
})

test_that("p-values of the first row are adjusted across the pairs", {
  set.seed(3); res <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 49)
  p <- sapply(res[-1], function(a) a[1, "Pr(>F)"])
  padj <- sapply(res[-1], function(a) a[1, "Pr(adj)"])
  expect_equal(padj, p.adjust(p, "bonferroni"))
  expect_true(all(is.na(res[[2]][-1, "Pr(adj)"])))
  expect_true(any(grepl("adjusted for 3 pairwise comparisons (bonferroni)",
                        attr(res[[2]], "heading"), fixed = TRUE)))
  set.seed(3); res2 <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 49, p.adjust.m = "holm")
  expect_equal(sapply(res2[-1], function(a) a[1, "Pr(adj)"]), p.adjust(p, "holm"))
  res3 <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 9, p.adjust.m = "none")
  expect_false("Pr(adj)" %in% names(res3[[2]]))
  # with by = "terms" the row of the grouping variable is adjusted
  res4 <- pairwise.adonis2(Y ~ NO3/field, data = dat, nperm = 9, by = "terms")
  expect_equal(rownames(res4[[2]])[!is.na(res4[[2]][["Pr(adj)"]])], "NO3")
  expect_output(print(res4[[2]]), "Pr(adj)", fixed = TRUE)
})

test_that("a test of the whole model is not presented as a test of the grouping variable", {
  # by = NULL is the default from vegan 2.6-8
  res <- pairwise.adonis2(Y ~ NO3 + field, data = dat, nperm = 9, by = NULL)
  h <- attr(res[["0_vs_10"]], "heading")
  expect_match(h, "Test of the whole model Y ~ NO3 + field for the pair 0 vs 10 of NO3", fixed = TRUE, all = FALSE)
  expect_match(h, 'use by = "terms" to test NO3 separately', fixed = TRUE, all = FALSE)
  expect_false(any(grepl("Pairwise comparison 0 vs 10", h)))
  expect_match(h, "p-value of row 'Model' adjusted for 3", fixed = TRUE, all = FALSE)
  # with one term, the whole model is the test of the grouping variable
  h <- attr(pairwise.adonis2(Y ~ NO3, data = dat, nperm = 9, by = NULL)[["0_vs_10"]], "heading")
  expect_match(h, "Pairwise comparison 0 vs 10 of NO3 in Y ~ NO3", fixed = TRUE, all = FALSE)
  # tests of single terms keep the pairwise heading
  h <- attr(pairwise.adonis2(Y ~ NO3 + field, data = dat, nperm = 9, by = "terms")[["0_vs_10"]], "heading")
  expect_match(h, "Pairwise comparison 0 vs 10 of NO3 in Y ~ NO3 + field", fixed = TRUE, all = FALSE)
  # a grouping variable that is called 'Model'
  datM <- data.frame(Model = dat$NO3, field = dat$field)
  h <- attr(pairwise.adonis2(Y ~ Model + field, data = datM, nperm = 9, by = "terms")[[2]], "heading")
  expect_match(h, "Pairwise comparison 0 vs 10 of Model", fixed = TRUE, all = FALSE)
  h <- attr(pairwise.adonis2(Y ~ Model + field, data = datM, nperm = 9, by = NULL)[[2]], "heading")
  expect_match(h, "Test of the whole model", fixed = TRUE, all = FALSE)
})

test_that("only the test of the grouping variable gets an adjusted p-value", {
  adj_rows <- function(a) rownames(a)[!is.na(a[["Pr(adj)"]])]
  # the main effect of 'field' comes before that of the first variable, NO3
  res <- pairwise.adonis2(Y ~ NO3:field + field + NO3, data = dat, nperm = 9, by = "terms")
  expect_named(res, c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
  expect_equal(rownames(res[[2]])[1], "field")
  expect_equal(unique(lapply(res[-1], adj_rows)), list("NO3"))
  p <- sapply(res[-1], function(a) a["NO3", "Pr(>F)"])
  expect_equal(sapply(res[-1], function(a) a["NO3", "Pr(adj)"]), p.adjust(p, "bonferroni"))
  # marginal tests: the grouping variable has its own row without an interaction ...
  res <- pairwise.adonis2(Y ~ NO3 + field, data = dat, nperm = 9, by = "margin")
  expect_equal(adj_rows(res[[2]]), "NO3")
  # ... but not with an interaction
  expect_warning(res <- pairwise.adonis2(Y ~ NO3 * field, data = dat, nperm = 9, by = "margin"),
                 "no separate test of the grouping variable 'NO3' in 3 of the 3 tables.*terms")
  expect_equal(rownames(res[[2]])[1], "NO3:field")
  expect_equal(adj_rows(res[[2]]), character(0))
  expect_match(attr(res[[2]], "heading"), "no separate test of NO3", all = FALSE)
  expect_output(print(res), "Pr(adj)", fixed = TRUE)
  expect_no_warning(pairwise.adonis2(Y ~ NO3 * field, data = dat, nperm = 9, by = "margin",
                                     p.adjust.m = "none"))
  # the first variable is only part of an interaction
  expect_warning(res <- pairwise.adonis2(Y ~ NO3:field + field, data = dat, nperm = 9, by = "terms"),
                 "no separate test")
  expect_equal(adj_rows(res[[2]]), character(0))
  # contrasts: one row per degree of freedom, two groups have one contrast
  res <- pairwise.adonis2(Y ~ NO3 + field, data = dat, nperm = 9, by = "onedf")
  expect_match(adj_rows(res[["10_vs_30"]]), "^NO3")
  # names that need backticks, and function calls
  datB <- data.frame(`N level` = dat$NO3, field = dat$field, check.names = FALSE)
  res <- pairwise.adonis2(Y ~ `N level` + field, data = datB, nperm = 9, by = "terms")
  expect_equal(adj_rows(res[[2]]), "`N level`")
  res <- pairwise.adonis2(Y ~ factor(NO3num) + field, data = dat, nperm = 9, by = "terms")
  expect_equal(adj_rows(res[[2]]), "factor(NO3num)")
})

test_that("unknown arguments give an error, known ones are passed on", {
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, p.adjust.method = "holm"), "'p.adjust.method'.*p.adjust.m")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, perm = 9), "'perm'.*nperm")
  expect_error(pairwise.adonis2(Y ~ NO3, data = dat, nperm = 9, binray = TRUE), "binray")
  idx <- dat$NO3 %in% c("0", "10")
  a <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 9, method = "jaccard", sqrt.dist = TRUE)[["0_vs_10"]]
  b <- adonis2(Y[idx, ] ~ NO3, data = dat[idx, ], permutations = 9, method = "jaccard", sqrt.dist = TRUE)
  expect_equal(a$F, b$F)
  # abbreviated names work as in adonis2, 'binary' goes to vegdist
  Y0 <- Y; Y0$A[c(1, 4, 9, 12)] <- 0; Y0$B[c(2, 7, 16)] <- 0
  a <- pairwise.adonis2(Y0 ~ NO3, data = dat, nperm = 9, meth = "jaccard", binary = TRUE)[["0_vs_10"]]
  b <- adonis2(vegdist(Y0[idx, ], "jaccard", binary = TRUE) ~ NO3, data = dat[idx, ], permutations = 9)
  expect_equal(a$F, b$F)
})

test_that("missing values with strata keep the permutation blocks aligned", {
  datNA <- dat
  datNA$rep[2] <- NA   # an observation of level 0
  idx <- dat$NO3 %in% c("0", "10") & !is.na(datNA$rep)
  set.seed(5); a <- pairwise.adonis2(Y ~ NO3 + rep, data = datNA, strata = "field", nperm = 99,
                                     na.action = na.omit, p.adjust.m = "none")[["0_vs_10"]]
  perm <- how(nperm = 99)
  setBlocks(perm) <- dat$field[idx]
  set.seed(5); b <- adonis2(Y[idx, ] ~ NO3 + rep, data = datNA[idx, ], permutations = perm)
  expect_equal(as.data.frame(a), as.data.frame(b), ignore_attr = TRUE)
  expect_error(pairwise.adonis2(Y ~ NO3 + rep, data = datNA, strata = "field"), "na.action = na.omit")
  # missing values in the grouping variable are dropped with na.omit too
  datG <- dat
  datG$NO3[1] <- NA
  res <- pairwise.adonis2(Y ~ NO3, data = datG, nperm = 9, na.action = na.omit)
  expect_equal(tail(res[["0_vs_10"]]$Df, 1), 10)
  # missing values in the strata column
  datS <- dat
  datS$field[3] <- NA
  expect_error(pairwise.adonis2(Y ~ NO3, data = datS, strata = "field"), "strata column")
})

test_that("a stratum absent from a pair is handled", {
  dat1 <- dat
  # block "4" contains only observations of level 30
  dat1$blk <- factor(ifelse(dat$NO3 == "30" & dat$field == "3", "4", as.character(dat$field)))
  idx <- dat$NO3 %in% c("0", "10")
  perm <- how(nperm = 99)
  setBlocks(perm) <- dat1$blk[idx]
  set.seed(5); a <- pairwise.adonis2(Y ~ NO3, data = dat1, strata = "blk", nperm = 99,
                                     p.adjust.m = "none")[["0_vs_10"]]
  set.seed(5); b <- adonis2(Y[idx, ] ~ NO3, data = dat1[idx, ], permutations = perm)
  expect_equal(as.data.frame(a), as.data.frame(b), ignore_attr = TRUE)
})

test_that("headings and the parent call describe the comparison", {
  res <- pairwise.adonis2(Y ~ NO3, data = dat, strata = "field", nperm = 9, by = "terms")
  h <- attr(res[["0_vs_30"]], "heading")
  expect_true(any(grepl("Blocks: +field", h)))
  expect_true(any(grepl("Pairwise comparison 0 vs 30 of NO3 in Y ~ NO3", h, fixed = TRUE)))
  expect_match(res$parent_call, '^pairwise.adonis2\\(x = Y ~ NO3, data = dat, strata = "field", nperm = 9, ')
  expect_match(res$parent_call, 'p.adjust.m = "bonferroni", by = "terms"\\)$')
  expect_match(pairwise.adonis2(Y ~ NO3, data = dat, nperm = 9)$parent_call,
               'strata = NULL, nperm = 9, p.adjust.m = "bonferroni"\\)$')
  # the data argument is shown by name, or by its class when it is an expression
  expect_match(pairwise.adonis2(Y ~ NO3, data = dat[1:18, ], nperm = 9)$parent_call,
               "data = `<data.frame>`", fixed = TRUE)
  out <- capture.output(print(res))
  expect_false(any(grepl("attr(,\"class\")", out, fixed = TRUE)))
})

test_that("Condition() terms are separated from the grouping variable", {
  s <- pairwiseAdonis:::split_condition(quote(Condition(field) + NO3 + Condition(rep)))
  expect_identical(s$rest, quote(NO3))
  expect_identical(s$cond, list(quote(field), quote(rep)))
  expect_error(pairwise.adonis2(Y ~ Condition(field), data = dat), "outside Condition")
})

test_that("Condition() terms are passed to adonis2 when it supports them", {
  # adonis2() accepts Condition() from vegan 2.8-0
  adonis2_has_condition <- !inherits(try(adonis2(Y ~ NO3 + Condition(field), data = dat,
                                                 permutations = 9), silent = TRUE), "try-error")
  skip_if_not(adonis2_has_condition, "adonis2() in this vegan version does not accept Condition()")
  idx <- dat$NO3 %in% c("0", "10")
  set.seed(5); a <- pairwise.adonis2(Y ~ Condition(field) + NO3, data = dat, nperm = 49,
                                     p.adjust.m = "none")
  expect_named(a, c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
  set.seed(5); b <- adonis2(Y[idx, ] ~ Condition(field) + NO3, data = dat[idx, ], permutations = 49)
  expect_equal(as.data.frame(a[["0_vs_10"]]), as.data.frame(b), ignore_attr = TRUE)
})

test_that("summary method is dispatched", {
  res <- pairwise.adonis2(Y ~ NO3, data = dat, nperm = 9)
  expect_output(summary(res), "Result of pairwise.adonis2")
})

test_that("functions defined by the user can be used on the right hand side", {
  # a function visible from the global environment, as in an interactive session
  assign("my_tr", function(z) factor(z), envir = globalenv())
  on.exit(rm("my_tr", envir = globalenv()))
  res <- pairwise.adonis2(Y ~ my_tr(NO3num), data = dat, nperm = 9, by = "terms")
  expect_named(res, c("parent_call", "0_vs_10", "0_vs_30", "10_vs_30"))
  expect_equal(rownames(res[[2]])[1], "my_tr(NO3num)")
})

test_that("objects local to the caller are found when adonis2 itself supports it", {
  # adonis2() replaces the formula environment up to vegan 2.7 and keeps it
  # from vegan 2.8-0; the wrapper must not be more restrictive than adonis2()
  adonis2_keeps_env <- function() {
    h <- function() {
      loc_tr <- function(z) factor(z)
      adonis2(Y ~ loc_tr(NO3num), data = dat, permutations = 9)
    }
    !inherits(try(h(), silent = TRUE), "try-error")
  }
  skip_if_not(adonis2_keeps_env(), "adonis2() in this vegan version drops the formula environment")
  f <- function() {
    loc_tr <- function(z) factor(z)
    pairwise.adonis2(Y ~ loc_tr(NO3num), data = dat, nperm = 9, by = "terms")
  }
  expect_equal(rownames(f()[[2]])[1], "loc_tr(NO3num)")
  g <- function() {
    cutoff <- 1.5
    pairwise.adonis2(Y ~ NO3 + I(as.numeric(rep) > cutoff), data = dat, nperm = 9, by = "terms")
  }
  expect_equal(rownames(g()[["0_vs_30"]])[1:2], c("NO3", "I(as.numeric(rep) > cutoff)"))
})

test_that("NA in a secondary right hand side term keeps response and data aligned", {
  datNA <- dat
  datNA$field[18] <- NA   # an observation of level 30
  # pair not involving the NA row: identical to the complete data
  set.seed(8); a <- pairwise.adonis2(Y ~ NO3 + field, data = datNA, nperm = 49,
                                     na.action = na.omit, p.adjust.m = "none")[["0_vs_10"]]
  set.seed(8); b <- pairwise.adonis2(Y ~ NO3 + field, data = dat, nperm = 49,
                                     p.adjust.m = "none")[["0_vs_10"]]
  expect_equal(as.data.frame(a), as.data.frame(b), ignore_attr = TRUE)
  # pair involving the NA row: identical to adonis2 with na.omit on the manual subset
  idx <- dat$NO3 %in% c("0", "30")
  # (this pair is not the first computed, so the permutation p-values use a
  # different random stream; compare the deterministic columns)
  a <- pairwise.adonis2(Y ~ NO3 + field, data = datNA, nperm = 49, na.action = na.omit)[["0_vs_30"]]
  b <- adonis2(Y[idx, ] ~ NO3 + field, data = datNA[idx, ], permutations = 49, na.action = na.omit)
  expect_equal(as.data.frame(a)[, 1:4], as.data.frame(b)[, 1:4], ignore_attr = TRUE)
  expect_equal(a$Df[length(a$Df)], sum(idx) - 2)
  # same with a distance matrix response
  d <- vegdist(Y, "euclidean")
  a <- pairwise.adonis2(d ~ NO3 + field, data = datNA, nperm = 49, na.action = na.omit)[["0_vs_30"]]
  b <- adonis2(as.dist(as.matrix(d)[idx, idx]) ~ NO3 + field, data = datNA[idx, ],
               permutations = 49, na.action = na.omit)
  expect_equal(as.data.frame(a)[, 1:4], as.data.frame(b)[, 1:4], ignore_attr = TRUE)
  # default na.fail still errors for the affected pair only
  expect_error(pairwise.adonis2(Y ~ NO3 + field, data = datNA, nperm = 9), "missing values")
})
