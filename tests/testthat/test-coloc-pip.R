library(testthat)
context("coloc_pip and related functions")

## ---- is_prob ----

test_that("is_prob accepts valid probabilities", {
  expect_true(is_prob(0.5))
  expect_true(is_prob(0.001))
  expect_true(is_prob(0.999))
})

test_that("is_prob accepts boundary values, allowing for rounding error", {
  expect_true(is_prob(0))
  expect_true(is_prob(1))
  expect_true(is_prob(sum(rep(0.1, 10))))   # not exactly 1 in floating point
  expect_true(is_prob(1 + 1e-12))
  expect_true(is_prob(-1e-12))
  expect_false(is_prob(1.01))
})

test_that("is_prob rejects invalid inputs", {
  expect_false(is_prob(-0.1))
  expect_false(is_prob(1.1))
  expect_false(is_prob("a"))
  expect_false(is_prob(c(0.1, 0.2))) # length > 1
  expect_false(is_prob(NA_real_))
})

## ---- check_PP ----

test_that("check_PP passes for valid credible set", {
  cs <- data.frame(snp = c("rs1", "rs2"), PP = c(0.6, 0.4))
  expect_null(check_PP(cs))
})

test_that("check_PP errors when snp or pip missing", {
  expect_error(check_PP(data.frame(snp = "rs1")), "must include snp and PP")
  expect_error(check_PP(data.frame(PP = 0.5)), "must include snp and PP")
})

test_that("check_PP errors for wrong types", {
  expect_error(check_PP(data.frame(snp = 1, PP = 0.5)), "snp must be a character")
  expect_error(check_PP(data.frame(snp = "rs1", PP = "a")), "PP must be a numeric")
})

test_that("check_PP errors for mismatched lengths", {
  cs <- list(snp = c("rs1", "rs2"), PP = 0.5)
  expect_error(check_PP(cs), "equal length")
})

## ---- clPP_to_coloc ----

test_that("clPP_to_coloc returns named vector with H3 and H4", {
  res <- clPP_to_coloc(clPP = 0.5, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, alpha1 = 0.95, alpha2 = 0.95)
  expect_named(res, c("PP.H3", "PP.H4"))
  expect_true(all(res >= 0 & res <= 1))
  expect_equal(sum(res), 1)
})

test_that("clPP_to_coloc h4_only returns scalar", {
 res <- clPP_to_coloc(clPP = 0.5, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, alpha1 = 0.95, alpha2 = 0.95, h4_only = TRUE)
  expect_length(res, 1)
  expect_null(names(res))
})

test_that("clPP_to_coloc: clPP=0 gives PP.H4=0", {
  res <- clPP_to_coloc(clPP = 0, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, alpha1 = 0.95, alpha2 = 0.95)
  expect_equal(res[["PP.H4"]], 0)
  expect_equal(res[["PP.H3"]], 1)
})

test_that("clPP_to_coloc validates probability inputs", {
  expect_error(clPP_to_coloc(clPP = 0.5, p1 = -1, p2 = 1e-4, p12 = 1e-5, alpha1 = 0.95, alpha2 = 0.95), "p1, p2, p12")
  expect_error(clPP_to_coloc(clPP = 2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, alpha1 = 0.95, alpha2 = 0.95), "clPP")
})

## ---- coloc_pip ----

test_that("coloc_pip returns correct structure", {
  cs1 <- data.frame(snp = c("rs1", "rs2", "rs3"), PP = c(0.5, 0.3, 0.2))
  cs2 <- data.frame(snp = c("rs1", "rs2", "rs4"), PP = c(0.6, 0.3, 0.1))
  res <- coloc_pip(cs1, cs2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  expect_true(all(c("nsnps1","nsnps2","nsnps_int", "PP.H3", "PP.H4") %in% names(res)))
})

test_that("coloc_pip with no overlap gives NA, not H3", {
  cs1 <- data.frame(snp = c("rs1", "rs2"), PP = c(0.6, 0.4))
  cs2 <- data.frame(snp = c("rs3", "rs4"), PP = c(0.7, 0.3))
  res <- coloc_pip(cs1, cs2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  expect_equal(res[["nsnps_int"]], 0)
  expect_true(is.na(res[["PP.H4"]]))
  expect_true(is.na(res[["PP.H3"]]))
})

test_that("coloc_pip with full overlap and high PP gives high PP.H4", {
  cs1 <- data.frame(snp = "rs1", PP = 0.99)
  cs2 <- data.frame(snp = "rs1", PP = 0.99)
  res <- coloc_pip(cs1, cs2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  expect_equal(res[["nsnps_int"]], 1)
  expect_gt(res[["PP.H4"]], 0.5) # should be high when single shared SNP dominates
})

test_that("coloc_pip PP.H3 + PP.H4 sums to 1", {
  cs1 <- data.frame(snp = c("rs1", "rs2"), PP = c(0.6, 0.4))
  cs2 <- data.frame(snp = c("rs1", "rs3"), PP = c(0.7, 0.3))
  res <- coloc_pip(cs1, cs2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  expect_equal(res[["PP.H3"]] + res[["PP.H4"]], 1)
})

test_that("coloc_pip validates probability inputs", {
  cs1 <- data.frame(snp = "rs1", PP = 0.9)
  cs2 <- data.frame(snp = "rs1", PP = 0.9)
  expect_error(coloc_pip(cs1, cs2, p1 = -1, p2 = 1e-4, p12 = 1e-5), "p1, p2, p12")
})

test_that("coloc_pip validates credible set format", {
  bad_cs <- data.frame(id = "rs1", prob = 0.5)
  good_cs <- data.frame(snp = "rs1", PP = 0.5)
  expect_error(coloc_pip(bad_cs, good_cs, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5))
})

## ---- review fixes 4-6 ----

test_that("check_PP rejects PPs outside [0,1], NA and zero sums", {
  expect_error(check_PP(data.frame(snp = c("a", "b"), PP = c(1.5, -0.5))), "each PP")
  expect_error(check_PP(data.frame(snp = c("a", "b"), PP = c(0.5, NA))), "NA")
  expect_error(check_PP(data.frame(snp = "a", PP = 0)), "positive")
})

test_that("check_PP tolerates sums within 1e-6 of 1", {
  expect_null(check_PP(data.frame(snp = c("a", "b"), PP = c(0.5, 0.5000001))))
  expect_error(check_PP(data.frame(snp = c("a", "b"), PP = c(0.5, 0.50001))), "sum")
})

test_that("coloc_pip warns and gives NA for a truncated set", {
  cs1 <- data.frame(snp = c("a", "b"), PP = c(0.2, 0.1))
  cs2 <- data.frame(snp = c("a", "b"), PP = c(0.5, 0.5))
  expect_warning(res <- coloc_pip(cs1, cs2), "min_alpha")
  expect_true(is.na(res[["PP.H4"]]))
  expect_false(is.na(coloc_pip(cs1, cs2, min_alpha = 0.1)[["PP.H4"]]))
})

test_that("sign agreement ignores NA and zero betas and has a weighted form", {
  cs1 <- data.frame(snp = c("a", "b", "c", "d"), PP = c(0.6, 0.2, 0.1, 0.1),
                    beta = c(1, -1, NA, 0))
  cs2 <- data.frame(snp = c("a", "b", "c", "d"), PP = c(0.5, 0.3, 0.1, 0.1),
                    beta = c(2, 1, 1, 1))
  res <- coloc_pip(cs1, cs2)
  expect_equal(res[["freq_sign_agree"]], 0.5)
  expect_equal(res[["freq_sign_agree_weighted"]], (0.6 * 0.5) / (0.6 * 0.5 + 0.2 * 0.3))
})

## library(coloc)
data(coloc_test_data)
attach(coloc_test_data)

## D3 should have two signals
s <- runsusie(D3)
a <- s$alpha[ s$sets$cs_index[1], s$sets$cs[[1]] ]
cs.D3a <- data.frame(snp=names(a),PP=unname(a))
b <- s$alpha[ s$sets$cs_index[2], s$sets$cs[[2]] ]
cs.D3b <- data.frame(snp=names(b),PP=unname(b))

## others have one signal
cs.D1 <- finemap.abf(D1) |> credible.sets()
cs.D2 <- finemap.abf(D2) |> credible.sets()
cs.D4 <- finemap.abf(D4) |> credible.sets()

## everything should colocalise
test_that("colocalises when it should", {
    expect_gt(coloc_pip(cs.D1,cs.D3a)["PP.H4"], .99)
    expect_gt(coloc_pip(cs.D2,cs.D3a)["PP.H4"], .99)
    expect_gt(coloc_pip(cs.D4,cs.D3a)["PP.H4"], 0.99)
})
## no shared SNPs now gives NA rather than 0 (NEWS 7.0.3.9001)
not_coloc <- function(x) is.na(x) || x < .1
test_that("doesn't colocalise when it shouldn't", {
    expect_true(not_coloc(coloc_pip(cs.D1,cs.D3b)[["PP.H4"]]))
    expect_true(not_coloc(coloc_pip(cs.D2,cs.D3b)[["PP.H4"]]))
    expect_true(not_coloc(coloc_pip(cs.D4,cs.D3b)[["PP.H4"]]))
})
## complete sets reproduce coloc.abf's H4 / (H3 + H4)
fm <- function(d) {
  x <- finemap.abf(d); x <- x[x$snp != "null", ]
  data.frame(snp = x$snp, PP = x$SNP.PP / sum(x$SNP.PP))
}
test_that("coloc_pip on complete sets matches coloc.abf", {
  for (p12 in c(5e-6, 1e-5)) {
    r <- suppressMessages(coloc.abf(D1, D2, p12 = p12))$summary
    expect_equal(coloc_pip(fm(D1), fm(D2), p12 = p12)[["PP.H4"]],
                 unname(r["PP.H4.abf"] / (r["PP.H4.abf"] + r["PP.H3.abf"])), tolerance = 1e-4)
  }
})
detach(coloc_test_data)
