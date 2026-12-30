# test-range.R - DESC
# FLXSA/tests/testthat/test-range.R

# Copyright (c) WMR, 2026.
# Author: Iago MOSQUEIRA <iago.mosqueira@wur.nl>
#
# Distributed under the terms of the EUPL-1.2

data(ple4)
data(ple4.indices)

test_that("output ends in the same year as the input stock", {
  res <- FLXSA(ple4, ple4.indices)
  expect_equal(dims(stock.n(res))$maxyear, dims(stock.n(ple4))$maxyear)
})

test_that("an incomplete stock range is an error in C++", {
  bad <- ple4
  bad@range <- bad@range[1:4]
  expect_error(
    .Call("runFLXSA", bad, ple4.indices, FLXSA.control(), TRUE,
      PACKAGE="FLXSA"),
    "stock range")
})
