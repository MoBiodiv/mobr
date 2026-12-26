test_that("sample rarefaction accounts for species found in the same plots", {
  x = rbind(c(1, 1, 0), c(1, 1, 0), c(0, 0, 1), c(0, 0, 1))
  rich = rarefaction(x, "SBR", effort = 1:4, sd = TRUE)

  # Single plots have richness 2, 2, 1, 1. The six pairs give 2, 3, 3, 3, 3, 1.
  expect_equal(as.numeric(rich), c(1.5, 2.5, 3, 3))
  expect_equal(attr(rich, "sd"), c(0.5, sqrt(7 / 12), 0, 0))
  expect_equal(rarefaction(cbind(x, 0), "SBR", sd = TRUE), rich)
})
