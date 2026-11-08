test_that("ppsFromBeta matches expected calculation", {
  bc = c(NA, 0.5, 0.85, 0.9, 0.95, 0.99, 0.999, 0.9999)
  expect_equal(
    ppsFromBeta(bc, threshold=0.85), 4.245641, tolerance = 1e-6
  )
})
