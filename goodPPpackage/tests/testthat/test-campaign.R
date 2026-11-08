test_that('buildCampaign works with reticulate imports', {
  skip_if_not(reticulate::py_module_available('baybe'))
  bp = reticulate::import('baybe.parameters')
  ncp = bp$NumericalContinuousParameter
  params = c(
    ncp(name = 'min_peakwidth', bounds = c(2, 6)),
    ncp(name = 'max_peakwidth', bounds = c(3, 30)),
    ncp(name = 'log_prefilter_intensity', bounds = c(4, 8)),
    ncp(name = 'log_noise', bounds = c(4, 8))
  )
  recs = buildCampaign(params)$recommend(batch_size=4L)

  expect_equal(nrow(recs), 4)
  expect_true(all(recs$max_peakwidth - recs$min_peakwidth >= 1 - 1e-8))
  expect_true(all(recs$log_prefilter_intensity - recs$log_noise >= -1e-8))
})