#' Run a BayBE optimization campaign with given data and centWave parameter
#' bounds.
#'
#' @param data MsExperiment objects to use as data.
#' @param lower CentWaveParam for lower bound of search.
#' @param upper CentWaveParam for upper bound of search.
#' @param beta_cor_threshold Number specifying beta_cor value at which peak scores 0.
#' @param budget Number of batches to run.
#' @param batch_size How many parameter sets to recommend per batch.
#' @param seed Number for the random seed to reproduce the random part of search.
#' @param switch_after Number of batches that use random recommendations before
#' switching to the BoTorch recommender.
#' @return Campaign object.
#' @export
#'
runCampaign <- function(
  data,
  lower = xcms::CentWaveParam(
    ppm = 1,
    peakwidth = c(2, 3),
    prefilter = c(2, 10^4),
    noise = 10^4
  ),
  upper = xcms::CentWaveParam(
    ppm = 20,
    peakwidth = c(6, 30),
    prefilter = c(12, 10^8),
    noise = 10^8
  ),
  beta_cor_threshold = 0.85,
  budget = 200L,
  batch_size = 4L,
  seed = 1L,
  switch_after = 1L,
  out_dir = NULL,
  overwrite = FALSE
) {
  if (!is.null(out_dir)) {
    dir.create(path = out_dir, recursive = TRUE, showWarnings = FALSE)
    if (
      file.exists(file.path(out_dir, 'campaign.json')) && overwrite == FALSE
    ) {
      stop('campaign.json already exists and overwrite == FALSE')
    }
  }

  NCP <- reticulate::import('baybe.parameters')$NumericalContinuousParameter
  campaign_parameters <- c(
    NCP(name = 'ppm.find', bounds = c(lower@ppm, upper@ppm)),
    NCP(
      name = 'min_peakwidth',
      bounds = c(lower@peakwidth[1], upper@peakwidth[1])
    ),
    NCP(
      name = 'max_peakwidth',
      bounds = c(lower@peakwidth[2], upper@peakwidth[2])
    ),
    NCP(
      name = 'prefilter_scans',
      bounds = c(lower@prefilter[1], upper@prefilter[1])
    ),
    NCP(
      name = 'log_prefilter_intensity',
      bounds = c(log10(lower@prefilter[2]), log10(upper@prefilter[2]))
    ),
    NCP(name = 'log_noise', bounds = c(log10(lower@noise), log10(upper@noise)))
  )

  reticulate::import('baybe.utils.random')$set_random_seed(as.integer(seed))
  campaign <- buildCampaign(
    parameters = campaign_parameters,
    switch_after = switch_after
  )

  params <- campaign$searchspace$continuous$parameter_names |> unlist()
  best <- 0
  start <- Sys.time()
  cli::cli_progress_bar(
    total = budget,
    format = paste(
      '{cli::pb_bar} {cli::pb_current}/{cli::pb_total} batches',
      '| best PPS {round(best, 1)} | {cli::pb_elapsed} | ETA {cli::pb_eta}'
    )
  )
  for (i in seq_len(budget)) {
    runIteration(
      campaign = campaign,
      data = data,
      batch_size = batch_size,
      beta_cor_threshold = beta_cor_threshold
    )
    if (!is.null(out_dir)) {
      readr::write_csv(
        dplyr::as_tibble(campaign$measurements),
        file = file.path(out_dir, 'log.csv')
      )
      saveCampaign(
        campaign,
        out = file.path(out_dir, 'campaign.json'),
        overwrite = TRUE
      )
      if (i %% 10 == 0 || i == budget) {
        plotProgress(campaign, params = params, out.dir = out_dir)
      }
    }
    best <- max(campaign$measurements$PPS)
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  cli::cli_alert_success(
    'Finished {budget} batches in {format(round(Sys.time() - start))}'
  )
  return(campaign)
}

runIteration <- function(campaign, data, batch_size, beta_cor_threshold) {
  recs <- campaign$recommend(batch_size = batch_size)
  # Discrete numerical parameters perform worse with BayBE so round cont
  recs[, 'prefilter_scans'] <- round(recs[, 'prefilter_scans'])
  print('Running recs:')
  print(recs)
  tasks <- expand.grid(rec = seq_len(nrow(recs)), sample = seq_along(data))
  bcs <- furrr::future_map2(
    tasks$rec,
    tasks$sample,
    ~ calcBetas(data = data[.y], settings = recs[.x, ]),
    .options = furrr::furrr_options(seed = TRUE, scheduling = Inf)
  )
  scores <- split(bcs, tasks$rec) |>
    purrr::map(~ scorePeaks(unlist(.x), beta_cor_threshold)) |>
    dplyr::bind_rows()
  results <- dplyr::bind_cols(recs, scores)
  print('Results:')
  print(results)
  campaign$add_measurements(results)
}

# have to rewrite this shit because it all needs to be abstracted to parallelize
#runIteration <- function(campaign, data, batch_size, beta_cor_threshold) {
#  recs <- campaign$recommend(batch_size = batch_size)
#  recs[, 'prefilter_scans'] <- round(recs[, 'prefilter_scans'])
#  print('Running recs:')
#  print(recs)
#  tasks <- expand.grid(rec = seq_len(nrow(recs)), sample = seq_along(data))
#  results <- furrr::future_map(
#    seq_len(nrow(recs)),
#    ~ {
#      evaluateSettings(
#        data,
#        settings = recs[.x, ],
#        beta_cor_threshold = beta_cor_threshold
#      )
#    }, .options = furrr::furrr_options(seed = TRUE)
#  ) |> dplyr::bind_rows()
#  print('Results:')
#  print(results)
#  campaign$add_measurements(results)
#}
#
