###
# Makes the data for the figure 5 C plot which sweeps peakwidth values
# at held lower or upper bounds to show that peakwidth doesn't behave
# continuously
###
source('R/functions_xcms.r')
library(readr)
library(dplyr)
library(purrr)
library(MsExperiment)

## Handling globals via CLI args
#args = commandArgs(trailingOnly = TRUE)
#ion.mode = if (length(args)) toupper(args[1]) else 'POS'
#stopifnot(ion.mode %in% c('POS', 'NEG'))

# Globals
sweep.step = 0.05
beta_cor.threshold = 0.85
cores = 4
#best.log_prefilter = 6.128755906759082
#best.ppm = 7.044635916774114
#best.noise = 1e5

positive.grid <- read_csv("figures/5/grid_POS.csv")
# Settings are taken from the best experiment from the grid data
best.settings = positive.grid |> slice_max(PPS, n = 1)

# After rerun, softcode ppm and noise
qc.files = dir(
  path = '_mzML',
  pattern = 'POS_\\w+_QC\\d+\\.mzML',
  full.names = TRUE
)
qc.data = readMsExperiment(qc.files) |> filterRt(c(25, 480))

sweep.settings = best.settings |>
  rowwise() |>
  reframe(
    bind_rows(
      tibble(
        sweep = 'min_peakwidth',
        min_peakwidth = seq(
          from = 2, to = max_pw - sweep.step, by = sweep.step
          ),
        max_peakwidth = max_pw
        ),
      tibble(
        sweep = 'max_peakwidth',
        min_peakwidth = min_pw,
        max_peakwidth = seq(
          from = min_pw + sweep.step, to = 12, by = sweep.step
        ),
      )
    ),
    prefilter_scans,
    log_prefilter,
    ppm,
    noise
  )
sweep.settings
sweepExp = function(data, row, BPPARAM) {
  peaks = findChromPeaks(
    object = data,
    param = CentWaveParam(
      ppm = row$ppm,
      peakwidth = c(row$min_peakwidth, row$max_peakwidth),
      snthresh = 0,
      prefilter = c(row$prefilter_scans, antilog(row$log_prefilter)),
      mzdiff = 0.001, # TODO looks weird to hardcode these here and not above
      noise = row$noise
    ),
    BPPARAM = BPPARAM
  )

  bc = chromPeakSummary(
    object = peaks,
    param = BetaDistributionParam(),
    BPPARAM = BPPARAM
  )[, 'beta_cor']
  tibble(
    npeaks = length(bc),
    good.peaks = sum(coalesce(bc, 0) > beta_cor.threshold),
    PPS = ppsFromBeta(bc = bc, threshold = beta_cor.threshold)
  )
}
# Check expected PPS from data and settings
regression.test = sweepExp(
  data = qc.data,
  row = best.settings,
  BPPARAM = BiocParallel::MulticoreParam(4)
)
message(sprintf(
  'check: PPS %.4f, grid %.4f',
  regression.test$PPS, best.settings$PPS
))
if (abs(regression.test$PPS - best.settings$PPS) > 0.01) {
  stop(' does not reproduce grid best; stopping')
}

#sweep.file = sprintf(
#  'figures/5/peakwidth_sweeps_%s.csv', format(Sys.time(),  '%Y%m%d')
#)
sweep.file = 'figures/5/peakwidth_sweeps.csv'

sweep.results <- sweep.settings |>
  mutate(row.id = row_number()) |>
  group_split(row.id) |>
  map(
    ~ {
      message(sprintf(
        '%s  %3d/%d  %s  %.2f-%.2f s',
        format(Sys.time(), '%H:%M:%S'),
        .x$row.id,
        nrow(sweep.settings),
        .x$sweep,
        .x$min_peakwidth,
        .x$max_peakwidth
      ))
      result <- bind_cols(
        .x,
        sweepExp(
          data = qc.data,
          row = .x,
          BPPARAM = BiocParallel::MulticoreParam(cores)
        )
      )
      write_csv(x = result, file = sweep.file, append = file.exists(sweep.file))
      result
    }
  ) |>
  list_rbind()