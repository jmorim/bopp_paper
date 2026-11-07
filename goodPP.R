source('R/functions_xcms.r')
source('R/functions_baybe.r')
library(xcms)
library(stringr)
library(dplyr)
library(MsExperiment)
library(tictoc)
library(purrr)
library(furrr)
library(readr)
library(ggplot2)
library(patchwork)
library(tidyr)
library(httpgd)
library(optparse)
if (interactive()) {
  hgd()
}

parsed = parse_args(
  positional_arguments = 1,
  OptionParser(
    usage = '%prog data_dir regex [options]',
    option_list = list(
      make_option(
        c('-r', '--rtrange'),
        type = 'character',
        default = 'none',
        help = "Comma-separated retention time range. Defaults to the whole
        chromatogram"
      ),
      make_option(
        c('-t', '--beta_cor_threshold'),
        type = 'numeric',
        default = 0.85,
        help = 'beta_cor threshold for qualifying good peaks'
      ),
      make_option(
        c('-s', '--seed'),
        type = 'integer',
        default = 1,
        help = "Random seed for reproducibility"
      ),
      make_option(
        c('-b', '--budget'),
        type = 'integer',
        default = 200,
        help = "Maximum iterations budget"
      ),
      make_option(
        c('-z', '--batch_size'),
        type = 'integer',
        default = 4,
        help = "Batch size. Affects reproducibility"
      ),
      make_option(
        c('-n', '--ncores'),
        type = 'integer',
        default = 1,
        help = "Number of CPU cores to use"
      ),
      make_option(
        c('-o', '--outdir'),
        type = 'character',
        default = 'campaigns',
        help = 'Output directory for serialized campaign json result and plots'
      )
    )
  )
)
opts = parsed$options
data.regex = parsed$args[1]
#qc.files = dir(
#  path = dirname(data.regex),
#  pattern = basename(data.regex),
#  full.names = TRUE
#)
qc.files = Sys.glob(data.regex)
print(paste('QC files:', qc.files, sep = '\n'))
stopifnot('no files match given regex' = length(qc.files) > 0)
# Important globals
beta_cor.threshold <- opts$beta_cor_threshold
random.seed = opts$seed
max.iterations = opts$budget
import('baybe.utils.random')$set_random_seed(random.seed)
# Set rtr if exists
if (opts$rtrange != 'none') {
  rtr = as.numeric(str_split_1(opts$rtrange, ','))
  stopifnot("rtrange must be two numbers in order"= length(rtr)==2 & rtr[2] > rtr[1])
}
# computational limiting stuff. linux specific
cores <- opts$ncores
workers = max(1L, opts$ncores %/% 2L) # specific to multicoreparam(2) for now
batch_size <- opts$batch_size
# Handle outdir
dir.create(opts$outdir, recursive = TRUE, showWarnings = TRUE)
outdir <- opts$outdir

# Handling globals via CLI args
#args = commandArgs(trailingOnly = TRUE)
#ion.mode = if (length(args)) toupper(args[1]) else 'POS'
#stopifnot(ion.mode %in% c('POS', 'NEG'))

# Load files as MsExperiment
#qc.files <- dir(path = data.dir, pattern = 'QC\\d+\\.mzML$', full.names = TRUE)
qc.metadata <- data.frame(
  mode = str_extract(string = qc.files, pattern = '(POS|NEG)'),
  name = str_extract(string = qc.files, pattern = 'QC\\d+')
)
qc.data <- readMsExperiment(spectraFiles = qc.files, sampleData = qc.metadata)
if (exists('rtr')) qc.data = qc.data |> filterRt(rtr)

# Set up campaign variables
# Needs to be an input
# Quick detect from mzml file, assuming first is same as others
# Changes peakwidth badly because my qtof method was hitting a wall
mzml.header = readLines(qc.files[1], n = 500)
analyzer.type = if (any(grepl('MS:1000484', mzml.header))) {
  'orbitrap'
} else if (any(grepl('MS:1000084', mzml.header))) {
  'tof'
} else {
  stop('no orbitrap or time-of-flight analyzer listed in ', qc.files[1])
}
message('Detected ', analyzer.type, ' data')

if (analyzer.type == 'orbitrap') {
  pp.parameters = c(
    NCP(name = 'ppm.find', bounds = c(1, 20)),
    NCP(name = 'min_peakwidth', bounds = c(2, 6)),
    NCP(name = 'max_peakwidth', bounds = c(3, 30)),
    NCP(name = 'prefilter_scans', bounds = c(2, 12)),
    NCP(name = 'log_prefilter_intensity', bounds = c(4, 8)),
    NCP(name = 'log_noise', bounds = c(4, 8))
  )
} else if (analyzer.type == 'tof') {
  pp.parameters = c(
    NCP(name = 'ppm.find', bounds = c(1, 40)),
    NCP(name = 'min_peakwidth', bounds = c(2, 10)),
    NCP(name = 'max_peakwidth', bounds = c(3, 30)),
    NCP(name = 'prefilter_scans', bounds = c(2, 12)),
    NCP(name = 'log_prefilter_intensity', bounds = c(2, 6)),
    NCP(name = 'log_noise', bounds = c(2, 6))
  )
}

pp.campaign = buildCampaign(
  parameters = pp.parameters,
  switch_after = 1L
)

params <- pp.campaign$searchspace$continuous$parameter_names |> unlist()

run.iteration <- function(campaign, data, batch_size) {
  recs <- campaign$recommend(batch_size = batch_size)
  recs[, 'prefilter_scans'] <- round(recs[, 'prefilter_scans'])
  print('Running recs:')
  print(recs)
  results <- future_map(
    seq_len(nrow(recs)),
    ~ {
      tryCatch(
        {
          inner <- BiocParallel::SnowParam(2)
          # Peak finding
          peaks.result <- findChromPeaks(
            data,
            param = CentWaveParam(
              ppm = recs[.x, 'ppm.find'],
              peakwidth = c(
                recs[.x, 'min_peakwidth'],
                recs[.x, 'max_peakwidth']
              ),
              snthresh = 0,
              prefilter = c(
                recs[.x, 'prefilter_scans'],
                10^recs[.x, 'log_prefilter_intensity']
              ),
              mzdiff = 0.001, #recs[.x, 'mzdiff'],
              noise = 10^recs[.x, 'log_noise']
            ),
            BPPARAM = inner
          )
          if (!hasChromPeaks(peaks.result)) {
            print(paste0('peak picking failed for: ', recs[.x, ]))
            return(bind_cols(
              recs[.x, ],
              'npeaks' = 0,
              'good.peaks' = 0,
              'PPS' = 0,
              'message' = 'peak picking failed'
            ))
          }
          beta.metrics <- chromPeakSummary(
            object = peaks.result,
            param = BetaDistributionParam(),
            BPPARAM = inner
          )
          bc <- beta.metrics[, 'beta_cor']
          PPS = ppsFromBeta(bc = bc, threshold = beta_cor.threshold)
          bind_cols(
            recs[.x, ],
            'npeaks' = length(bc),
            'good.peaks' = sum(coalesce(bc, 0) > beta_cor.threshold),
            'PPS' = PPS
          )
        },
        error = function(msg) {
          return(
            bind_cols(
              recs[.x, ],
              'npeaks' = 0,
              'good.peaks' = 0,
              'PPS' = 0,
              'message' = conditionMessage(msg)
            )
          )
        }
      )
    },
    .options = furrr_options(seed = TRUE)
  ) |>
    bind_rows()
  print('Results:')
  print(results)
  #    # Random feature diagnostic
  #    plotRandFeatures(peaks.filled)
  stopifnot(nrow(results) == nrow(recs))
  campaign$add_measurements(results)
  list(recommendations = recs, measurements = results)
}

ts <- paste0('seed', random.seed, '_', format(Sys.time(), '%Y%m%d_%H%M'))
plan(strategy = multisession, workers = workers)
tic()
for (i in seq_len(max.iterations)) {
#  while (mem.mb() < 1000 * 4) {
#    message('waiting for system memory to free up')
#    Sys.sleep(60)
#  } # revisit with more dynamic param
  ms.data = qc.data#[sampleData(qc.data)$mode == ion.mode]
  result <- run.iteration(
    campaign = pp.campaign,
    data = ms.data,
    batch_size = batch_size
  )
#  cat(
#    i,
#    "R: ",
#    round(sum(gc()[, 2]), digits = 1),
#    " MB | RSS: ",
#    round(
#      as.numeric(system(command = "ps -o rss= -p $PPID", intern = TRUE)) / 1024
#    ),
#    " MB\n"
#  ) Needs to be redone for windows compatability
  write_csv(
    as_tibble(pp.campaign$measurements),
    file.path(outdir, sprintf("pp_campaign_log_%s.csv", ts))
  )
#  writeLines(pp.campaign$to_json(), sprintf("pp_campaign_results_%s.json", ts))
#  pp.campaign$to_json(sprintf('pp_campaign_results_%s.json', ts), overwrite = TRUE)
#  saveCampaign(pp.campaign, out = sprintf('pp_campaign_results_%s.json', ts), overwrite = TRUE)
  saveCampaign(pp.campaign, out = file.path(outdir, sprintf('pp_campaign_results_%s.json', ts)), overwrite = TRUE)
  if (i %% 10 == 0) {
    plot.progress(pp.campaign)
    #    plan(sequential); plan(multisession, workers = 4)
  }
}
toc()
