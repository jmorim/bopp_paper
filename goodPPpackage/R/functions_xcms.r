# i hate reaching for ^ when typing out exponential functions
antilog <- function(x, base = 10) base^x

# For making expensive functions memory aware
mem.mb <- function() {
  as.numeric(sub(
    pattern = '.*:\\s*([0-9]+) kB',
    replacement = '\\1',
    grep(pattern = '^MemAvailable', readLines('/proc/meminfo'), value = TRUE)
  )) /
    1024
}

# Beta score based on regression coefficient to Gaussian profile
#' @export
scoreBeta <- function(beta_cor, threshold = 0.85, cap = 3) {
  nines <- function(r) pmin(-log10(1 - pmax(r, 0)), cap)
  pmax(nines(beta_cor) - nines(threshold), 0)
}

# PPS from a beta_cor vector
#' @export
ppsFromBeta <- function(bc, threshold = 0.85) {
  # From original function
  #PPS <- sum(peak.scores)^2 / (length(bc) + 1)
  bc[is.na(bc)] <- 0
  sum(scoreBeta(beta_cor = bc, threshold = threshold))^2 / (length(bc) + 1)
}

# not called. easier to calculate ppsFromBeta and use downstream
#ppsFromPeaks <- function(
#  peaksObject,
#  threshold = 0.85,
#  BPPARAM = BiocParallel::SerialParam() # Parallel or serial?
#) {
#  stopifnot(hasChromPeaks(peaksObject))
#  chromPeakSummary(
#    object = peaksObject,
#    param = BetaDistributionParam(),
#    BPPARAM = BPPARAM
#  )[, 'beta_cor'] |>
#    ppsFromBeta(threshold = threshold)
#}

# centWave peakwidth to scale conversion
# for paper only
peakwidthToScale <- function(peakwidth, spacing) {
  round((peakwidth / spacing) / 2)
}

filterBeta <- function(object, cor.t = 0.85, snr.t = 0) {
  beta.scores <- xcms::chromPeakSummary(
    object,
    param = xcms::BetaDistributionParam()
  )
  good.peaks <- which(
    beta.scores[, 'beta_cor'] > cor.t & beta.scores[, 'beta_snr'] > snr.t
  )
  xcms::filterChromPeaks(object, keep = good.peaks)
}

calcBetas <- function(
  data,
  settings
) {
  peaks_result <- xcms::findChromPeaks(
    object = data,
    param = xcms::CentWaveParam(
      ppm = settings[['ppm.find']],
      peakwidth = c(
        settings[['min_peakwidth']],
        settings[['max_peakwidth']]
      ),
      snthresh = 0,
      prefilter = c(
        settings[['prefilter_scans']],
        10^settings[['log_prefilter_intensity']]
      ),
      mzdiff = 0.001,
      noise = 10^settings[['log_noise']]
    ),
    BPPARAM = BiocParallel::SerialParam()
  )
  if (!xcms::hasChromPeaks(peaks_result)) {
    message(
      'no peaks found for: ',
      paste(names(settings), unlist(settings), sep = '=', collapse = ', ')
    )
    return(numeric(0))
  }
  beta_metrics <- xcms::chromPeakSummary(
    object = peaks_result,
    param = xcms::BetaDistributionParam(),
    BPPARAM = BiocParallel::SerialParam()
  )
  bc <- beta_metrics[, 'beta_cor']
  return(bc)
}

scorePeaks <- function(
  bcs,
  beta_cor_threshold = 0.85
) {
  dplyr::tibble(
    npeaks = length(bcs),
    good.peaks = sum(dplyr::coalesce(bcs, 0) > beta_cor_threshold),
    PPS = ppsFromBeta(bcs, threshold = beta_cor_threshold)
  )
}

#' @export
evaluateSettings <- function(
  data,
  settings,
  beta_cor_threshold = 0.85,
  BPPARAM = BiocParallel::bpparam()
) {
  peaks_result <- xcms::findChromPeaks(
    data,
    param = xcms::CentWaveParam(
      ppm = settings[['ppm.find']], # TODO change dotcase
      peakwidth = c(
        settings[['min_peakwidth']],
        settings[['max_peakwidth']]
      ),
      snthresh = 0,
      prefilter = c(
        settings[['prefilter_scans']],
        10^settings[['log_prefilter_intensity']]
      ),
      mzdiff = 0.001,
      noise = 10^settings[['log_noise']]
    ),
    BPPARAM = BiocParallel::bpparam()
  )
  if (!xcms::hasChromPeaks(peaks_result)) {
    message(
      'no peaks found for: ',
      paste(names(settings), unlist(settings), sep = '=', collapse = ', ')
    )
    return(dplyr::bind_cols(
      settings,
      'npeaks' = 0,
      'good.peaks' = 0,
      'PPS' = 0,
      'message' = 'no peaks found'
    ))
  }
  beta_metrics <- xcms::chromPeakSummary(
    object = peaks_result,
    param = xcms::BetaDistributionParam(),
    BPPARAM = BiocParallel::bpparam()
  )
  bc <- beta_metrics[, 'beta_cor']
  PPS <- ppsFromBeta(bc = bc, threshold = beta_cor_threshold)
  dplyr::bind_cols(
    settings,
    'npeaks' = length(bc),
    'good.peaks' = sum(dplyr::coalesce(bc, 0) > beta_cor_threshold),
    'PPS' = PPS
  )
}
