#Sys.setenv(PYTHONNOUSERSITE = '1')
##library(reticulate)
#use_condaenv(
#  condaenv = 'baybe',
#  conda = Sys.which('conda'),
#  required = TRUE
#)
#baybe <- import('baybe')
#torch <- import('torch')
#baybe.parameters <- import('baybe.parameters')
#baybe.constraints <- import('baybe.constraints')
#baybe.searchspace <- import('baybe.searchspace')
#baybe.targets <- import('baybe.targets')
#baybe.objectives <- import('baybe.objectives')
#baybe.recommenders <- import('baybe.recommenders')
#Campaign <- import('baybe.campaign')
#NCP <- baybe.parameters$NumericalContinuousParameter
#TwoPhaseMetaRecommender <- baybe.recommenders$TwoPhaseMetaRecommender
#BotorchRecommender <- baybe.recommenders$BotorchRecommender
#RandomRecommender <- baybe.recommenders$RandomRecommender

# TODO make this take a CentWaveParam object instead of NCP parameters
#' @export
buildCampaign <- function(
  parameters,
  switch_after = 1L
) {
  bc <- reticulate::import('baybe.constraints')  
  bss <- reticulate::import('baybe.searchspace')  
  brex <- reticulate::import('baybe.recommenders')  
  btgt <- reticulate::import('baybe.targets')  
  bobj <- reticulate::import('baybe.objectives')  
  bcamp <- reticulate::import('baybe.campaign')  
  # Handle this better in case peakwidth skipped
  constraints <- c(
    bc$ContinuousLinearConstraint(
      parameters = c('max_peakwidth', 'min_peakwidth'),
      operator = '>=',
      coefficients = c(1, -1),
      rhs = 1
    ),
    bc$ContinuousLinearConstraint(
      parameters = c('log_prefilter_intensity', 'log_noise'),
      operator = '>=',
      coefficients = c(1, -1),
      rhs = 0
    )
  )

  searchspace <- bss$SearchSpace$from_product(
    parameters,
    constraints
  )

  recommender <- brex$TwoPhaseMetaRecommender(
    initial_recommender = brex$RandomRecommender(),
    recommender = brex$BotorchRecommender(),
    switch_after = switch_after
  )

  target <- btgt$NumericalTarget(name = 'PPS')

  objective <- bobj$SingleTargetObjective(target)

  campaign <- bcamp$Campaign(
    searchspace = searchspace,
    objective = objective,
    recommender = recommender
  )
  return(campaign)
}

#' @export
saveCampaign <- function(campaign, out = 'campaign.json', overwrite = FALSE) {
  if (overwrite == FALSE && file.exists(out)) {
    print('uhoh')
  }
  campaign$to_json(out, overwrite = overwrite)
}

#' @export
loadCampaign <- function(serializedCampaignJSON) {
  return(reticulate::import('baybe.campaign')$Campaign$from_json(serializedCampaignJSON))
}

#' @export
plotProgress <- function(campaign, params, out.dir) {
  m <- campaign$measurements |>
    dplyr::as_tibble() |>
    dplyr::mutate(run = dplyr::row_number(), best = cummax(PPS))

  #trace = ggplot(m, aes(run, feature.score)) +
  trace <- ggplot2::ggplot(m, ggplot2::aes(run, PPS)) +
    ggplot2::geom_point(alpha = 0.5) +
    ggplot2::geom_step(ggplot2::aes(y = best), colour = 'firebrick') +
    ggplot2::theme_classic()

  marginals <- m |>
    tidyr::pivot_longer(dplyr::all_of(params), names_to = 'param') |>
    #ggplot(aes(value, feature.score, colour = run)) +
    ggplot2::ggplot(ggplot2::aes(value, PPS, colour = run)) +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(~param, scales = 'free_x', nrow = 2) +
    ggplot2::scale_colour_viridis_c() +
    ggplot2::theme_classic()

  p <- patchwork::wrap_plots(
    trace, marginals, ncol = 1, heights = c(1, 2)
  )

  if (interactive()) {
    print(p)
  }
  dir.create(out.dir) # Move this, make param in Campaign obj for campaign/plots dir
  ggplot2::ggsave(
    sprintf(
      '%s/progress_%s.pdf',
      out.dir,
      format(Sys.time(), '%Y%m%d_%H%M%S')
    ),
    p,
    width = 12,
    height = 9
  )
}

.onLoad <- function(libname, pkgname) {
  reticulate::py_require(c('baybe==0.15.0', 'botorch==0.18.1'))
}