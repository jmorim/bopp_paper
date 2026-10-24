Sys.setenv(PYTHONNOUSERSITE = '1')
library(reticulate)
use_condaenv(
  condaenv = 'baybe',
  conda = Sys.which('conda'),
  required = TRUE
)
#source('R/functions_xcms.r')
library(dplyr)
library(ggplot2)
library(tidyr)
baybe <- import('baybe')
torch <- import('torch')
baybe.parameters <- import('baybe.parameters')
baybe.constraints <- import('baybe.constraints')
baybe.searchspace <- import('baybe.searchspace')
baybe.targets <- import('baybe.targets')
baybe.objectives <- import('baybe.objectives')
baybe.recommenders <- import('baybe.recommenders')
Campaign <- import('baybe.campaign')
NCP <- baybe.parameters$NumericalContinuousParameter
TwoPhaseMetaRecommender <- baybe.recommenders$TwoPhaseMetaRecommender
BotorchRecommender <- baybe.recommenders$BotorchRecommender
RandomRecommender <- baybe.recommenders$RandomRecommender

# TODO make this take a CentWaveParam object instead of NCP parameters
buildCampaign <- function(
  parameters,
  switch_after = 1L
) {
  # Handle this better in case peakwidth skipped
  constraints <- c(
    baybe.constraints$ContinuousLinearConstraint(
      parameters = c('max_peakwidth', 'min_peakwidth'),
      operator = '>=',
      coefficients = c(1, -1),
      rhs = 1
    ),
    baybe.constraints$ContinuousLinearConstraint(
      parameters = c('log_prefilter_intensity', 'log_noise'),
      operator = '>=',
      coefficients = c(1, -1),
      rhs = 0
    )
  )

  searchspace <- baybe.searchspace$SearchSpace$from_product(
    parameters,
    constraints
  )

  recommender <- TwoPhaseMetaRecommender(
    initial_recommender = RandomRecommender(),
    recommender = BotorchRecommender(),
    switch_after = switch_after
  )

  target <- baybe.targets$NumericalTarget(name = 'PPS')

  objective <- baybe.objectives$SingleTargetObjective(target)

  campaign <- Campaign$Campaign(
    searchspace = searchspace,
    objective = objective,
    recommender = recommender
  )
  return(campaign)
}

saveCampaign <- function(campaign, out = 'campaign.json', overwrite = FALSE) {
  if (overwrite == FALSE && file.exists(out)) {
    print('uhoh')
  }
  campaign$to_json(out, overwrite = overwrite)
}

loadCampaign <- function(serializedCampaignJSON) {
  return(Campaign$Campaign$from_json(serializedCampaignJSON))
}

plot.progress <- function(campaign) {
  m <- campaign$measurements |>
    as_tibble() |>
    mutate(run = row_number(), best = cummax(PPS))

  #trace = ggplot(m, aes(run, feature.score)) +
  trace <- ggplot(m, aes(run, PPS)) +
    geom_point(alpha = 0.5) +
    geom_step(aes(y = best), colour = 'firebrick') +
    theme_classic()

  marginals <- m |>
    pivot_longer(all_of(params), names_to = 'param') |>
    #ggplot(aes(value, feature.score, colour = run)) +
    ggplot(aes(value, PPS, colour = run)) +
    geom_point() +
    facet_wrap(~param, scales = 'free_x', nrow = 2) +
    scale_colour_viridis_c() +
    theme_classic()

  p <- trace / marginals + plot_layout(heights = c(1, 2))

  if (interactive()) {
    print(p)
  }
  dir.create(sprintf('pp_campaign_%s', ts))
  ggsave(
    sprintf(
      'pp_campaign_%s/progress_%s.pdf',
      ts,
      format(Sys.time(), '%Y%m%d_%H%M%S')
    ),
    p,
    width = 12,
    height = 9
  )
}
