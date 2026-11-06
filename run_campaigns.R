library(purrr)

runs = tidyr::expand_grid(seed = 17:19, mode = c('POS', 'NEG'))
out.dir = 'campaigns/20261106'
dir.create(path = out.dir, recursive = TRUE, showWarnings = FALSE)

walk2(runs$seed, runs$mode, ~ {
  log.file = file.path(out.dir, sprintf('%s_seed%d.log', .y, .x))
  status = system2(command = 'Rscript',
    args = c('goodPP.R', shQuote(sprintf('_mzML/%s_.*QC\\d+\\.mzML$', .y)),
    '-s', .x, '-r', '25,480', '-n', 4, '-o', out.dir),
    stdout = log.file, stderr = log.file)
  message(Sys.time(), ' | ', .y, ' | seed = ', .x, ' | exit ', status)
})