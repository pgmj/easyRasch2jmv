- **Bootstrap Item-Restscore** — non-parametric bootstrap of
  `iarm::item_restscore()` at a chosen sample size, via
  `easyRasch2::RMitemRestscoreBoot()` (numerically identical draws and
  classifications with the same seed). Each draw uses the asymptotic
  test, so the percentages are flag rates at that sample size rather than
  probabilities of misfit. For testing item fit, use the simulation-based
  cutoffs in Item-Restscore Correlations.
