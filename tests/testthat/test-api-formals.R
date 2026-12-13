# ZV144: an exported `...` that no line reads is a formal like any other. It
# swallowed typos and advertised options that did not exist, so it is gone; an
# unknown argument is now an error at the call site (ADR 0106).

test_that("an exported `...` with no reader is gone (ZV144)", {
  fns <- list(
    plot_alignment = plot_alignment,
    marker_patent_export = marker_patent_export,
    marker_defensive_publication = marker_defensive_publication,
    marker_plot = marker_plot,
    design_taqman_marker_engine = design_taqman_marker_engine
  )
  for (nm in names(fns)) {
    expect_false("..." %in% names(formals(fns[[nm]])), info = nm)
  }
  expect_error(plot_alignment(NULL, bogus = 1), "unused argument")
  expect_error(marker_patent_export(NULL, bogus = 1), "unused argument")
  expect_error(marker_defensive_publication(NULL, bogus = 1), "unused argument")
  expect_error(marker_plot(NULL, bogus = 1), "unused argument")
  expect_error(design_taqman_marker_engine(NULL, NULL, bogus = 1), "unused argument")
})
