# Which soft gates does C5 currently not see?  Prints an R literal ready to
# paste into tests/testthat/helper-dag.R (ZV211).
pkgload::load_all(".", helpers = FALSE, quiet = TRUE)
source("tests/testthat/helper-dag.R")
out <- list()
for (sc in marker_schemes()$scheme) {
  gn <- marker_decision_schema(sc)$nodes
  gn <- gn[gn$kind == "gate", ]
  ids <- sub("^[^:]+:gate:", "", gn$name)
  fl <- dag_scheme_floors(sc, ids)
  soft <- ids[!gn$hard]
  missing <- setdiff(soft, names(fl$values))
  if (!length(missing)) next
  out[[sc]] <- missing
}
for (nm in names(out)) {
  cat(sprintf("  %s = c(%s),\n", nm, paste0('"', out[[nm]], '"', collapse = ", ")))
}
