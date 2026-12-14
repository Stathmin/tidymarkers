# =============================================================================
#  marker_colours.R  --  the off-target / product class colour scale (T20)
# =============================================================================
#  One decoded scale, from clean to worst:
#    green          clean
#    light green    single-primer body/seed-mismatch site
#    yellow-green   single-primer exact off-target site
#    orange/yellow  product with mismatches (tolerant product)
#    red            off-target PCR product
#  The legend names the direction clean -> warn -> product, so a reader never
#  needs the source to decode a colour.
# =============================================================================

MARKER_SEVERITY_COLOURS <- c(
  clean = "#1b7837",
  site_body = "#a6d96a",
  site_seed = "#a6d96a",
  site_exact = "#c7e021",
  tolerant_product = "#f2b134",
  product_offtarget = "#d7301f"
)

#' The class -> colour lookup for the severity scale
#' @param class one of `names(MARKER_SEVERITY_COLOURS)`.
#' @return a hex colour, or `NA_character_` for an unknown class.
#' @keywords internal
#' @noRd
severity_colour <- function(class) {
  unname(MARKER_SEVERITY_COLOURS[as.character(class)])
}

#' The named legend of the severity scale
#'
#' Names the scale `clean -> warn -> product` with every band's colour.
#' @return a tibble with `class`, `label`, `colour`.
#' @keywords internal
#' @noRd
severity_scale <- function() {
  tibble::tibble(
    class = c(
      "clean", "site_body", "site_seed", "site_exact",
      "tolerant_product", "product_offtarget"
    ),
    label = c(
      "clean", "single-primer body site (warn)",
      "single-primer seed-mismatch site (warn)",
      "single-primer exact off-target (warn)",
      "tolerant / mismatched product (warn)",
      "off-target PCR product (fail)"
    ),
    colour = unname(MARKER_SEVERITY_COLOURS[class])
  )
}

#' Colour of one single-primer off-target class
#' @param class `exact`, `body`, `seed`.
#' @return hex colour (yellow-green for exact, light green for body/seed).
#' @keywords internal
#' @noRd
offtarget_class_colour <- function(class) {
  switch(as.character(class),
    exact = severity_colour("site_exact"),
    body = severity_colour("site_body"),
    seed = severity_colour("site_seed"),
    NA_character_
  )
}

#' Colour of one product class
#' @param class `exact`, `tolerant`, `seed`, `other`.
#' @return hex colour (green exact, orange tolerant, red seed/other).
#' @keywords internal
#' @noRd
product_class_colour <- function(class) {
  switch(as.character(class),
    exact = severity_colour("clean"),
    tolerant = severity_colour("tolerant_product"),
    seed = severity_colour("product_offtarget"),
    other = severity_colour("product_offtarget"),
    NA_character_
  )
}

#' Worst severity class of a marker's off-targets and products
#' @param marker a designed marker carrying `off_target_classes` / `products`.
#' @return one of `names(MARKER_SEVERITY_COLOURS)`.
#' @keywords internal
#' @noRd
marker_severity_class <- function(marker) {
  prods <- unlist(lapply(marker$products, function(d) {
    if (is.null(d) || !nrow(d) || !"product_class" %in% names(d)) {
      return(character())
    }
    as.character(d$product_class)
  }))
  if (any(prods %in% c("seed", "other"))) {
    return("product_offtarget")
  }
  if (any(prods == "tolerant")) {
    return("tolerant_product")
  }
  oc <- marker$off_target_classes
  if (!is.null(oc) && length(oc)) {
    exact <- sum(vapply(oc, function(x) as.integer(x$exact %||% 0L), integer(1)))
    body <- sum(vapply(oc, function(x) {
      as.integer(x$body %||% 0L) +
        as.integer(x$seed %||% 0L)
    }, integer(1)))
    if (exact > 0L) {
      return("site_exact")
    }
    if (body > 0L) {
      return("site_body")
    }
  }
  "clean"
}

#' Colour of a marker on the severity scale
#' @param marker a designed marker.
#' @return hex colour.
#' @keywords internal
#' @noRd
marker_severity_colour <- function(marker) {
  severity_colour(marker_severity_class(marker))
}

#' The legend caption shown on marker plots
#' @return one string naming clean -> warn -> product.
#' @keywords internal
#' @noRd
severity_scale_caption <- function() {
  sc <- severity_scale()
  paste0(
    "severity: ",
    paste(sc$label, sc$colour, sep = " ", collapse = "; ")
  )
}

#' Check-badge colours for the new T16 criteria rows
#'
#' Adds a `badge_colour` column to an evaluation/check table: off-target sites
#' are coloured by their class (exact yellow-green, body/seed light green),
#' tolerant products orange, and everything else by its status.
#' @param chk an evaluation table (`criterion`, `status`).
#' @return `chk` with `badge_colour`.
#' @keywords internal
#' @noRd
check_badge_colours <- function(chk) {
  if (is.null(chk) || !nrow(chk)) {
    return(chk)
  }
  crit <- as.character(chk$criterion)
  st <- evaluation_row_status(chk)
  col <- ifelse(st == "fail", "#d7301f", ifelse(st == "pass", "#1b7837", "#9ca3af"))
  col[crit == "off-target exact primer hits (n)"] <- ifelse(
    st[crit == "off-target exact primer hits (n)"] == "pass",
    severity_colour("clean"),
    offtarget_class_colour("exact")
  )
  col[crit == "off-target body sites (n)"] <- offtarget_class_colour("body")
  col[crit == "off-target seed-mismatch sites (n)"] <- offtarget_class_colour("seed")
  col[crit == "tolerant in-silico PCR products (n)"] <- ifelse(
    st[crit == "tolerant in-silico PCR products (n)"] == "pass",
    severity_colour("clean"),
    severity_colour("tolerant_product")
  )
  chk$badge_colour <- col
  chk
}
