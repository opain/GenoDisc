#' Generate JS callback for scientific notation formatting
#'
#' @param col_indices Integer vector of 0-based column indices to format
#' @return Character vector containing the JS rowCallback function
sci_notation_js <- function(col_indices) {
  body_lines <- character(0)
  for (idx in col_indices) {
    var_name <- paste0("v", idx)
    body_lines <- c(body_lines,
                    paste0("  var ", var_name, " = data[", idx, "];"),
                    paste0("  $('td:eq(", idx, ")', row).html(", var_name, ".toExponential(2));"))
  }
  c(
    "function(row, data, displayNum, index){",
    body_lines,
    "}"
  )
}

#' Render a datatable with standard options used throughout the app
#'
#' @param data Data frame or data.table to display
#' @param sci_cols Integer vector of 0-based column indices for scientific notation, or NULL
#' @param center_targets Column targets for centering (default "_all")
#' @param width_specs Named list of width specifications, e.g. list("60px" = 4:5). NULL for none.
#' @param escape Passed to datatable(). TRUE by default.
#' @param ... Additional arguments passed to datatable()
#' @return A DT datatable object
render_standard_dt <- function(data, sci_cols = NULL, center_targets = "_all",
                               width_specs = NULL, escape = TRUE, ...) {

  opts <- list()

  if (!is.null(sci_cols)) {
    js <- sci_notation_js(sci_cols)
    opts$rowCallback <- DT::JS(js)
  }

  col_defs <- list(list(className = 'dt-center', targets = center_targets))

  if (!is.null(width_specs)) {
    for (w in names(width_specs)) {
      col_defs <- c(col_defs, list(list(width = w, targets = width_specs[[w]])))
    }
  }

  opts$columnDefs <- col_defs

  DT::datatable(data, rownames = FALSE, options = opts, escape = escape, ...)
}

#' Format numeric DT columns for display only, so they still sort numerically
#'
#' Tables render with server-side processing, where sorting happens in R on the
#' column itself: a P value pre-formatted as text ("1.06e-17") then sorts
#' alphabetically. Keep such columns numeric and format them in the browser
#' instead: `digits` significant digits (exponential below 1e-4, like %g), and
#' "NA" for missing values.
#'
#' @param dt A DT datatable (rownames = FALSE)
#' @param columns Column names to format
#' @param digits Significant digits
#' @return The datatable with a columnDefs render added
gd_dt_signif <- function(dt, columns, digits = 3) {
  idx <- match(columns, names(dt$x$data)) - 1L
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) return(dt)
  js <- DT::JS(sprintf(paste0(
    "function(d, type) {",
    "  if (type !== 'display') return d;",
    "  if (d === null || d === '' || d === 'NA' || isNaN(+d)) return 'NA';",
    "  var x = +d; if (x === 0) return '0';",
    "  var e = Math.floor(Math.log10(Math.abs(x)));",
    "  var s = (e < -4 || e >= %d) ? x.toExponential(%d) : x.toPrecision(%d);",
    "  var m = s.split('e');",
    "  if (m[0].indexOf('.') >= 0) m[0] = m[0].replace(/0+$/, '').replace(/\\.$/, '');",
    "  return m.join('e');",
    "}"), digits, digits - 1L, digits))
  dt$x$options$columnDefs <- c(dt$x$options$columnDefs,
                               list(list(targets = idx, render = js)))
  dt
}

#' Display whole-number DT columns with thousands separators ("NA" if missing),
#' keeping them numeric so they sort numerically (see gd_dt_signif).
#'
#' @param dt A DT datatable (rownames = FALSE)
#' @param columns Column names to format
#' @return The datatable with a columnDefs render added
gd_dt_int <- function(dt, columns) {
  idx <- match(columns, names(dt$x$data)) - 1L
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) return(dt)
  js <- DT::JS(paste0(
    "function(d, type) {",
    "  if (type !== 'display') return d;",
    "  if (d === null || d === '' || d === 'NA' || isNaN(+d)) return 'NA';",
    "  return Math.round(+d).toLocaleString('en-US');",
    "}"))
  dt$x$options$columnDefs <- c(dt$x$options$columnDefs,
                               list(list(targets = idx, render = js)))
  dt
}
