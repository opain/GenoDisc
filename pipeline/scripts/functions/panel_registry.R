# GenoDisc molecular-QTL panel registry — R reader.
#
# Thin loader over pipeline/panels/registry.yaml. The AUTHORITATIVE strict
# schema validation lives in scripts/panel_registry.py and runs at Snakemake
# parse time (rules/dependencies.smk), so by the time any R rule runs the
# registry is already validated. This reader therefore loads + does minimal
# sanity on the fields R consumes; keep the controlled vocab in sync with the
# Python module when the schema changes.
suppressMessages(library(yaml))

# Resolve <repo>/pipeline/panels/registry.yaml from this file's location unless
# an explicit path is given. Callers inside the pipeline pass the resolved path.
.default_registry_path <- function() {
  # options(pipeline_dir=...) is set by the pipeline scripts.
  pd <- getOption("pipeline_dir", default = NA)
  if (!is.na(pd)) return(file.path(pd, "panels", "registry.yaml"))
  "panels/registry.yaml"
}

load_panel_registry <- function(path = NULL) {
  if (is.null(path)) path <- .default_registry_path()
  if (!file.exists(path)) stop("panel registry not found: ", path)
  reg <- yaml::read_yaml(path)
  if (!is.list(reg) || length(reg) == 0L) stop("panel registry is empty or malformed: ", path)
  # NB: the sample-size field is 'sample_size', NOT 'n' - the R yaml package is
  # YAML 1.1 and parses a bare key 'n' as the boolean false (PyYAML keeps it a
  # string), so 'n' would silently vanish here. Keep it 'sample_size'.
  req <- c("id", "display_name", "analysis", "feature_type", "ancestry",
           "training_population", "sample_size")
  for (e in reg) {
    miss <- setdiff(req, names(e))
    if (length(miss)) stop("panel ", (e$id %||% "<no id>"),
                           ": missing field(s) ", paste(miss, collapse = ", "))
  }
  reg
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L || is.na(a[1])) b else a

# id -> field lookups, as named character/list vectors.
registry_field_map <- function(reg, field) {
  stats::setNames(lapply(reg, function(e) e[[field]]),
                  vapply(reg, function(e) e$id, character(1)))
}

# Flat id -> scalar map (NA when absent).
registry_scalar_map <- function(reg, field) {
  stats::setNames(vapply(reg, function(e) {
    v <- e[[field]]
    if (is.null(v) || length(v) == 0L) NA_character_ else as.character(v[1])
  }, character(1)), vapply(reg, function(e) e$id, character(1)))
}

# A panel's N for one analysis (mirrors panel_registry.sample_size_for):
# sample_size_by_analysis[[analysis]] when given, else sample_size; NA for an
# id not in the registry (or no registry).
registry_sample_size <- function(reg, id, analysis) {
  for (e in reg) if (identical(e$id, id))
    return(e$sample_size_by_analysis[[analysis]] %||% e$sample_size)
  NA_integer_
}

# The metadata subset exported into the bundle manifest (mirrors
# panel_registry.manifest_entries in Python).
registry_manifest_entries <- function(reg) {
  keys <- c("id", "display_name", "analysis", "qtl_type", "feature_type", "tissue",
            "ancestry", "training_population", "sample_size", "sample_size_by_analysis",
            "platform", "genome_build", "id_type", "citation", "licence", "panel_version",
            "date_added")
  lapply(reg, function(e) e[keys])
}
