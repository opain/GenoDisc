#' Build the bivariate-LDSC forest plot as a ggplot object.
#'
#' Shared by the on-screen renderPlot and the download handler so saved
#' files match what's on screen. Returns `NULL` if there's no data.
#'
#' @param tab data.table with columns label, rg, rg_se, rg_p, rg_p_fdr.
#' @param sort_choice one of "rg", "significance", "alphabetical".
#' @param font_size,point_size,theme_fn,title standard plot-options params.
# Columns that are always in the gencor results table (not offered as
# facet options).
GENCOR_CORE_COLS <- c("name", "label", "rg", "rg_se", "rg_p", "rg_p_fdr",
                      "n_snps", "gcov_int")

#' Detect facet-able extra columns in a gencor table (anything beyond the
#' core LDSC output columns).
detect_gencor_facet_cols <- function(tab) {
  if (is.null(tab) || nrow(tab) == 0) return(character(0))
  setdiff(names(tab), GENCOR_CORE_COLS)
}

#' LD Hub reliability (see utils_gencor_reliability.R) as a plot key: "OK" when
#' the column is absent or empty (older bundles / rows without an estimate).
gencor_rel_key <- function(tab) {
  r <- if ("reliability" %in% names(tab)) as.character(tab$reliability) else rep(NA_character_, nrow(tab))
  r[is.na(r) | !nzchar(r)] <- "OK"
  r
}
#' Reliability table cell: status (with a warning sign) and the reasons.
#' `banner = TRUE` (single-GWAS view): reasons about this GWAS are stated once in
#' the banner above the plot, so rows only point to it.
gencor_reliability_cell <- function(tab, banner = FALSE) {
  rel <- gencor_rel_key(tab)
  note <- if ("reliability_note" %in% names(tab)) as.character(tab$reliability_note) else rep("", nrow(tab))
  note[is.na(note)] <- ""
  if (!"reliability" %in% names(tab)) return(rep("", nrow(tab)))
  if (banner) note <- vapply(strsplit(note, "; ", fixed = TRUE), function(r) {
    own <- startsWith(r, "this GWAS")
    paste(c(if (any(own)) "this GWAS, see warning above", r[!own]), collapse = "; ")
  }, character(1))
  ifelse(rel == "OK", "OK",
         sprintf('<span title="%s">&#9888; %s</span><br><small>%s</small>',
                 htmltools::htmlEscape(note, attribute = TRUE), rel, htmltools::htmlEscape(note)))
}

#' Banner above the rG plot when the submitted GWAS itself fails an LD Hub
#' criterion (it then affects every estimate). NULL when it passes.
gencor_primary_banner <- function(tab) {
  pr <- gencor_primary_reliability(tab)
  if (is.null(pr) || pr$status == "OK") return(NULL)
  unrel <- pr$status == "Unreliable"
  tags$div(
    style = paste0("border-left: 4px solid ", if (unrel) "#d62728" else "#ff7f0e",
                   "; padding: 8px 12px; margin: 8px 0 12px; background: rgba(128,128,128,0.08);"),
    tags$strong(if (unrel) "\u26a0 Genetic correlations for this GWAS are unreliable"
                else "\u26a0 Interpret genetic correlations for this GWAS with caution"),
    tags$p(style = "margin: 4px 0 0;",
      sprintf("This GWAS has an LDSC SNP-h\u00b2 Z-score of %.1f and a mean \u03c7\u00b2 of %.3f. ",
              pr$h2_z, pr$mean_chi2),
      if (unrel) "LD Hub (Zheng et al. 2017) treats genetic correlations as unreliable when a GWAS has an SNP-h\u00b2 Z-score below 1.5 or a mean \u03c7\u00b2 of 1.02 or less, so the estimates below should not be interpreted."
      else "LD Hub (Zheng et al. 2017) recommends an SNP-h\u00b2 Z-score above 4 for genetic correlations, so interpret the estimates below with caution.")
  )
}

#' Multi-GWAS view: one banner naming each selected GWAS that itself fails an
#' LD Hub criterion. `long` is build_gencor_long() output; `labels` maps
#' GWAS name -> display label. NULL when all pass.
gencor_compare_banner <- function(long, labels) {
  if (is.null(long) || nrow(long) == 0 || !"h2_z_1" %in% names(long)) return(NULL)
  flagged <- Filter(Negate(is.null), lapply(unique(long$gwas), function(g) {
    pr <- gencor_primary_reliability(long[long$gwas == g, ])
    if (is.null(pr) || pr$status == "OK") return(NULL)
    lab <- if (!is.null(labels[[g]])) labels[[g]] else g
    list(unrel = pr$status == "Unreliable",
         text = sprintf("%s (SNP-h\u00b2 Z = %.1f, mean \u03c7\u00b2 = %.3f): %s", lab, pr$h2_z, pr$mean_chi2,
                        if (pr$status == "Unreliable") "unreliable, do not interpret" else "interpret with caution"))
  }))
  if (!length(flagged)) return(NULL)
  unrel <- any(vapply(flagged, `[[`, logical(1), "unrel"))
  tags$div(
    style = paste0("border-left: 4px solid ", if (unrel) "#d62728" else "#ff7f0e",
                   "; padding: 8px 12px; margin: 8px 0 12px; background: rgba(128,128,128,0.08);"),
    tags$strong("\u26a0 Genetic correlations for some GWAS fall short of the LD Hub criteria"),
    tags$ul(style = "margin: 4px 0 0;", lapply(flagged, function(f) tags$li(f$text))),
    tags$p(style = "margin: 4px 0 0;",
      "LD Hub (Zheng et al. 2017) treats genetic correlations as unreliable when a GWAS has an SNP-h\u00b2 Z-score below 1.5 ",
      "or a mean \u03c7\u00b2 of 1.02 or less, and recommends a Z-score above 4."))
}

build_gencor_plot <- function(tab, sort_choice = "rg", facet_by = NULL,
                               font_size = 14, point_size = 5,
                               theme_fn = ggplot2::theme_bw, title = "") {
  if (is.null(tab) || nrow(tab) == 0) return(NULL)
  dt <- data.table::as.data.table(tab)[!is.na(rg) & !is.na(rg_se)]
  if (nrow(dt) == 0) return(NULL)
  dt[, ci_lo := rg - 1.96 * rg_se]
  dt[, ci_hi := rg + 1.96 * rg_se]
  dt[, tier := data.table::fifelse(
        !is.na(rg_p_fdr) & rg_p_fdr < 0.05, "FDR significant",
        data.table::fifelse(!is.na(rg_p) & rg_p < 0.05, "Nominal (p < 0.05)",
                                                        "Non-significant"))]
  tier_levels <- c("FDR significant", "Nominal (p < 0.05)", "Non-significant")
  dt[, tier := factor(tier, levels = tier_levels)]

  # y-axis order — first factor level renders at the BOTTOM.
  ord <- switch(sort_choice %||% "rg",
    alphabetical = order(as.character(dt$label), decreasing = TRUE),
    significance = order(-log10(pmax(dt$rg_p, 1e-300)), na.last = FALSE),
    order(dt$rg))
  dt[, label := factor(label, levels = as.character(label)[ord])]

  # Optional facet column: bucket NA / empty into "Unknown".
  use_facet <- !is.null(facet_by) && nzchar(facet_by) && facet_by %in% names(dt)
  if (use_facet) {
    vals <- as.character(dt[[facet_by]])
    vals[is.na(vals) | vals == ""] <- "Unknown"
    dt[[facet_by]] <- vals
  }

  tier_cols <- c("FDR significant"    = "#d62728",
                 "Nominal (p < 0.05)" = "#ff7f0e",
                 "Non-significant"    = "#7f7f7f")
  tier_shapes <- c("FDR significant"    = 15,
                   "Nominal (p < 0.05)" = 17,
                   "Non-significant"    = 16)

  # Ghost rows so the legend renders a glyph for every tier even when the
  # data doesn't cover all three levels.
  ghost <- data.table::data.table(
    rg    = rep(dt$rg[1],    length(tier_levels)),
    ci_lo = rep(dt$rg[1],    length(tier_levels)),
    ci_hi = rep(dt$rg[1],    length(tier_levels)),
    label = rep(dt$label[1], length(tier_levels)),
    tier  = factor(tier_levels, levels = tier_levels)
  )
  if (use_facet) ghost[[facet_by]] <- dt[[facet_by]][1]

  p <- ggplot2::ggplot(dt, ggplot2::aes(x = rg, y = label, colour = tier, shape = tier)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lo, xmax = ci_hi), height = 0) +
    ggplot2::geom_point(size = point_size) +
    # Ghost layer AFTER the data layers: the y scale takes its order from the
    # first layer with y values, so a leading ghost (one trait) put that trait
    # at the bottom regardless of the chosen sort.
    ggplot2::geom_point(data = ghost, size = point_size, alpha = 0) +
    ggplot2::scale_colour_manual(values = tier_cols, limits = tier_levels,
                                  drop = FALSE, name = NULL) +
    ggplot2::scale_shape_manual(values = tier_shapes, limits = tier_levels,
                                 drop = FALSE, name = NULL) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(override.aes = list(size = point_size + 1, alpha = 1)),
      shape  = ggplot2::guide_legend(override.aes = list(size = point_size + 1, alpha = 1))
    ) +
    ggplot2::labs(x = expression("Genetic correlation ("*r[g]*")"), y = NULL,
                  title = if (nzchar(title)) title else NULL) +
    theme_fn(base_size = font_size) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    )

  # facet_grid rows with space="free_y" so each band is sized by its trait
  # count, keeping row height constant. Strips render on the right (ggplot's
  # default for row facets).
  if (use_facet) {
    p <- p +
      ggplot2::facet_grid(rows = as.formula(paste0("`", facet_by, "` ~ .")),
                          scales = "free_y", space = "free_y") +
      ggplot2::theme(
        strip.background.y = ggplot2::element_rect(fill = "grey93", colour = NA),
        strip.text.y       = ggplot2::element_text(angle = 0, face = "bold")
      )
  }
  p
}

# Horizontal forest plot of per-annotation heritability enrichment: enrichment on
# the x-axis (dashed null at 1), annotation on y, 95% CI whiskers (est +/- 1.96*se).
# Rows ordered by enrichment (largest at top); coloured by whether the CI excludes 1.
# Shared by the SBayesRC enrichment view (and, later, SumHer). `est`/`se`/`label` are
# column names in `df`.
build_enrich_plot <- function(df, est = "Enrich", se = "SD", label = "Annotation",
                               xlab = "Per-SNP h² enrichment",
                               facet_var = NULL,
                               font_size = 13, theme_fn = ggplot2::theme_bw, title = "") {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  dt <- data.table::as.data.table(df)
  dt[, enr    := suppressWarnings(as.numeric(get(est)))]
  dt[, enr_se := suppressWarnings(as.numeric(get(se)))]
  dt[, annot  := as.character(get(label))]
  dt <- dt[is.finite(enr)]
  if (nrow(dt) == 0) return(NULL)
  dt[, ci_lo := enr - 1.96 * enr_se]
  dt[, ci_hi := enr + 1.96 * enr_se]
  dt[, sig := data.table::fifelse(
        !is.na(ci_lo) & !is.na(ci_hi) & (ci_lo > 1 | ci_hi < 1),
        "95% CI excludes 1", "Not significant")]
  dt[, sig := factor(sig, levels = c("95% CI excludes 1", "Not significant"))]
  # Order annotations by MEAN enrichment across GWAS so the shared y-axis is
  # consistent when faceting multiple traits (largest enrichment at top).
  ord <- dt[, .(m = mean(enr, na.rm = TRUE)), by = annot][order(m), annot]
  dt[, annot := factor(annot, levels = ord)]
  sig_cols <- c("95% CI excludes 1" = "#d62728", "Not significant" = "#7f7f7f")
  p <- ggplot2::ggplot(dt, ggplot2::aes(x = enr, y = annot, colour = sig)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lo, xmax = ci_hi), height = 0, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.4, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = sig_cols, drop = FALSE, name = NULL) +
    ggplot2::labs(x = xlab, y = NULL, title = if (nzchar(title)) title else NULL) +
    theme_fn(base_size = font_size) +
    ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  # One forest panel per GWAS when more than one trait is present.
  if (!is.null(facet_var) && facet_var %in% names(dt) &&
      length(unique(dt[[facet_var]])) > 1) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_var)),
                                 nrow = 1, scales = "free_x")
  }
  p
}

# BLD-LDAK annotation labels for SumHer's opaque LDAK category codes (A1..A65 +
# Base). Authoritative mapping from LDAK's own construction (ldak_bld/README +
# dougspeed.com/bldldak): A1..A64 are the 64 BLD-LDAK annotations — baseline-LD
# v2.1 annotations 1-58 and 69-74 in order (the 10 MAF bins excluded) — A65 is the
# LDAK per-SNP weighting, and Base is all SNPs. Codes not found here fall back to
# the raw code, so an unexpected tagging build degrades gracefully (never mislabels).
.sumher_bld_labels <- local({
  bld64 <- c(
    "Coding_UCSC","Coding_UCSC.extend.500","Conserved_LindbladToh","Conserved_LindbladToh.extend.500",
    "CTCF_Hoffman","CTCF_Hoffman.extend.500","DGF_ENCODE","DGF_ENCODE.extend.500",
    "DHS_peaks_Trynka","DHS_Trynka","DHS_Trynka.extend.500","Enhancer_Andersson","Enhancer_Andersson.extend.500",
    "Enhancer_Hoffman","Enhancer_Hoffman.extend.500","FetalDHS_Trynka","FetalDHS_Trynka.extend.500",
    "H3K27ac_Hnisz","H3K27ac_Hnisz.extend.500","H3K27ac_PGC2","H3K27ac_PGC2.extend.500",
    "H3K4me1_peaks_Trynka","H3K4me1_Trynka","H3K4me1_Trynka.extend.500","H3K4me3_peaks_Trynka",
    "H3K4me3_Trynka","H3K4me3_Trynka.extend.500","H3K9ac_peaks_Trynka","H3K9ac_Trynka","H3K9ac_Trynka.extend.500",
    "Intron_UCSC","Intron_UCSC.extend.500","PromoterFlanking_Hoffman","PromoterFlanking_Hoffman.extend.500",
    "Promoter_UCSC","Promoter_UCSC.extend.500","Repressed_Hoffman","Repressed_Hoffman.extend.500",
    "SuperEnhancer_Hnisz","SuperEnhancer_Hnisz.extend.500","TFBS_ENCODE","TFBS_ENCODE.extend.500",
    "Transcr_Hoffman","Transcr_Hoffman.extend.500","TSS_Hoffman","TSS_Hoffman.extend.500",
    "UTR_3_UCSC","UTR_3_UCSC.extend.500","UTR_5_UCSC","UTR_5_UCSC.extend.500",
    "WeakEnhancer_Hoffman","WeakEnhancer_Hoffman.extend.500","Super_Enhancer_Vahedi","Super_Enhancer_Vahedi.extend.500",
    "Typical_Enhancer_Vahedi","Typical_Enhancer_Vahedi.extend.500","GERP.NS","GERP.RSsup4",
    "MAF_Adj_Predicted_Allele_Age","MAF_Adj_LLD_AFR","Recomb_Rate_10kb","Nucleotide_Diversity_10kb",
    "Backgrd_Selection_Stat","CpG_Content_50kb")
  stats::setNames(c(bld64, "LDAK weighting", "Base (all SNPs)"),
                  c(paste0("A", seq_len(65)), "Base"))
})

# SNP-h² and rG tab
#
# A dedicated top-level tab that groups the LDSC SNP-based heritability
# estimates and bivariate LDSC (genetic correlation) results. The LDSC
# intercept lives on the GWAS QC tab (it is a QC-relevant metric).
#
# Two sub-tabs:
#   - "SNP-based heritability" — DT table with h², SE, Z-score, and p-value,
#      one row per GWAS. Same table for single- and multi-GWAS modes
#      (single = one row).
#   - "Genetic correlation (rG)" — single-GWAS forest plot or the cross-GWAS
#      gencor matrix (compare mode).

h2GencorUI <- function(id) {
  ns <- NS(id)
  tabPanel(
    title = "SNP-h² & rG",
    br(),
    p("SNP-based heritability (LDSC, SBayesRC and SumHer) and cross-trait genetic correlations (bivariate LDSC). The three heritability methods assume different models, so their estimates are not expected to agree."),
    tags$details(class = "gd-details",
      tags$summary("Heritability scale (observed / liability)"),
      tags$div(class = "gd-details-body",
        radioButtons(ns("h2_scale"), NULL, inline = TRUE,
                     choices = c("Observed scale" = "observed",
                                 "Also show liability scale (binary traits)" = "liability")),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'liability'", ns("h2_scale")),
          p(style = "color:#6c757d;",
            "Enter the population prevalence (K) and sample prevalence (P) of each binary trait. ",
            "P is the proportion of cases in the GWAS sample: use 0.5 if the GWAS N is the effective ",
            "sample size (Neff, common for meta-analyses), otherwise cases / (cases + controls). ",
            "Liability-scale estimates are added to the LDSC, SBayesRC and SumHer tables; GWAS ",
            "without both K and P are left on the observed scale. Genetic correlations and ",
            "enrichment ratios do not depend on the scale."),
          uiOutput(ns("liab_inputs"))
        )
      )
    ),
    hr(),
    tabsetPanel(
      id = ns("h2_gencor_tabs"),
      tabPanel(
        title = "LDSC",
        value = "ldsc",
        br(),
        tabsetPanel(
          id = ns("ldsc_tabs"),
          tabPanel(
            title = "SNP-based heritability",
            value = "h2",
            br(),
            div(style = "max-width: 900px;",
              DT::DTOutput(ns("h2_table"))
            ),
            br(),
            uiOutput(ns("h2_legend"))
          ),
          tabPanel(
            title = "Genetic correlation (rG)",
            value = "gencor",
            br(),
            uiOutput(ns("gencor_ui"))
          )
        )
      ),
      tabPanel(
        title = "SBayesRC",
        value = "sbayesrc_r",
        br(),
        div(style = "max-width: 900px;",
          DT::DTOutput(ns("sbayesrc_r_table"))
        ),
        br(),
        uiOutput(ns("sbayesrc_r_legend")),
        br(),
        tags$details(class = "gd-details",
          tags$summary("Functional-annotation h² enrichment"),
          tags$div(class = "gd-details-body",
            p(style = "color:#6c757d;",
              "Per-SNP heritability enrichment across LDSC baseline-LD (v2.2) functional ",
              "annotations, for the selected GWAS. Enrichment = the category's per-SNP h² ",
              "divided by the genome-wide per-SNP h² (1 = no enrichment); whiskers are 95% CIs ",
              "(enrichment ± 1.96·SD)."),
            plotOutput(ns("sbayesrc_r_enrich_plot"), height = "auto"),
            br(),
            div(style = "max-width: 760px;", DT::DTOutput(ns("sbayesrc_r_enrich_table")))
          )
        ),
        tags$div(style = "height: 1.5rem;")
      ),
      tabPanel(
        title = "SumHer",
        value = "sumher",
        br(),
        uiOutput(ns("sumher_warning")),
        div(style = "max-width: 900px;",
          DT::DTOutput(ns("sumher_table"))
        ),
        br(),
        uiOutput(ns("sumher_legend")),
        br(),
        tags$details(class = "gd-details",
          tags$summary("Functional-annotation h² enrichment"),
          tags$div(class = "gd-details-body",
            p(style = "color:#6c757d;",
              "Heritability enrichment across the BLD-LDAK functional annotations, for the selected GWAS. ",
              "Enrichment = the category's share of h² divided by its expected share (1 = no enrichment); ",
              "whiskers are 95% CIs (enrichment ± 1.96·SE). Treat with the same caution as the SNP-h² above ",
              "when reference coverage is low or the model did not converge."),
            plotOutput(ns("sumher_enrich_plot"), height = "auto"),
            br(),
            div(style = "max-width: 760px;", DT::DTOutput(ns("sumher_enrich_table")))
          )
        ),
        tags$div(style = "height: 1.5rem;")
      )
    )
  )
}

h2GencorServer <- function(id, gwas_data, selected_gwas, gwas_list, config_flags,
                            selected_gwas_multi = NULL,
                            comparison_mode = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Cross-GWAS gencor sub-module (registered unconditionally; self-guards
    # on selected_gwas_multi being length >= 1).
    if (!is.null(selected_gwas_multi)) {
      gencor_compare_server("gencor_compare",
                              gwas_data, selected_gwas_multi)
    }

    # -------------------------------------------------------------------
    # SNP heritability table
    # -------------------------------------------------------------------

    h2_gwas_vec <- reactive({
      req(gwas_data())
      if (!is.null(comparison_mode) && isTRUE(comparison_mode())) {
        selected_gwas_multi()
      } else {
        selected_gwas()
      }
    })

    h2_data <- reactive({
      req(gwas_data(), config_flags())
      build_heritability_long(gwas_data(), h2_gwas_vec())
    })

    # -------------------------------------------------------------------
    # Liability-scale conversion: per-GWAS population prevalence (K) and sample
    # prevalence (P), pre-filled from gwas_list `prevalence` / `sampling` when the
    # submission supplied them (otherwise blank: no conversion until both are set).
    # liab() is NULL on the observed scale, else data.frame(gwas, K, P, factor).
    # -------------------------------------------------------------------

    liab_id <- function(prefix, g) paste0(prefix, gsub("[^A-Za-z0-9_]", "_", g))

    gl_value <- function(g, col) {
      gl <- gwas_list()
      if (!is.data.frame(gl) || !all(c("name", col) %in% names(gl))) return(NA_real_)
      v <- suppressWarnings(as.numeric(gl[[col]][as.character(gl$name) == g]))
      if (length(v) == 0 || is.na(v[1]) || v[1] <= 0 || v[1] >= 1) NA_real_ else v[1]
    }

    output$liab_inputs <- renderUI({
      gvec <- h2_gwas_vec()
      req(length(gvec) > 0)
      rows <- lapply(gvec, function(g) {
        k_id <- liab_id("liabK_", g); p_id <- liab_id("liabP_", g)
        k0 <- isolate(input[[k_id]]) %||% gl_value(g, "prevalence")
        p0 <- isolate(input[[p_id]]) %||% gl_value(g, "sampling")
        cell <- "padding-right:32px; vertical-align:middle;"
        tags$tr(
          tags$td(style = cell, g),
          tags$td(style = cell, numericInput(ns(k_id), NULL, value = k0, min = 0, max = 1, step = 0.001, width = "130px")),
          tags$td(style = cell, numericInput(ns(p_id), NULL, value = p0, min = 0, max = 1, step = 0.01, width = "130px"))
        )
      })
      th <- function(x) tags$th(style = "padding-right:32px;", x)
      tags$table(class = "gd-liab-inputs",
        tags$thead(tags$tr(th("GWAS"), th("Population prevalence (K)"),
                           th("Sample prevalence (P)"))),
        tags$tbody(rows))
    })

    liab <- reactive({
      if (!identical(input$h2_scale, "liability")) return(NULL)
      gvec <- h2_gwas_vec()
      if (length(gvec) == 0) return(NULL)
      K <- vapply(gvec, function(g) as.numeric(input[[liab_id("liabK_", g)]] %||% NA_real_), numeric(1))
      P <- vapply(gvec, function(g) as.numeric(input[[liab_id("liabP_", g)]] %||% NA_real_), numeric(1))
      data.frame(gwas = gvec, K = K, P = P, factor = liability_factor(K, P),
                 stringsAsFactors = FALSE)
    })

    # Columns appended to each h² table on the liability scale. `est`/`se` are
    # observed-scale vectors aligned with `gwas`; `digits` matches the table.
    liab_cols <- function(gwas, est, se, digits = 3, label = "Liability SNP-h² (SE)") {
      l <- liab()
      if (is.null(l)) return(NULL)
      i <- match(gwas, l$gwas)
      f <- l$factor[i]
      fmt <- sprintf("%%.%df (%%.%df)", digits, digits)
      out <- data.frame(
        `K (pop. prev.)`    = ifelse(is.na(l$K[i]), "—", formatC(l$K[i], format = "g", digits = 3)),
        `P (sample prev.)`  = ifelse(is.na(f), "—", formatC(l$P[i], format = "g", digits = 3)),
        x = ifelse(is.na(f) | is.na(est), "—", sprintf(fmt, est * f, se * f)),
        check.names = FALSE, stringsAsFactors = FALSE)
      names(out)[3] <- label
      out
    }

    liab_legend <- function() {
      if (is.null(liab())) return(list())
      list(
        "Liability SNP-h²" = paste0(
          "SNP-h² transformed to the liability scale (Lee et al. 2011, AJHG 88:294-305) as ",
          "h²(obs) × K²(1−K)² / (P(1−P)·z²), where z is the standard normal density at the ",
          "liability threshold for prevalence K. The SE/SD is scaled by the same factor; Z and P ",
          "are unchanged. Only meaningful for binary traits; sensitive to the choice of K and P."),
        "K / P" = paste0(
          "Population prevalence and sample prevalence (proportion of cases) used for the ",
          "conversion. Use P = 0.5 when the GWAS N is the effective sample size."))
    }

    output$h2_table <- DT::renderDT({
      req(config_flags())
      cf <- config_flags()
      if (!isTRUE(cf$ldsc)) {
        return(NULL)
      }
      d <- h2_data()
      if (is.null(d) || nrow(d) == 0) return(NULL)
      # Wald Z and two-sided p from h² / SE. Both blow up when SE is 0
      # so guard explicitly.
      z <- ifelse(is.na(d$h2) | is.na(d$h2_se) | d$h2_se == 0,
                   NA_real_, d$h2 / d$h2_se)
      p <- ifelse(is.na(z), NA_real_, 2 * stats::pnorm(-abs(z)))
      out <- data.frame(
        GWAS            = d$gwas,
        `SNP-h² (SE)`   = ifelse(is.na(d$h2), "—",
                                   sprintf("%.3f (%.3f)", d$h2, d$h2_se)),
        `Z`             = ifelse(is.na(z), "—", sprintf("%.2f", z)),
        `P`             = ifelse(is.na(p), "—",
                                   formatC(p, format = "g", digits = 3)),
        check.names = FALSE, stringsAsFactors = FALSE
      )
      lc <- liab_cols(d$gwas, d$h2, d$h2_se)
      if (!is.null(lc)) out <- cbind(out, lc)
      DT::datatable(
        out, rownames = FALSE, escape = FALSE, selection = "none",
        options = list(dom = "t", paging = FALSE, ordering = FALSE)
      )
    })

    output$h2_legend <- renderUI({
      req(config_flags())
      cf <- config_flags()
      if (!isTRUE(cf$ldsc)) {
        return(div(
          style = "background-color: #e9ecef; border-radius: 8px; padding: 60px 20px; text-align: center; color: #6c757d;",
          tags$strong("LDSC not run"),
          br(),
          "Enable ldsc in the pipeline config to populate this view."
        ))
      }
      gd_legend(c(list(
        "SNP-h²"          = paste0(
          "SNP-based heritability — the proportion of trait variance ",
          "explained by common SNPs, estimated by LD-score regression on ",
          "the observed scale. Standard error in brackets."),
        "Z"               = paste0(
          "Wald Z-score for SNP-h² (h² divided by its standard error). ",
          "Large positive values are strong evidence that heritability > 0."),
        "P"               = paste0(
          "Two-sided p-value derived from Z, testing SNP-h² ≠ 0. Not a ",
          "test against any biologically meaningful null (h² is bounded ",
          "at 0), but useful as a quick signal-to-noise indicator."),
        "See also"        = paste0(
          "The LDSC intercept — a QC-relevant statistic — is shown on ",
          "the GWAS QC tab.")
      ), liab_legend()))
    })

    # -------------------------------------------------------------------
    # SBayesRC (R package): same model via the SBayesRC R package (faster
    # engine). Posterior mean + SD from <prefix>.par (no MCMC trace, so no
    # mode / HPD / density). Parsed into gwas_qc$sbayesrc_r_dat$val.
    # -------------------------------------------------------------------

    output$sbayesrc_r_table <- DT::renderDT({
      req(gwas_data(), config_flags())
      cf <- config_flags()
      if (!isTRUE(cf$sbayesrc_r)) return(NULL)
      gvec <- h2_gwas_vec()
      if (is.null(gvec) || length(gvec) == 0) return(NULL)
      rows <- lapply(gvec, function(g) {
        v <- tryCatch(gd_read(gwas_data(), g, "gwas_qc")$sbayesrc_r_dat$val,
                      error = function(e) NULL)
        if (is.null(v)) return(NULL)
        data.frame(
          GWAS                   = g,
          `SNP-h² (mean (SD))`   = if (is.null(v$h2_mean) || is.na(v$h2_mean)) "—" else sprintf("%.3f (%.3f)", v$h2_mean, v$h2_sd),
          `Non-zero SNPs`        = if (is.null(v$n_nonzero) || is.na(v$n_nonzero)) "—" else formatC(round(v$n_nonzero), format = "d", big.mark = ","),
          `Polygenicity (π)`     = if (is.null(v$pi_est) || is.na(v$pi_est)) "—" else formatC(v$pi_est, format = "g", digits = 3),
          h2_mean = if (is.null(v$h2_mean)) NA_real_ else as.numeric(v$h2_mean),
          h2_sd   = if (is.null(v$h2_sd))   NA_real_ else as.numeric(v$h2_sd),
          check.names = FALSE, stringsAsFactors = FALSE
        )
      })
      rows <- Filter(Negate(is.null), rows)
      if (length(rows) == 0) return(NULL)
      out <- do.call(rbind, rows)
      lc <- liab_cols(out$GWAS, out$h2_mean, out$h2_sd, label = "Liability SNP-h² (mean (SD))")
      out$h2_mean <- NULL; out$h2_sd <- NULL
      if (!is.null(lc)) out <- cbind(out, lc)
      DT::datatable(
        out, rownames = FALSE, escape = FALSE, selection = "none",
        options = list(dom = "t", paging = FALSE, ordering = FALSE)
      )
    })

    output$sbayesrc_r_legend <- renderUI({
      req(config_flags())
      cf <- config_flags()
      if (!isTRUE(cf$sbayesrc_r)) {
        return(div(
          style = "background-color: #e9ecef; border-radius: 8px; padding: 60px 20px; text-align: center; color: #6c757d;",
          tags$strong("SBayesRC not run"),
          br(),
          "Enable sbayesrc_r in the pipeline config to populate this view."
        ))
      }
      gd_legend(c(list(
        "SNP-h² (mean (SD))" = paste0(
          "SNP-based heritability from SBayesRC — a Bayesian, annotation-informed mixed model ",
          "over a genome-wide eigen-decomposed UKB HapMap3 LD reference. Reported as the ",
          "posterior mean with its SD (the SD is the standard error). Complements the LDSC ",
          "estimate; the two assume different models, so they need not agree."),
        "Non-zero SNPs"      = paste0(
          "Number of variants assigned a non-zero effect — a measure of polygenicity."),
        "Polygenicity (π)"   = paste0(
          "Proportion of modelled variants with a non-zero effect (non-zero SNPs / total ",
          "SNPs in the model)."),
        "Reference"          = paste0(
          "SBayesRC: Zheng et al. 2024, Nature Genetics ",
          "(github.com/zhilizheng/SBayesRC).")
      ), liab_legend()))
    })

    # SBayesRC (R package) functional-annotation h2 enrichment, over every GWAS in
    # the current selection (h2_gwas_vec), stamped with a GWAS column so the plot
    # facets one forest panel per trait and the table carries a GWAS column. The
    # Intercept row is dropped.
    sbayesrc_r_enrich <- reactive({
      req(gwas_data(), config_flags(), h2_gwas_vec())
      cf <- config_flags()
      if (!isTRUE(cf$sbayesrc_r)) return(NULL)
      parts <- lapply(h2_gwas_vec(), function(g) {
        e <- tryCatch(gd_read(gwas_data(), g, "gwas_qc")$sbayesrc_r_dat$enrich,
                      error = function(e) NULL)
        if (is.null(e) || nrow(e) == 0) return(NULL)
        e <- data.table::as.data.table(e)
        if (!all(c("Annotation", "Enrich", "SD") %in% names(e))) return(NULL)
        e <- e[tolower(as.character(Annotation)) != "intercept"]
        e[, GWAS := g]
        e
      })
      parts <- parts[!vapply(parts, is.null, logical(1))]
      if (length(parts) == 0) return(NULL)
      data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    })

    output$sbayesrc_r_enrich_table <- DT::renderDT({
      e <- sbayesrc_r_enrich()
      if (is.null(e) || nrow(e) == 0) return(NULL)
      multi <- length(unique(e$GWAS)) > 1
      tab <- if (multi) e[, .(GWAS, Annotation, Enrichment = Enrich, SD)]
             else        e[, .(Annotation, Enrichment = Enrich, SD)]
      ord_col <- if (multi) 2 else 1
      dt <- DT::datatable(
        tab, selection = "none", rownames = FALSE,
        options = list(pageLength = 15, order = list(list(ord_col, "desc")))
      )
      DT::formatRound(dt, c("Enrichment", "SD"), 3)
    })

    output$sbayesrc_r_enrich_plot <- renderPlot({
      e <- sbayesrc_r_enrich()
      if (is.null(e) || nrow(e) == 0) return(NULL)
      build_enrich_plot(e, est = "Enrich", se = "SD", label = "Annotation",
                        xlab = "Per-SNP h² enrichment (SBayesRC, baseline-LD v2.2)",
                        facet_var = "GWAS")
    }, height = function() {
      e <- sbayesrc_r_enrich()
      n_annot <- if (is.null(e)) 0 else length(unique(e$Annotation))
      max(300, 60 + 16 * n_annot)
    })

    # -------------------------------------------------------------------
    # LDAK SumHer: a third, independent SNP-h2 estimate (BLD-LDAK model) over a
    # pre-computed HapMap3 tagging file. A different heritability model from LDSC
    # / SBayesRC, so not expected to agree. Parsed into gwas_qc$sumher_dat$val.
    # -------------------------------------------------------------------

    sumher_rows <- reactive({
      req(gwas_data(), config_flags())
      cf <- config_flags()
      if (!isTRUE(cf$sumher)) return(NULL)
      gvec <- h2_gwas_vec()
      if (is.null(gvec) || length(gvec) == 0) return(NULL)
      vals <- lapply(gvec, function(g) {
        v <- tryCatch(gd_read(gwas_data(), g, "gwas_qc")$sumher_dat$val,
                      error = function(e) NULL)
        if (is.null(v)) return(NULL)
        v$GWAS <- g
        v
      })
      Filter(Negate(is.null), vals)
    })

    output$sumher_warning <- renderUI({
      vals <- sumher_rows()
      if (is.null(vals) || length(vals) == 0) return(NULL)
      flagged <- Filter(function(v) isTRUE(v$missing_warning) || isFALSE(v$converged), vals)
      if (length(flagged) == 0) return(NULL)
      msgs <- lapply(flagged, function(v) {
        notes <- character(0)
        if (isTRUE(v$missing_warning)) {
          pct <- if (is.null(v$prop_missing) || is.na(v$prop_missing)) "A large share" else sprintf("%.0f%%", 100 * v$prop_missing)
          notes <- c(notes, sprintf("%s of the reference SNPs used by SumHer are absent after GenoDisc QC (above the 20%% level LDAK's author advises for pre-computed taggings)", pct))
        }
        if (isFALSE(v$converged)) notes <- c(notes, "the LDAK optimiser did not converge")
        tags$li(HTML(sprintf("<strong>%s:</strong> %s; interpret with caution.",
                             htmltools::htmlEscape(v$GWAS), paste(notes, collapse = ", and "))))
      })
      div(class = "gd-warn",
          tags$strong("SumHer reliability warning"),
          tags$ul(msgs))
    })

    output$sumher_table <- DT::renderDT({
      vals <- sumher_rows()
      if (is.null(vals) || length(vals) == 0) return(NULL)
      rows <- lapply(vals, function(v) {
        data.frame(
          GWAS                = v$GWAS,
          `SNP-h² (SD)`       = if (is.null(v$h2) || is.na(v$h2)) "—" else sprintf("%.4f (%.4f)", v$h2, v$h2_sd),
          Model               = if (is.null(v$model)) "BLD-LDAK" else v$model,
          `Ref. SNPs matched` = if (is.null(v$n_matched) || is.na(v$n_matched) || is.null(v$n_tagging) || is.na(v$n_tagging) || v$n_tagging == 0) "—" else sprintf("%s / %s (%.0f%%)", formatC(round(v$n_matched), format = "d", big.mark = ","), formatC(round(v$n_tagging), format = "d", big.mark = ","), 100 * v$n_matched / v$n_tagging),
          check.names = FALSE, stringsAsFactors = FALSE
        )
      })
      out <- do.call(rbind, rows)
      num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
      lc <- liab_cols(out$GWAS, vapply(vals, function(v) num(v$h2), numeric(1)),
                      vapply(vals, function(v) num(v$h2_sd), numeric(1)),
                      digits = 4, label = "Liability SNP-h² (SD)")
      if (!is.null(lc)) out <- cbind(out, lc)
      DT::datatable(
        out, rownames = FALSE, escape = FALSE, selection = "none",
        options = list(dom = "t", paging = FALSE, ordering = FALSE)
      )
    })

    output$sumher_legend <- renderUI({
      req(config_flags())
      cf <- config_flags()
      if (!isTRUE(cf$sumher)) {
        return(div(
          style = "background-color: #e9ecef; border-radius: 8px; padding: 60px 20px; text-align: center; color: #6c757d;",
          tags$strong("SumHer not run"),
          br(),
          "Enable sumher in the pipeline config to populate this view."
        ))
      }
      tagList(
        p(style = "color: #6c757d; font-style: italic;",
          "SumHer, LDSC and SBayesRC assume different heritability models, so their estimates are not expected to agree."),
        gd_legend(c(list(
          "SNP-h² (SD)"       = paste0(
            "SNP-based heritability from LDAK SumHer using the BLD-LDAK heritability model over a ",
            "pre-computed HapMap3 tagging file, on the observed scale. Reported as the point estimate ",
            "with its SD (the SD is the standard error)."),
          "Model"             = "BLD-LDAK (Baseline-LD + LDAK), LDAK's recommended SNP-heritability model.",
          "Ref. SNPs matched" = paste0(
            "How many of the tagging file's reference SNPs are present in this GWAS after GenoDisc QC ",
            "(matched / total). SumHer can only use matched SNPs; low coverage makes the estimate less reliable."),
          "Reference"         = paste0(
            "SumHer: Speed & Balding 2019, Nature Genetics 51:277-284. BLD-LDAK model: Speed, Holmes & ",
            "Balding 2020, Nature Genetics 52:458-462. LDAK: dougspeed.com (GPLv3).")
        ), liab_legend()))
      )
    })

    # SumHer functional-annotation h2 enrichment (BLD-LDAK). Per-GWAS; read the
    # single selected GWAS. LDAK reports opaque category codes A1..A65 + Base, mapped
    # to BLD-LDAK annotation names via .sumher_bld_labels. The .enrich columns are
    # `Component Share SE Expected Enrichment SE Z` (duplicate SE header), so read the
    # enrichment estimate + its SE BY POSITION (5, 6). The Base row (=1 by def.) is dropped.
    sumher_enrich <- reactive({
      req(gwas_data(), config_flags(), h2_gwas_vec())
      cf <- config_flags()
      if (!isTRUE(cf$sumher)) return(NULL)
      parts <- lapply(h2_gwas_vec(), function(g) {
        e <- tryCatch(gd_read(gwas_data(), g, "gwas_qc")$sumher_dat$enrich,
                      error = function(e) NULL)
        if (is.null(e) || nrow(e) == 0 || ncol(e) < 6) return(NULL)
        e <- data.table::as.data.table(e)
        code <- sub("^Enrich_", "", as.character(e[[1]]))
        lab  <- unname(.sumher_bld_labels[code]); lab[is.na(lab)] <- code[is.na(lab)]
        out <- data.table::data.table(
          Annotation = lab,
          Enrichment = suppressWarnings(as.numeric(e[[5]])),
          SE         = suppressWarnings(as.numeric(e[[6]])),
          code       = code, GWAS = g)
        out[code != "Base"]
      })
      parts <- parts[!vapply(parts, is.null, logical(1))]
      if (length(parts) == 0) return(NULL)
      data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    })

    output$sumher_enrich_table <- DT::renderDT({
      e <- sumher_enrich()
      if (is.null(e) || nrow(e) == 0) return(NULL)
      multi <- length(unique(e$GWAS)) > 1
      tab <- if (multi) e[, .(GWAS, Annotation, Enrichment, SE)]
             else        e[, .(Annotation, Enrichment, SE)]
      ord_col <- if (multi) 2 else 1
      dt <- DT::datatable(tab, rownames = FALSE, selection = "none",
                          options = list(pageLength = 15, order = list(list(ord_col, "desc"))))
      DT::formatRound(dt, c("Enrichment", "SE"), 3)
    })

    output$sumher_enrich_plot <- renderPlot({
      e <- sumher_enrich()
      if (is.null(e) || nrow(e) == 0) return(NULL)
      build_enrich_plot(e, est = "Enrichment", se = "SE", label = "Annotation",
                        xlab = "h² enrichment (SumHer, BLD-LDAK)", facet_var = "GWAS")
    }, height = function() {
      e <- sumher_enrich()
      n_annot <- if (is.null(e)) 0 else length(unique(e$Annotation))
      max(300, 60 + 16 * n_annot)
    })

    # -------------------------------------------------------------------
    # Bivariate LDSC (genetic correlation)
    #
    # Single-GWAS: forest plot of rG between the selected GWAS and each
    # secondary trait tested. Compare mode: cross-GWAS rG matrix via the
    # gencor_compare_ui swap. Below reactives / renderers are lifted from
    # the previous location in mod_gwas_qc.R.
    # -------------------------------------------------------------------

    gencor_table <- reactive({
      req(gwas_data(), selected_gwas())
      d <- gd_read(gwas_data(), selected_gwas(), "gwas_qc")$ldsc_gencor_dat
      if (is.null(d) || is.null(d$table)) return(NULL)
      data.table::as.data.table(gencor_ensure_reliability(d$table, d$logs))
    })

    gencor_table_filtered <- reactive({
      tab <- gencor_table()
      if (is.null(tab)) return(NULL)
      picked <- input$gencor_traits
      if (!is.null(picked) && length(picked) > 0) {
        tab <- tab[as.character(tab$label) %in% picked, ]
      }
      if (isTRUE(as.logical(input$gencor_conf_only))) {
        tab <- tab[!is.na(tab$rg_p_fdr) & tab$rg_p_fdr < 0.05, ]
      }
      tab
    })

    gencor_table_filtered_plot <- gencor_table_filtered %>% debounce(400)

    plot_dim_gencor <- reactive({
      tab <- gencor_table_filtered_plot()
      if (is.null(tab) || nrow(tab) == 0) return(list(width_px = 700L, height_px = 220L))
      fs <- input$gencor_font_size %||% 14
      label_pt <- max(strwidth_pt(as.character(tab$label), ps = fs)) + 10
      label_px <- label_pt * 96 / 72
      chrome_px <- 60 + 480 + 40
      fb <- input$gencor_facet
      has_facet <- !is.null(fb) && nzchar(fb) && fb %in% names(tab)
      if (has_facet) {
        facet_vals <- as.character(tab[[fb]])
        facet_vals[is.na(facet_vals) | facet_vals == ""] <- "Unknown"
        strip_pt   <- max(strwidth_pt(facet_vals, ps = fs)) + 20
        chrome_px  <- chrome_px + strip_pt * 96 / 72
      }
      total_px <- round(label_px + chrome_px)
      width_px <- as.integer(min(max(total_px, 700L), 1800L))

      n <- sum(!is.na(tab$rg))
      # Fixed overhead for the top legend, x-axis labels and title (scales with
      # font size) plus one row per trait; previously the overhead was ignored,
      # which squashed plots with few traits.
      overhead_px <- 60 + 6 * fs
      row_px <- max(22, 1.7 * fs)
      height_px <- as.integer(max(220, overhead_px + row_px * n))
      if (has_facet) {
        n_facets  <- length(unique(tab[[fb]]))
        height_px <- height_px + as.integer(30 * max(n_facets - 1, 0))
      }
      list(width_px = width_px, height_px = height_px)
    })

    # Within-primary-list rG data. Aggregates every primary's
    # `ldsc_gencor_within_dat$table` from the bundle into a long-form matrix
    # so the heatmap can render an N×N grid keyed on primary labels.
    gencor_within_long <- reactive({
      req(gwas_data())
      pri <- if (!is.null(selected_gwas_multi)) selected_gwas_multi()
             else selected_gwas()
      build_gencor_within_long(gwas_data(), pri)
    })

    output$gencor_ui <- renderUI({
      req(gwas_data(), selected_gwas(), config_flags())

      in_compare <- !is.null(comparison_mode) && isTRUE(comparison_mode())
      if (in_compare) {
        # Two sub-tabs: within-primary-list matrix and against-reference
        # panel (the pre-existing gencor_compare view). Order chosen so the
        # user's own trait relationships are the default landing view.
        return(tagList(
          tabsetPanel(
            id = ns("gencor_sub_tabs"),
            tabPanel(
              title = "Within primary GWAS list",
              value = "within",
              br(),
              uiOutput(ns("gencor_within_ui"))
            ),
            tabPanel(
              title = "Against reference panel",
              value = "reference",
              br(),
              gencor_compare_ui(NS(ns("gencor_compare")))
            )
          )
        ))
      }

      cf  <- config_flags()
      tab <- gencor_table()

      if (!isTRUE(cf$ldsc_gencor) || is.null(tab) || nrow(tab) == 0) {
        # Distinguish "not requested" from "requested but skipped because the GWAS
        # is cross-ancestry": LDSC rg needs matched-ancestry LD scores for both
        # traits, and the reference-GWAS panel is European, so cross-ancestry rg is
        # not computed (gwas_qc$cross_ancestry_weights set by package_results).
        cross <- isTRUE(gd_read(gwas_data(), selected_gwas(), "gwas_qc")$cross_ancestry_weights)
        msg <- if (isTRUE(cf$ldsc_gencor) && cross) {
          tagList(
            tags$strong("Genetic correlation not available for this cross-ancestry GWAS"),
            br(),
            paste("This GWAS is non-European, while the reference-GWAS panel is",
                  "European. LDSC genetic correlation requires both traits to use",
                  "matched-ancestry LD scores, so cross-ancestry rg is not valid",
                  "and is omitted.")
          )
        } else {
          tagList(
            tags$strong("Bivariate LDSC not run"),
            br(),
            "Set gencor_gwas_list in the pipeline config to enable genetic-correlation analysis."
          )
        }
        return(div(
          style = "background-color: #e9ecef; border-radius: 8px; padding: 60px 20px; text-align: center; color: #6c757d;",
          icon("link", style = "font-size: 2em;"),
          br(), br(),
          msg
        ))
      }

      all_labels <- sort(unique(as.character(tab$label)))
      facet_choices <- c("None" = "",
                         stats::setNames(detect_gencor_facet_cols(tab),
                                         detect_gencor_facet_cols(tab)))

      tagList(
        tags$p(
          style = "font-size: 0.85em; color: var(--gd-text-mute);",
          "Note: rg estimated from externally-munged sumstats can be affected by ",
          "strand-ambiguous SNPs and by low SNP overlap (see N SNPs)."
        ),
        gencor_primary_banner(tab),
        tags$details(class = "gd-details",
          tags$summary("Filter data"),
          tags$div(class = "gd-details-body",
            tags$p(class = "gd-details-intro",
              "Restrict which secondary traits appear in the plot and how they ",
              "are ordered."),
            fluidRow(
              column(4,
                selectInput(ns("gencor_traits"), "Include these traits:",
                            choices = all_labels, selected = all_labels,
                            multiple = TRUE),
                selectInput(ns("gencor_facet"), "Facet by:",
                            choices = facet_choices, selected = "")
              ),
              column(4,
                selectInput(ns("gencor_sort"), "Sort traits by:",
                            choices = c("Genetic correlation (rg)" = "rg",
                                        "Significance" = "significance",
                                        "Alphabetical" = "alphabetical"),
                            selected = "rg")
              ),
              column(4,
                radioButtons(ns("gencor_conf_only"),
                             "Show FDR-significant traits only :",
                             choices = c("True" = T, "False" = F),
                             selected = F)
              )
            )
          )
        ),
        tags$details(class = "gd-details",
          tags$summary("Plot options"),
          tags$div(class = "gd-details-body",
            tags$p(class = "gd-details-intro",
              "Customise how the plot looks (title, theme, font size, point size) ",
              "and download it as a PNG, PDF, or SVG at the size and resolution you choose."),
            fluidRow(
              column(4,
                textInput(ns("gencor_title"), "Plot title (optional):", value = ""),
                selectInput(ns("gencor_theme"), "Theme:",
                            choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                        "Classic" = "classic", "Light" = "light"),
                            selected = "bw")
              ),
              column(4,
                sliderInput(ns("gencor_font_size"), "Font size (pt):",
                            min = 8, max = 20, value = 14, step = 1),
                sliderInput(ns("gencor_point_size"), "Point size:",
                            min = 1, max = 8, value = 5, step = 1)
              ),
              column(4,
                selectInput(ns("gencor_dl_format"), "Download format:",
                            choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                            selected = "png"),
                selectInput(ns("gencor_dl_units"), "Units:",
                            choices = .dl_units_choices, selected = "in"),
                numericInput(ns("gencor_dl_width"), "Width:",
                             value = 8, min = 0.1, max = 20000, step = 0.5),
                numericInput(ns("gencor_dl_height"), "Height:",
                             value = 9, min = 0.1, max = 20000, step = 0.5),
                conditionalPanel(
                  condition = sprintf("input['%s'] == 'png'", ns("gencor_dl_format")),
                  numericInput(ns("gencor_dl_dpi"), "Resolution (DPI, PNG only):",
                               value = 300, min = 72, max = 600, step = 25)
                ),
                downloadButton(ns("gencor_download"), "Download plot")
              )
            )
          )
        ),
        br(),
        uiOutput(ns("gencor_plot_ui")),
        gd_legend(list(
          "rg" = "Genetic correlation between this GWAS and each secondary trait, normally between -1 and 1.",
          "Values beyond -1 or 1" = paste0(
            "LDSC does not constrain its estimate, so rg (or its confidence interval) can fall outside -1 to 1. ",
            "This happens when the estimate is imprecise, typically because one trait has low SNP-heritability ",
            "or a small sample size (rg divides by the square root of both heritabilities). Read such values ",
            "as a strong correlation with substantial uncertainty, and check the SE."),
          "Whiskers" = "95% confidence interval (rg plus/minus 1.96 x SE).",
          "Dashed vertical line" = "rg = 0 (no genetic correlation).",
          "Colour and shape" = paste0(
            "FDR-significant (red square), nominally significant p < 0.05 (orange triangle), ",
            "or non-significant (grey circle).")
        ), heading = "How to read this plot"),
        br(),
        fluidRow(column(width = 8, dataTableOutput(ns("gencor_table")))),
        if ("h2_2" %in% names(tab)) tags$details(class = "gd-details", style = "margin-top: 20px;",
          ontoggle = "if (this.open) $(this).find('.shiny-bound-output').trigger('shown');",
          tags$summary("LD score regression results for each GWAS"),
          tags$div(class = "gd-details-body",
            tags$p(class = "gd-details-intro",
              "Univariate LDSC results for this GWAS and each reference GWAS, as estimated within the genetic-correlation ",
              "analysis (using the SNPs the two GWAS share, so values for a GWAS vary slightly between pairs; this ",
              "GWAS's row shows the median across pairs). The SNP-heritability Z-score (h\u00b2 / SE) and mean ",
              "\u03c7\u00b2 indicate how much heritable signal a GWAS carries; LD Hub (Zheng et al. 2017) treats genetic ",
              "correlations as unreliable when either is low (Z < 1.5 or mean \u03c7\u00b2 \u2264 1.02) and recommends ",
              "Z > 4. h\u00b2 is on the observed scale."),
            tags$style(".gd-ldsc-tbl th { text-transform: none !important; }"),
            fluidRow(column(width = 10, class = "gd-ldsc-tbl", DT::DTOutput(ns("gencor_ldsc_table"))))
          ))
      )
    })

    # Univariate LDSC results per GWAS (trait 2 = each reference; trait 1 = this
    # GWAS, median over pairs) from the rG logs; see utils_gencor_reliability.R.
    output$gencor_ldsc_table <- DT::renderDT({
      tab <- gencor_table()
      req(tab, "h2_2" %in% names(tab))
      med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
      gl <- gd_config(gwas_data())$gwas_list
      me <- selected_gwas()
      me_lab <- if (!is.null(gl) && "label" %in% names(gl) && any(gl$name == me)) gl$label[gl$name == me][1] else me
      out <- data.frame(
        GWAS = c(paste0(me_lab, " (this GWAS)"), as.character(tab$label)),
        h2   = c(med(tab$h2_1), tab$h2_2),
        SE   = c(med(tab$h2_se_1), tab$h2_se_2),
        Z    = c(med(tab$h2_z_1), tab$h2_z_2),
        chi2 = c(med(tab$mean_chi2_1), tab$mean_chi2_2),
        int  = c(med(tab$intercept_1), tab$intercept_2),
        stringsAsFactors = FALSE)
      out <- out[c(1, 1 + order(tolower(out$GWAS[-1]))), ]
      DT::datatable(out, rownames = FALSE, selection = "none",
        colnames = c("GWAS", "SNP-h\u00b2", "SE", "h\u00b2 Z", "Mean \u03c7\u00b2", "Intercept"),
        options = list(pageLength = 10, order = list())) %>%
        DT::formatRound(columns = c("h2", "SE", "int"), digits = 3) %>%
        DT::formatRound(columns = "Z", digits = 1) %>%
        DT::formatRound(columns = "chi2", digits = 3)
    })

    # Citation of each reference GWAS (bundles packaged before the refs were
    # recorded have none: the Publication column is then omitted).
    gencor_refs <- reactive({
      req(gwas_data(), selected_gwas())
      gd_read(gwas_data(), selected_gwas(), "gwas_qc")$ldsc_gencor_dat$refs
    })

    output$gencor_table <- renderDataTable({
      tab <- gencor_table_filtered()
      req(tab)
      show <- tab[, .(label, rg, rg_se, rg_p, rg_p_fdr, n_snps)]
      show[, reliability := gencor_reliability_cell(tab, banner = TRUE)]
      refs <- gencor_refs()
      has_refs <- !is.null(refs) && nrow(refs) > 0 && "name" %in% names(tab)
      if (has_refs) {
        show[, publication := gd_gencor_ref_link(refs[match(tab$name, refs$code)])]
      }
      na_callback <- JS(
        "function(row, data, displayNum, displayIndex, dataIndex) {",
        "  for (var i = 0; i < data.length; i++) {",
        "    if (data[i] === null) { $('td:eq(' + i + ')', row).html('NA'); }",
        "  }",
        "}"
      )
      datatable(
        show, rownames = FALSE, selection = "none",
        colnames = c("Secondary trait", "rg", "SE", "p", "FDR p", "N SNPs", "Reliability",
                     if (has_refs) "Publication"),
        escape = setdiff(seq_len(ncol(show)), c(7L, if (has_refs) 8L)),
        options  = list(
          pageLength   = 25,
          order        = list(list(1, 'asc')),
          rowCallback  = na_callback
        )
      ) %>%
        formatRound(columns = c("rg", "rg_se"), digits = 3) %>%
        formatSignif(columns = c("rg_p", "rg_p_fdr"), digits = 3)
    })

    output$gencor_plot_ui <- renderUI({
      plotOutput(ns("gencor_forest"), height = "auto",
                 width = paste0(plot_dim_gencor()$width_px, "px"))
    })

    output$gencor_forest <- renderPlot({
      build_gencor_plot(
        tab = gencor_table_filtered_plot(),
        sort_choice = input$gencor_sort %||% "rg",
        facet_by = input$gencor_facet %||% "",
        font_size = input$gencor_font_size %||% 14,
        point_size = input$gencor_point_size %||% 5,
        theme_fn = mol_theme_fn(input$gencor_theme),
        title = input$gencor_title %||% ""
      )
    }, res = 96, height = function() plot_dim_gencor()$height_px)

    observeEvent(plot_dim_gencor(), {
      dims <- plot_dim_gencor()
      u    <- input$gencor_dl_units %||% "in"
      dpi  <- input$gencor_dl_dpi   %||% 300
      w    <- .convert_dim(dims$width_px  / 96, "in", u, dpi = dpi)
      h    <- .convert_dim(dims$height_px / 96, "in", u, dpi = dpi)
      rd   <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "gencor_dl_width",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "gencor_dl_height", value = round(h, rd))
    })

    gencor_units_prev <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "gencor_dl_units",
                           width_id = "gencor_dl_width",
                           height_id = "gencor_dl_height",
                           prev_val = gencor_units_prev,
                           dpi_id   = "gencor_dl_dpi",
                           default_dpi = 300)

    output$gencor_download <- downloadHandler(
      filename = function() {
        sprintf("bivariate_ldsc_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$gencor_dl_format %||% "png")
      },
      content = function(file) {
        p <- build_gencor_plot(
          tab = gencor_table_filtered(),
          sort_choice = input$gencor_sort %||% "rg",
          font_size = input$gencor_font_size %||% 14,
          point_size = input$gencor_point_size %||% 5,
          theme_fn = mol_theme_fn(input$gencor_theme),
          title = input$gencor_title %||% ""
        )
        if (is.null(p)) {
          grDevices::png(file, width = 4, height = 1, units = "in", res = 96)
          grid::grid.text("No genetic-correlation results to plot.")
          grDevices::dev.off()
          return(invisible())
        }
        open_plot_device(file,
          fmt   = input$gencor_dl_format %||% "png",
          w     = input$gencor_dl_width  %||% 8,
          h     = input$gencor_dl_height %||% 9,
          units = input$gencor_dl_units  %||% "in",
          dpi   = input$gencor_dl_dpi    %||% 300)
        print(p)
        grDevices::dev.off()
      }
    )

    # -------------------------------------------------------------------
    # Within-primary-list rG heatmap (multi-GWAS only sub-tab)
    # -------------------------------------------------------------------

    output$gencor_within_ui <- renderUI({
      req(gwas_data(), config_flags())
      cf <- config_flags()

      # Feature must have been on when the pipeline packaged this bundle.
      # `gencor_within` mirrors `ldsc_gencor` in config_flags().
      if (!isTRUE(cf$gencor_within)) {
        return(div(
          style = "background-color: #e9ecef; border-radius: 8px; padding: 60px 20px; text-align: center; color: #6c757d;",
          icon("link", style = "font-size: 2em;"),
          br(), br(),
          tags$strong("Within-list bivariate LDSC not run"),
          br(),
          "Set gencor_within_gwas_list: T in the pipeline config to enable this view."
        ))
      }

      long <- gencor_within_long()
      if (is.null(long) || nrow(long) == 0) {
        return(div(
          style = "background-color: #e9ecef; border-radius: 8px; padding: 60px 20px; text-align: center; color: #6c757d;",
          tags$strong("No within-list rG results in this bundle."),
          br(),
          "Requires ≥2 EUR primary GWAS in the run."
        ))
      }

      # GWAS pool (all primaries appearing anywhere in the long form).
      # Baked into the multi-select at renderUI time so the choices are
      # available as soon as the tab is rendered — no updateSelectInput
      # race. Kept in first-appearance order so the picker matches the
      # heatmap axis ordering.
      gwas_pool  <- unique(long$gwas_row)
      label_pool <- vapply(gwas_pool,
                            function(g) unique(as.character(long$label_row[long$gwas_row == g]))[1L],
                            character(1L))
      choices    <- stats::setNames(gwas_pool, label_pool)

      tagList(
        tags$p(
          "Bivariate LDSC genetic correlation between every pair of primary ",
          "GWAS in this bundle. Diagonal is self-correlation (rG = 1); ",
          "off-diagonal cells marked with * are FDR-significant."
        ),
        tags$details(class = "gd-details",
          tags$summary("Filter data"),
          tags$div(class = "gd-details-body",
            tags$p(class = "gd-details-intro",
              "Restrict the heatmap to a subset of primary GWAS."),
            fluidRow(
              column(6,
                selectInput(ns("gencor_within_include"),
                            "Include these GWAS:",
                            choices = choices, selected = gwas_pool,
                            multiple = TRUE)
              )
            )
          )
        ),
        tags$details(class = "gd-details",
          tags$summary("Plot options"),
          tags$div(class = "gd-details-body",
            tags$p(class = "gd-details-intro",
              "Customise how the heatmap looks (title, theme, font sizes, ",
              "cell labels) and download it as a PNG, PDF, or SVG at the ",
              "size and resolution you choose."),
            fluidRow(
              column(4,
                textInput(ns("gencor_within_title"),
                          "Plot title (optional):", value = ""),
                selectInput(ns("gencor_within_theme"), "Theme:",
                            choices = c("Black & white" = "bw",
                                        "Minimal" = "minimal",
                                        "Classic" = "classic",
                                        "Light" = "light"),
                            selected = "bw"),
                radioButtons(ns("gencor_within_show_labels"),
                              "Show rG numbers on cells:",
                              choices = c("Yes" = "TRUE", "No" = "FALSE"),
                              selected = "TRUE", inline = TRUE),
                radioButtons(ns("gencor_within_flip_colours"),
                              "Colour scale:",
                              choices = c("Red = positive rG"  = "FALSE",
                                          "Blue = positive rG" = "TRUE"),
                              selected = "FALSE", inline = TRUE)
              ),
              column(4,
                sliderInput(ns("gencor_within_axis_font_size"),
                            "Axis / legend font size (pt):",
                            min = 8, max = 20, value = 14, step = 1),
                sliderInput(ns("gencor_within_cell_font_size"),
                            "Cell rG font size (pt):",
                            min = 6, max = 16, value = 9, step = 1)
              ),
              column(4,
                selectInput(ns("gencor_within_dl_format"), "Download format:",
                            choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                            selected = "png"),
                selectInput(ns("gencor_within_dl_units"), "Units:",
                            choices = .dl_units_choices, selected = "in"),
                numericInput(ns("gencor_within_dl_width"), "Width:",
                             value = 8, min = 0.1, max = 20000, step = 0.5),
                numericInput(ns("gencor_within_dl_height"), "Height:",
                             value = 8, min = 0.1, max = 20000, step = 0.5),
                conditionalPanel(
                  condition = sprintf("input['%s'] == 'png'", ns("gencor_within_dl_format")),
                  numericInput(ns("gencor_within_dl_dpi"),
                               "Resolution (DPI, PNG only):",
                               value = 300, min = 72, max = 600, step = 25)
                ),
                downloadButton(ns("gencor_within_download"), "Download plot")
              )
            )
          )
        ),
        br(),
        # Plot lives inside its own uiOutput so that plot-dim changes
        # (driven by font-size sliders and the GWAS filter) do NOT
        # invalidate the enclosing renderUI — which would rebuild every
        # widget above and reset the sliders to their static defaults.
        tags$div(style = "max-width: 1400px; overflow-x: auto;",
          uiOutput(ns("gencor_within_plot_slot"))
        ),
        br(),
        tags$div(style = "max-width: 900px;",
          h4("Underlying data"),
          DT::DTOutput(ns("gencor_within_table")),
          gd_legend(list(
            "GWAS 1 / GWAS 2" = "The two primary GWAS in this bundle whose bivariate LDSC genetic correlation is reported (one row per unordered pair, both directions kept since each primary's ldsc_gencor_within block reports rg against every other primary).",
            "rg"              = "Bivariate LDSC genetic correlation estimate. Bounded roughly in [-1, 1]; occasional out-of-bounds estimates reflect LDSC noise.",
            "SE"              = "Standard error of the rg estimate.",
            "p"               = "Bivariate LDSC p-value for rg differing from 0.",
            "FDR p"           = "Benjamini-Hochberg-adjusted p-value across all off-diagonal pairs in the bundle; < 0.05 is the usual significance threshold.",
            "N SNPs"          = "Number of SNPs LDSC used to estimate rg for this pair.",
            "Reliability"     = "LD Hub criteria (Zheng et al. 2017): Unreliable if either GWAS has an LDSC SNP-h\u00b2 Z-score below 1.5 or a mean \u03c7\u00b2 of 1.02 or less; Caution if a SNP-h\u00b2 Z-score is below 4."
          ), heading = "Column guide")
        )
      )
    })

    # Long-form data filtered to the user's included GWAS. Falls back to
    # the full set when nothing is selected so the plot never goes blank.
    gencor_within_long_filtered <- reactive({
      long <- gencor_within_long()
      req(long, nrow(long) > 0)
      keep <- input$gencor_within_include
      if (is.null(keep) || length(keep) == 0) return(long)
      long[gwas_row %in% keep & gwas_col %in% keep]
    })

    gencor_within_dim <- reactive({
      long <- gencor_within_long_filtered()
      if (is.null(long) || nrow(long) == 0) return(list(width_px = 400, height_px = 300))
      n <- length(unique(long$label_row))
      axis_fs <- input$gencor_within_axis_font_size %||% 14
      cell_fs <- input$gencor_within_cell_font_size %||% 9
      # Longest label in pt -> px (~1.33 px/pt); cell size floored at
      # 3.5× the larger of axis/cell font so "%.2f*" fits and axis
      # labels aren't crushed.
      lbl_pt   <- max(strwidth_pt(as.character(unique(long$label_row)), ps = axis_fs))
      lbl_px   <- lbl_pt * 96 / 72
      cell_px  <- max(40, round(max(axis_fs, cell_fs) * 3.5))
      legend_px <- 140
      list(
        width_px  = as.integer(min(1400, n * cell_px + lbl_px + legend_px)),
        height_px = as.integer(min(1400, n * cell_px + lbl_px + 40))
      )
    })

    output$gencor_within_plot_slot <- renderUI({
      legend_items <- list(
        "Rows / columns" = "Each row and each column is a primary GWAS in this bundle; a cell (row i, column j) is the bivariate LDSC genetic correlation between GWAS i and GWAS j.",
        "Colour"         = "Genetic correlation: red = positive rg (traits share direction of effect), blue = negative rg (opposing direction), near-white = ~zero. Colour is stretched around zero so weak-but-real signals still show direction.",
        "Cell number"    = "Point estimate of rg. Trailing '*' = FDR-significant off-diagonal pair (BH across the bundle, adjusted p < 0.05).",
        "Diagonal"       = "Self-correlation, fixed at rg = 1 by construction (drawn to keep the grid square)."
      )
      # Pairs flagged Caution / Unreliable, one line per unordered pair.
      long <- gencor_within_long_filtered()
      flag_ui <- NULL
      if (!is.null(long) && nrow(long) > 0) {
        f <- long[gencor_rel_key(long) != "OK" & gwas_row != gwas_col]
        if (nrow(f) > 0) {
          f[, pair := ifelse(gwas_row < gwas_col, paste(gwas_row, gwas_col), paste(gwas_col, gwas_row))]
          f <- f[!duplicated(pair)]
          flag_ui <- tags$div(style = "margin-top: 8px;",
            tags$strong("Reliability flags (LD Hub criteria)"),
            tags$ul(lapply(seq_len(nrow(f)), function(i) tags$li(sprintf("%s \u2013 %s: %s (%s)",
              f$label_row[i], f$label_col[i], f$reliability[i],
              gsub("this GWAS", f$label_row[i], gsub("other GWAS", f$label_col[i], f$reliability_note[i], fixed = TRUE), fixed = TRUE))))))
        }
      }
      tagList(
        plotOutput(session$ns("gencor_within_heatmap"),
                    height = paste0(gencor_within_dim()$height_px, "px"),
                    width  = paste0(gencor_within_dim()$width_px,  "px")),
        flag_ui,
        gd_legend(legend_items, heading = "How to read this plot")
      )
    })

    output$gencor_within_heatmap <- renderPlot({
      long <- gencor_within_long_filtered()
      req(long, nrow(long) > 0)
      build_gencor_within_heatmap(
        long,
        font_size      = input$gencor_within_axis_font_size %||% 14,
        cell_font_size = input$gencor_within_cell_font_size %||% 9,
        show_cell_text = isTRUE(as.logical(input$gencor_within_show_labels %||% "TRUE")),
        flip_colours   = isTRUE(as.logical(input$gencor_within_flip_colours %||% "FALSE")),
        title          = input$gencor_within_title %||% "",
        theme_fn       = mol_theme_fn(input$gencor_within_theme)
      )
    }, res = 96)

    # Keep the default download dims in sync with the on-screen plot so
    # the first download matches what the user is looking at. Once the
    # user edits Width/Height the observer re-syncs on the next on-screen
    # dim change (matches the mol_assoc download pattern).
    observeEvent(gencor_within_dim(), {
      dims <- gencor_within_dim()
      if (!(dims$width_px > 100)) return()
      u   <- input$gencor_within_dl_units %||% "in"
      dpi <- input$gencor_within_dl_dpi   %||% 300
      w   <- .convert_dim(dims$width_px  / 96, "in", u, dpi = dpi)
      h   <- .convert_dim(dims$height_px / 96, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "gencor_within_dl_width",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "gencor_within_dl_height", value = round(h, rd))
    })

    gencor_within_units_prev <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "gencor_within_dl_units",
                           width_id = "gencor_within_dl_width",
                           height_id = "gencor_within_dl_height",
                           prev_val = gencor_within_units_prev,
                           dpi_id   = "gencor_within_dl_dpi",
                           default_dpi = 300)

    output$gencor_within_download <- downloadHandler(
      filename = function() {
        sprintf("gencor_within_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$gencor_within_dl_format %||% "png")
      },
      content = function(file) {
        long <- gencor_within_long_filtered()
        if (is.null(long) || nrow(long) == 0) {
          grDevices::png(file, width = 4, height = 1, units = "in", res = 96)
          grid::grid.text("No data to plot.")
          grDevices::dev.off()
          return(invisible())
        }
        p <- build_gencor_within_heatmap(
          long,
          font_size      = input$gencor_within_axis_font_size %||% 14,
          cell_font_size = input$gencor_within_cell_font_size %||% 9,
          show_cell_text = isTRUE(as.logical(input$gencor_within_show_labels %||% "TRUE")),
          flip_colours   = isTRUE(as.logical(input$gencor_within_flip_colours %||% "FALSE")),
          title          = input$gencor_within_title %||% "",
          theme_fn       = mol_theme_fn(input$gencor_within_theme)
        )
        open_plot_device(file,
          fmt   = input$gencor_within_dl_format %||% "png",
          w     = input$gencor_within_dl_width  %||% 8,
          h     = input$gencor_within_dl_height %||% 8,
          units = input$gencor_within_dl_units  %||% "in",
          dpi   = input$gencor_within_dl_dpi    %||% 300)
        if (!is.null(p)) print(p)
        grDevices::dev.off()
      }
    )

    output$gencor_within_table <- DT::renderDT({
      long <- gencor_within_long_filtered()
      req(long, nrow(long) > 0)
      # Off-diagonal pairs only for the table; diagonal is trivially 1.
      off <- long[as.character(long$gwas_row) != as.character(long$gwas_col)]
      if (nrow(off) == 0) return(NULL)
      off <- data.table::copy(off)
      off[, reliability_note := mapply(function(n, a, b) gsub("this GWAS", a, gsub("other GWAS", b, n, fixed = TRUE), fixed = TRUE),
                                       reliability_note, label_row, label_col)]
      show <- data.frame(
        `GWAS 1`  = off$label_row,
        `GWAS 2`  = off$label_col,
        rg        = off$rg,
        SE        = off$rg_se,
        p         = off$rg_p,
        `FDR p`   = off$rg_p_fdr,
        `N SNPs`  = off$n_snps,
        Reliability = gencor_reliability_cell(off),
        check.names = FALSE, stringsAsFactors = FALSE
      )
      DT::datatable(
        show, rownames = FALSE, selection = "none", escape = setdiff(seq_len(ncol(show)), ncol(show)),
        options = list(pageLength = 25, order = list(list(3, "asc")))
      ) %>%
        DT::formatRound(columns = c("rg", "SE"), digits = 3) %>%
        DT::formatSignif(columns = c("p", "FDR p"), digits = 3)
    })

    # Show only the method tabs for analyses that ran: LDSC (h² and/or rG
    # sub-tabs), SBayesRC, SumHer. If the selected tab gets hidden, move to the
    # first visible one. input$h2_gencor_tabs is a dependency so this re-runs
    # once the tabsets are bound and the messages aren't dropped.
    observe({
      cf <- config_flags(); req(cf)
      input$h2_gencor_tabs
      show_h2     <- isTRUE(cf$ldsc)
      show_rg     <- isTRUE(cf$ldsc_gencor) || isTRUE(cf$gencor_within)
      show <- c(ldsc = show_h2 || show_rg, sbayesrc_r = isTRUE(cf$sbayesrc_r),
                sumher = isTRUE(cf$sumher))
      for (v in names(show))
        if (show[[v]]) showTab("h2_gencor_tabs", v) else hideTab("h2_gencor_tabs", v)
      if (show_h2) showTab("ldsc_tabs", "h2") else hideTab("ldsc_tabs", "h2")
      if (show_rg) showTab("ldsc_tabs", "gencor") else hideTab("ldsc_tabs", "gencor")
      cur <- isolate(input$h2_gencor_tabs)
      if (any(show) && (is.null(cur) || !isTRUE(show[[cur]])))
        updateTabsetPanel(session, "h2_gencor_tabs", selected = names(show)[show][1])
      cur_l <- isolate(input$ldsc_tabs)
      if (!show_h2 && show_rg && !identical(cur_l, "gencor"))
        updateTabsetPanel(session, "ldsc_tabs", selected = "gencor")
    })

    # Auto-jump between sub-tabs on compare-mode transition would confuse
    # users here — both sub-tabs work in both modes (h² shows 1 vs N rows;
    # rG swaps content in-place), so no showTab/hideTab / auto-focus is
    # needed.
  })
}


# "Author et al. (Year)" linked to the DOI (else PubMed, else URL) for rows of a
# reference-GWAS citation table (ldsc_gencor_dat$refs); "" where unknown.
gd_gencor_ref_link <- function(refs) {
  if (is.null(refs) || nrow(refs) == 0) return(character(0))
  v <- function(col) { x <- refs[[col]]; if (is.null(x)) x <- rep("", nrow(refs)); x[is.na(x)] <- ""; x }
  author <- v("first_author"); year <- v("year")
  au <- sub(" [A-Z]{1,3}$", "", author)
  au <- ifelse(nzchar(au) & au != author, paste(au, "et al."), au)
  txt <- trimws(paste(au, ifelse(nzchar(year), paste0("(", year, ")"), "")))
  url <- ifelse(nzchar(v("doi")), paste0("https://doi.org/", v("doi")),
         ifelse(nzchar(v("pmid")), paste0("https://pubmed.ncbi.nlm.nih.gov/", v("pmid"), "/"), v("url")))
  txt <- ifelse(nzchar(txt), txt, ifelse(nzchar(url), "link", ""))
  txt <- htmltools::htmlEscape(txt)
  ifelse(nzchar(url), sprintf('<a href="%s" target="_blank" rel="noopener">%s</a>', url, txt), txt)
}
