#' Build an <a> tag linking to the current ChEMBL search URL for a drug name,
#' opening in a new tab. Called at table-render time to overwrite whatever
#' ChEMBL link the bundle baked in — old bundles use the pre-2025 URL form
#' (`chembl/g/#search_results/all/query=...`) which no longer works, and
#' the baked links have no `target="_blank"` so they navigate away from
#' the Shiny app.
.chembl_search_link <- function(name) {
  # URL-encode the name so drugs with spaces or `%` work.
  encoded <- vapply(as.character(name), utils::URLencode, character(1L),
                     reserved = TRUE)
  paste0('<a href="https://www.ebi.ac.uk/chembl/search_results/', encoded,
         '" target="_blank" rel="noopener noreferrer">Link</a>')
}

#' Resolve the "Plot options" theme dropdown value to a ggplot theme function.
enr_theme_fn <- function(name) {
  switch(name %||% "bw",
    bw = ggplot2::theme_bw,
    minimal = ggplot2::theme_minimal,
    classic = ggplot2::theme_classic,
    light = ggplot2::theme_light,
    ggplot2::theme_bw
  )
}

#' Collapsed "Correlation between ..." section shown at the bottom of the Tissue
#' (kind = "tissue") and Developmental stage (kind = "brainspan") tabs. The
#' matrices are GWAS-independent and shipped with the viewer; NULL if absent.
#' The <details> fires Shiny's "shown" event on opening so the plot renders.
label_corr_ui <- function(ns, kind) {
  if (is.null(load_label_correlations())) return(NULL)
  bs <- kind == "brainspan"
  what <- if (bs) "developmental stages (or ages)" else "tissues"
  tags$details(class = "gd-details", style = "margin-top: 20px;",
    ontoggle = "if (this.open) $(this).find('.shiny-bound-output').trigger('shown');",
    tags$summary(if (bs) "Correlation between developmental stages" else "Correlation between tissues"),
    tags$div(class = "gd-details-body",
      tags$p(class = "gd-details-intro", paste0(
        "Pearson correlation across genes between the expression profiles of the ", what,
        ". The default shows each profile after removing the average expression across all ",
        if (bs) "labels" else "tissues",
        ", which is the component MAGMA tests. Strongly correlated ", what,
        " carry largely the same signal, so the conditional analysis usually retains only one of them; ",
        "negatively correlated ones carry distinct signals. These correlations depend only on the reference expression data, not on your GWAS.")),
      fluidRow(
        if (bs) column(3, radioButtons(ns("corr_bs_type"), "Show:",
                                       c("Stages" = "stage", "Ages" = "age"), inline = TRUE)),
        column(6, radioButtons(ns(paste0("corr_", kind, "_scale")), "Correlation of:",
                               c("Expression after removing the average (what MAGMA tests)" = "resid",
                                 "Expression" = "raw")))
      ),
      tags$div(style = if (bs) "max-width: 800px;" else "max-width: 1000px;",
        plotOutput(ns(paste0("corr_", kind, "_plot")), height = "auto"))
    ))
}

#' Heatmap of one correlation matrix (labels in the matrix's own order).
build_label_corr_plot <- function(m, fs = 11) {
  lv <- colnames(m)
  df <- data.frame(a = factor(rep(lv, each = length(lv)), levels = lv),
                   b = factor(rep(lv, length(lv)), levels = rev(lv)), r = as.vector(m))
  p <- ggplot(df, aes(a, b, fill = r)) + geom_tile() +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                         limits = c(-1, 1), name = "r") +
    labs(x = NULL, y = NULL) + coord_fixed() +
    theme_minimal(base_size = fs) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())
  if (length(lv) <= 11) p <- p + geom_text(aes(label = sprintf("%.2f", r)), size = fs * 0.25)
  p
}

#' Custom legend-key glyph for the tissue lollipop plots (single- and
#' multi-GWAS). Draws a plain filled circle for the first two levels of the
#' fill scale ("Not FDR-significant", "FDR-significant"), and a composite
#' outer-teal / inner-white dot for the "FDR-significant + independent"
#' level (tissues retained after MAGMA's conditional analysis).
#'
#' The independent key is identified via a sentinel alpha value smuggled
#' through `override.aes = list(alpha = c(1, 1, 0.99))`. `alpha` only
#' affects legend keys (not plot data), so the difference is invisible
#' outside the guide. Referenced from both `build_tissue_plot()` and
#' `.tissue_compare_facet_ggplot()` so the two views share the exact same
#' legend rendering.
.draw_key_tissue_dot <- function(data, params, size) {
  outer <- grid::pointsGrob(
    0.5, 0.5, pch = 21,
    gp = grid::gpar(col = data$colour %||% "black",
                    fill = data$fill %||% "grey50",
                    lwd = 0.6)
  )
  is_independent <- !is.null(data$alpha) && !is.na(data$alpha) &&
                    data$alpha < 1 - 1e-4
  if (is_independent) {
    inner <- grid::pointsGrob(
      0.5, 0.5, pch = 21,
      gp = grid::gpar(col = "black", fill = "white", lwd = 0.6),
      size = grid::unit(0.4, "char")
    )
    return(grid::grobTree(outer, inner))
  }
  outer
}

#' Build the tissue-enrichment lollipop plot as a ggplot object.
#'
#' Shared by the on-screen `renderPlot` and the download handler so saved
#' files match what's on screen. Returns `NULL` if there's no data.
#'
#' @param d Filtered tissue data (Tissue, negLog10P, FDR_Sig, Retained).
#' @param font_size Base font size in pt.
#' @param point_size Point size for the dots.
#' @param theme_fn A ggplot theme function (e.g. `ggplot2::theme_bw`).
#' @param title Optional plot title; empty string draws no title.
build_tissue_plot <- function(d, sort_choice = "significance",
                               font_size = 14, point_size = 5,
                               theme_fn = ggplot2::theme_bw, title = "") {
  if (is.null(d) || nrow(d) == 0) return(NULL)

  # For y-axis, first factor level renders at the BOTTOM of the plot.
  # Significance: least-significant at bottom, most at top.
  # Alphabetical: A at top, Z at bottom → reverse-alphabetical factor order.
  if (identical(sort_choice, "alphabetical")) {
    d <- d[order(as.character(d$Tissue), decreasing = TRUE), ]
  } else if (identical(sort_choice, "developmental") && "Order" %in% names(d)) {
    # Developmental order (BrainSpan): earliest at the top.
    d <- d[order(d$Order, decreasing = TRUE), ]
  } else {
    d <- d[order(d$negLog10P), ]
  }
  d$Label <- factor(d$Tissue, levels = d$Tissue)

  # 3-level status factor drives the fill legend. Retention (independence
  # after conditioning) is only ever computed among FDR-sig tissues
  # (magma_tissue_conditional.R), so the "independent-only" combination
  # doesn't exist as a category.
  d$Status <- factor(
    ifelse(d$FDR_Sig & d$Retained, "FDR-significant + independent",
      ifelse(d$FDR_Sig, "FDR-significant", "Not FDR-significant")),
    levels = c("Not FDR-significant", "FDR-significant", "FDR-significant + independent")
  )
  # Drop unused levels so the legend only lists categories actually
  # present in the data — without this, bundles with no FDR-sig
  # tissues still show ghost legend entries for the two teal levels.
  d$Status <- droplevels(d$Status)

  # Alpha overrides indexed by level so they still line up after
  # droplevels reshuffles which entries the guide draws. Sentinel
  # `alpha < 1` on the composite key tells .draw_key_tissue_dot to
  # render outer teal + inner white; alpha doesn't affect plot data.
  alpha_by_level <- c(
    "Not FDR-significant"           = 1,
    "FDR-significant"               = 1,
    "FDR-significant + independent" = 0.99
  )
  alpha_override <- unname(alpha_by_level[levels(d$Status)])

  gg <- ggplot2::ggplot(d, ggplot2::aes(x = negLog10P, y = Label)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = negLog10P, yend = Label),
                          colour = "grey78", linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(fill = Status),
                        shape = 21, size = point_size, colour = "black", stroke = 0.4,
                        key_glyph = .draw_key_tissue_dot) +
    ggplot2::scale_fill_manual(
      values = c(
        "Not FDR-significant"           = "white",
        "FDR-significant"               = "#0f766e",
        "FDR-significant + independent" = "#0f766e"
      ),
      name = NULL,
      guide = ggplot2::guide_legend(override.aes = list(alpha = alpha_override)))

  # Retained-in-conditional overlay in the plot area — the inner white dot
  # that sits on top of the FDR-sig teal fill. `show.legend = FALSE` because
  # the composite key comes from the main fill scale via key_glyph.
  ret <- d[d$FDR_Sig & d$Retained, , drop = FALSE]
  if (nrow(ret) > 0) {
    gg <- gg + ggplot2::geom_point(data = ret, shape = 21, fill = "white",
                                   colour = "black", stroke = 0.6,
                                   size = point_size * 0.45,
                                   show.legend = FALSE)
  }

  gg +
    ggplot2::labs(x = expression(-log[10](italic(P))), y = NULL,
                  title = if (nzchar(title)) title else NULL) +
    theme_fn(base_size = font_size) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    )
}

#' Build the drug-enrichment summary heatmap as a gtable
#'
#' Shared by the on-screen `renderPlot` and the download handler so downloaded
#' files match what's on screen. Returns `NULL` if there's no data.
build_tx_drug_gtable <- function(all_gs, sort_choice = "Alphabetical",
                                  font_size = 14, point_size = 5,
                                  theme_fn = ggplot2::theme_bw, title = "",
                                  panel_h_pt = NULL, left_pad_pt = 0) {
  if (is.null(all_gs) || nrow(all_gs) == 0) return(NULL)
  all_gs$`ATC Code` <- NULL

  # Insert missing Panel × Method combinations so the heatmap grid is complete.
  all_gs_all <- NULL
  for (i in unique(all_gs$Panel)) {
    for (j in unique(all_gs$Method[all_gs$Panel == i])) {
      all_gs_panel <- all_gs[all_gs$Panel == i & all_gs$Method == j, ]
      all_gs_other <- all_gs[!(all_gs$Panel %in% all_gs_panel$Panel) & !(all_gs$Method %in% all_gs_panel$Method), ]
      all_gs_other <- all_gs_other[!(all_gs_other$Name %in% all_gs_panel$Name), ]
      all_gs_other <- unique(all_gs_other$Name)

      if (length(all_gs_other) > 0) {
        all_gs_panel_missing <- data.frame(Name = all_gs_other)
        all_gs_panel_missing$Panel  <- i
        all_gs_panel_missing$Name   <- all_gs_other
        all_gs_panel_missing$Z      <- NA
        all_gs_panel_missing$P      <- NA
        all_gs_panel_missing$P.FDR  <- NA
        all_gs_panel_missing$Method <- j
        all_gs_panel_missing <- all_gs_panel_missing[, names(all_gs_panel)]
        all_gs_all <- rbind(all_gs_all, all_gs_panel_missing)
      }
      all_gs_all <- rbind(all_gs_all, all_gs_panel)
    }
  }
  all_gs_all <- all_gs_all[all_gs_all$Name != 'Placeholder', ]
  # Filters may leave only Placeholder rows (e.g. no FDR-significant drugs in
  # the selected methods). Bail before ggplot's facet_wrap errors on an empty
  # factor; the "no drugs" UI message explains the situation to the user.
  if (nrow(all_gs_all) == 0) return(NULL)

  methods <- c('MAGMA','GCSC','TWAS-GSEA','TWAS-GSEA (non-dir)')
  methods <- methods[methods %in% all_gs_all$Method]
  all_gs_all$Method <- factor(all_gs_all$Method, levels = methods)

  # Sort levels by user choice
  if (sort_choice == 'Alphabetical') {
    all_gs_all$Name <- factor(all_gs_all$Name, levels = unique(all_gs_all$Name[rev(order(all_gs_all$Name))]))
  } else if (sort_choice == 'All - Z') {
    all_gs_all$Name <- factor(all_gs_all$Name, levels = rev(unique(rev(all_gs_all$Name[order(all_gs_all$Z, na.last = FALSE)]))))
  } else if (sort_choice == 'TWAS-GSEA - Z') {
    all_gs_all$Name <- factor(all_gs_all$Name, levels = rev(unique(rev(all_gs_all$Name[all_gs_all$Method == 'TWAS-GSEA'][order(all_gs_all$Z[all_gs_all$Method == 'TWAS-GSEA'], na.last = FALSE)]))))
  } else if (sort_choice == 'TWAS-GSEA (non-dir) - Z') {
    all_gs_all$Name <- factor(all_gs_all$Name, levels = rev(unique(rev(all_gs_all$Name[all_gs_all$Method == 'TWAS-GSEA (non-dir)'][order(all_gs_all$Z[all_gs_all$Method == 'TWAS-GSEA (non-dir)'], na.last = FALSE)]))))
  } else if (sort_choice == 'MAGMA - Z') {
    all_gs_all$Name <- factor(all_gs_all$Name, levels = unique(all_gs_all$Name[all_gs_all$Method == 'MAGMA'][order(all_gs_all$Z[all_gs_all$Method == 'MAGMA'], na.last = FALSE)]))
  } else if (sort_choice == 'GCSC - Z') {
    all_gs_all$Name <- factor(all_gs_all$Name, levels = unique(all_gs_all$Name[all_gs_all$Method == 'GCSC'][order(all_gs_all$Z[all_gs_all$Method == 'GCSC'], na.last = FALSE)]))
  }

  # Per-facet width scaling (min-2 floor, proportional to panel count).
  group_siz <- do.call(rbind, lapply(methods, function(m)
    data.frame(Group = m, Size = length(unique(all_gs_all$Panel[all_gs_all$Method == m])))))
  group_siz$Size[group_siz$Size < 2] <- 2
  group_siz$Prop <- group_siz$Size / sum(group_siz$Size)
  group_siz$Width <- 4 * group_siz$Prop

  all_gs_all <- data.table::data.table(all_gs_all)
  # Drop rows for (drug, panel, method) combinations that weren't tested
  # by that method — Z is NA there. Previously kept them and relied on
  # na.value in the scale to drop them, which left a faintly visible
  # grey shape 21 outline in some ggplot versions.
  dir_data <- all_gs_all[Method == 'TWAS-GSEA' & !is.na(Z)]
  pos_data <- all_gs_all[Method != 'TWAS-GSEA' & !is.na(Z)]
  # Match_Z inverts Reversal_Z so positive = matches the trait signature.
  # The colour palette is red→white→blue mapped low→high, so blue now
  # falls on positive Match_Z (matches) and red on negative (opposes) —
  # consistent with the multi-GWAS view.
  if (nrow(dir_data) > 0) dir_data[, Match_Z := -Z]
  dir_max <- if (nrow(dir_data) > 0) suppressWarnings(max(abs(dir_data$Match_Z), na.rm = TRUE)) else NA
  pos_max <- if (nrow(pos_data) > 0) suppressWarnings(max(pos_data$Z,      na.rm = TRUE)) else NA
  if (!is.finite(dir_max)) dir_max <- NA
  if (!is.finite(pos_max)) pos_max <- NA

  heatmap <- ggplot2::ggplot(data = all_gs_all, ggplot2::aes(x = Panel, y = Name)) +
    # geom_blank on the FULL data (including NA-Z rows) trains each
    # facet's x-scale so panels with only untested cells still show up
    # on the x-axis and the grid renders behind them. Actual points are
    # only drawn from the !is.na(Z) subsets below.
    ggplot2::geom_blank() +
    theme_fn()
  if (nrow(dir_data) > 0 && is.finite(dir_max)) {
    heatmap <- heatmap +
      ggplot2::geom_point(data = dir_data, ggplot2::aes(fill = Match_Z), shape = 21, stroke = 0, size = point_size) +
      ggplot2::scale_fill_gradientn(colours = c("#FF0000","#FF6666","#FFFFFF","#0099FF","#0066FF"),
                                    na.value = "transparent", name = "TWAS-GSEA\nMatch Z-score",
                                    limits = c(-dir_max, dir_max))
  }
  if (nrow(pos_data) > 0 && is.finite(pos_max)) {
    heatmap <- heatmap +
      ggplot2::geom_point(data = pos_data, ggplot2::aes(colour = Z), shape = 16, size = point_size) +
      ggplot2::scale_colour_gradientn(colours = c("#FFFFFF","#00CC66"),
                                      na.value = "transparent", name = "Enrichment\nZ-score",
                                      limits = c(0, pos_max))
  }
  # Nominal / FDR ring overlays are drawn only for cells that have a
  # tested value (P / P.FDR non-NA and small enough).
  heatmap <- heatmap +
    ggplot2::geom_point(data = all_gs_all[!is.na(P)     & P     < 0.05, ], ggplot2::aes(x = Panel, y = Name), colour = 'black', fill = NA, size = point_size + 1) +
    ggplot2::geom_point(data = all_gs_all[!is.na(P.FDR) & P.FDR < 0.05, ], ggplot2::aes(x = Panel, y = Name), colour = 'black', fill = NA, size = point_size + 2, shape = 15)
  if (nrow(dir_data) > 0) {
    heatmap <- heatmap + ggplot2::geom_point(data = dir_data, ggplot2::aes(fill = Match_Z), shape = 21, stroke = 0, size = point_size)
  }
  if (nrow(pos_data) > 0) {
    heatmap <- heatmap + ggplot2::geom_point(data = pos_data, ggplot2::aes(colour = Z), shape = 16, size = point_size)
  }
  heatmap <- heatmap +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   plot.title = ggplot2::element_text(hjust = 0.5)) +
    ggplot2::labs(x = '', y = '', title = if (nzchar(title)) title else NULL) +
    ggplot2::facet_wrap(~ Method, nrow = 1, scales = "free_x") +
    ggplot2::theme(text = ggplot2::element_text(size = font_size),
                   plot.margin = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                                 l = left_pad_pt, unit = "pt"))

  gt <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(heatmap))
  for (i in seq_len(nrow(group_siz))) {
    panel_l <- gt$layout$l[grep(paste0('panel-', i, '-1'), gt$layout$name)]
    gt$widths[panel_l] <- group_siz$Width[i] * gt$widths[panel_l]
  }
  reserve_legend_space(gt, panel_h_pt)
}

#' Build the ATC-class enrichment summary heatmap as a gtable
build_tx_atc_gtable <- function(all_gs_atc, sort_choice = "Alphabetical",
                                 font_size = 14, point_size = 5,
                                 theme_fn = ggplot2::theme_bw, title = "",
                                 panel_h_pt = NULL, left_pad_pt = 0) {
  if (is.null(all_gs_atc) || nrow(all_gs_atc) == 0) return(NULL)

  all_gs_atc_all <- NULL
  for (i in unique(all_gs_atc$Panel)) {
    for (j in unique(all_gs_atc$Method[all_gs_atc$Panel == i])) {
      all_gs_atc_panel <- all_gs_atc[all_gs_atc$Panel == i & all_gs_atc$Method == j, ]
      all_gs_atc_other <- all_gs_atc[!(all_gs_atc$Panel %in% all_gs_atc_panel$Panel) & !(all_gs_atc$Method %in% all_gs_atc_panel$Method), ]
      all_gs_atc_other <- all_gs_atc_other[!(all_gs_atc_other$Name %in% all_gs_atc_panel$Name), ]
      all_gs_atc_other <- unique(all_gs_atc_other$Name)

      if (length(all_gs_atc_other) > 0) {
        all_gs_atc_panel_missing <- data.frame(Name = all_gs_atc_other)
        all_gs_atc_panel_missing$Panel   <- i
        all_gs_atc_panel_missing$Name    <- all_gs_atc_other
        all_gs_atc_panel_missing$Z       <- NA
        all_gs_atc_panel_missing$FDR_Sig <- NA
        all_gs_atc_panel_missing$Nom_Sig <- NA
        all_gs_atc_panel_missing$Method  <- j
        all_gs_atc_panel_missing <- all_gs_atc_panel_missing[, names(all_gs_atc_panel)]
        all_gs_atc_all <- rbind(all_gs_atc_all, all_gs_atc_panel_missing)
      }
      all_gs_atc_all <- rbind(all_gs_atc_all, all_gs_atc_panel)
    }
  }
  all_gs_atc_all <- all_gs_atc_all[all_gs_atc_all$Name != 'Placeholder', ]
  # See build_tx_drug_gtable: bail before facet_wrap errors on an empty factor.
  if (nrow(all_gs_atc_all) == 0) return(NULL)

  # Methods are whatever the current ATC source produced (e.g. "TWAS-GSEA (GLS)",
  # "MAGMA (GLS)" for the GLS view; the Wilcoxon variants for the legacy view).
  # Facet order: MAGMA first, then GCSC, then TWAS-GSEA.
  methods <- unique(all_gs_atc_all$Method)
  rank_m <- function(m) ifelse(grepl("^MAGMA", m), 1L,
                        ifelse(grepl("^GCSC", m), 2L,
                        ifelse(grepl("TWAS-GSEA", m), 3L, 4L)))
  methods <- methods[order(rank_m(methods), methods)]
  all_gs_atc_all$Method <- factor(all_gs_atc_all$Method, levels = methods)
  # A method is directional (red/blue palette) if it is a TWAS-GSEA test other than
  # the non-directional Wilcoxon; everything else (MAGMA, GCSC) is positive-only.
  is_dir <- function(m) grepl("TWAS-GSEA", m) & !grepl("non-dir", m)

  # Shorten long ATC descriptions
  for (i in unique(all_gs_atc_all$Name)) {
    if (nchar(i) > 30) {
      i_new <- paste0(substr(i, 1, 27), '...')
      i_new <- gsub(' \\.\\.\\.', '...', i_new)
      all_gs_atc_all$Name[all_gs_atc_all$Name == i] <- i_new
    }
  }

  if (sort_choice == 'Alphabetical') {
    all_gs_atc_all$Name <- factor(all_gs_atc_all$Name, levels = unique(all_gs_atc_all$Name[rev(order(all_gs_atc_all$Name))]))
  } else if (sort_choice == 'All - Z') {
    all_gs_atc_all$Name <- factor(all_gs_atc_all$Name, levels = rev(unique(rev(all_gs_atc_all$Name[order(all_gs_atc_all$Z, na.last = FALSE)]))))
  } else if (grepl(' - Z$', sort_choice)) {
    # Sort by Z within one method, e.g. "TWAS-GSEA (GLS) - Z" / "MAGMA (GLS) - Z".
    m <- sub(' - Z$', '', sort_choice)
    sel <- all_gs_atc_all$Method == m
    if (any(sel))
      all_gs_atc_all$Name <- factor(all_gs_atc_all$Name,
        levels = rev(unique(rev(all_gs_atc_all$Name[sel][order(all_gs_atc_all$Z[sel], na.last = FALSE)]))))
  }

  group_siz <- do.call(rbind, lapply(methods, function(m)
    data.frame(Group = m, Size = length(unique(all_gs_atc_all$Panel[all_gs_atc_all$Method == m])))))
  group_siz$Size[group_siz$Size < 2] <- 2
  group_siz$Prop <- group_siz$Size / sum(group_siz$Size)
  group_siz$Width <- 4 * group_siz$Prop

  all_gs_atc_all <- data.table::data.table(all_gs_atc_all)
  # Drop untested (ATC, panel, method) rows so no point is drawn for
  # them — previously na.value = NA left a faint grey outline for
  # shape 21 in some ggplot versions.
  dir_data_atc <- all_gs_atc_all[is_dir(as.character(Method)) & !is.na(Z)]
  pos_data_atc <- all_gs_atc_all[!is_dir(as.character(Method)) & !is.na(Z)]
  # Match_Z = -Reversal_Z so positive value = matches trait signature; the
  # palette then puts blue on positive (matches) and red on negative
  # (opposes), matching the multi-GWAS ATC compare view.
  if (nrow(dir_data_atc) > 0) dir_data_atc[, Match_Z := -Z]
  dir_max_atc <- if (nrow(dir_data_atc) > 0) suppressWarnings(max(abs(dir_data_atc$Match_Z), na.rm = TRUE)) else NA
  pos_max_atc <- if (nrow(pos_data_atc) > 0) suppressWarnings(max(pos_data_atc$Z,      na.rm = TRUE)) else NA
  if (!is.finite(dir_max_atc)) dir_max_atc <- NA
  if (!is.finite(pos_max_atc)) pos_max_atc <- NA

  heatmap <- ggplot2::ggplot(data = all_gs_atc_all, ggplot2::aes(x = Panel, y = Name)) +
    # geom_blank on the FULL data trains each facet's x-scale so panels
    # with only untested cells still show up on the x-axis and the grid
    # renders behind them. Points are drawn only from the !is.na(Z)
    # subsets below.
    ggplot2::geom_blank() +
    theme_fn()
  if (nrow(dir_data_atc) > 0 && is.finite(dir_max_atc)) {
    heatmap <- heatmap +
      ggplot2::geom_point(data = dir_data_atc, ggplot2::aes(fill = Match_Z), shape = 21, stroke = 0, size = point_size) +
      ggplot2::scale_fill_gradientn(colours = c("#FF0000","#FF6666","#FFFFFF","#0099FF","#0066FF"),
                                    na.value = "transparent", name = "TWAS-GSEA\nMatch Z-score",
                                    limits = c(-dir_max_atc, dir_max_atc))
  }
  if (nrow(pos_data_atc) > 0 && is.finite(pos_max_atc)) {
    heatmap <- heatmap +
      ggplot2::geom_point(data = pos_data_atc, ggplot2::aes(colour = Z), shape = 16, size = point_size) +
      ggplot2::scale_colour_gradientn(colours = c("#FFFFFF","#00CC66"),
                                      na.value = "transparent", name = "Enrichment\nZ-score",
                                      limits = c(0, pos_max_atc))
  }
  heatmap <- heatmap +
    ggplot2::geom_point(data = all_gs_atc_all[which(all_gs_atc_all$Nom_Sig == TRUE), ], ggplot2::aes(x = Panel, y = Name), colour = 'black', fill = NA, size = point_size + 1) +
    ggplot2::geom_point(data = all_gs_atc_all[which(all_gs_atc_all$FDR_Sig == TRUE), ], ggplot2::aes(x = Panel, y = Name), colour = 'black', fill = NA, size = point_size + 2, shape = 15)
  if (nrow(dir_data_atc) > 0) {
    heatmap <- heatmap + ggplot2::geom_point(data = dir_data_atc, ggplot2::aes(fill = Match_Z), shape = 21, stroke = 0, size = point_size)
  }
  if (nrow(pos_data_atc) > 0) {
    heatmap <- heatmap + ggplot2::geom_point(data = pos_data_atc, ggplot2::aes(colour = Z), shape = 16, size = point_size)
  }
  heatmap <- heatmap +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   plot.title = ggplot2::element_text(hjust = 0.5)) +
    ggplot2::labs(x = '', y = '', title = if (nzchar(title)) title else NULL) +
    ggplot2::facet_wrap(~ Method, nrow = 1, scales = "free_x") +
    ggplot2::theme(text = ggplot2::element_text(size = font_size),
                   plot.margin = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                                 l = left_pad_pt, unit = "pt"))

  gt <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(heatmap))
  for (i in seq_len(nrow(group_siz))) {
    panel_l <- gt$layout$l[grep(paste0('panel-', i, '-1'), gt$layout$name)]
    gt$widths[panel_l] <- group_siz$Width[i] * gt$widths[panel_l]
  }
  reserve_legend_space(gt, panel_h_pt)
}

enrichmentUI <- function(id) {
  ns <- NS(id)

  tabPanel(
    title="Enrichment Analysis",
    br(),
    p("Enrichment analysis results. Drug Targetor and CMap have Single-GWAS and Multi-GWAS sub-tabs; the Single-GWAS sub-tab shows a GWAS picker at the top. Tissue is always the cross-GWAS view (it collapses cleanly to a single facet for one-GWAS bundles)."),
    hr(),
    uiOutput(ns("enrichment_tabs"))
  )
}

# ---- Drug-gene evidence figure: shared UI (used by the Drug and ATC MAGMA tabs) ----

# Legend for the drug-gene figure (verbatim Mol Assoc items + the drug strip).
DG_LEGEND_ITEMS <- list(
  "Drug targets strip" = "The leading facet: one column per drug, with a marker where the gene is a target of that drug, classified by its Drug Targetor activity. Dark = a pharmacological/mechanistic link (the gene responds to or is modulated by the drug); grey = a drug-induced expression-change signature (the drug alters the gene's expression). Shape shows direction: circle = none/mixed; down triangle = inhibition (dark) or down-regulation (grey); up triangle = activation (dark) or up-regulation (grey). Note: the Drug Targetor database does not resolve the DSigDB evidence category, so links are labelled by activity type, not by source.",
  "Rows / columns" = "Each row is a gene; each column is an expression or protein reference panel, grouped by method (shown in the facet headers).",
  "TWAS/PWAS Z-score (blue→red)" = "Directional association Z for TWAS / PWAS / SMR: blue = the molecular feature is lower with the trait-increasing allele, red = higher, white is approximately no association.",
  "MAGMA Z score (white→green)" = "MAGMA's gene-based test is non-directional, so it has its own magnitude scale: white ≈ no association, green = stronger. The sign of MAGMA's Z is not a direction of effect.",
  "Black outline" = "The association is FDR-significant in that panel and method.",
  "Black square" = "FDR-significant AND supported by colocalisation.",
  "Black dot" = "Gene highlighted by SuSiE fine-mapping or as the nearest gene to a lead variant.",
  "CALDERA (purple)" = "Effector-gene prioritiser, not an association test (no Z-score): each gene is a purple circle shaded by its maximum CALDERA causal probability. A solid black circle behind it marks the top-ranked gene in the credible set; a solid black square behind it marks genes whose probability exceeds the high-confidence threshold (set under Figure options) — the same convention as FDR-significant / colocalised genes."
)

# Figure-options + plot-options controls, prefixed so the Drug (`dg`) and ATC
# (`adg`) tabs each carry an independent set of persistent inputs.
.dg_controls_ui <- function(ns, pfx) {
  id <- function(s) ns(paste0(pfx, s))
  tagList(
    tags$details(class = "gd-details",
      tags$summary("Figure options"),
      tags$div(class = "gd-details-body",
        tags$p(class = "gd-details-intro",
          "Choose which molecular-association panels appear beside the drug-target strip. ",
          "Genes linked only by a drug-induced expression-change signature are hidden by default."),
        fluidRow(
          column(4,
            uiOutput(id("_methods_ui")),
            uiOutput(id("_expr_panels_ui")),
            uiOutput(id("_protein_panels_ui"))
          ),
          column(4,
            checkboxInput(id("_show_pert"),
              "Include genes linked only by a drug-induced expression-change signature",
              value = FALSE),
            numericInput(id("_caldera_hc_thresh"),
              "CALDERA high-confidence threshold:", value = 0.5, min = 0, max = 1, step = 0.05)
          )
        )
      )
    ),
    tags$details(class = "gd-details",
      tags$summary("Plot options"),
      tags$div(class = "gd-details-body",
        tags$p(class = "gd-details-intro",
          "Customise how the figure looks (title, theme, font size, point size) ",
          "and download it as a PNG, PDF, or SVG, or the evidence table as CSV."),
        fluidRow(
          column(4,
            textInput(id("_plot_title"), "Plot title (optional):", value = ""),
            selectInput(id("_plot_theme"), "Theme:",
                        choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                    "Classic" = "classic", "Light" = "light"),
                        selected = "bw")
          ),
          column(4,
            sliderInput(id("_plot_font_size"), "Font size (pt):", min = 10, max = 20, value = 14, step = 1),
            sliderInput(id("_plot_point_size"), "Point size:", min = 2, max = 8, value = 4, step = 1)
          ),
          column(4,
            selectInput(id("_dl_format"), "Download format:",
                        choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"), selected = "png"),
            selectInput(id("_dl_units"), "Units:", choices = .dl_units_choices, selected = "in"),
            numericInput(id("_dl_width"), "Width:", value = 12, min = 0.1, max = 20000, step = 0.5),
            numericInput(id("_dl_height"), "Height:", value = 8, min = 0.1, max = 20000, step = 0.5),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'png'", id("_dl_format")),
              numericInput(id("_dl_dpi"), "Resolution (DPI, PNG only):", value = 300, min = 72, max = 600, step = 25)
            ),
            downloadButton(id("_download_plot"), "Download plot"),
            downloadButton(id("_download_csv"), "Download table (CSV)")
          )
        )
      )
    )
  )
}

# Assemble the evidence tagList (notes + plot + legend + provenance table) shared
# by both tabs; `heading`/`intro` and the `pfx`-prefixed plot/table output ids vary.
.dg_evidence_taglist <- function(ns, pfx, fd, dim, heading, intro) {
  if (is.null(fd) || isTRUE(fd$empty) || is.null(fd$mol) || !nrow(fd$mol)) {
    note <- if (!is.null(fd) && length(fd$notes)) tags$ul(lapply(fd$notes, function(x) tags$li(x)))
    return(tagList(hr(),
      tags$p(tags$em("No target genes to show for the current selection and filters.")), note))
  }
  too_large <- dim[["height"]] >= 10000
  notes_ui <- NULL
  if (length(fd$notes) || !is.null(fd$trunc_note)) {
    items <- c(fd$notes, if (!is.null(fd$trunc_note)) fd$trunc_note)
    lst <- tags$ul(lapply(items, function(x) tags$li(x)))
    # Collapse into a <details> when there are many (e.g. the ATC view with up to
    # 10 drugs) so the per-drug coverage notes don't dominate the page.
    notes_ui <- if (length(items) > 4)
      tags$details(class = "gd-details",
        tags$summary(sprintf("Coverage & hidden-link notes (%d)", length(items))),
        tags$div(class = "gd-details-body", lst))
    else tags$div(class = "gd-details-intro", lst)
  }
  tagList(hr(),
    tags$p(tags$b(heading)),
    tags$p(class = "gd-details-intro", intro),
    notes_ui,
    if (too_large)
      HTML("<div style='color: red;'>Figure is too large. Reduce the number of panels.</div>")
    else
      plotOutput(ns(paste0(pfx, "_plot")), height = dim[["height"]], width = dim[["width"]]),
    gd_legend(DG_LEGEND_ITEMS, heading = "How to read this plot"),
    br(), tags$div(style = "max-width:1000px;", DT::dataTableOutput(ns(paste0(pfx, "_evidence_table")))))
}

enrichmentServer <- function(id, gwas_data, selected_gwas, config_flags,
                              selected_gwas_multi = NULL,
                              comparison_mode = NULL,
                              comparison_long = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Per-Single-GWAS-view pickers. Each Single sub-tab (Drug Single,
    # ATC Single, CMap Single) renders its own selectInput so the picker
    # lives visually inside the tab it controls (per user request —
    # keeping it at the enrichment tab top was misleading since it did
    # NOT apply to Tissue or Multi-GWAS content).
    #
    # A shared `active_enrichment_gwas` reactiveVal holds the currently
    # selected GWAS; the three pickers stay in sync via observers
    # (changes to any one propagate to the others via
    # updateSelectInput), and `selected_gwas` is shadowed to read from
    # it so every downstream output picks up the change.
    parent_selected_gwas <- selected_gwas
    active_enrichment_gwas <- reactiveVal(NULL)

    selected_gwas <- reactive({
      v <- active_enrichment_gwas()
      if (is.null(v) || !nzchar(v)) parent_selected_gwas() else v
    })

    # Initialise `active_enrichment_gwas` from selected_gwas_multi() so
    # the pickers all render with a sensible default on bundle load.
    observe({
      choices <- if (!is.null(selected_gwas_multi)) selected_gwas_multi() else parent_selected_gwas()
      req(length(choices) >= 1)
      cur <- isolate(active_enrichment_gwas())
      if (is.null(cur) || !(cur %in% choices)) active_enrichment_gwas(choices[1L])
    })

    # Render helper — 3 uiOutputs, 3 unique input ids, one shared value.
    .render_enrichment_picker <- function(output_id, input_id) {
      output[[output_id]] <- renderUI({
        gwas_vec <- if (!is.null(selected_gwas_multi)) selected_gwas_multi() else parent_selected_gwas()
        req(length(gwas_vec) >= 1)
        # Suppress the picker for single-GWAS bundles.
        if (length(gwas_vec) < 2L) return(NULL)
        v <- isolate(active_enrichment_gwas())
        keep <- if (!is.null(v) && v %in% gwas_vec) v else gwas_vec[1L]
        choices <- gwas_choices(gwas_data(), gwas_vec)
        widest <- max(nchar(names(choices)), 12L, na.rm = TRUE)
        w_px   <- max(320L, as.integer(round(widest * 8.5)) + 60L)
        div(style = sprintf("width: %dpx; margin-bottom: 12px;", w_px),
          selectInput(session$ns(input_id), "GWAS:",
                       choices = choices, selected = keep,
                       multiple = FALSE, width = "100%"))
      })
    }
    .render_enrichment_picker("drug_single_gwas_ui", "drug_single_gwas")
    .render_enrichment_picker("atc_single_gwas_ui",  "atc_single_gwas")
    .render_enrichment_picker("cmap_single_gwas_ui", "cmap_single_gwas")
    .render_enrichment_picker("pathway_single_gwas_ui", "pathway_single_gwas")

    # Hide the "Multi-GWAS" sub-tab under each Drug / ATC / CMap
    # panel when the bundle has only one GWAS — the cross-trait
    # compare views degenerate to a single column and just duplicate
    # the Single-GWAS content. Wait on input[[tab_id]] because these
    # tabsetPanels are created inside `enrichment_tabs` renderUI —
    # hideTab messages sent before the client-side widget binds are
    # silently dropped.
    if (!is.null(selected_gwas_multi)) {
      .hide_multi_when_single <- function(tab_id) {
        observe({
          # Trigger only after the tabsetPanel is bound on the client.
          req(input[[tab_id]])
          is_multi <- length(selected_gwas_multi()) > 1L
          if (is_multi) {
            showTab(tab_id, "multi", session = session)
            shinyjs::removeClass(id = tab_id, class = "hide-inner-nav")
          } else {
            hideTab(tab_id, "multi", session = session)
            cur <- isolate(input[[tab_id]])
            if (!is.null(cur) && cur == "multi") {
              updateTabsetPanel(session, tab_id, selected = "single")
            }
            # Suppress the whole nav-tabs row on the inner tabsetPanel
            # so a lone "Single GWAS" tab-header doesn't sit there
            # doing nothing.
            shinyjs::addClass(id = tab_id, class = "hide-inner-nav")
          }
        })
      }
      .hide_multi_when_single("drug_view_tabs")
      .hide_multi_when_single("atc_view_tabs")
      .hide_multi_when_single("cmap_view_tabs")
      .hide_multi_when_single("pathway_view_tabs")
    }

    # Sync — any picker changed by the user becomes the new
    # active_enrichment_gwas; the reactive then propagates back to the
    # other widgets via updateSelectInput. `ignoreInit = TRUE`
    # keeps the initial default from bouncing around.
    .enrichment_picker_ids <- c("drug_single_gwas", "atc_single_gwas",
                                "cmap_single_gwas", "pathway_single_gwas")
    for (id in .enrichment_picker_ids) {
      local({
        this_id <- id
        observeEvent(input[[this_id]], {
          v <- input[[this_id]]
          if (!is.null(v) && nzchar(v) && !identical(v, active_enrichment_gwas())) {
            active_enrichment_gwas(v)
          }
        }, ignoreInit = TRUE)
      })
    }
    observeEvent(active_enrichment_gwas(), {
      v <- active_enrichment_gwas()
      for (id in .enrichment_picker_ids) {
        if (!identical(isolate(input[[id]]), v)) {
          updateSelectInput(session, id, selected = v)
        }
      }
    }, ignoreInit = TRUE)

    # Cross-GWAS compare-mode sub-modules. Registered unconditionally so their
    # outputs exist for the DOM; they self-guard on comparison_mode() and
    # only render content when >=2 GWAS are selected.
    if (!is.null(selected_gwas_multi) && !is.null(comparison_long)) {
      tissue_compare_server("tissue_compare",
                             gwas_data, selected_gwas_multi,
                             comparison_long)
      tissue_compare_server("brainspan_compare",
                             gwas_data, selected_gwas_multi,
                             comparison_long, kind = "brainspan")
      # Drive the multi-GWAS ATC compare view from the same central control bar as the
      # single-GWAS view: pass the ATC method + level inputs through as reactives so there is
      # one shared set of controls (atc_default_src() is the vif->gls->legacy fallback).
      atc_compare_server("atc_compare",
                          gwas_data, selected_gwas_multi,
                          comparison_long,
                          atc_source = reactive(input$atc_source %||% atc_default_src()),
                          atc_level  = reactive(input$atc_level  %||% "L3"))
      drug_compare_server("drug_compare",
                           gwas_data, selected_gwas_multi,
                           comparison_long)
      cmap_compare_server("cmap_compare",
                           gwas_data, selected_gwas_multi,
                           comparison_long)
    }

    # Column-guide legend for an enrichment results table. Text is centralised
    # here so each table sub-tab just inserts enr_legend("<key>").
    enr_legend <- function(which) {
      lg_p    <- "Enrichment p-value (smaller = stronger enrichment)."
      lg_pfdr <- "Benjamini-Hochberg FDR-adjusted p-value; < 0.05 is the usual significance threshold."
      lg_panel<- "Gene-expression reference panel (tissue or dataset) used for the TWAS."
      lg_est  <- "Enrichment effect size from the gene-set analysis."
      lg_dir  <- paste0(
        "Direction of effect (relative to the trait being analysed): ",
        "'Opposes trait signature' = the drug's expression signature counteracts the trait's ",
        "predicted signature; 'Matches trait signature' = it mimics the trait's signature.")
      items <- switch(which,
        drug_magma = list(
          "Name" = "Drug name.",
          "ATC Code" = "Anatomical Therapeutic Chemical (ATC) classification code.",
          "BETA" = "Enrichment effect size (MAGMA competitive gene-set test).",
          "SE" = "Standard error of BETA.",
          "P" = lg_p, "P.FDR" = lg_pfdr),
        drug_gcsc = list(
          "Name" = "Drug name.",
          "ATC Code" = "ATC classification code.",
          "Enrichment" = "Gene co-regulation score (GCSC) enrichment effect size.",
          "SE" = "Standard error of the enrichment.",
          "Z" = "Enrichment Z-score (higher = stronger).",
          "P" = lg_p, "P.FDR" = lg_pfdr),
        drug_twas = list(
          "Name" = "Drug name.",
          "Panel" = lg_panel,
          "N Genes" = "Number of target genes tested for this drug.",
          "Estimate" = lg_est,
          "SE" = "Standard error of Estimate.",
          "Direction" = lg_dir,
          "P" = lg_p, "P.FDR" = lg_pfdr,
          "ATC Code" = "ATC classification code.",
          "ATC Description" = "Text label for the ATC class.",
          "ChEMBL" = "ChEMBL database identifier for the drug."),
        atc_pval = list(
          "Name" = "Drug class (ATC code: description).",
          "N Drugs" = "Number of drugs in the class that were tested.",
          "P" = lg_p, "P.FDR" = lg_pfdr),
        atc_twas_dir = list(
          "Name" = "Drug class (ATC code: description).",
          "Panel" = lg_panel,
          "N Drugs" = "Number of drugs in the class (unique per drug; consistent across the VIF-OLS, GLS and Wilcoxon tests).",
          "95% CI" = "95% confidence interval for the drug-level coefficient (VIF-OLS and GLS; TWAS-GSEA only). If it spans 0 the class effect is not distinguishable from zero — read the CI, not the Direction, near the null.",
          "Estimate" = paste0(
            "Enrichment effect size. The three tests all ask whether a class's drugs ",
            "are more associated than other drugs, from the same per-drug statistics. ",
            "VIF-OLS (CAMERA-style; Wu & Smyth 2012) is an OLS contrast of in-class vs other ",
            "drugs with the standard error inflated for drugs sharing targets; GLS ",
            "(DRUGSETS-style; Bell et al. 2022) fits the same regression by whitening the ",
            "drug-drug correlation; Wilcoxon (rank-sum) ranks the per-drug statistics. ",
            "TWAS-GSEA is directional and per eQTL panel (with a 95% CI ",
            "for VIF-OLS / GLS); MAGMA is non-directional and genome-wide. Read the Direction (and, ",
            "for TWAS-GSEA, the CI) not the raw sign."),
          "Direction" = paste0(lg_dir,
            " NOTE: the direction reflects the drug-gene set encoding and which ",
            "target genes are modelled in the panel, not necessarily the clinical ",
            "effect — e.g. a lipid-lowering class can 'match' a CAD signature ",
            "because a compensatory PCSK9 up-regulation is the modelled driver. ",
            "Use the Evidence tab to see the per-gene contributions and sources."),
          "P" = lg_p, "P.FDR" = lg_pfdr),
        atc_twas_nondir = list(
          "Name" = "Drug class (ATC code: description).",
          "Panel" = lg_panel,
          "N Drugs" = "Number of drugs in the class.",
          "Estimate" = paste0(
            "Enrichment effect size (Wilcoxon-Hodges-Lehmann estimate on ",
            "ranked drug-level T-statistics). Positive Estimate = the class's ",
            "drugs have larger T on average = the class is enriched. No ",
            "direction-of-effect interpretation is claimed here (the sign of ",
            "the drug-level T is not interpretable as matches / opposes in ",
            "non-directional mode)."),
          "Direction" = lg_dir,
          "P" = lg_p, "P.FDR" = lg_pfdr),
        cmap_drug = list(
          "cmap_name" = "Compound (CMAP drug signature).",
          "cell_iname" = "Cell line the signature was measured in.",
          "pert_itime" = "Treatment duration.",
          "pert_idose" = "Treatment dose.",
          "moa" = "Mechanism of action.",
          "Panel" = lg_panel,
          "Estimate" = lg_est,
          "Direction" = lg_dir,
          "P" = lg_p, "P.FDR" = lg_pfdr),
        cmap_moa = list(
          "MOA" = "Mechanism of action (drugs grouped by target/mechanism).",
          "Cell_Line" = "Cell line the signatures were measured in.",
          "Panel" = lg_panel,
          "Estimate" = lg_est,
          "Direction" = lg_dir,
          "P" = lg_p, "P.FDR" = lg_pfdr),
        tissue = list(
          "Tissue" = "GTEx v8 tissue.",
          "N Gene" = "Number of genes used in the test for this tissue.",
          "BETA" = "Tissue-specific expression enrichment effect size.",
          "SE" = "Standard error of BETA.",
          "P" = lg_p, "P.FDR" = lg_pfdr,
          "Retained" = "TRUE = the tissue is kept after conditional analysis, because it still shows independent enrichment (conditional P < 0.05) or is too collinear with a more significant tissue to distinguish."),
        brainspan = list(
          "Label" = "BrainSpan developmental stage or age (post-conception weeks, months or years).",
          "N Gene" = "Number of genes used in the test for this stage/age.",
          "BETA" = "Stage/age-specific expression enrichment effect size (conditioned on the average across all stages/ages).",
          "SE" = "Standard error of BETA.",
          "P" = lg_p, "P.FDR" = lg_pfdr,
          "Retained" = "TRUE = kept after conditional analysis, because it still shows independent enrichment (conditional P < 0.05) or is too collinear with a more significant stage/age to distinguish.")
      )
      gd_legend(items, heading = "Column guide")
    }

    ########
    # Dynamic tab rendering
    ########

    # Bundle-level summaries used by `enrichment_tabs` to derive method /
    # panel choices for the filter widgets. These read from the FIRST
    # bundle GWAS (parent_selected_gwas — never changes for a loaded
    # bundle) rather than the shadowed selected_gwas (which reacts to
    # the enrichment picker). If enrichment_tabs took a dependency on
    # the picker via the summary reactives, every picker change would
    # rebuild the whole tabsetPanel and reset the user's active
    # sub-tab back to Tissue.
    bundle_drug_data <- reactive({
      req(gwas_data())
      g <- parent_selected_gwas(); req(g)
      build_drug_summary_data(gwas_data(), g)
    })
    bundle_atc_data <- reactive({
      req(gwas_data())
      g <- parent_selected_gwas(); req(g)
      build_atc_summary_data(gwas_data(), g, atc_source = default_atc_source(gwas_data(), g))
    })

    output$enrichment_tabs <- renderUI({
      req(config_flags())
      cf <- config_flags()

      # Number of GWAS in the currently-loaded bundle. This renderUI re-runs
      # whenever the bundle changes (config_flags depends on gwas_data), so the
      # tab structure is always rebuilt fresh for the new data.
      n_gwas <- tryCatch(length(gd_gwas(gwas_data())), error = function(e) 1L)

      # Build the Single/Multi-GWAS inner tabset only for multi-GWAS bundles.
      # A single-GWAS bundle shows the single-GWAS content directly — no
      # meaningless Multi-GWAS tab, and no stale-tab race when switching bundles
      # (previously the Multi tab was hidden post-hoc via hideTab, which was
      # dropped when the rebuilt tabset had not yet bound on the client).
      .gwas_view <- function(view_id, single_ui, multi_ui) {
        if (n_gwas < 2L) return(single_ui)
        tabsetPanel(id = ns(view_id),
          tabPanel(title = "Single GWAS", value = "single", single_ui),
          tabPanel(title = "Multi-GWAS",  value = "multi",  multi_ui))
      }

      drug_targetor_available <- any(cf$magma_drugtargetor, cf$gcsc,
                                     cf$twas_gsea_drugtargetor,
                                     cf$twas_gsea_drugtargetor_nondirectional)

      # Method / panel choices for the filter widgets. Reads
      # bundle_drug_data / bundle_atc_data — anchored to the first
      # bundle GWAS so the tab structure is stable when the user
      # changes the enrichment-level GWAS picker (see comment above).
      drug_data <- if (drug_targetor_available) bundle_drug_data() else NULL
      drug_methods <- unique(drug_data$Method)
      drug_expr_panels <- unique(drug_data$Panel[grepl('^TWAS-GSEA', drug_data$Method)])

      atc_data <- if (drug_targetor_available) bundle_atc_data() else NULL
      atc_methods <- unique(atc_data$Method)
      atc_expr_panels <- unique(atc_data$Panel[grepl('^TWAS-GSEA', atc_data$Method)])

      # Drug-level model-based tests (VIF-OLS recommended, GLS/DRUGSETS) drive the
      # method-source toggle and the ATC-level selector. Their presence also enables
      # the shared ATC control bar.
      atc_vif_available <- isTRUE(drug_targetor_available) &&
        (has_atc_vif(gwas_data(), parent_selected_gwas()) ||
         has_atc_vif_magma(gwas_data(), parent_selected_gwas()))
      atc_gls_available <- isTRUE(drug_targetor_available) &&
        (has_atc_gls(gwas_data(), parent_selected_gwas()) ||
         has_atc_gls_magma(gwas_data(), parent_selected_gwas()))
      # Older bundles carry only the legacy Wilcoxon ATC block; still show the control bar
      # (with just the Legacy option) so those results render.
      atc_legacy_available <- isTRUE(drug_targetor_available) &&
        has_atc_legacy(gwas_data(), parent_selected_gwas())
      atc_controls_available <- atc_vif_available || atc_gls_available || atc_legacy_available
      # The ATC level selector is rendered source-aware server-side (output$atc_level_ui).
      # Method-source choices: VIF-OLS (recommended), GLS (DRUGSETS), legacy Wilcoxon.
      atc_src_choices <- c(if (atc_vif_available) c("VIF-OLS (CAMERA-style)" = "vif"),
                           if (atc_gls_available) c("GLS (DRUGSETS-style)" = "gls"),
                           c("Wilcoxon (rank-sum)" = "legacy"))

      # Build Drug sub-tabs
      drug_tabs <- list(
        tabPanel(title="Summary", br(),
          p("This tab shows a heatmap summarising, for each candidate drug, whether the genes it targets are enriched for association with the trait across every method and reference panel included in the analysis. Use ", tags$b("Filter data"), " to control which results appear and ", tags$b("Plot options"), " to customise or download the figure."),
          hr(),
          tags$details(class = "gd-details",
            tags$summary("Filter data"),
            tags$div(class = "gd-details-body",
              tags$p(class = "gd-details-intro",
                "Choose which drug-enrichment results appear in the heatmap, ",
                "restrict the view to specific drugs or ATC classes, and choose ",
                "how to sort the rows."),
              fluidRow(
                column(4,
                  selectInput(ns("selected_methods_drug"), "Include results from these methods:", choices=drug_methods, selected=drug_methods, multiple=T),
                  selectInput(ns("selected_expr_panels_drug"), "Include expression / splicing panels:", choices=drug_expr_panels, selected=drug_expr_panels, multiple=T)
                ),
                column(4,
                  textInput(ns("drugInput_drug"), "Show only these drugs (comma- or space-separated):"),
                  textInput(ns("atcInput_drug"), "Show only these ATC codes (comma- or space-separated):")
                ),
                column(4,
                  selectInput(ns("selected_sort_drug"), "Sort rows by:", '', multiple = F),
                  radioButtons(ns("conf_only_drug"), "Show FDR-significant drugs only :",
                               choices = c("True" = T, "False" = F), selected = T)
                )
              )
            )
          ),
          tags$details(class = "gd-details",
            tags$summary("Plot options"),
            tags$div(class = "gd-details-body",
              tags$p(class = "gd-details-intro",
                "Customise how the heatmap looks (title, theme, font size, point size) ",
                "and download it as a PNG, PDF, or SVG at the size and resolution you choose."),
              fluidRow(
                column(4,
                  textInput(ns("plot_title_drug"), "Plot title (optional):", value = ""),
                  selectInput(ns("plot_theme_drug"), "Theme:",
                              choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                          "Classic" = "classic", "Light" = "light"),
                              selected = "bw")
                ),
                column(4,
                  sliderInput(ns("plot_font_size_drug"), "Font size (pt):",
                              min = 10, max = 20, value = 14, step = 1),
                  sliderInput(ns("plot_point_size_drug"), "Point size:",
                              min = 2, max = 8, value = 5, step = 1)
                ),
                column(4,
                  selectInput(ns("dl_format_drug"), "Download format:",
                              choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                              selected = "png"),
                  selectInput(ns("dl_units_drug"), "Units:",
                              choices = .dl_units_choices, selected = "in"),
                  numericInput(ns("dl_width_drug"), "Width:",
                               value = 12, min = 2, max = 40, step = 0.5),
                  numericInput(ns("dl_height_drug"), "Height:",
                               value = 8, min = 2, max = 40, step = 0.5),
                  conditionalPanel(
                    condition = sprintf("input['%s'] == 'png'", ns("dl_format_drug")),
                    numericInput(ns("dl_dpi_drug"), "Resolution (DPI, PNG only):",
                                 value = 300, min = 72, max = 600, step = 25)
                  ),
                  downloadButton(ns("download_plot_drug"), "Download plot")
                )
              )
            )
          ),
          br(),
          uiOutput(ns("message_too_large_drug")),
          uiOutput(ns("message_no_drugs_drug")),
          uiOutput(ns("tx_drug_plot.ui"))
        )
      )
      if (cf$magma_drugtargetor) {
        drug_tabs <- c(drug_tabs, list(tabPanel(title="MAGMA", br(),
          p("This tab shows MAGMA drug enrichment results. Select up to six drug rows to see, for each selected drug, how its target genes link to the gene-level molecular evidence across GenoDisc (MAGMA, SuSiE, FUSION, SMR, nearest gene, CALDERA, ...)."), hr(), br(),
          fluidRow(column(width=9, dataTableOutput(ns("tx_drug_magma_table")))), enr_legend("drug_magma"), br(),
          # Controls are persistent (built inside this per-bundle renderUI), so
          # changing the drug selection doesn't reset the user's choices.
          .dg_controls_ui(ns, "dg"),
          br(),
          uiOutput(ns("tx_drug_magma_evidence"))
        )))
      }
      if (cf$gcsc) {
        drug_tabs <- c(drug_tabs, list(tabPanel(title="GCSC", br(),
          p("This tab shows GCSC drug enrichment results."), hr(), br(),
          fluidRow(column(width=9, dataTableOutput(ns("tx_drug_gcsc_table")))), enr_legend("drug_gcsc"), br()
        )))
      }
      if (cf$twas_gsea_drugtargetor) {
        drug_tabs <- c(drug_tabs, list(tabPanel(title="TWAS-GSEA", br(),
          p(HTML("TWAS-GSEA drug enrichment results. Select a row to see the per-gene evidence behind that drug below the table.")), hr(), br(),
          fluidRow(column(width=9, DT::dataTableOutput(ns("tx_drug_twas_gsea_table")))), enr_legend("drug_twas"), br(),
          uiOutput(ns("tx_drug_twas_gsea_evidence"))
        )))
      }
      if (cf$twas_gsea_drugtargetor_nondirectional) {
        drug_tabs <- c(drug_tabs, list(tabPanel(title="TWAS-GSEA (non-directional)", br(),
          p(HTML("TWAS-GSEA drug enrichment results using the full DrugTargetor gene-set file (no direction of effect).")), hr(), br(),
          fluidRow(column(width=9, dataTableOutput(ns("tx_drug_twas_gsea_nondir_table")))), enr_legend("drug_twas"), br()
        )))
      }

      # Build ATC sub-tabs
      atc_tabs <- list(
        tabPanel(title="Summary", br(),
          p("This tab shows a heatmap summarising, for each ATC drug class, whether drugs in that class collectively target genes enriched for trait association, across every method and reference panel included in the analysis. Use ", tags$b("Filter data"), " to control which results appear and ", tags$b("Plot options"), " to customise or download the figure."),
          hr(),
          tags$details(class = "gd-details",
            tags$summary("Filter data"),
            tags$div(class = "gd-details-body",
              tags$p(class = "gd-details-intro",
                "Choose which ATC-class enrichment results appear in the heatmap, ",
                "restrict the view to specific ATC codes, and choose how to sort ",
                "the rows. The ATC-class test and level are set once for the whole ",
                "ATC section (control at the top)."),
              fluidRow(
                column(4,
                  selectInput(ns("selected_methods_atc"), "Include results from these methods:", choices=atc_methods, selected=atc_methods, multiple=T),
                  selectInput(ns("selected_expr_panels_atc"), "Include expression / splicing panels:", choices=atc_expr_panels, selected=atc_expr_panels, multiple=T)
                ),
                column(4,
                  textInput(ns("atcInput_atc"), "Show only these ATC codes (comma- or space-separated):")
                ),
                column(4,
                  selectInput(ns("selected_sort_atc"), "Sort rows by:", '', multiple = F),
                  radioButtons(ns("conf_only_atc"), "Show FDR-significant classes only :",
                               choices = c("True" = T, "False" = F), selected = T)
                )
              )
            )
          ),
          tags$details(class = "gd-details",
            tags$summary("Plot options"),
            tags$div(class = "gd-details-body",
              tags$p(class = "gd-details-intro",
                "Customise how the heatmap looks (title, theme, font size, point size) ",
                "and download it as a PNG, PDF, or SVG at the size and resolution you choose."),
              fluidRow(
                column(4,
                  textInput(ns("plot_title_atc"), "Plot title (optional):", value = ""),
                  selectInput(ns("plot_theme_atc"), "Theme:",
                              choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                          "Classic" = "classic", "Light" = "light"),
                              selected = "bw")
                ),
                column(4,
                  sliderInput(ns("plot_font_size_atc"), "Font size (pt):",
                              min = 10, max = 20, value = 14, step = 1),
                  sliderInput(ns("plot_point_size_atc"), "Point size:",
                              min = 2, max = 8, value = 5, step = 1)
                ),
                column(4,
                  selectInput(ns("dl_format_atc"), "Download format:",
                              choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                              selected = "png"),
                  selectInput(ns("dl_units_atc"), "Units:",
                              choices = .dl_units_choices, selected = "in"),
                  numericInput(ns("dl_width_atc"), "Width:",
                               value = 12, min = 2, max = 40, step = 0.5),
                  numericInput(ns("dl_height_atc"), "Height:",
                               value = 8, min = 2, max = 40, step = 0.5),
                  conditionalPanel(
                    condition = sprintf("input['%s'] == 'png'", ns("dl_format_atc")),
                    numericInput(ns("dl_dpi_atc"), "Resolution (DPI, PNG only):",
                                 value = 300, min = 72, max = 600, step = 25)
                  ),
                  downloadButton(ns("download_plot_atc"), "Download plot")
                )
              )
            )
          ),
          br(),
          uiOutput(ns("message_too_large_atc")),
          uiOutput(ns("message_no_atcs_atc")),
          uiOutput(ns("tx_atc_plot.ui"))
        )
      )
      if (cf$magma_drugtargetor) {
        atc_tabs <- c(atc_tabs, list(tabPanel(title="MAGMA", br(),
          p("MAGMA ATC-class enrichment (non-directional, genome-wide). The 'ATC-class test' selector above chooses how a class is scored — VIF-OLS (CAMERA-style), GLS (DRUGSETS-style) or Wilcoxon (rank-sum); all three test whether the class's drugs are more associated than other drugs. Select a class row to see how the target genes of its most-significant drugs link to the gene-level molecular evidence across GenoDisc."), hr(), br(),
          fluidRow(column(width=8, dataTableOutput(ns("tx_atc_magma_table")))), enr_legend("atc_pval"), br(),
          .dg_controls_ui(ns, "adg"),
          br(),
          uiOutput(ns("tx_atc_magma_evidence"))
        )))
      }
      if (cf$gcsc) {
        atc_tabs <- c(atc_tabs, list(tabPanel(title="GCSC", br(),
          p("This tab shows GCSC ATC enrichment results."), hr(), br(),
          fluidRow(column(width=6, dataTableOutput(ns("tx_atc_gcsc_table")))), enr_legend("atc_pval"), br()
        )))
      }
      if (cf$twas_gsea_drugtargetor) {
        atc_tabs <- c(atc_tabs, list(tabPanel(title="TWAS-GSEA", br(),
          p(HTML("TWAS-GSEA ATC-class enrichment (directional, per eQTL panel) at the ATC level chosen above. The 'ATC-class test' selector chooses how a class is scored — VIF-OLS (CAMERA-style, with 95% CI), GLS (DRUGSETS-style, with 95% CI) or Wilcoxon (rank-sum); all three test whether the class's drugs are more associated than other drugs. Select a row to see the per-gene evidence behind that class below the table.")), hr(), br(),
          fluidRow(column(width=8, DT::dataTableOutput(ns("tx_atc_twas_gsea_table")))), enr_legend("atc_twas_dir"), br(),
          uiOutput(ns("tx_atc_twas_gsea_evidence"))
        )))
      }
      if (cf$twas_gsea_drugtargetor_nondirectional) {
        atc_tabs <- c(atc_tabs, list(tabPanel(title="TWAS-GSEA (non-directional)", br(),
          p(HTML("TWAS-GSEA ATC-class enrichment using the full DrugTargetor gene-set file (no direction of effect); a Wilcoxon (rank-sum) at ATC level L3.")), hr(), br(),
          fluidRow(column(width=8, DT::dataTableOutput(ns("tx_atc_twas_gsea_nondir_table")))), enr_legend("atc_twas_nondir"), br()
        )))
      }

      # Build CMAP sub-tabs (per-signature drug heatmap + per-MOA heatmap +
      # raw tables). Only assembled when the run produced CMAP results.
      # Read from parent_selected_gwas (first bundle GWAS) so picker
      # changes don't rebuild the tabsetPanel (see the bundle_drug_data
      # / bundle_atc_data comment).
      cmap_drug_data <- if (cf$twas_gsea_cmap) build_cmap_drug_summary_data(gwas_data(), parent_selected_gwas()) else NULL
      cmap_moa_data  <- if (cf$twas_gsea_cmap) build_cmap_moa_summary_data(gwas_data(), parent_selected_gwas())  else NULL
      cmap_panels    <- unique(c(cmap_drug_data$Panel, cmap_moa_data$Panel))

      cmap_core_cells <- c("A375", "HA1E", "HCC515", "HT29", "MCF7", "PC3", "VCAP", "HEPG2", "A549")

      cmap_tab <- NULL
      if (cf$twas_gsea_cmap && (!is.null(cmap_drug_data) || !is.null(cmap_moa_data))) {
        cmap_inner <- list()

        cmap_inner <- c(cmap_inner, list(tabPanel(
          title="Drug",
          br(),
          fluidPage(
            sidebarPanel(
              selectInput(ns("selected_expr_panels_cmap_drug"), "Select expression panels", choices=cmap_panels, selected=cmap_panels, multiple=T),
              selectInput(ns("selected_cell_lines_cmap_drug"), "Select cell lines",
                          choices=unique(cmap_drug_data$cell_iname),
                          selected=intersect(cmap_core_cells, unique(cmap_drug_data$cell_iname)),
                          multiple=T),
              radioButtons(ns("conf_only_cmap_drug"), "Show FDR significant only :",
                           choices = c("True" = T, "False" = F), selected = T),
              textInput(ns("drugInput_cmap_drug"), "Search drug (whitespace- or comma-separated):"),
              textInput(ns("moaInput_cmap_drug"),  "Search MOA (whitespace- or comma-separated):"),
              selectInput(ns("selected_sort_cmap_drug"), "Sort by:", c('Z (best panel)', 'Alphabetical'), selected='Z (best panel)')
            ),
            mainPanel(
              uiOutput(ns("message_too_large_cmap_drug")),
              uiOutput(ns("message_no_cmap_drug")),
              uiOutput(ns("tx_cmap_drug_plot.ui"))
            )
          )
        )))

        cmap_inner <- c(cmap_inner, list(tabPanel(
          title="MOA",
          br(),
          fluidPage(
            sidebarPanel(
              selectInput(ns("selected_expr_panels_cmap_moa"), "Select expression panels", choices=cmap_panels, selected=cmap_panels, multiple=T),
              selectInput(ns("selected_cell_lines_cmap_moa"), "Select cell lines",
                          choices=unique(cmap_moa_data$Cell_Line),
                          selected=intersect(cmap_core_cells, unique(cmap_moa_data$Cell_Line)),
                          multiple=T),
              radioButtons(ns("conf_only_cmap_moa"), "Show FDR significant only :",
                           choices = c("True" = T, "False" = F), selected = T),
              textInput(ns("moaInput_cmap_moa"), "Search MOA (whitespace- or comma-separated):"),
              selectInput(ns("selected_sort_cmap_moa"), "Sort by:", c('Z (best panel)', 'Alphabetical'), selected='Z (best panel)')
            ),
            mainPanel(
              uiOutput(ns("message_too_large_cmap_moa")),
              uiOutput(ns("message_no_cmap_moa")),
              uiOutput(ns("tx_cmap_moa_plot.ui"))
            )
          )
        )))

        cmap_inner <- c(cmap_inner, list(tabPanel(
          title="Drug table", br(),
          p("All per-signature CMAP TWAS-GSEA results."), hr(), br(),
          fluidRow(column(width=12, dataTableOutput(ns("tx_cmap_drug_table")))), enr_legend("cmap_drug"), br()
        )))

        cmap_inner <- c(cmap_inner, list(tabPanel(
          title="MOA table", br(),
          p("All per-MOA CMAP TWAS-GSEA enrichment results."), hr(), br(),
          fluidRow(column(width=10, dataTableOutput(ns("tx_cmap_moa_table")))), enr_legend("cmap_moa"), br()
        )))

        # CMap always exposes both single-GWAS and cross-GWAS content
        # under sibling sub-tabs so neither view is ever hidden. Single
        # keeps the pipeline's per-signature (Drug) + per-mechanism (MOA)
        # split behind a GWAS picker; Multi hosts the CMap compare heatmaps.
        cmap_tab <- tabPanel(
          title = "CMAP", br(),
          p("Drug repurposing using TWAS-GSEA against reprocessed CMAP level5 drug signatures. Each compound was assayed in multiple cell lines, durations and doses, so per-signature results live under the 'Drug' subtab; per-mechanism aggregation (computed separately per cell line) lives under 'MOA'."),
          .gwas_view("cmap_view_tabs",
            tagList(uiOutput(ns("cmap_single_gwas_ui")), do.call(tabsetPanel, cmap_inner)),
            cmap_compare_ui(NS(ns("cmap_compare"))))
        )
      }

      # Build Tissue tab (MAGMA tissue-specific enrichment)
      # Compare-mode swap: when >=2 GWAS are selected, replace the tissue tab
      # body with the cross-GWAS heatmap. The single-GWAS UI is unchanged.
      in_compare <- !is.null(comparison_mode) && isTRUE(comparison_mode())

      tissue_tab <- NULL
      if (cf$tissue_magma && in_compare) {
        tissue_tab <- tabPanel(
          title = "Tissue", br(),
          tissue_compare_ui(NS(ns("tissue_compare"))),
          label_corr_ui(ns, "tissue"), br()
        )
      } else if (cf$tissue_magma) {
        # Anchored to parent_selected_gwas so picker changes don't
        # rebuild the enrichment tab structure.
        tissue_data <- build_tissue_data(gwas_data(), parent_selected_gwas())
        if (!is.null(tissue_data) && nrow(tissue_data) > 0) {
          tissue_tab <- tabPanel(
            title="Tissue", br(),
            p("MAGMA tissue-specific enrichment across GTEx v8 tissues. Each dot is a tissue; further right means stronger enrichment. Filled teal dots are FDR-significant; a small inner white dot means the tissue is ", tags$em("independent"), " in the conditional analysis — i.e. it still contributes signal after conditioning on the more significant tissues, or is too collinear with them to distinguish (see the ", tags$a(href = "https://opain.github.io/GenoDisc/pipeline_technical.html#magma-tissue-enrichment", target = "_blank", "technical docs"), " for the exact criteria). Use ", tags$b("Filter data"), " to restrict which tissues appear and ", tags$b("Plot options"), " to customise or download the figure."),
            hr(),
            tags$details(class = "gd-details",
              tags$summary("Filter data"),
              tags$div(class = "gd-details-body",
                tags$p(class = "gd-details-intro",
                  "Restrict which tissues appear in the plot and how they are ordered."),
                fluidRow(
                  column(4,
                    selectInput(ns("selected_tissues_tissue"),
                                "Include these tissues:",
                                choices = sort(unique(tissue_data$Tissue)),
                                selected = sort(unique(tissue_data$Tissue)),
                                multiple = TRUE)
                  ),
                  column(4,
                    selectInput(ns("sort_tissue"), "Sort tissues by:",
                                choices = c("Significance" = "significance",
                                            "Alphabetical" = "alphabetical"),
                                selected = "significance")
                  ),
                  column(4,
                    radioButtons(ns("conf_only_tissue"),
                                 "Show FDR-significant tissues only :",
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
                    textInput(ns("plot_title_tissue"), "Plot title (optional):", value = ""),
                    selectInput(ns("plot_theme_tissue"), "Theme:",
                                choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                            "Classic" = "classic", "Light" = "light"),
                                selected = "bw")
                  ),
                  column(4,
                    sliderInput(ns("plot_font_size_tissue"), "Font size (pt):",
                                min = 8, max = 20, value = 14, step = 1),
                    sliderInput(ns("plot_point_size_tissue"), "Point size:",
                                min = 1, max = 8, value = 5, step = 1)
                  ),
                  column(4,
                    selectInput(ns("dl_format_tissue"), "Download format:",
                                choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                                selected = "png"),
                    selectInput(ns("dl_units_tissue"), "Units:",
                                choices = .dl_units_choices, selected = "in"),
                    numericInput(ns("dl_width_tissue"), "Width:",
                                 value = 8, min = 2, max = 40, step = 0.5),
                    numericInput(ns("dl_height_tissue"), "Height:",
                                 value = 9, min = 2, max = 40, step = 0.5),
                    conditionalPanel(
                      condition = sprintf("input['%s'] == 'png'", ns("dl_format_tissue")),
                      numericInput(ns("dl_dpi_tissue"), "Resolution (DPI, PNG only):",
                                   value = 300, min = 72, max = 600, step = 25)
                    ),
                    downloadButton(ns("download_plot_tissue"), "Download plot")
                  )
                )
              )
            ),
            br(),
            tags$div(style = "max-width: 900px;",
              plotOutput(ns("tx_tissue_plot"), height = "auto")
            ),
            gd_legend(list(
              "X-axis" = "-log10(p-value) for tissue-specific expression enrichment; further right = stronger.",
              "Y-axis" = "GTEx v8 tissue, ordered by significance or alphabetically (chosen in Filter data).",
              "Filled teal dot" = "FDR-significant (P.FDR < 0.05).",
              "Inner white dot (black outline)" = "Independent in the conditional analysis (still contributes signal after conditioning on the more significant tissues, or too collinear with them to distinguish).",
              "Teal dot with inner white dot" = "FDR-significant and independent in the conditional analysis."
            ), heading = "How to read this plot"),
            br(),
            fluidRow(column(width = 8, dataTableOutput(ns("tx_tissue_table")))),
            enr_legend("tissue"),
            label_corr_ui(ns, "tissue"),
            br()
          )
        }
      }

      # Build Developmental stage tab (MAGMA BrainSpan gene-property enrichment).
      # Mirrors the Tissue tab: with >=2 GWAS selected the body is the shared
      # cross-GWAS view (facets / heatmap); otherwise the single-GWAS view.
      brainspan_tab <- NULL
      if (isTRUE(cf$brainspan_magma) && in_compare) {
        brainspan_tab <- tabPanel(
          title = "Developmental stage", br(),
          tissue_compare_ui(NS(ns("brainspan_compare")), kind = "brainspan"),
          label_corr_ui(ns, "brainspan"), br()
        )
      } else if (isTRUE(cf$brainspan_magma)) {
        bs_any <- !is.null(build_brainspan_data(gwas_data(), parent_selected_gwas(), "stage")) ||
                  !is.null(build_brainspan_data(gwas_data(), parent_selected_gwas(), "age"))
        if (bs_any) {
          brainspan_tab <- tabPanel(
            title = "Developmental stage", br(),
            p("MAGMA gene-property enrichment across brain developmental stages using BrainSpan RNA-seq (as in FUMA): each label's average log2(RPKM+1) expression is tested, conditioning on the average across all labels. Results are shown for 11 general developmental stages or 29 ages. Filled teal dots are FDR-significant; a small inner white dot means the stage/age is ", tags$em("independent"), " in the conditional analysis (same criteria as the Tissue tab; see the ", tags$a(href = "https://opain.github.io/GenoDisc/pipeline_technical.html#magma-tissue-enrichment", target = "_blank", "technical docs"), ")."),
            hr(),
            tags$details(class = "gd-details", open = NA,
              tags$summary("Filter data"),
              tags$div(class = "gd-details-body",
                fluidRow(
                  column(4,
                    radioButtons(ns("bs_type"), "Labels:",
                                 choices = c("11 developmental stages" = "stage",
                                             "29 ages" = "age"),
                                 selected = "stage")
                  ),
                  column(4,
                    selectInput(ns("sort_bs"), "Sort by:",
                                choices = c("Developmental order" = "developmental",
                                            "Significance" = "significance"),
                                selected = "developmental")
                  ),
                  column(4,
                    radioButtons(ns("conf_only_bs"),
                                 "Show FDR-significant only :",
                                 choices = c("True" = T, "False" = F),
                                 selected = F)
                  )
                )
              )
            ),
            tags$details(class = "gd-details",
              tags$summary("Plot options"),
              tags$div(class = "gd-details-body",
                fluidRow(
                  column(4,
                    textInput(ns("plot_title_bs"), "Plot title (optional):", value = ""),
                    selectInput(ns("plot_theme_bs"), "Theme:",
                                choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                            "Classic" = "classic", "Light" = "light"),
                                selected = "bw")
                  ),
                  column(4,
                    sliderInput(ns("plot_font_size_bs"), "Font size (pt):",
                                min = 8, max = 20, value = 14, step = 1),
                    sliderInput(ns("plot_point_size_bs"), "Point size:",
                                min = 1, max = 8, value = 5, step = 1)
                  ),
                  column(4,
                    selectInput(ns("dl_format_bs"), "Download format:",
                                choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                                selected = "png"),
                    selectInput(ns("dl_units_bs"), "Units:",
                                choices = .dl_units_choices, selected = "in"),
                    numericInput(ns("dl_width_bs"), "Width:",
                                 value = 8, min = 2, max = 40, step = 0.5),
                    numericInput(ns("dl_height_bs"), "Height:",
                                 value = 7, min = 2, max = 40, step = 0.5),
                    conditionalPanel(
                      condition = sprintf("input['%s'] == 'png'", ns("dl_format_bs")),
                      numericInput(ns("dl_dpi_bs"), "Resolution (DPI, PNG only):",
                                   value = 300, min = 72, max = 600, step = 25)
                    ),
                    downloadButton(ns("download_plot_bs"), "Download plot")
                  )
                )
              )
            ),
            br(),
            tags$div(style = "max-width: 900px;",
              plotOutput(ns("tx_bs_plot"), height = "auto")
            ),
            gd_legend(list(
              "X-axis" = "-log10(p-value) for stage/age-specific expression enrichment; further right = stronger.",
              "Y-axis" = "BrainSpan developmental stage or age, in developmental order (earliest at top) or by significance.",
              "Filled teal dot" = "FDR-significant (P.FDR < 0.05).",
              "Inner white dot (black outline)" = "Independent in the conditional analysis.",
              "Teal dot with inner white dot" = "FDR-significant and independent in the conditional analysis."
            ), heading = "How to read this plot"),
            br(),
            fluidRow(column(width = 8, dataTableOutput(ns("tx_bs_table")))),
            enr_legend("brainspan"),
            label_corr_ui(ns, "brainspan"),
            br()
          )
        }
      }

      outer_tabs <- list()
      if (!is.null(tissue_tab)) outer_tabs <- c(outer_tabs, list(tissue_tab))
      if (!is.null(brainspan_tab)) outer_tabs <- c(outer_tabs, list(brainspan_tab))
      if (drug_targetor_available) {
        # Drug Targetor: Drug + ATC are top-level inner sub-tabs; each
        # exposes Single-GWAS and Multi-GWAS as its own inner sub-tabs
        # so both views are always accessible without a mode toggle.
        drug_targetor_inner <- list(
          tabPanel(title = "Drug", br(),
            .gwas_view("drug_view_tabs",
              tagList(uiOutput(ns("drug_single_gwas_ui")), do.call(tabsetPanel, drug_tabs)),
              drug_compare_ui(NS(ns("drug_compare"))))
          ),
          tabPanel(title = "ATC", br(),
            # Shared ATC control bar: the test (VIF-OLS / GLS / Wilcoxon) and the ATC level are
            # chosen once and drive the Summary heatmap, the tables, and the per-class evidence.
            # The level selector is source-aware (atc_level_ui) - each test offers only the levels
            # it has (GCSC and pre-L2/L4 bundles are L3 only).
            if (atc_controls_available) tags$div(class = "gd-details-body", style = "margin-bottom:8px;",
              fluidRow(
                column(6, radioButtons(ns("atc_source"), "ATC-class test:",
                          choices = atc_src_choices,
                          selected = atc_src_choices[[1]], inline = TRUE)),
                column(6, uiOutput(ns("atc_level_ui")))
              ),
              tags$p(class = "gd-details-intro",
                "All three tests ask the same question — are a class's drugs more associated than ",
                "other drugs? — from the same per-drug statistics. VIF-OLS (CAMERA-style, Wu & Smyth ",
                "2012) uses a variance-inflated OLS contrast; GLS (DRUGSETS-style, Bell et al. 2022) ",
                "fits the same regression by whitening the drug-drug correlation; Wilcoxon (rank-sum) ",
                "ranks the per-drug statistics within each class.")
            ),
            .gwas_view("atc_view_tabs",
              tagList(uiOutput(ns("atc_single_gwas_ui")), do.call(tabsetPanel, atc_tabs)),
              atc_compare_ui(NS(ns("atc_compare"))))
          )
        )
        outer_tabs <- c(outer_tabs, list(
          do.call(tabPanel, c(list(title="Drug Targetor", br()), list(do.call(tabsetPanel, drug_targetor_inner))))
        ))
      }

      # Pathway (MSigDB .gmt) enrichment — MAGMA + non-directional TWAS-GSEA.
      # Structure mirrors Drug Targetor > Drug: Single-GWAS view (one sub-tab
      # per method), Multi-GWAS view (long-form pooled tables with a GWAS
      # column). Only shown when the pipeline flag(s) were on.
      if (isTRUE(cf$pathway)) {
        pathway_inner_single <- list(
          tabPanel(title = "Summary", br(),
            p("Top pathways across every method and gmt. Colour is the enrichment Z-score (MAGMA: BETA/SE; TWAS-GSEA: emitted Z; positive-only scale, white → green). Nominally-significant cells get a black ring; FDR-significant cells get a black square outline. FDR is pooled across every gene set in every gmt for this GWAS (and across TWAS panels for TWAS-GSEA), so a cell that clears FDR here has cleared the full pathway-pass burden. Same shape/colour convention as the DrugTargetor Drug summary."),
            hr(),
            tags$details(class = "gd-details",
              tags$summary("Filter data"),
              tags$div(class = "gd-details-body",
                fluidRow(
                  column(3,
                    uiOutput(ns("pathway_summary_gmt_ui")),
                    uiOutput(ns("pathway_summary_method_ui")),
                    uiOutput(ns("pathway_summary_panel_ui"))
                  ),
                  column(3,
                    numericInput(ns("pathway_summary_fdr"),
                                 "FDR threshold:",
                                 value = 0.05, min = 1e-6, max = 1, step = 0.01),
                    radioButtons(ns("pathway_summary_fdr_only"),
                                 "Show FDR-significant pathways only:",
                                 choices = c("True" = TRUE, "False" = FALSE),
                                 selected = TRUE, inline = TRUE)
                  ),
                  column(3,
                    numericInput(ns("pathway_summary_top_n"),
                                 "Top N pathways (by min FDR):",
                                 value = 30, min = 5, max = 200, step = 5),
                    textInput(ns("pathway_summary_name"),
                              "Filter by pathway name substring (optional):",
                              value = "")
                  ),
                  column(3,
                    selectInput(ns("pathway_summary_sort"), "Sort rows by:",
                                choices = c("Significance (min FDR)" = "significance",
                                            "Alphabetical" = "alphabetical"),
                                selected = "significance")
                  )
                )
              )
            ),
            tags$details(class = "gd-details",
              tags$summary("Plot options"),
              tags$div(class = "gd-details-body",
                tags$p(class = "gd-details-intro",
                  "Customise how the heatmap looks (title, theme, font size, point size) ",
                  "and download it as a PNG, PDF, or SVG at the size and resolution you choose."),
                fluidRow(
                  column(4,
                    textInput(ns("plot_title_pathway"), "Plot title (optional):", value = ""),
                    selectInput(ns("plot_theme_pathway"), "Theme:",
                                choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                            "Classic" = "classic", "Light" = "light"),
                                selected = "bw")
                  ),
                  column(4,
                    sliderInput(ns("plot_font_size_pathway"), "Font size (pt):",
                                min = 10, max = 20, value = 14, step = 1),
                    sliderInput(ns("plot_point_size_pathway"), "Point size:",
                                min = 2, max = 8, value = 5, step = 1)
                  ),
                  column(4,
                    selectInput(ns("dl_format_pathway"), "Download format:",
                                choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                                selected = "png"),
                    selectInput(ns("dl_units_pathway"), "Units:",
                                choices = .dl_units_choices, selected = "in"),
                    numericInput(ns("dl_width_pathway"), "Width:",
                                 value = 12, min = 2, max = 40, step = 0.5),
                    numericInput(ns("dl_height_pathway"), "Height:",
                                 value = 8, min = 2, max = 40, step = 0.5),
                    conditionalPanel(
                      condition = sprintf("input['%s'] == 'png'", ns("dl_format_pathway")),
                      numericInput(ns("dl_dpi_pathway"), "Resolution (DPI, PNG only):",
                                   value = 300, min = 72, max = 600, step = 25)
                    ),
                    downloadButton(ns("download_plot_pathway"), "Download plot")
                  )
                )
              )
            ),
            br(),
            uiOutput(ns("pathway_summary_plot_ui"))
          )
        )
        if (isTRUE(cf$magma_pathway)) {
          pathway_inner_single <- c(pathway_inner_single, list(
            tabPanel(title = "MAGMA", br(),
              p("MAGMA gene-set analysis on user-supplied pathway .gmt files. FDR is pooled across every gene set in every gmt for this GWAS."),
              hr(),
              dataTableOutput(ns("tx_pathway_magma_table"))
            )
          ))
        }
        if (isTRUE(cf$twas_gsea_pathway)) {
          pathway_inner_single <- c(pathway_inner_single, list(
            tabPanel(title = "TWAS-GSEA (non-directional)", br(),
              p("Non-directional TWAS-GSEA on user-supplied pathway .gmt files. FDR is pooled across every gene set in every gmt across every TWAS panel for this GWAS."),
              hr(),
              dataTableOutput(ns("tx_pathway_twas_gsea_table"))
            )
          ))
        }

        pathway_multi_inner <- list(
          tabPanel(title = "Summary", br(),
            p("Cross-GWAS pathway enrichment heatmap. Same shape/colour convention as the DrugTargetor Drug summary — filled circle coloured by Z-score, nominal-sig cells get a black ring, FDR-sig cells get a black square outline. Facets are ", tags$em("GWAS × Method"), " so cross-primary patterns are legible side-by-side. FDR is per-GWAS (already pooled across gmts and TWAS panels within each primary at bundle-write time)."),
            hr(),
            tags$details(class = "gd-details",
              tags$summary("Filter data"),
              tags$div(class = "gd-details-body",
                fluidRow(
                  column(3,
                    uiOutput(ns("pathway_summary_multi_gmt_ui")),
                    uiOutput(ns("pathway_summary_multi_method_ui")),
                    uiOutput(ns("pathway_summary_multi_panel_ui"))
                  ),
                  column(3,
                    numericInput(ns("pathway_summary_multi_fdr"),
                                 "FDR threshold:",
                                 value = 0.05, min = 1e-6, max = 1, step = 0.01),
                    radioButtons(ns("pathway_summary_multi_fdr_only"),
                                 "Show FDR-significant pathways only:",
                                 choices = c("True" = TRUE, "False" = FALSE),
                                 selected = TRUE, inline = TRUE)
                  ),
                  column(3,
                    numericInput(ns("pathway_summary_multi_top_n"),
                                 "Top N pathways (by min FDR):",
                                 value = 30, min = 5, max = 200, step = 5),
                    textInput(ns("pathway_summary_multi_name"),
                              "Filter by pathway name substring (optional):",
                              value = "")
                  ),
                  column(3,
                    selectInput(ns("pathway_summary_multi_sort"), "Sort rows by:",
                                choices = c("Significance (min FDR)" = "significance",
                                            "Alphabetical" = "alphabetical"),
                                selected = "significance")
                  )
                )
              )
            ),
            tags$details(class = "gd-details",
              tags$summary("Plot options"),
              tags$div(class = "gd-details-body",
                tags$p(class = "gd-details-intro",
                  "Customise how the heatmap looks (title, theme, font size, point size) ",
                  "and download it as a PNG, PDF, or SVG at the size and resolution you choose."),
                fluidRow(
                  column(4,
                    textInput(ns("plot_title_pathway_multi"), "Plot title (optional):", value = ""),
                    selectInput(ns("plot_theme_pathway_multi"), "Theme:",
                                choices = c("Black & white" = "bw", "Minimal" = "minimal",
                                            "Classic" = "classic", "Light" = "light"),
                                selected = "bw")
                  ),
                  column(4,
                    sliderInput(ns("plot_font_size_pathway_multi"), "Font size (pt):",
                                min = 10, max = 20, value = 14, step = 1),
                    sliderInput(ns("plot_point_size_pathway_multi"), "Point size:",
                                min = 2, max = 8, value = 5, step = 1)
                  ),
                  column(4,
                    selectInput(ns("dl_format_pathway_multi"), "Download format:",
                                choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                                selected = "png"),
                    selectInput(ns("dl_units_pathway_multi"), "Units:",
                                choices = .dl_units_choices, selected = "in"),
                    numericInput(ns("dl_width_pathway_multi"), "Width:",
                                 value = 12, min = 2, max = 40, step = 0.5),
                    numericInput(ns("dl_height_pathway_multi"), "Height:",
                                 value = 8, min = 2, max = 40, step = 0.5),
                    conditionalPanel(
                      condition = sprintf("input['%s'] == 'png'", ns("dl_format_pathway_multi")),
                      numericInput(ns("dl_dpi_pathway_multi"), "Resolution (DPI, PNG only):",
                                   value = 300, min = 72, max = 600, step = 25)
                    ),
                    downloadButton(ns("download_plot_pathway_multi"), "Download plot")
                  )
                )
              )
            ),
            br(),
            uiOutput(ns("pathway_summary_multi_plot_ui"))
          )
        )
        if (isTRUE(cf$magma_pathway)) {
          pathway_multi_inner <- c(pathway_multi_inner, list(
            tabPanel(title = "MAGMA", br(),
              p("MAGMA pathway results pooled across every GWAS in this bundle. FDR is per-GWAS (pooled across gmts within each primary)."),
              hr(),
              dataTableOutput(ns("tx_pathway_magma_table_multi"))
            )
          ))
        }
        if (isTRUE(cf$twas_gsea_pathway)) {
          pathway_multi_inner <- c(pathway_multi_inner, list(
            tabPanel(title = "TWAS-GSEA (non-directional)", br(),
              p("TWAS-GSEA pathway results pooled across every GWAS in this bundle. FDR is per-GWAS (pooled across panels and gmts within each primary)."),
              hr(),
              dataTableOutput(ns("tx_pathway_twas_gsea_table_multi"))
            )
          ))
        }

        pathway_tab_body <- .gwas_view("pathway_view_tabs",
          tagList(uiOutput(ns("pathway_single_gwas_ui")), do.call(tabsetPanel, pathway_inner_single)),
          do.call(tabsetPanel, pathway_multi_inner))
        outer_tabs <- c(outer_tabs, list(
          tabPanel(title = "Pathway", br(), pathway_tab_body)
        ))
      }

      if (!is.null(cmap_tab)) outer_tabs <- c(outer_tabs, list(cmap_tab))

      do.call(tabsetPanel, outer_tabs)
    })

    #######
    # Pathway enrichment tables (MSigDB .gmt files)
    #
    # The bundle carries per-GWAS long-form tables with pooled FDR
    # (read_pathway_magma / read_pathway_twas_gsea in
    # package_results_functions.R). Single-GWAS tables show one primary at
    # a time; Multi-GWAS tables stack every primary with a GWAS column.
    #######

    .render_pathway_table <- function(df, expo_cols_zero_indexed) {
      # DT with exponential notation for P / P.FDR columns, matching the
      # look-and-feel of the DrugTargetor tables.
      js <- c(
        "function(row, data, displayNum, index){",
        paste0("  [", paste(expo_cols_zero_indexed, collapse = ","), "].forEach(function(i){"),
        "    var v = data[i];",
        "    if (v !== null && v !== undefined && v !== '') { $('td:eq(' + i + ')', row).html((+v).toExponential(2)); }",
        "  });",
        "}"
      )
      datatable(
        df,
        rownames = FALSE,
        selection = "none",
        options = list(
          rowCallback = JS(js),
          pageLength  = 25,
          order       = list(list(match("P.FDR", names(df)) - 1L, "asc")),
          columnDefs  = list(list(className = "dt-center", targets = "_all"))
        ),
        escape = FALSE
      )
    }

    # Single-GWAS
    output$tx_pathway_magma_table <- renderDataTable({
      req(gwas_data(), selected_gwas())
      tmp <- gd_read(gwas_data(), selected_gwas(), "tx/pathway")$magma
      if (is.null(tmp) || nrow(tmp) == 0) return(NULL)
      tmp$BETA <- round(tmp$BETA, 3)
      tmp$SE   <- round(tmp$SE, 3)
      .render_pathway_table(tmp, expo_cols_zero_indexed =
                              c(match("P",     names(tmp)),
                                match("P.FDR", names(tmp))) - 1L)
    })

    output$tx_pathway_twas_gsea_table <- renderDataTable({
      req(gwas_data(), selected_gwas())
      tmp <- gd_read(gwas_data(), selected_gwas(), "tx/pathway")$twas_gsea
      if (is.null(tmp) || nrow(tmp) == 0) return(NULL)
      tmp$Estimate <- round(tmp$Estimate, 3)
      tmp$SE       <- round(tmp$SE, 3)
      tmp$Z        <- round(tmp$Z, 3)
      .render_pathway_table(tmp, expo_cols_zero_indexed =
                              c(match("P",     names(tmp)),
                                match("P.FDR", names(tmp))) - 1L)
    })

    # Multi-GWAS: pool every primary with a GWAS column. Note that FDR is
    # per-GWAS (already pooled across gmts / panels within each primary at
    # bundle-write time); we're not re-pooling across primaries here.
    .pathway_pooled <- function(method) {
      req(gwas_data())
      gs <- if (!is.null(selected_gwas_multi)) selected_gwas_multi() else selected_gwas()
      rows <- list()
      for (g in gs) {
        d <- gd_read(gwas_data(), g, "tx/pathway")[[method]]
        if (is.null(d) || nrow(d) == 0) next
        d <- as.data.frame(d)
        d$GWAS <- g
        rows[[length(rows) + 1L]] <- d
      }
      if (length(rows) == 0L) return(NULL)
      out <- do.call(rbind, rows)
      # Put GWAS column first for readability.
      out[, c("GWAS", setdiff(names(out), "GWAS")), drop = FALSE]
    }

    output$tx_pathway_magma_table_multi <- renderDataTable({
      tmp <- .pathway_pooled("magma")
      if (is.null(tmp)) return(NULL)
      tmp$BETA <- round(tmp$BETA, 3)
      tmp$SE   <- round(tmp$SE, 3)
      .render_pathway_table(tmp, expo_cols_zero_indexed =
                              c(match("P",     names(tmp)),
                                match("P.FDR", names(tmp))) - 1L)
    })

    output$tx_pathway_twas_gsea_table_multi <- renderDataTable({
      tmp <- .pathway_pooled("twas_gsea")
      if (is.null(tmp)) return(NULL)
      tmp$Estimate <- round(tmp$Estimate, 3)
      tmp$SE       <- round(tmp$SE, 3)
      tmp$Z        <- round(tmp$Z, 3)
      .render_pathway_table(tmp, expo_cols_zero_indexed =
                              c(match("P",     names(tmp)),
                                match("P.FDR", names(tmp))) - 1L)
    })

    # -------- Pathway Summary heatmap (single-GWAS Summary sub-tab) --------

    # Full long form for the current primary; downstream reactives filter it.
    pathway_long_full <- reactive({
      req(gwas_data(), selected_gwas())
      build_pathway_long(gwas_data(), selected_gwas())
    })

    # Populate the filter widgets (gmt + method) from the actual data on
    # each bundle load. renderUI ensures options match the loaded bundle.
    output$pathway_summary_gmt_ui <- renderUI({
      long <- pathway_long_full()
      if (is.null(long) || nrow(long) == 0) return(NULL)
      choices <- sort(unique(long$Gmt))
      selectInput(ns("pathway_summary_gmt"),
                  "Include these gmts:",
                  choices = choices, selected = choices, multiple = TRUE)
    })

    output$pathway_summary_method_ui <- renderUI({
      long <- pathway_long_full()
      if (is.null(long) || nrow(long) == 0) return(NULL)
      choices <- unique(long$Method)
      selectInput(ns("pathway_summary_method"),
                  "Include these methods:",
                  choices = choices, selected = choices, multiple = TRUE)
    })

    # TWAS panel picker — MAGMA has a single "MAGMA" pseudo-panel so
    # excluding it here means only the TWAS-GSEA panels (Whole_Blood,
    # Brain_Cortex, etc.) are user-selectable. Matches the "Include
    # expression / splicing panels" widget in the DrugTargetor Drug
    # summary.
    output$pathway_summary_panel_ui <- renderUI({
      long <- pathway_long_full()
      if (is.null(long) || nrow(long) == 0) return(NULL)
      panels <- sort(unique(long[Method != "MAGMA", Panel]))
      if (length(panels) == 0L) return(NULL)
      selectInput(ns("pathway_summary_panel"),
                  "Include TWAS panels:",
                  choices = panels, selected = panels, multiple = TRUE)
    })

    # Filtered long form + top-N truncation.
    pathway_long_filt <- reactive({
      long <- pathway_long_full()
      if (is.null(long) || nrow(long) == 0) return(long)

      # Method filter
      m <- input$pathway_summary_method
      if (!is.null(m) && length(m) > 0) long <- long[Method %in% m]
      # Gmt filter
      g <- input$pathway_summary_gmt
      if (!is.null(g) && length(g) > 0) long <- long[Gmt %in% g]
      # TWAS-GSEA panel filter (leaves MAGMA rows untouched — its Panel
      # value "MAGMA" is a pseudo-panel and isn't in the widget's choices).
      p <- input$pathway_summary_panel
      if (!is.null(p) && length(p) > 0) {
        long <- long[Method == "MAGMA" | Panel %in% p]
      }
      # FDR-only toggle
      thr <- input$pathway_summary_fdr %||% 0.05
      if (isTRUE(as.logical(input$pathway_summary_fdr_only))) {
        # Keep only pathways with AT LEAST ONE cell < threshold, then keep
        # all their cells so the heatmap row is complete.
        sig_names <- unique(long[!is.na(P.FDR) & P.FDR < thr, Name])
        long <- long[Name %in% sig_names]
      }
      # Substring name filter
      needle <- trimws(input$pathway_summary_name %||% "")
      if (nzchar(needle)) {
        long <- long[grepl(needle, Name, ignore.case = TRUE)]
      }
      if (nrow(long) == 0) return(long)

      # Top N by min FDR across methods
      top_n <- input$pathway_summary_top_n %||% 30
      agg <- long[, .(min_fdr = suppressWarnings(min(P.FDR, na.rm = TRUE))),
                  by = Name]
      agg[is.infinite(min_fdr), min_fdr := NA_real_]
      keep <- agg[order(min_fdr, na.last = TRUE), head(Name, top_n)]
      long[Name %in% keep]
    })

    # Same calc_plot_dims used by the DrugTargetor Summary so row spacing
    # is derived from font size and points can't overlap adjacent rows.
    pathway_summary_dim <- reactive({
      long <- pathway_long_filt()
      if (is.null(long) || nrow(long) == 0) {
        return(list(height = 400, width = 700, panel_h_pt = 200, left_pad_pt = 0))
      }
      calc_plot_dims(as.data.frame(long),
                     y_col = "Name", x_col = "Panel", facet_col = "Method",
                     font_size = input$plot_font_size_pathway %||% 14,
                     min_height = 350, min_panel_h_pt = 200)
    })

    output$pathway_summary_plot_ui <- renderUI({
      long <- pathway_long_filt()
      if (is.null(long) || nrow(long) == 0) {
        return(tags$div(
          class = "well",
          style = "max-width: 720px; margin-top: 12px;",
          tags$p(tags$b("No pathways to plot."),
                 " Loosen the FDR threshold, disable the ",
                 tags$em("FDR-significant only"),
                 " toggle, or widen the name filter.")
        ))
      }
      dims <- pathway_summary_dim()
      tags$div(style = "max-width: 100%; overflow-x: auto;",
        plotOutput(ns("pathway_summary_plot"),
                   width  = paste0(round(dims$width),  "px"),
                   height = paste0(round(dims$height), "px"))
      )
    })

    output$pathway_summary_plot <- renderPlot({
      long <- pathway_long_filt()
      req(long, nrow(long) > 0)
      dims <- pathway_summary_dim()
      gt <- build_pathway_summary_gtable(
        long,
        sort_choice = input$pathway_summary_sort %||% "significance",
        font_size   = input$plot_font_size_pathway %||% 14,
        point_size  = input$plot_point_size_pathway %||% 5,
        theme_fn    = enr_theme_fn(input$plot_theme_pathway),
        title       = input$plot_title_pathway %||% "",
        panel_h_pt  = dims$panel_h_pt,
        left_pad_pt = dims$left_pad_pt
      )
      if (!is.null(gt)) grid::grid.draw(gt)
    })

    # Sync download width/height with on-screen dims (same idiom as
    # the DrugTargetor Summary observer). Converts to the current unit.
    observeEvent(pathway_summary_dim(), {
      dims <- pathway_summary_dim()
      if (is.null(dims$width) || !(dims$width > 100 && dims$height < 10000)) return()
      u   <- input$dl_units_pathway %||% "in"
      dpi <- input$dl_dpi_pathway   %||% 300
      w   <- .convert_dim(dims$width  / 72, "in", u, dpi = dpi)
      h   <- .convert_dim(dims$height / 72, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "dl_width_pathway",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "dl_height_pathway", value = round(h, rd))
    })

    dl_units_prev_pathway <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units_pathway",
                           width_id = "dl_width_pathway",
                           height_id = "dl_height_pathway",
                           prev_val = dl_units_prev_pathway,
                           dpi_id   = "dl_dpi_pathway",
                           default_dpi = 300)

    output$download_plot_pathway <- downloadHandler(
      filename = function() {
        sprintf("pathway_enrichment_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format_pathway %||% "png")
      },
      content = function(file) {
        long <- pathway_long_filt()
        req(long, nrow(long) > 0)
        dims <- pathway_summary_dim()
        gt <- build_pathway_summary_gtable(
          long,
          sort_choice = input$pathway_summary_sort %||% "significance",
          font_size   = input$plot_font_size_pathway %||% 14,
          point_size  = input$plot_point_size_pathway %||% 5,
          theme_fn    = enr_theme_fn(input$plot_theme_pathway),
          title       = input$plot_title_pathway %||% "",
          panel_h_pt  = dims$panel_h_pt,
          left_pad_pt = dims$left_pad_pt
        )
        open_plot_device(file,
          fmt   = input$dl_format_pathway %||% "png",
          w     = input$dl_width_pathway  %||% 12,
          h     = input$dl_height_pathway %||% 8,
          units = input$dl_units_pathway  %||% "in",
          dpi   = input$dl_dpi_pathway    %||% 300)
        if (!is.null(gt)) grid::grid.draw(gt) else grid::grid.text("No pathway data.")
        grDevices::dev.off()
      }
    )

    # -------- Pathway Summary heatmap (Multi-GWAS Summary sub-tab) --------
    # Same shape as the single-GWAS Summary but pooled across every primary
    # in the bundle with a GWAS facet dimension. FDR remains per-primary
    # (pooled across gmts / panels within each primary at bundle-write time).

    pathway_long_multi_full <- reactive({
      req(gwas_data())
      gs <- if (!is.null(selected_gwas_multi)) selected_gwas_multi() else selected_gwas()
      build_pathway_long_multi(gwas_data(), gs)
    })

    output$pathway_summary_multi_gmt_ui <- renderUI({
      long <- pathway_long_multi_full()
      if (is.null(long) || nrow(long) == 0) return(NULL)
      choices <- sort(unique(long$Gmt))
      selectInput(ns("pathway_summary_multi_gmt"),
                  "Include these gmts:",
                  choices = choices, selected = choices, multiple = TRUE)
    })

    output$pathway_summary_multi_method_ui <- renderUI({
      long <- pathway_long_multi_full()
      if (is.null(long) || nrow(long) == 0) return(NULL)
      choices <- unique(long$Method)
      selectInput(ns("pathway_summary_multi_method"),
                  "Include these methods:",
                  choices = choices, selected = choices, multiple = TRUE)
    })

    output$pathway_summary_multi_panel_ui <- renderUI({
      long <- pathway_long_multi_full()
      if (is.null(long) || nrow(long) == 0) return(NULL)
      panels <- sort(unique(long[Method != "MAGMA", Panel]))
      if (length(panels) == 0L) return(NULL)
      selectInput(ns("pathway_summary_multi_panel"),
                  "Include TWAS panels:",
                  choices = panels, selected = panels, multiple = TRUE)
    })

    pathway_long_multi_filt <- reactive({
      long <- pathway_long_multi_full()
      if (is.null(long) || nrow(long) == 0) return(long)

      m <- input$pathway_summary_multi_method
      if (!is.null(m) && length(m) > 0) long <- long[Method %in% m]
      g <- input$pathway_summary_multi_gmt
      if (!is.null(g) && length(g) > 0) long <- long[Gmt %in% g]
      p <- input$pathway_summary_multi_panel
      if (!is.null(p) && length(p) > 0) {
        long <- long[Method == "MAGMA" | Panel %in% p]
      }
      thr <- input$pathway_summary_multi_fdr %||% 0.05
      if (isTRUE(as.logical(input$pathway_summary_multi_fdr_only))) {
        sig_names <- unique(long[!is.na(P.FDR) & P.FDR < thr, Name])
        long <- long[Name %in% sig_names]
      }
      needle <- trimws(input$pathway_summary_multi_name %||% "")
      if (nzchar(needle)) {
        long <- long[grepl(needle, Name, ignore.case = TRUE)]
      }
      if (nrow(long) == 0) return(long)

      top_n <- input$pathway_summary_multi_top_n %||% 30
      agg <- long[, .(min_fdr = suppressWarnings(min(P.FDR, na.rm = TRUE))),
                  by = Name]
      agg[is.infinite(min_fdr), min_fdr := NA_real_]
      keep <- agg[order(min_fdr, na.last = TRUE), head(Name, top_n)]
      long <- long[Name %in% keep]
      # Relabel GWAS facets with human-readable labels for display.
      if (nrow(long) > 0) {
        lut <- gwas_labels(gwas_data())
        long[, GWAS := unname(ifelse(GWAS %in% names(lut), lut[GWAS], GWAS))]
      }
      long
    })

    # Multi-GWAS dim calc: facets are `GWAS × Method` so we synthesise a
    # combined facet column to hand to calc_plot_dims (which takes one
    # facet_col). The exact per-facet width doesn't matter for the height
    # decision, which is what actually drives row spacing.
    pathway_summary_multi_dim <- reactive({
      long <- pathway_long_multi_filt()
      if (is.null(long) || nrow(long) == 0) {
        return(list(height = 400, width = 700, panel_h_pt = 200, left_pad_pt = 0))
      }
      df <- as.data.frame(long)
      df$.facet <- paste(df$GWAS, df$Method, sep = "\n")
      calc_plot_dims(df,
                     y_col = "Name", x_col = "Panel", facet_col = ".facet",
                     font_size = input$plot_font_size_pathway_multi %||% 14,
                     min_height = 350, min_panel_h_pt = 200)
    })

    output$pathway_summary_multi_plot_ui <- renderUI({
      long <- pathway_long_multi_filt()
      if (is.null(long) || nrow(long) == 0) {
        return(tags$div(
          class = "well",
          style = "max-width: 720px; margin-top: 12px;",
          tags$p(tags$b("No pathways to plot."),
                 " Loosen the FDR threshold, disable the ",
                 tags$em("FDR-significant only"),
                 " toggle, or widen the name filter.")
        ))
      }
      dims <- pathway_summary_multi_dim()
      tags$div(style = "max-width: 100%; overflow-x: auto;",
        plotOutput(ns("pathway_summary_multi_plot"),
                   width  = paste0(round(dims$width),  "px"),
                   height = paste0(round(dims$height), "px"))
      )
    })

    output$pathway_summary_multi_plot <- renderPlot({
      long <- pathway_long_multi_filt()
      req(long, nrow(long) > 0)
      dims <- pathway_summary_multi_dim()
      gt <- build_pathway_summary_multi_gtable(
        long,
        sort_choice = input$pathway_summary_multi_sort %||% "significance",
        font_size   = input$plot_font_size_pathway_multi %||% 14,
        point_size  = input$plot_point_size_pathway_multi %||% 5,
        theme_fn    = enr_theme_fn(input$plot_theme_pathway_multi),
        title       = input$plot_title_pathway_multi %||% "",
        panel_h_pt  = dims$panel_h_pt,
        left_pad_pt = dims$left_pad_pt
      )
      if (!is.null(gt)) grid::grid.draw(gt)
    })

    observeEvent(pathway_summary_multi_dim(), {
      dims <- pathway_summary_multi_dim()
      if (is.null(dims$width) || !(dims$width > 100 && dims$height < 10000)) return()
      u   <- input$dl_units_pathway_multi %||% "in"
      dpi <- input$dl_dpi_pathway_multi   %||% 300
      w   <- .convert_dim(dims$width  / 72, "in", u, dpi = dpi)
      h   <- .convert_dim(dims$height / 72, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "dl_width_pathway_multi",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "dl_height_pathway_multi", value = round(h, rd))
    })

    dl_units_prev_pathway_multi <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units_pathway_multi",
                           width_id = "dl_width_pathway_multi",
                           height_id = "dl_height_pathway_multi",
                           prev_val = dl_units_prev_pathway_multi,
                           dpi_id   = "dl_dpi_pathway_multi",
                           default_dpi = 300)

    output$download_plot_pathway_multi <- downloadHandler(
      filename = function() {
        sprintf("pathway_enrichment_multi_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format_pathway_multi %||% "png")
      },
      content = function(file) {
        long <- pathway_long_multi_filt()
        req(long, nrow(long) > 0)
        dims <- pathway_summary_multi_dim()
        gt <- build_pathway_summary_multi_gtable(
          long,
          sort_choice = input$pathway_summary_multi_sort %||% "significance",
          font_size   = input$plot_font_size_pathway_multi %||% 14,
          point_size  = input$plot_point_size_pathway_multi %||% 5,
          theme_fn    = enr_theme_fn(input$plot_theme_pathway_multi),
          title       = input$plot_title_pathway_multi %||% "",
          panel_h_pt  = dims$panel_h_pt,
          left_pad_pt = dims$left_pad_pt
        )
        open_plot_device(file,
          fmt   = input$dl_format_pathway_multi %||% "png",
          w     = input$dl_width_pathway_multi  %||% 12,
          h     = input$dl_height_pathway_multi %||% 8,
          units = input$dl_units_pathway_multi  %||% "in",
          dpi   = input$dl_dpi_pathway_multi    %||% 300)
        if (!is.null(gt)) grid::grid.draw(gt) else grid::grid.text("No pathway data.")
        grDevices::dev.off()
      }
    )

    #######
    # Prepare data for drug-specific association tables
    #######

    # MAGMA per-drug table (row-selectable when the MAGMA per-gene evidence block
    # is present, so a click opens the drug's member-gene drill-down below).
    drug_magma_tbl <- reactive({
      req(gwas_data(), selected_gwas())
      tmp<-gd_read(gwas_data(), selected_gwas(), "tx/drug")$magma
      if(is.null(tmp)) return(NULL)
      tmp<-as.data.frame(tmp)
      tmp$BETA<-round(tmp$BETA,3); tmp$SE<-round(tmp$SE,3)
      if ("ChEMBL" %in% names(tmp) && "Name" %in% names(tmp)) tmp$ChEMBL <- .chembl_search_link(tmp$Name)
      cols<-intersect(c("Name","ATC Description","N Genes","BETA","SE","P","P.FDR","ChEMBL"), names(tmp))
      tmp[, cols, drop = FALSE]
    })
    output$tx_drug_magma_table<-DT::renderDataTable({
      .tx_gsea_datatable(drug_magma_tbl(),
                         selectable = isTRUE(has_magma_evidence(gwas_data(), selected_gwas())),
                         selection_mode = 'multiple')
    })

    output$tx_drug_gcsc_table<-renderDataTable({
      req(gwas_data(), selected_gwas())
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[4];",
        "  $('td:eq(4)', row).html(x.toExponential(2));",
        "  var y = data[5];",
        "  $('td:eq(5)', row).html(y.toExponential(2));",
        "}"
      )

      tmp<-gd_read(gwas_data(), selected_gwas(), "tx/drug")$gcsc
      if(is.null(tmp)) return(NULL)
      tmp$Enrichment<-round(tmp$Enrichment, 3)
      tmp$SE<-round(tmp$SE, 3)
      tmp$Z<-round(tmp$Z, 3)
      if ("ChEMBL" %in% names(tmp) && "Name" %in% names(tmp)) {
        tmp$ChEMBL <- .chembl_search_link(tmp$Name)
      }

      datatable(
        tmp,
        rownames = F, selection = "none",
        options = list(# Apply javascript for P value column
          rowCallback = JS(js),
          # Centre column contents and fix width of Pvalue column
          columnDefs = list(
            list(className = 'dt-center', targets = '_all'),
            list(width = '60px', targets = 4:5)
          )),
        escape = FALSE
      )
    })

    # Shared DT builder for the drug/ATC TWAS-GSEA tables: single-row selection
    # (drives the inline evidence panel) + scientific-notation P / P.FDR.
    # Row selection is only enabled when per-gene evidence is available in the
    # bundle (older packages predate it); otherwise clicking a row must do nothing.
    evidence_available <- reactive({
      req(gwas_data(), selected_gwas())
      !is.null(get_evidence_block(gwas_data(), selected_gwas()))
    })

    .tx_gsea_datatable <- function(df, selectable = FALSE, selection_mode = 'single'){
      if (is.null(df) || nrow(df) == 0) return(NULL)
      pidx <- which(names(df) == "P") - 1L
      fidx <- which(names(df) == "P.FDR") - 1L
      js <- c("function(row, data, displayNum, index){",
              if (length(pidx)) sprintf("  $('td:eq(%d)', row).html(Number(data[%d]).toExponential(2));", pidx, pidx),
              if (length(fidx)) sprintf("  $('td:eq(%d)', row).html(Number(data[%d]).toExponential(2));", fidx, fidx),
              "}")
      DT::datatable(df, rownames = FALSE,
        selection = if (isTRUE(selectable)) list(mode = selection_mode, target = 'row') else 'none',
        options = list(rowCallback = JS(js),
          columnDefs = list(list(className = 'dt-center', targets = '_all'))),
        escape = FALSE)
    }

    # Per-drug TWAS-GSEA table DATA (shared by the table render and the inline
    # evidence panel, so a selected row index maps to the same row).
    drug_twas_tbl <- function(slot){
      req(gwas_data(), selected_gwas())
      tmp<-gd_read(gwas_data(), selected_gwas(), "tx/drug")[[slot]]
      if(is.null(tmp)) return(NULL)
      tmp<-as.data.frame(tmp)
      tmp$Estimate<-round(tmp$Estimate, 3); tmp$SE<-round(tmp$SE, 3)
      if ("ChEMBL" %in% names(tmp) && "Name" %in% names(tmp)) tmp$ChEMBL <- .chembl_search_link(tmp$Name)
      keep <- intersect(c('Name','Panel','N Genes','Estimate','SE','Direction',
                          'P','P.FDR','ATC Code','ATC Description','ChEMBL'), names(tmp))
      tmp <- tmp[, keep, drop = FALSE]
      if ("Direction" %in% names(tmp)) tmp$Direction <- direction_display(tmp$Direction)
      tmp
    }
    drug_tbl_dir    <- reactive(drug_twas_tbl('twas_gsea'))
    drug_tbl_nondir <- reactive(drug_twas_tbl('twas_gsea_nondir'))

    output$tx_drug_twas_gsea_table<-DT::renderDataTable({ .tx_gsea_datatable(drug_tbl_dir(), selectable = isTRUE(evidence_available())) })
    output$tx_drug_twas_gsea_nondir_table<-DT::renderDataTable({ .tx_gsea_datatable(drug_tbl_nondir()) })

    #######
    # Prepare data for drug enrichment plot
    #######

    tx_drug_summary_data <- reactive({
      req(gwas_data(), selected_gwas())
      build_drug_summary_data(gwas_data(), selected_gwas())
    })

    tx_drug_summary_data_filtered<-reactive({
      req(input$conf_only_drug, input$selected_methods_drug)
      all_gs<-tx_drug_summary_data()

      # Filter results table by user specified methods
      all_gs<-all_gs[all_gs$Method %in% input$selected_methods_drug,]

      # Filter results table by user specified expression (applies to both directional and non-directional TWAS-GSEA)
      gsea_rows <- grepl('^TWAS-GSEA', all_gs$Method)
      if(any(gsea_rows)){
        all_gs<-all_gs[!(gsea_rows & !(all_gs$Panel %in% input$selected_expr_panels_drug)),]
      }

      # Insert NA rows for all panels and methods so when filtering by drug, all selected panels and methods remain
      na_rows<-all_gs[!(duplicated(paste0(all_gs$Panel, all_gs$Method))),]
      na_rows$Name<-'Placeholder'
      na_rows$`ATC Code`<-'Placeholder'
      na_rows$Z<-NA
      na_rows$P<-NA
      na_rows$P.FDR<-NA

      all_gs<-rbind(na_rows, all_gs)

      # Filter results table if user specifies high confidence genes only
      if(input$conf_only_drug){
        hc_drugs<-all_gs$Name[
          which(
            (all_gs$Method == 'TWAS-GSEA' & all_gs$P.FDR < 0.05) |
              (all_gs$Method == 'TWAS-GSEA (non-dir)' & all_gs$P.FDR < 0.05 & all_gs$Z > 0) |
              (all_gs$Method == 'MAGMA' & all_gs$P.FDR < 0.05 & all_gs$Z > 0) |
              (all_gs$Method == 'GCSC' & all_gs$P.FDR < 0.05 & all_gs$Z > 0)
          )]

        all_gs<-all_gs[all_gs$Name %in% c(hc_drugs,'Placeholder'),]
      }

      input_drugs <- unlist(strsplit(input$drugInput_drug, "[, ]"))
      selected_drugs <- input_drugs[input_drugs != ""]

      input_atc <- unlist(strsplit(input$atcInput_drug, "[, ]"))
      selected_atc <- input_atc[input_atc != ""]

      if(length(selected_drugs) > 0){
        if(sum(grepl(paste(selected_drugs, collapse='|'), all_gs$Name, ignore.case = T)) > 0){
          selected_drugs<-c(selected_drugs, 'Placeholder')
          all_gs<-all_gs[grepl(paste(selected_drugs, collapse='|'), all_gs$Name, ignore.case = T) & !is.na(all_gs$Name),]
        } else {
          all_gs<-data.frame(matrix(nrow=0, ncol=5))
        }
      }

      if(length(selected_atc) > 0){
        if(sum(grepl(paste(selected_atc, collapse='|'), all_gs$`ATC Code`, ignore.case = T)) > 0){
          selected_atc<-c(selected_atc, 'Placeholder')
          all_gs<-all_gs[grepl(paste(selected_atc, collapse='|'), all_gs$`ATC Code`, ignore.case = T) & !is.na(all_gs$`ATC Code`),]
        } else {
          all_gs<-data.frame(matrix(nrow=0, ncol=5))
        }
      }

      return(all_gs)
    }) %>% debounce(1000)

    # Identify number of drugs
    plot_dim_drug<-reactive({
      all_gs<-tx_drug_summary_data_filtered()
      # `min_height = 350` reserves overall device height. `min_panel_h_pt
      # = 200` floors the panel row so the two stacked colourbar legends
      # (centred on the panel) don't clip even when only a handful of
      # drugs are visible — row spacing spreads slightly in that
      # edge case, in exchange for a fully-visible legend.
      calc_plot_dims(all_gs, y_col = "Name", x_col = "Panel", facet_col = "Method",
                     font_size = input$plot_font_size_drug %||% 14,
                     min_height = 350, min_panel_h_pt = 200)
    })

    observeEvent(tx_drug_summary_data_filtered(), {
      tmp<-tx_drug_summary_data_filtered()
      choices<-'All - Z'
      if(any(tmp$Method == 'MAGMA')){
        choices<-c(choices, 'MAGMA - Z')
      }
      if(any(tmp$Method == 'GCSC')){
        choices<-c(choices, 'GCSC - Z')
      }
      if(any(tmp$Method == 'TWAS-GSEA')){
        choices<-c(choices, 'TWAS-GSEA - Z')
      }
      if(any(tmp$Method == 'TWAS-GSEA (non-dir)')){
        choices<-c(choices, 'TWAS-GSEA (non-dir) - Z')
      }
      if(length(unique(tmp$Method)) == 1){
        choices<-choices[choices != 'All - Z']
      }
      choices<-c(choices, 'Alphabetical')

      updateSelectInput(session, "selected_sort_drug", choices = choices, selected=choices[1])
    })

    output$tx_drug_plot <- renderPlot({
      all_gs <- tx_drug_summary_data_filtered()
      if (plot_dim_drug()[['height']] >= 10000 || nrow(all_gs) == 0) return(NULL)
      gt <- build_tx_drug_gtable(
        all_gs = all_gs,
        sort_choice = input$selected_sort_drug %||% "Alphabetical",
        font_size = input$plot_font_size_drug %||% 14,
        point_size = input$plot_point_size_drug %||% 5,
        theme_fn = enr_theme_fn(input$plot_theme_drug),
        title = input$plot_title_drug %||% "",
        panel_h_pt = plot_dim_drug()[['panel_h_pt']],
        left_pad_pt = plot_dim_drug()[['left_pad_pt']]
      )
      if (!is.null(gt)) grid::grid.draw(gt)
    })

    # Keep download width/height in sync with the on-screen plot so the
    # default download matches the current window. User overrides get
    # replaced whenever the on-screen dims change.
    observeEvent(plot_dim_drug(), {
      dims <- plot_dim_drug()
      if (!(dims$width > 100 && dims$height < 10000)) return()
      u   <- input$dl_units_drug %||% "in"
      dpi <- input$dl_dpi_drug   %||% 300
      w   <- .convert_dim(dims$width  / 72, "in", u, dpi = dpi)
      h   <- .convert_dim(dims$height / 72, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "dl_width_drug",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "dl_height_drug", value = round(h, rd))
    })

    dl_units_prev_drug <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units_drug",
                           width_id = "dl_width_drug",
                           height_id = "dl_height_drug",
                           prev_val = dl_units_prev_drug,
                           dpi_id   = "dl_dpi_drug",
                           default_dpi = 300)

    output$download_plot_drug <- downloadHandler(
      filename = function() {
        sprintf("drug_enrichment_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format_drug %||% "png")
      },
      content = function(file) {
        gt <- build_tx_drug_gtable(
          all_gs = tx_drug_summary_data_filtered(),
          sort_choice = input$selected_sort_drug %||% "Alphabetical",
          font_size = input$plot_font_size_drug %||% 14,
          point_size = input$plot_point_size_drug %||% 5,
          theme_fn = enr_theme_fn(input$plot_theme_drug),
          title = input$plot_title_drug %||% "",
          panel_h_pt = plot_dim_drug()[['panel_h_pt']],
          left_pad_pt = plot_dim_drug()[['left_pad_pt']]
        )
        open_plot_device(file,
          fmt   = input$dl_format_drug %||% "png",
          w     = input$dl_width_drug  %||% 12,
          h     = input$dl_height_drug %||% 8,
          units = input$dl_units_drug  %||% "in",
          dpi   = input$dl_dpi_drug    %||% 300)
        if (!is.null(gt)) grid::grid.draw(gt)
        grDevices::dev.off()
      }
    )

    output$tx_drug_plot.ui <- renderUI({
      filtered <- tx_drug_summary_data_filtered()
      has_real <- any(filtered$Name != 'Placeholder')
      if(plot_dim_drug()[['height']] < 10000 && has_real){
        tagList(
          plotOutput(ns("tx_drug_plot"), height = plot_dim_drug()[['height']], width=plot_dim_drug()[['width']]),
          tags$div(style = "max-width: 800px; font-size: 0.9em; margin-top: 10px;",
            tags$b("Figure legend. "),
            "Each point shows a drug-enrichment Z-score for one method/expression-panel combination. ",
            tags$b("Directional TWAS-GSEA"), " uses a diverging palette on the Match Z-score (= -Reversal_Z): ",
            tags$span(style = "color:#0066FF;", tags$b("blue")), " (positive Match Z) indicates the drug-target signature ",
            tags$i("matches"), " the trait's TWAS signature, and ",
            tags$span(style = "color:#FF0000;", tags$b("red")), " (negative Match Z) indicates the drug-target signature is ",
            tags$i("opposite"), " to the trait's signature. ",
            tags$b("MAGMA, GCSC, and non-directional TWAS-GSEA"), " use a sequential white-to-",
            tags$span(style = "color:#00CC66;", tags$b("green")),
            " palette: green indicates that genes targeted by the drug are enriched for the trait's association signal (no direction-of-effect interpretation). ",
            "Hollow black circles mark nominally significant results (P < 0.05); black squares mark FDR-significant results (FDR < 0.05)."
          )
        )
      } else {
        NULL
      }
    })

    output$message_too_large_drug <- renderUI({
      if(plot_dim_drug()[['height']] > 10000){
        HTML(sprintf(
          "<div style='color: red;'>%s</div>",
          "Plot is too large. Restrict to significant drugs or specify a list of drugs."
        ))
      }
    })

    output$message_no_drugs_drug <- renderUI({
      filtered <- tx_drug_summary_data_filtered()
      real_drugs <- filtered$Name[filtered$Name != 'Placeholder']
      if (length(real_drugs) == 0 && isTRUE(as.logical(input$conf_only_drug))) {
        return(HTML(paste0(
          "<div style='color: #666; font-style: italic; margin: 10px 0;'>",
          "No FDR-significant drugs match your current filters. ",
          "Set <b>Show FDR-significant drugs only</b> to <b>False</b> to see all results, ",
          "or broaden the method / panel / drug / ATC filters.",
          "</div>"
        )))
      }
      if (length(real_drugs) == 0) {
        return(HTML(sprintf(
          "<div style='color: red;'>%s</div>",
          "No drugs match your current filters. Try broadening the method / panel / drug / ATC filters."
        )))
      }
    })

    #######
    # Prepare data for atc-specific association tables
    #######

    # Fallback ATC source before the radio initialises (and for legacy-only bundles that
    # have no VIF/GLS blocks): the first method actually present, so results still render.
    atc_default_src <- reactive({
      req(gwas_data(), selected_gwas())
      default_atc_source(gwas_data(), selected_gwas())
    })

    # MAGMA ATC table data (retains ATC Code + Level for the row-click drill-down;
    # source-aware: VIF/GLS under 'vif'/'gls', competitive Wilcoxon under 'legacy').
    atc_magma_tbl <- reactive({
      req(gwas_data(), selected_gwas())
      src <- input$atc_source %||% atc_default_src()
      if (src %in% c("vif", "gls")) {
        lvl <- input$atc_level %||% "L3"
        blk <- if (src == "vif") "tx/atc_vif_magma" else "tx/atc_gls_magma"
        tmp <- gd_read(gwas_data(), selected_gwas(), blk)
        if (is.null(tmp)) return(NULL)
        if ("Level" %in% names(tmp)) tmp <- tmp[tmp$Level == lvl, ]
        if (nrow(tmp) == 0) return(NULL)
        tmp <- as.data.frame(tmp)
        tmp$Name <- paste0(tmp$`ATC Code`, ': ', tmp$`ATC Description`)
        tmp$Estimate <- round(tmp$Estimate, 3)
        keep <- intersect(c('Name','ATC Code','Level','N Drugs','Estimate','Direction','P','P.FDR'), names(tmp))
        return(tmp[, keep, drop = FALSE])
      }
      lvl <- input$atc_level %||% "L3"
      tmp <- gd_read(gwas_data(), selected_gwas(), "tx/atc")$magma
      if (is.null(tmp)) return(NULL)
      tmp <- as.data.frame(tmp)
      # MAGMA Wilcoxon carries a Level column (L2/L3/L4) post-change; filter to the selected
      # level. Pre-change bundles have no Level -> L3 only.
      if ("Level" %in% names(tmp)) tmp <- tmp[tmp$Level == lvl, , drop = FALSE]
      else { if (!identical(lvl, "L3")) return(NULL); tmp$Level <- "L3" }
      if (nrow(tmp) == 0) return(NULL)
      tmp$Name <- paste0(tmp$`ATC Code`, ': ', tmp$`ATC Description`)
      keep <- intersect(c('Name','ATC Code','Level','N Drugs','P','P.FDR'), names(tmp))
      tmp[, keep, drop = FALSE]
    })

    # Source-aware ATC level selector: offers only the levels the chosen test actually has
    # (VIF-OLS/GLS L2/L3/L4; Wilcoxon L2/L3/L4 on new bundles, L3 only on old ones / GCSC).
    # Re-rendering on source change clamps the level to an available one, so switching tests
    # never leaves a stale level that shows an empty table.
    output$atc_level_ui <- renderUI({
      req(gwas_data(), parent_selected_gwas())
      src  <- input$atc_source %||% default_atc_source(gwas_data(), parent_selected_gwas())
      lvls <- atc_levels_for_source(gwas_data(), parent_selected_gwas(), src)
      selectInput(ns("atc_level"), "ATC level:", choices = lvls,
                  selected = if ("L3" %in% lvls) "L3" else lvls[1])
    })
    output$tx_atc_magma_table<-DT::renderDataTable({
      drugs_ok <- !is.null(safe_access(gd_read(gwas_data(), selected_gwas(), "tx/drug"), "magma"))
      .tx_gsea_datatable(.atc_tbl_display(atc_magma_tbl()), selectable = isTRUE(drugs_ok))
    })

    output$tx_atc_gcsc_table<-renderDataTable({
      req(gwas_data(), selected_gwas())
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[2];",
        "  $('td:eq(2)', row).html(x.toExponential(2));",
        "  var y = data[3];",
        "  $('td:eq(3)', row).html(y.toExponential(2));",
        "}"
      )

      tmp<-gd_read(gwas_data(), selected_gwas(), "tx/atc")$gcsc
      if(is.null(tmp)) return(NULL)
      tmp$Name<-paste0(tmp$`ATC Code`,': ',tmp$`ATC Description`)
      tmp<-tmp[,c('Name','N Drugs','P','P.FDR'), with=F]

      datatable(
        tmp,
        rownames = F, selection = "none",
        options = list(# Apply javascript for P value column
          rowCallback = JS(js),
          # Centre column contents and fix width of Pvalue column
          columnDefs = list(
            list(className = 'dt-center', targets = 0:3),
            list(width = '60px', targets = 2:3)
          )),
        escape = FALSE
      )
    })

    # ATC TWAS-GSEA table DATA, honouring the shared ATC control bar: the model-based
    # test (VIF-OLS or GLS) filtered to the chosen level, or the legacy per-drug Wilcoxon
    # (L3 only). Keeps ATC Code / Panel / Level so a selected row maps to its
    # per-gene evidence. Shared by the render and the inline evidence panel.
    atc_twas_tbl <- function(slot){
      req(gwas_data(), selected_gwas())
      src <- input$atc_source %||% atc_default_src()
      lvl <- input$atc_level  %||% "L3"
      if (slot == "twas_gsea" && src %in% c("vif", "gls")) {
        # Recommended: TWAS-GSEA drug-level VIF-OLS / GLS (directional, per panel).
        blk <- if (src == "vif") "tx/atc_vif" else "tx/atc_gls"
        tmp <- gd_read(gwas_data(), selected_gwas(), blk)
        if (!is.null(tmp) && "Level" %in% names(tmp)) tmp <- tmp[tmp$Level == lvl, ]
      } else {
        # Legacy competitive Wilcoxon (directional slot under 'legacy'; nondir always Wilcoxon).
        # Post-change blocks carry a Level column -> filter to the selected level; pre-change
        # blocks are L3 only, so show them only on an L3 view.
        tmp <- gd_read(gwas_data(), selected_gwas(), "tx/atc")[[slot]]
        if (!is.null(tmp) && "Level" %in% names(tmp)) tmp <- tmp[tmp$Level == lvl, ]
        else if (!is.null(tmp) && !identical(lvl, "L3")) tmp <- NULL
      }
      if (is.null(tmp) || nrow(tmp) == 0) return(NULL)
      tmp <- as.data.frame(tmp)
      tmp$Name <- paste0(tmp$`ATC Code`, ': ', tmp$`ATC Description`)
      tmp$Estimate <- round(tmp$Estimate, 3)
      if (all(c("CI_lo","CI_hi") %in% names(tmp)))
        tmp$`95% CI` <- sprintf("[%.2f, %.2f]", tmp$CI_lo, tmp$CI_hi)   # GLS coefficient CI
      ncol_name <- if ("N Genes" %in% names(tmp)) "N Genes" else if ("N Drugs" %in% names(tmp)) "N Drugs" else NULL
      keep <- intersect(c("Name","Panel","ATC Code","Level", ncol_name,
                          "Estimate","95% CI","Direction","P","P.FDR"), names(tmp))
      tmp <- tmp[, keep, drop = FALSE]
      if ("Direction" %in% names(tmp)) tmp$Direction <- direction_display(tmp$Direction)
      tmp
    }
    atc_tbl_dir    <- reactive(atc_twas_tbl('twas_gsea'))
    atc_tbl_nondir <- reactive(atc_twas_tbl('twas_gsea_nondir'))

    # Display copy hides the lookup-only columns (ATC Code, Level).
    .atc_tbl_display <- function(df){
      if (is.null(df)) return(NULL)
      df[, setdiff(names(df), c("ATC Code","Level")), drop = FALSE]
    }
    output$tx_atc_twas_gsea_table<-DT::renderDataTable({ .tx_gsea_datatable(.atc_tbl_display(atc_tbl_dir()), selectable = isTRUE(evidence_available())) })
    output$tx_atc_twas_gsea_nondir_table<-DT::renderDataTable({ .tx_gsea_datatable(.atc_tbl_display(atc_tbl_nondir())) })

    #######
    # Prepare data for atc enrichment plot
    #######

    tx_atc_summary_data <- reactive({
      req(gwas_data(), selected_gwas())
      build_atc_summary_data(gwas_data(), selected_gwas(),
                             level = input$atc_level %||% "L3",
                             atc_source = input$atc_source %||% atc_default_src())
    })

    tx_atc_summary_data_filtered<-reactive({
      req(input$conf_only_atc, input$selected_methods_atc)
      all_gs_atc<-tx_atc_summary_data()

      # Filter results table by user specified methods
      all_gs_atc<-all_gs_atc[all_gs_atc$Method %in% input$selected_methods_atc,]

      # Filter results table by user specified expression
      gsea_rows_atc <- grepl('^TWAS-GSEA', all_gs_atc$Method)
      if(any(gsea_rows_atc)){
        all_gs_atc<-all_gs_atc[!(gsea_rows_atc & !(all_gs_atc$Panel %in% input$selected_expr_panels_atc)),]
      }

      # Insert NA rows for all panels and methods so when filtering by atc, all selected panels and methods remain
      na_rows<-all_gs_atc[!(duplicated(paste0(all_gs_atc$Panel, all_gs_atc$Method))),]
      na_rows$Name<-'Placeholder'
      na_rows$Z<-NA
      na_rows$FDR_Sig<-NA
      na_rows$Nom_Sig<-NA

      all_gs_atc<-rbind(na_rows, all_gs_atc)

      # Filter results table if user specifies high confidence genes only.
      # Method-agnostic (labels vary by source, e.g. 'TWAS-GSEA (GLS)',
      # 'MAGMA (Wilcoxon)'): keep a class that is FDR-significant in any method —
      # for the directional TWAS-GSEA tests either direction counts; for the
      # non-directional / positive-only methods require an enriched (Z > 0) hit.
      if(input$conf_only_atc){
        dir_m <- grepl('TWAS-GSEA', all_gs_atc$Method) & !grepl('non-dir', all_gs_atc$Method)
        hc_atc<-all_gs_atc$Name[
          which(all_gs_atc$FDR_Sig & (dir_m | all_gs_atc$Z > 0))]

        all_gs_atc<-all_gs_atc[all_gs_atc$Name %in% c(hc_atc,'Placeholder'),]
      }

      input_atcs <- unlist(strsplit(input$atcInput_atc, "[, ]"))
      selected_atcs <- input_atcs[input_atcs != ""]

      if(length(selected_atcs) > 0){
        if(sum(grepl(paste(selected_atcs, collapse='|'), all_gs_atc$Name, ignore.case = T)) > 0){
          selected_atcs<-c(selected_atcs, 'Placeholder')
          all_gs_atc<-all_gs_atc[grepl(paste(selected_atcs, collapse='|'), all_gs_atc$Name, ignore.case = T) & !is.na(all_gs_atc$Name),]
        } else {
          all_gs_atc<-data.frame(matrix(nrow=0, ncol=5))
        }
      }

      return(all_gs_atc)
    }) %>% debounce(1000)

    # Identify number of atcs
    plot_dim_atc<-reactive({
      all_gs_atc<-tx_atc_summary_data_filtered()
      # Truncate long ATC names to match what the plot displays
      long <- nchar(all_gs_atc$Name) > 30
      all_gs_atc$Name[long] <- paste0(substr(all_gs_atc$Name[long], 1, 27), '...')
      # Same rationale as plot_dim_drug — reserve device height for the
      # stacked colourbar legends and floor the panel row so they don't
      # clip when only a few ATC classes are visible.
      calc_plot_dims(all_gs_atc, y_col = "Name", x_col = "Panel", facet_col = "Method",
                     font_size = input$plot_font_size_atc %||% 14,
                     min_height = 350, min_panel_h_pt = 200)
    })

    # When the ATC source (GLS / legacy) or level changes, the set of methods in
    # the summary data changes too — refresh the "Include results from these
    # methods" choices so the Wilcoxon methods are selectable under the legacy
    # source (and only the GLS methods under GLS).
    observeEvent(tx_atc_summary_data(), {
      ms <- unique(tx_atc_summary_data()$Method)
      updateSelectInput(session, "selected_methods_atc", choices = ms, selected = ms)
    }, ignoreNULL = FALSE)

    observeEvent(tx_atc_summary_data_filtered(), {
      tmp<-tx_atc_summary_data_filtered()
      ms <- unique(tmp$Method)
      choices <- c('All - Z', paste0(ms, ' - Z'))
      if(length(ms) == 1){
        choices<-choices[choices != 'All - Z']
      }
      choices<-c(choices, 'Alphabetical')

      updateSelectInput(session, "selected_sort_atc", choices = choices, selected=choices[1])
    })

    output$tx_atc_plot <- renderPlot({
      all_gs_atc <- tx_atc_summary_data_filtered()
      if (plot_dim_atc()[['height']] >= 10000 || nrow(all_gs_atc) == 0) return(NULL)
      gt <- build_tx_atc_gtable(
        all_gs_atc = all_gs_atc,
        sort_choice = input$selected_sort_atc %||% "Alphabetical",
        font_size = input$plot_font_size_atc %||% 14,
        point_size = input$plot_point_size_atc %||% 5,
        theme_fn = enr_theme_fn(input$plot_theme_atc),
        title = input$plot_title_atc %||% "",
        panel_h_pt = plot_dim_atc()[['panel_h_pt']],
        left_pad_pt = plot_dim_atc()[['left_pad_pt']]
      )
      if (!is.null(gt)) grid::grid.draw(gt)
    })

    observeEvent(plot_dim_atc(), {
      dims <- plot_dim_atc()
      if (!(dims$width > 100 && dims$height < 10000)) return()
      u   <- input$dl_units_atc %||% "in"
      dpi <- input$dl_dpi_atc   %||% 300
      w   <- .convert_dim(dims$width  / 72, "in", u, dpi = dpi)
      h   <- .convert_dim(dims$height / 72, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "dl_width_atc",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "dl_height_atc", value = round(h, rd))
    })

    dl_units_prev_atc <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units_atc",
                           width_id = "dl_width_atc",
                           height_id = "dl_height_atc",
                           prev_val = dl_units_prev_atc,
                           dpi_id   = "dl_dpi_atc",
                           default_dpi = 300)

    output$download_plot_atc <- downloadHandler(
      filename = function() {
        sprintf("atc_enrichment_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format_atc %||% "png")
      },
      content = function(file) {
        gt <- build_tx_atc_gtable(
          all_gs_atc = tx_atc_summary_data_filtered(),
          sort_choice = input$selected_sort_atc %||% "Alphabetical",
          font_size = input$plot_font_size_atc %||% 14,
          point_size = input$plot_point_size_atc %||% 5,
          theme_fn = enr_theme_fn(input$plot_theme_atc),
          title = input$plot_title_atc %||% "",
          panel_h_pt = plot_dim_atc()[['panel_h_pt']],
          left_pad_pt = plot_dim_atc()[['left_pad_pt']]
        )
        open_plot_device(file,
          fmt   = input$dl_format_atc %||% "png",
          w     = input$dl_width_atc  %||% 12,
          h     = input$dl_height_atc %||% 8,
          units = input$dl_units_atc  %||% "in",
          dpi   = input$dl_dpi_atc    %||% 300)
        if (!is.null(gt)) grid::grid.draw(gt)
        grDevices::dev.off()
      }
    )

    output$tx_atc_plot.ui <- renderUI({
      filtered <- tx_atc_summary_data_filtered()
      has_real <- any(filtered$Name != 'Placeholder')
      if(plot_dim_atc()[['height']] < 10000 && has_real){
        tagList(
          plotOutput(ns("tx_atc_plot"), height = plot_dim_atc()[['height']], width=plot_dim_atc()[['width']]),
          tags$div(style = "max-width: 800px; font-size: 0.9em; margin-top: 10px;",
            tags$b("Figure legend. "),
            "Each point shows an ATC-class enrichment Z-score for one method/expression-panel combination. ",
            tags$b("Directional TWAS-GSEA"), " uses a diverging palette on the Match Z-score (= -Reversal_Z): ",
            tags$span(style = "color:#0066FF;", tags$b("blue")), " (positive Match Z) indicates drugs in the ATC class collectively ",
            tags$i("match"), " the trait's TWAS signature, and ",
            tags$span(style = "color:#FF0000;", tags$b("red")), " (negative Match Z) indicates the class collectively ",
            tags$i("opposes"), " the trait's signature. ",
            tags$b("MAGMA, GCSC, and non-directional TWAS-GSEA"), " use a sequential white-to-",
            tags$span(style = "color:#00CC66;", tags$b("green")),
            " palette: green indicates that drugs in the ATC class are enriched for the trait's association signal (no direction-of-effect interpretation). ",
            "Hollow black circles mark nominally significant results (P < 0.05); black squares mark FDR-significant results (FDR < 0.05)."
          )
        )
      } else {
        NULL
      }
    })

    output$message_too_large_atc <- renderUI({
      if(plot_dim_atc()[['height']] > 10000){
        HTML(sprintf(
          "<div style='color: red;'>%s</div>",
          "Plot is too large. Restrict to significant atcs or specify a list of atcs."
        ))
      }
    })

    output$message_no_atcs_atc <- renderUI({
      filtered <- tx_atc_summary_data_filtered()
      real_atcs <- filtered$Name[filtered$Name != 'Placeholder']
      if (length(real_atcs) == 0 && isTRUE(as.logical(input$conf_only_atc))) {
        return(HTML(paste0(
          "<div style='color: #666; font-style: italic; margin: 10px 0;'>",
          "No FDR-significant ATC classes match your current filters. ",
          "Set <b>Show FDR-significant classes only</b> to <b>False</b> to see all results, ",
          "or broaden the method / panel / ATC-code filters.",
          "</div>"
        )))
      }
      if (length(real_atcs) == 0) {
        return(HTML(sprintf(
          "<div style='color: red;'>%s</div>",
          "No ATC classes match your current filters. Try broadening the method / panel / ATC-code filters."
        )))
      }
    })

    #######
    # CMAP TWAS-GSEA enrichment (per-signature drug + per-MOA)
    #######

    tx_cmap_drug_data <- reactive({
      req(gwas_data(), selected_gwas())
      build_cmap_drug_summary_data(gwas_data(), selected_gwas())
    })

    tx_cmap_moa_data <- reactive({
      req(gwas_data(), selected_gwas())
      build_cmap_moa_summary_data(gwas_data(), selected_gwas())
    })

    # ----- per-MOA -----
    tx_cmap_moa_filtered <- reactive({
      d <- tx_cmap_moa_data()
      if(is.null(d) || nrow(d) == 0) return(d)
      if(!is.null(input$selected_expr_panels_cmap_moa) && length(input$selected_expr_panels_cmap_moa) > 0)
        d <- d[d$Panel %in% input$selected_expr_panels_cmap_moa, ]
      if(!is.null(input$selected_cell_lines_cmap_moa) && length(input$selected_cell_lines_cmap_moa) > 0)
        d <- d[d$Cell_Line %in% input$selected_cell_lines_cmap_moa, ]
      if(isTRUE(as.logical(input$conf_only_cmap_moa))){
        keep_names <- unique(d$Name[d$FDR_Sig %in% TRUE])
        d <- d[d$Name %in% keep_names, ]
      }
      input_moas <- unlist(strsplit(input$moaInput_cmap_moa, "[, ]+"))
      selected_moas <- input_moas[input_moas != ""]
      if(length(selected_moas) > 0){
        d <- d[grepl(paste(selected_moas, collapse='|'), d$Name, ignore.case = TRUE) & !is.na(d$Name), ]
      }
      d
    }) %>% debounce(500)

    plot_dim_cmap_moa <- reactive({
      d <- tx_cmap_moa_filtered()
      calc_plot_dims(d, y_col = "Name", x_col = "Panel", facet_col = "Cell_Line")
    })

    # ----- per-signature drug -----
    tx_cmap_drug_filtered <- reactive({
      d <- tx_cmap_drug_data()
      if(is.null(d) || nrow(d) == 0) return(d)
      if(!is.null(input$selected_expr_panels_cmap_drug) && length(input$selected_expr_panels_cmap_drug) > 0)
        d <- d[d$Panel %in% input$selected_expr_panels_cmap_drug, ]
      if(!is.null(input$selected_cell_lines_cmap_drug) && length(input$selected_cell_lines_cmap_drug) > 0)
        d <- d[d$cell_iname %in% input$selected_cell_lines_cmap_drug, ]
      if(isTRUE(as.logical(input$conf_only_cmap_drug))){
        keep_names <- unique(d$Name[d$FDR_Sig %in% TRUE])
        d <- d[d$Name %in% keep_names, ]
      }
      input_drugs <- unlist(strsplit(input$drugInput_cmap_drug, "[, ]+"))
      selected_drugs <- input_drugs[input_drugs != ""]
      if(length(selected_drugs) > 0){
        d <- d[grepl(paste(selected_drugs, collapse='|'), d$Name, ignore.case = TRUE) & !is.na(d$Name), ]
      }
      input_moas <- unlist(strsplit(input$moaInput_cmap_drug, "[, ]+"))
      selected_moas <- input_moas[input_moas != ""]
      if(length(selected_moas) > 0){
        d <- d[grepl(paste(selected_moas, collapse='|'), d$moa, ignore.case = TRUE) & !is.na(d$moa), ]
      }
      d
    }) %>% debounce(500)

    plot_dim_cmap_drug <- reactive({
      d <- tx_cmap_drug_filtered()
      calc_plot_dims(d, y_col = "Name", x_col = "Panel", facet_col = "cell_iname")
    })

    # Shared CMAP heatmap helper. Faceted by cell line, reuses the red/blue
    # diverging palette + nominal/FDR overlays as the directional DrugTargetor
    # TWAS-GSEA plot. Match_Z = -Reversal_Z so positive = perturbation
    # matches the trait signature and blue (positive Match_Z) = matches,
    # red (negative Match_Z) = opposes.
    cmap_heatmap <- function(d, sort_choice, facet_col = NULL, left_pad_pt = 0){
      if(is.null(d) || nrow(d) == 0) return(NULL)
      d$Match_Z <- -d$Z
      best_z <- tapply(d$Match_Z, d$Name, function(x) max(x, na.rm = TRUE))
      best_z[!is.finite(best_z)] <- NA
      if(identical(sort_choice, 'Alphabetical')){
        lvl <- sort(names(best_z), decreasing = TRUE)
      } else {
        lvl <- names(sort(best_z, decreasing = FALSE, na.last = FALSE))
      }
      d$Name <- factor(d$Name, levels = lvl)

      z_max <- max(abs(d$Match_Z), na.rm = TRUE)
      if(!is.finite(z_max) || z_max == 0) z_max <- 1

      p <- ggplot(d, aes(x = Panel, y = Name)) +
        theme_bw() +
        geom_point(aes(fill = Match_Z), shape = 21, stroke = 0, size = 5) +
        scale_fill_gradientn(colours = c("#FF0000","#FF6666","#FFFFFF","#0099FF","#0066FF"),
                             na.value = NA, name = "CMAP\nMatch Z-score",
                             limits = c(-z_max, z_max)) +
        geom_point(data = d[d$Nom_Sig %in% TRUE, ], colour = 'black', fill = NA, size = 6) +
        geom_point(data = d[d$FDR_Sig %in% TRUE, ], colour = 'black', fill = NA, size = 7, shape = 15) +
        geom_point(aes(fill = Match_Z), shape = 21, stroke = 0, size = 5) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              plot.title  = element_text(hjust = 0.5),
              text        = element_text(size = 14),
              plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = left_pad_pt, unit = "pt")) +
        labs(x = '', y = '')

      if (!is.null(facet_col)) {
        p <- p + facet_wrap(as.formula(paste("~", facet_col)), nrow = 1, scales = "free_x")
      }
      p
    }

    cmap_legend_div <- tags$div(style = "max-width: 800px; font-size: 0.9em; margin-top: 10px;",
      tags$b("Figure legend. "),
      "Each point shows a CMAP TWAS-GSEA Match Z-score (= -Reversal_Z) for one expression panel. ",
      tags$span(style = "color:#0066FF;", tags$b("Blue")), " (positive Match Z) = drug signature ", tags$i("matches"),
      " the trait's TWAS signature. ",
      tags$span(style = "color:#FF0000;", tags$b("Red")), " (negative Match Z) = drug signature is ", tags$i("opposite"),
      " to the trait's TWAS signature. ",
      "Hollow black circles mark nominally significant results (P < 0.05); black squares mark FDR-significant results (FDR < 0.05)."
    )

    output$tx_cmap_moa_plot <- renderPlot({
      d <- tx_cmap_moa_filtered()
      if(is.null(d) || nrow(d) == 0) return(NULL)
      if(plot_dim_cmap_moa()[['height']] >= 10000) return(NULL)
      cmap_heatmap(d, input$selected_sort_cmap_moa, facet_col = "Cell_Line",
                   left_pad_pt = plot_dim_cmap_moa()[['left_pad_pt']])
    })

    output$tx_cmap_moa_plot.ui <- renderUI({
      d <- tx_cmap_moa_filtered()
      if(is.null(d) || nrow(d) == 0) return(NULL)
      if(plot_dim_cmap_moa()[['height']] >= 10000) return(NULL)
      tagList(
        plotOutput(ns("tx_cmap_moa_plot"),
                   height = plot_dim_cmap_moa()[['height']],
                   width  = plot_dim_cmap_moa()[['width']]),
        cmap_legend_div
      )
    })

    output$message_too_large_cmap_moa <- renderUI({
      if(plot_dim_cmap_moa()[['height']] >= 10000)
        HTML("<div style='color: red;'>Plot is too large. Restrict to FDR-significant MOAs or pick specific MOAs in the search box.</div>")
    })

    output$message_no_cmap_moa <- renderUI({
      d <- tx_cmap_moa_filtered()
      if(is.null(d) || nrow(d) == 0)
        HTML("<div style='color: red;'>No MOAs to display. Disable the FDR filter or check that twas_gsea_cmap was run.</div>")
    })

    output$tx_cmap_drug_plot <- renderPlot({
      d <- tx_cmap_drug_filtered()
      if(is.null(d) || nrow(d) == 0) return(NULL)
      if(plot_dim_cmap_drug()[['height']] >= 10000) return(NULL)
      cmap_heatmap(d, input$selected_sort_cmap_drug, facet_col = "cell_iname",
                   left_pad_pt = plot_dim_cmap_drug()[['left_pad_pt']])
    })

    output$tx_cmap_drug_plot.ui <- renderUI({
      d <- tx_cmap_drug_filtered()
      if(is.null(d) || nrow(d) == 0) return(NULL)
      if(plot_dim_cmap_drug()[['height']] >= 10000) return(NULL)
      tagList(
        plotOutput(ns("tx_cmap_drug_plot"),
                   height = plot_dim_cmap_drug()[['height']],
                   width  = plot_dim_cmap_drug()[['width']]),
        cmap_legend_div
      )
    })

    output$message_too_large_cmap_drug <- renderUI({
      if(plot_dim_cmap_drug()[['height']] >= 10000)
        HTML("<div style='color: red;'>Too many signatures to plot. Restrict to FDR-significant rows, or use the search boxes to pick specific drugs / MOAs.</div>")
    })

    output$message_no_cmap_drug <- renderUI({
      d <- tx_cmap_drug_filtered()
      if(is.null(d) || nrow(d) == 0)
        HTML("<div style='color: red;'>No drug signatures to display. Disable the FDR filter or check that twas_gsea_cmap was run.</div>")
    })

    output$tx_cmap_drug_table <- renderDataTable({
      req(gwas_data(), selected_gwas())
      d <- gd_read(gwas_data(), selected_gwas(), "tx/cmap")$drug
      if(is.null(d)) return(NULL)
      if ("Direction" %in% names(d)) d$Direction <- direction_display(d$Direction)
      # Hide Reversal_Z from the table (it is used by the heatmap; Direction
      # column conveys the same information in human-readable form).
      hide_idx <- which(names(d) == 'Reversal_Z') - 1L
      cdefs <- list(list(className = 'dt-center', targets = '_all'))
      if(length(hide_idx) == 1L) cdefs <- c(cdefs, list(list(visible = FALSE, targets = hide_idx)))
      datatable(d, rownames = FALSE, selection = "none",
                options = list(scrollX = TRUE, columnDefs = cdefs))
    })

    output$tx_cmap_moa_table <- renderDataTable({
      req(gwas_data(), selected_gwas())
      d <- gd_read(gwas_data(), selected_gwas(), "tx/cmap")$moa
      if(is.null(d)) return(NULL)
      if ("Direction" %in% names(d)) d$Direction <- direction_display(d$Direction)
      hide_idx <- which(names(d) == 'Reversal_Z') - 1L
      cdefs <- list(list(className = 'dt-center', targets = '_all'))
      if(length(hide_idx) == 1L) cdefs <- c(cdefs, list(list(visible = FALSE, targets = hide_idx)))
      datatable(d, rownames = FALSE, selection = "none",
                options = list(scrollX = TRUE, columnDefs = cdefs))
    })

    #######
    # Tissue-specific enrichment (MAGMA tissue_spec + conditional retention)
    #######

    tx_tissue_data <- reactive({
      req(gwas_data(), selected_gwas())
      build_tissue_data(gwas_data(), selected_gwas())
    })

    tx_tissue_data_filtered <- reactive({
      d <- tx_tissue_data()
      if (is.null(d)) return(NULL)
      picked <- input$selected_tissues_tissue
      if (!is.null(picked) && length(picked) > 0) {
        d <- d[d$Tissue %in% picked, ]
      }
      if (isTRUE(as.logical(input$conf_only_tissue))) {
        d <- d[which(d$FDR_Sig), ]
      }
      d
    })

    # Single-GWAS lollipop height scales with the number of rows (same
    # per-row spacing as the multi-GWAS facet view) plus room for the
    # legend, title and x-axis.
    .lollipop_height <- function(d, fs) {
      n <- if (is.null(d)) 0L else nrow(d)
      fs <- as.numeric(fs %||% 14)
      round(max(300, 60 + 6 * fs + 40 + max(14, 18 * fs / 14) * max(1L, n)))
    }
    .sync_dl_height <- function(h_px, id_suffix) {
      u   <- input[[paste0("dl_units_", id_suffix)]] %||% "in"
      dpi <- input[[paste0("dl_dpi_", id_suffix)]]   %||% 300
      h   <- .convert_dim(h_px / 72, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(h)) updateNumericInput(session, paste0("dl_height_", id_suffix), value = round(h, rd))
    }
    tx_tissue_height <- reactive(.lollipop_height(tx_tissue_data_filtered(),
                                                  input$plot_font_size_tissue))
    observeEvent(tx_tissue_height(), .sync_dl_height(tx_tissue_height(), "tissue"))

    output$tx_tissue_plot <- renderPlot(height = function() tx_tissue_height(), {
      d <- tx_tissue_data_filtered()
      if (is.null(d) || nrow(d) == 0) return(NULL)
      build_tissue_plot(
        d = d,
        sort_choice = input$sort_tissue %||% "significance",
        font_size = input$plot_font_size_tissue %||% 14,
        point_size = input$plot_point_size_tissue %||% 5,
        theme_fn = enr_theme_fn(input$plot_theme_tissue),
        title = input$plot_title_tissue %||% ""
      )
    })

    dl_units_prev_tissue <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units_tissue",
                           width_id = "dl_width_tissue",
                           height_id = "dl_height_tissue",
                           prev_val = dl_units_prev_tissue,
                           dpi_id   = "dl_dpi_tissue",
                           default_dpi = 300)

    output$download_plot_tissue <- downloadHandler(
      filename = function() {
        sprintf("tissue_enrichment_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format_tissue %||% "png")
      },
      content = function(file) {
        p <- build_tissue_plot(
          d = tx_tissue_data_filtered(),
          sort_choice = input$sort_tissue %||% "significance",
          font_size = input$plot_font_size_tissue %||% 14,
          point_size = input$plot_point_size_tissue %||% 5,
          theme_fn = enr_theme_fn(input$plot_theme_tissue),
          title = input$plot_title_tissue %||% ""
        )
        if (is.null(p)) {
          grDevices::png(file, width = 4, height = 1, units = "in", res = 96)
          grid::grid.text("No tissues to plot.")
          grDevices::dev.off()
          return(invisible())
        }
        open_plot_device(file,
          fmt   = input$dl_format_tissue %||% "png",
          w     = input$dl_width_tissue  %||% 8,
          h     = input$dl_height_tissue %||% 9,
          units = input$dl_units_tissue  %||% "in",
          dpi   = input$dl_dpi_tissue    %||% 300)
        print(p)
        grDevices::dev.off()
      }
    )

    # Between-label expression correlation heatmaps (collapsed sections at the
    # bottom of the Tissue / Developmental stage tabs; see label_corr_ui()).
    corr_mat <- function(set, scale) {
      lc <- load_label_correlations(); req(lc, lc[[set]])
      lc[[set]][[if (identical(scale, "raw")) "raw" else "resid"]]
    }
    corr_height <- function(n) round(max(350, 160 + 16 * n))
    output$corr_tissue_plot <- renderPlot(height = function() corr_height(54), {
      print(build_label_corr_plot(corr_mat("tissue", input$corr_tissue_scale), fs = 10))
    })
    output$corr_brainspan_plot <- renderPlot(height = function()
      corr_height(if (identical(input$corr_bs_type, "age")) 29 else 22), {
      print(build_label_corr_plot(corr_mat(input$corr_bs_type %||% "stage", input$corr_brainspan_scale)))
    })

    output$tx_tissue_table <- renderDataTable({
      d <- tx_tissue_data_filtered()
      if (is.null(d) || nrow(d) == 0) return(NULL)
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[4];",
        "  $('td:eq(4)', row).html(x.toExponential(2));",
        "  var y = data[5];",
        "  $('td:eq(5)', row).html(y.toExponential(2));",
        "}"
      )
      tmp <- d[, c("Tissue", "N Gene", "BETA", "SE", "P", "P.FDR", "Retained")]
      tmp$BETA <- round(tmp$BETA, 3)
      tmp$SE   <- round(tmp$SE, 3)
      datatable(
        tmp,
        rownames = FALSE, selection = "none",
        options = list(
          rowCallback = JS(js),
          columnDefs = list(
            list(className = 'dt-center', targets = '_all'),
            list(width = '60px', targets = 4:5)
          )
        ),
        escape = FALSE
      )
    })

    #######
    # BrainSpan developmental-stage enrichment (MAGMA gene-property + conditional)
    #######

    tx_bs_data_filtered <- reactive({
      req(gwas_data(), selected_gwas())
      d <- build_brainspan_data(gwas_data(), selected_gwas(), input$bs_type %||% "stage")
      if (is.null(d)) return(NULL)
      if (isTRUE(as.logical(input$conf_only_bs))) d <- d[which(d$FDR_Sig), ]
      d
    })

    .bs_plot <- function() {
      build_tissue_plot(
        d = tx_bs_data_filtered(),
        sort_choice = input$sort_bs %||% "developmental",
        font_size = input$plot_font_size_bs %||% 14,
        point_size = input$plot_point_size_bs %||% 5,
        theme_fn = enr_theme_fn(input$plot_theme_bs),
        title = input$plot_title_bs %||% ""
      )
    }

    tx_bs_height <- reactive(.lollipop_height(tx_bs_data_filtered(),
                                              input$plot_font_size_bs))
    observeEvent(tx_bs_height(), .sync_dl_height(tx_bs_height(), "bs"))

    output$tx_bs_plot <- renderPlot(height = function() tx_bs_height(), {
      d <- tx_bs_data_filtered()
      shiny::validate(shiny::need(!is.null(d) && nrow(d) > 0,
                    "No BrainSpan developmental-stage results to show for this GWAS."))
      .bs_plot()
    })

    dl_units_prev_bs <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units_bs",
                           width_id = "dl_width_bs",
                           height_id = "dl_height_bs",
                           prev_val = dl_units_prev_bs,
                           dpi_id   = "dl_dpi_bs",
                           default_dpi = 300)

    output$download_plot_bs <- downloadHandler(
      filename = function() {
        sprintf("brainspan_%s_enrichment_%s.%s",
                input$bs_type %||% "stage",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format_bs %||% "png")
      },
      content = function(file) {
        p <- .bs_plot()
        if (is.null(p)) {
          grDevices::png(file, width = 4, height = 1, units = "in", res = 96)
          grid::grid.text("Nothing to plot.")
          grDevices::dev.off()
          return(invisible())
        }
        open_plot_device(file,
          fmt   = input$dl_format_bs %||% "png",
          w     = input$dl_width_bs  %||% 8,
          h     = input$dl_height_bs %||% 7,
          units = input$dl_units_bs  %||% "in",
          dpi   = input$dl_dpi_bs    %||% 300)
        print(p)
        grDevices::dev.off()
      }
    )

    output$tx_bs_table <- renderDataTable({
      d <- tx_bs_data_filtered()
      if (is.null(d) || nrow(d) == 0) return(NULL)
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[4];",
        "  $('td:eq(4)', row).html(x.toExponential(2));",
        "  var y = data[5];",
        "  $('td:eq(5)', row).html(y.toExponential(2));",
        "}"
      )
      tmp <- d[, c("Label", "N Gene", "BETA", "SE", "P", "P.FDR", "Retained")]
      tmp$BETA <- round(tmp$BETA, 3)
      tmp$SE   <- round(tmp$SE, 3)
      datatable(
        tmp,
        rownames = FALSE, selection = "none",
        options = list(
          pageLength = 30,
          rowCallback = JS(js),
          columnDefs = list(
            list(className = 'dt-center', targets = '_all'),
            list(width = '60px', targets = 4:5)
          )
        ),
        escape = FALSE
      )
    })

    ## ---- Inline per-gene evidence (rendered below the TWAS-GSEA tables) ----
    # Shared renderers for a set of evidence rows (gene, membership, TWAS.Z,
    # contribution, source/activity provenance).
    .evidence_plot <- function(rows){
      if (is.null(rows) || nrow(rows) == 0) return(NULL)
      d <- as.data.frame(rows)
      d <- head(d[order(abs(d$contribution), decreasing = TRUE), ], 25)
      d$gene <- factor(d$gene, levels = rev(d$gene))
      d$Membership <- ifelse(d$membership > 0, "Up (+)", ifelse(d$membership < 0, "Down (-)", "Mixed"))
      ggplot2::ggplot(d, ggplot2::aes(x = contribution, y = gene, fill = Membership)) +
        ggplot2::geom_col() +
        ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
        ggplot2::scale_fill_manual(values = c("Up (+)" = "#0066FF", "Down (-)" = "#FF0000", "Mixed" = "grey60")) +
        ggplot2::labs(x = "Contribution (membership x TWAS Z)", y = NULL,
                      title = "Top member-gene contributions") +
        ggplot2::theme_bw()
    }
    .evidence_dt <- function(rows){
      if (is.null(rows) || nrow(rows) == 0) return(NULL)
      d <- as.data.frame(rows)
      cols <- intersect(c("gene","membership","TWAS.Z","TWAS.P","contribution","n_drugs","activity","source"), names(d))
      d <- d[, cols, drop = FALSE]
      ren <- c(gene="Gene", membership="Membership", contribution="Contribution",
               n_drugs="N Drugs", activity="Activity", source="Source")
      for (nm in names(ren)) names(d)[names(d) == nm] <- ren[[nm]]
      DT::datatable(d, rownames = FALSE,
                    options = list(pageLength = 10,
                                   columnDefs = list(list(className = 'dt-center', targets = '_all'))),
                    escape = FALSE)
    }
    .evidence_header <- function(rows, label, coverage){
      if (is.null(rows) || nrow(rows) == 0)
        return(tags$p(tags$em("No modelled member genes for this selection.")))
      net  <- sum(rows$contribution, na.rm = TRUE)
      dirw <- if (net > 0) "matches" else if (net < 0) "opposes" else "is neutral to"
      tags$p(tags$b(paste0(label, ":")),
             sprintf(" net modelled-gene contribution %+.2f (%s the trait signature).", net, dirw),
             if (!is.null(coverage)) tagList(tags$br(), coverage))
    }
    .evidence_legend <- tags$p(class = "gd-details-intro",
      "Bars show each member gene's contribution = signed membership x TWAS Z ",
      "(blue = the drug increases the gene, red = decreases). Source / activity show ",
      "where the drug-gene link came from (e.g. DSIGDB perturbation signatures vs ",
      "ChEMBL / DGIdb target annotations). Only genes modelled in this panel contribute ",
      "— see the coverage count above.")

    # Drug-level evidence for an ATC class: the drugs in the class are the
    # observations the drug-level GLS aggregates, so the drill-down shows the
    # per-drug enrichment statistics, not per-gene contributions.
    .atc_drug_plot <- function(d){
      if (is.null(d) || nrow(d) == 0) return(NULL)
      d <- as.data.frame(d)
      d$stat <- if ("T" %in% names(d)) d$T else d$Estimate
      d <- head(d[order(abs(d$stat), decreasing = TRUE), ], 25)
      d$Name <- factor(d$Name, levels = rev(d$Name))
      # Colour by Direction only when it's a directional (TWAS-GSEA) result; MAGMA is
      # non-directional (no Direction) -> single colour, no legend (avoids a grey "NA").
      directional <- "Direction" %in% names(d) && any(!is.na(d$Direction))
      g <- if (directional) {
        ggplot2::ggplot(d, ggplot2::aes(x = stat, y = Name, fill = Direction)) +
          ggplot2::geom_col() +
          ggplot2::scale_fill_manual(values = c("Opposes disease" = "#0066FF", "Matches disease" = "#FF0000"),
                                     na.value = "grey60", name = "Direction")
      } else {
        ggplot2::ggplot(d, ggplot2::aes(x = stat, y = Name)) +
          ggplot2::geom_col(fill = "#00CC66")
      }
      g +
        ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
        ggplot2::labs(x = "Per-drug enrichment T", y = NULL, title = "Drugs in this ATC class") +
        ggplot2::theme_bw()
    }
    .atc_drug_dt <- function(d){
      if (is.null(d) || nrow(d) == 0) return(NULL)
      d <- as.data.frame(d)
      if ("T" %in% names(d)) d$T <- round(d$T, 2)
      if ("Estimate" %in% names(d)) d$Estimate <- round(d$Estimate, 3)
      if ("BETA" %in% names(d)) d$BETA <- round(d$BETA, 3)
      cols <- intersect(c("Name","N Genes","Estimate","BETA","T","P","P.FDR","Direction","ChEMBL"), names(d))
      .tx_gsea_datatable(d[, cols, drop = FALSE])
    }

    # ---- Drug-target gene evidence drill-down (multi-drug) -------------------
    # Perturbation-signature sources (only DSIGDB in the Drug Targetor DB today;
    DRUG_MAGMA_MAX_DRUGS <- 6L     # multi-select cap
    DRUG_MAGMA_MAX_GENES <- 60L    # union-gene truncation threshold

    # Canonical display symbol (mirrors build_mol_assoc_data's canon_sym so the
    # drug strip row-keys align with the molecular-association IDs).
    .dg_canon <- function(sym){
      out <- harmonise_genes(as.character(sym))$symbol
      bad <- is.na(out) | grepl('^ENSG', out)
      out[bad] <- as.character(sym)[bad]
      out
    }

    # Classify each (drug, gene) row of the evidence_magma$drug block by its
    # Drug Targetor ACTIVITY vocabulary (not its source — the export collapses
    # DSigDB's mixed target/signature collections to a single "DSIGDB" label, so
    # source can't tell the two apart; the activity term can):
    #   * a *_RESPONSE / MODULATOR / *_AGONIST activity => "pharmacological"
    #     (the gene responds to / is modulated by the drug); direction from
    #     NEGATIVE_RESPONSE (down) / POSITIVE_RESPONSE (up).
    #   * otherwise (only *_EXPRESSION activities) => "expression-signature"
    #     (the drug changes the gene's expression); direction from
    #     DECREASED_EXPRESSION (down) / INCREASED_EXPRESSION (up).
    # Ambiguous / MIXED / un-mapped activities => no direction (plain marker).
    .dg_classify <- function(rows){
      if (is.null(rows) || nrow(rows) == 0) return(NULL)
      d <- as.data.frame(rows, stringsAsFactors = FALSE)
      act <- d$activity; act[is.na(act)] <- ""
      pharmacological <- grepl("RESPONSE|MODULATOR|AGONIST", act)
      d$link_class <- ifelse(pharmacological, "pharmacological", "expression-signature")
      d$direction <- ifelse(pharmacological,
        ifelse(grepl("NEGATIVE_RESPONSE", act) & !grepl("POSITIVE_RESPONSE", act), "down",
        ifelse(grepl("POSITIVE_RESPONSE", act) & !grepl("NEGATIVE_RESPONSE", act), "up", NA_character_)),
        ifelse(grepl("DECREASED_EXPRESSION", act) & !grepl("INCREASED_EXPRESSION", act), "down",
        ifelse(grepl("INCREASED_EXPRESSION", act) & !grepl("DECREASED_EXPRESSION", act), "up", NA_character_)))
      d$ID   <- .dg_canon(d$gene)
      d$drug <- d$drug_name
      d
    }

    ATC_MAGMA_TOP_DRUGS <- 10L   # ATC-class figure shows this many top drugs

    # Classified target-gene rows for a set of drugs + per-drug target counts.
    .dg_links_for_drugs <- function(gd, gwas, drug_names) {
      if (!length(drug_names) || !isTRUE(has_magma_evidence(gd, gwas))) return(NULL)
      ev   <- gd_read(gd, gwas, "tx/evidence_magma")
      drug <- safe_access(ev, "drug"); if (is.null(drug) || !nrow(drug)) return(NULL)
      drug <- as.data.frame(drug)
      d <- .dg_classify(drug[toupper(drug$drug_name) %in% toupper(drug_names), ])
      if (is.null(d)) return(NULL)
      s <- safe_access(ev, "drug_summary")
      ntar <- stats::setNames(rep(NA_integer_, length(drug_names)), toupper(drug_names))
      if (!is.null(s) && nrow(s)) {
        s <- as.data.frame(s); m <- match(toupper(drug_names), toupper(s$drug_name))
        ntar <- stats::setNames(s$n_target[m], toupper(drug_names))
      }
      list(links = d, n_target = ntar)
    }

    # Apply the perturbation toggle + truncation; assemble figure data + notes.
    .dg_assemble_fig <- function(la, drug_names, show_pert, mol, methods, expr_panels, protein_panels) {
      if (is.null(la) || is.null(la$links) || !nrow(la$links)) return(NULL)
      links  <- la$links
      hidden <- links[links$link_class == "expression-signature", , drop = FALSE]
      shown  <- if (show_pert) links else links[links$link_class == "pharmacological", , drop = FALSE]
      notes  <- character(0)
      # Per-drug block-cap note (packaging keeps the top-50 MAGMA-scored targets).
      for (nm in drug_names) {
        bc <- length(unique(links$ID[toupper(links$drug) == toupper(nm)]))
        n  <- la$n_target[[toupper(nm)]]; if (is.null(n) || is.na(n)) n <- bc
        if (bc < n) notes <- c(notes, sprintf(
          "Showing the %d highest-MAGMA target genes of %d for %s; the MAGMA drug-set P-value uses all %d.",
          bc, n, nm, n))
      }
      # Hidden-links note per drug (required when the toggle is off).
      if (!show_pert) {
        for (nm in drug_names) {
          k <- length(unique(hidden$ID[toupper(hidden$drug) == toupper(nm)]))
          n <- la$n_target[[toupper(nm)]]
          if (is.null(n) || is.na(n)) n <- length(unique(links$ID[toupper(links$drug) == toupper(nm)]))
          if (k > 0) notes <- c(notes, sprintf(
            "%d of %d target genes for %s are linked only by a drug-induced expression-change signature and are hidden; the MAGMA drug-set P-value includes them.",
            k, n, nm))
        }
      }
      if (!nrow(shown)) return(list(links = NULL, notes = notes, empty = TRUE))
      # Large figure truncation: keep the top N union genes by best (min) MAGMA P.
      genes <- unique(shown$ID); trunc_note <- NULL
      if (length(genes) > DRUG_MAGMA_MAX_GENES) {
        best <- stats::aggregate(MAGMA.P ~ ID, data = shown, FUN = function(x) min(x, na.rm = TRUE))
        keep <- best$ID[order(best$MAGMA.P)][seq_len(DRUG_MAGMA_MAX_GENES)]
        trunc_note <- sprintf(
          "Showing the top %d of %d target genes by MAGMA P across the drug(s) in view.",
          DRUG_MAGMA_MAX_GENES, length(genes))
        shown <- shown[shown$ID %in% keep, , drop = FALSE]; genes <- keep
      }
      mol_r <- mol[mol$ID %in% genes, , drop = FALSE]
      if (is.null(methods)) methods <- setdiff(unique(mol$Method), c("SuSiE (L=10)", "CALDERA (L=10)"))
      mol_r <- mol_r[mol_r$Method %in% methods, , drop = FALSE]
      if (!is.null(expr_panels)) mol_r <- mol_r[!((mol_r$Type %in% c("Expr.", "Splice")) & !(mol_r$Panel %in% expr_panels)), , drop = FALSE]
      if (!is.null(protein_panels)) mol_r <- mol_r[!(mol_r$Type == "Protein" & !(mol_r$Panel %in% protein_panels)), , drop = FALSE]
      list(mol = mol_r,
           links = unique(shown[, c("ID", "drug", "link_class", "direction")]),
           prov = shown, notes = notes, trunc_note = trunc_note,
           drugs = drug_names, show_pert = show_pert)
    }

    # Long-format provenance data.frame (one row per drug x gene). MAGMA.Z is
    # omitted (one-sided ZSTAT = qnorm(1 - P); its sign is not a direction).
    .dg_prov_df <- function(prov) {
      if (is.null(prov) || !nrow(prov)) return(NULL)
      p <- prov
      data.frame(
        Drug = p$drug, Gene = p$ID,
        `Link class` = ifelse(p$link_class == "expression-signature", "Expression signature", "Pharmacological"),
        Activity = p$activity, Source = p$source, P = p$MAGMA.P,
        check.names = FALSE, stringsAsFactors = FALSE)[order(p$drug, p$MAGMA.P), ]
    }

    # Figure dimensions (floors the panel row at 240pt so the stacked Z-score +
    # CALDERA colourbars aren't clipped on short figures).
    .dg_dim <- function(fd, font_size) {
      if (is.null(fd) || isTRUE(fd$over_cap) || is.null(fd$mol) || !nrow(fd$mol))
        return(list(height = 100, width = 100, panel_h_pt = 0, left_pad_pt = 0))
      d <- data.frame(ID = fd$mol$ID, Panel = as.character(fd$mol$Panel),
                      Group = make_group_labels(fd$mol$Method, fd$mol$Type), stringsAsFactors = FALSE)
      strip <- data.frame(ID = fd$links$ID, Panel = as.character(fd$links$drug),
                          Group = "Drug\ntargets", stringsAsFactors = FALSE)
      calc_plot_dims(rbind(strip, d), y_col = "ID", x_col = "Panel", facet_col = "Group",
                     facet_order = c("Drug\ntargets", get_group_order()),
                     font_size = font_size %||% 14, min_height = 200, min_panel_h_pt = 120,
                     legend = "top")
    }

    .dg_gtable <- function(fd, dim, font_size, point_size, theme_name, title, caldera_thresh) {
      build_mol_assoc_gtable(
        all_func_res = fd$mol, locus_mode = FALSE, locus_map = NULL,
        font_size = font_size %||% 14, point_size = point_size %||% 4,
        theme_fn = mol_theme_fn(theme_name), title = title %||% "",
        panel_h_pt = dim[["panel_h_pt"]], left_pad_pt = dim[["left_pad_pt"]],
        caldera_hc_thresh = caldera_thresh %||% 0.5, drug_links = fd$links)
    }

    # Register the three method/panel selectors for a prefix (choices baked in at
    # creation to avoid the updateSelectInput binding race).
    .dg_register_selectors <- function(pfx) {
      output[[paste0(pfx, "_methods_ui")]] <- renderUI({
        m <- dg_mol_all(); req(m); methods <- unique(m$Method)
        default <- methods[!methods %in% c("SuSiE (L=10)", "CALDERA (L=10)")]
        selectInput(ns(paste0(pfx, "_methods")), "Include molecular-association methods:",
                    choices = methods, selected = default, multiple = TRUE)
      })
      output[[paste0(pfx, "_expr_panels_ui")]] <- renderUI({
        m <- dg_mol_all(); req(m); ep <- unique(m$Panel[m$Type %in% c("Expr.", "Splice")])
        if (!length(ep)) return(NULL)
        selectInput(ns(paste0(pfx, "_expr_panels")), "Include expression / splicing panels:",
                    choices = ep, selected = ep, multiple = TRUE)
      })
      output[[paste0(pfx, "_protein_panels_ui")]] <- renderUI({
        m <- dg_mol_all(); req(m); pp <- unique(m$Panel[m$Type == "Protein"])
        if (!length(pp)) return(NULL)
        selectInput(ns(paste0(pfx, "_protein_panels")), "Include protein panels:",
                    choices = pp, selected = pp, multiple = TRUE)
      })
    }

    # Register the plot/CSV downloads + width/height sync for a prefix.
    .dg_register_downloads <- function(pfx, fig_fn, prov_fn, dim_fn, gtable_fn) {
      iid <- function(s) paste0(pfx, s)
      observeEvent(dim_fn(), {
        dims <- dim_fn()
        if (!is.list(dims) || is.null(dims$width) || is.null(dims$height)) return()
        if (!(dims$width > 100 && dims$height < 10000)) return()
        u <- input[[iid("_dl_units")]] %||% "in"; dpi <- input[[iid("_dl_dpi")]] %||% 300
        w <- .convert_dim(dims$width / 72, "in", u, dpi = dpi)
        h <- .convert_dim(dims$height / 72, "in", u, dpi = dpi)
        rd <- if (identical(u, "px")) 0 else 1
        if (is.finite(w)) updateNumericInput(session, iid("_dl_width"),  value = round(w, rd))
        if (is.finite(h)) updateNumericInput(session, iid("_dl_height"), value = round(h, rd))
      })
      prev <- reactiveVal("in")
      dl_units_auto_convert(input, session, units_id = iid("_dl_units"),
                            width_id = iid("_dl_width"), height_id = iid("_dl_height"),
                            prev_val = prev, dpi_id = iid("_dl_dpi"), default_dpi = 300)
      output[[iid("_download_plot")]] <- downloadHandler(
        filename = function() sprintf("drug_gene_evidence_%s.%s",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), input[[iid("_dl_format")]] %||% "png"),
        content = function(file) {
          fd <- fig_fn()
          if (is.null(fd) || is.null(fd$mol) || !nrow(fd$mol)) {
            grDevices::png(file, width = 4, height = 1, units = "in", res = 96)
            grid::grid.text("No data to plot."); grDevices::dev.off(); return(invisible())
          }
          gt <- gtable_fn(fd, dim_fn())
          open_plot_device(file, fmt = input[[iid("_dl_format")]] %||% "png",
                           w = input[[iid("_dl_width")]] %||% 12, h = input[[iid("_dl_height")]] %||% 8,
                           units = input[[iid("_dl_units")]] %||% "in", dpi = input[[iid("_dl_dpi")]] %||% 300)
          if (!is.null(gt)) grid::grid.draw(gt)
          grDevices::dev.off()
        })
      output[[iid("_download_csv")]] <- downloadHandler(
        filename = function() sprintf("drug_gene_evidence_%s.csv", format(Sys.time(), "%Y%m%d_%H%M%S")),
        content = function(file) {
          d <- prov_fn(); if (is.null(d)) d <- data.frame(Message = "No data to export.")
          utils::write.csv(d, file, row.names = FALSE)
        })
    }

    # ATC-class evidence (directional TWAS-GSEA tab; keyed by the selected row).
    atc_evidence_sel <- reactive({
      sel <- input$tx_atc_twas_gsea_table_rows_selected
      if (is.null(sel) || !length(sel)) return(NULL)
      df <- atc_tbl_dir(); if (is.null(df) || sel > nrow(df)) return(NULL)
      row <- df[sel, ]
      lvl <- if ("Level" %in% names(row)) row$Level else "L3"
      list(drugs = get_atc_class_drugs(gwas_data(), selected_gwas(), code = row$`ATC Code`,
                                       level = lvl, panel = row$Panel, engine = "twas_gsea"),
           name = row$Name, panel = row$Panel, level = lvl, code = row$`ATC Code`)
    })
    output$tx_atc_evidence_plot <- renderPlot({ r <- atc_evidence_sel(); if (is.null(r)) return(NULL); .atc_drug_plot(r$drugs) })
    output$tx_atc_evidence_dt   <- DT::renderDataTable({ r <- atc_evidence_sel(); if (is.null(r)) return(NULL); .atc_drug_dt(r$drugs) })
    output$tx_atc_twas_gsea_evidence <- renderUI({
      r <- atc_evidence_sel()
      if (is.null(r)) return(tags$p(tags$em("Select an ATC class row above to see the drugs driving it.")))
      n <- if (is.null(r$drugs)) 0 else nrow(r$drugs)
      note <- if (identical(r$level, "L4")) " (matched at their ATC level-3 parent)" else ""
      tagList(hr(),
        tags$p(tags$b(sprintf("ATC class %s (%s, %s):", r$name, r$level, r$panel)),
               sprintf(" %d drug%s in this class%s — the drug-level observations the GLS aggregates.",
                       n, if (n == 1) "" else "s", note)),
        tags$div(style = "max-width:760px;", plotOutput(ns("tx_atc_evidence_plot"), height = "360px")),
        br(), tags$div(style = "max-width:900px;", DT::dataTableOutput(ns("tx_atc_evidence_dt"))),
        tags$p(class = "gd-details-intro",
          "Bars show each drug's per-drug enrichment statistic (T = Estimate/SE) within this ATC class ",
          "for the selected eQTL panel (red = matches, blue = opposes the trait signature). These per-drug ",
          "results are the observations the VIF-OLS / GLS coefficient aggregates."))
    })

    # Drug evidence (directional TWAS-GSEA tab; keyed by the selected row).
    drug_evidence_sel <- reactive({
      sel <- input$tx_drug_twas_gsea_table_rows_selected
      if (is.null(sel) || !length(sel)) return(NULL)
      df <- drug_tbl_dir(); if (is.null(df) || sel > nrow(df)) return(NULL)
      row <- df[sel, ]
      list(rows = get_evidence_rows(gwas_data(), selected_gwas(), what = "drug",
                                    id = toupper(row$Name), panel = row$Panel),
           name = row$Name, panel = row$Panel)
    })
    output$tx_drug_evidence_plot <- renderPlot({ r <- drug_evidence_sel(); if (is.null(r)) return(NULL); .evidence_plot(r$rows) })
    output$tx_drug_evidence_dt   <- DT::renderDataTable({ r <- drug_evidence_sel(); if (is.null(r)) return(NULL); .evidence_dt(r$rows) })
    output$tx_drug_twas_gsea_evidence <- renderUI({
      if (!isTRUE(evidence_available())) return(NULL)   # older bundle: no evidence, no section
      r <- drug_evidence_sel()
      if (is.null(r)) return(tags$p(tags$em("Select a drug row above to see the genes driving it.")))
      ev <- get_evidence_block(gwas_data(), selected_gwas()); cov <- NULL
      if (!is.null(ev) && !is.null(ev$drug_summary)) {
        s <- ev$drug_summary; s <- s[s$Panel == r$panel & toupper(s$drug_name) == toupper(r$name), ]
        if (nrow(s)) cov <- sprintf("%d of %d target genes modelled in this panel.", s$n_modelled[1], s$n_target[1])
      }
      tagList(hr(),
        .evidence_header(r$rows, sprintf("Drug %s (%s)", r$name, r$panel), cov),
        tags$div(style = "max-width:760px;", plotOutput(ns("tx_drug_evidence_plot"), height = "360px")),
        br(), tags$div(style = "max-width:900px;", DT::dataTableOutput(ns("tx_drug_evidence_dt"))),
        .evidence_legend)
    })

    # MAGMA drug -> target-gene evidence drill-down (multi-drug). The selected
    # drugs' target genes are shown as a Molecular-Associations heatmap restricted
    # to those genes, with a leading "Drug targets" strip linking each gene to each
    # drug (link class + direction). Information only — no combined score.

    # Bundle-anchored molecular-association data (cached per GWAS).
    dg_mol_all <- reactive({
      req(gwas_data(), selected_gwas(), config_flags())
      build_mol_assoc_data(gwas_data(), selected_gwas(), config_flags())
    })

    # Selected drug Names from the (multi-select) table + cap state.
    dg_selected <- reactive({
      sel <- input$tx_drug_magma_table_rows_selected
      df  <- drug_magma_tbl()
      if (is.null(sel) || !length(sel) || is.null(df))
        return(list(names = character(0), n = 0L, over_cap = FALSE))
      sel <- sel[sel <= nrow(df)]
      nm  <- unique(df$Name[sel])
      list(names = nm, n = length(nm), over_cap = length(nm) > DRUG_MAGMA_MAX_DRUGS)
    })

    # Figure data for the selected drugs (shared helpers do the work).
    dg_fig_data <- reactive({
      sel <- dg_selected()
      if (sel$over_cap) return(list(over_cap = TRUE, n = sel$n))
      mol <- dg_mol_all(); req(mol)
      la <- .dg_links_for_drugs(gwas_data(), selected_gwas(), sel$names)
      .dg_assemble_fig(la, sel$names, isTRUE(input$dg_show_pert), mol,
                       input$dg_methods, input$dg_expr_panels, input$dg_protein_panels)
    })
    .dg_register_selectors("dg")

    dg_plot_dim  <- reactive(.dg_dim(dg_fig_data(), input$dg_plot_font_size))
    dg_gtable_fn <- function(fd, dim) .dg_gtable(fd, dim, input$dg_plot_font_size,
      input$dg_plot_point_size, input$dg_plot_theme, input$dg_plot_title, input$dg_caldera_hc_thresh)
    dg_prov_table <- reactive(.dg_prov_df(dg_fig_data()$prov))

    output$dg_plot <- renderPlot({
      fd <- dg_fig_data(); req(fd, fd$mol)
      if (dg_plot_dim()[["height"]] >= 10000) return(NULL)
      gt <- dg_gtable_fn(fd, dg_plot_dim()); if (!is.null(gt)) grid::grid.draw(gt)
    })
    output$dg_evidence_table <- DT::renderDataTable({
      d <- dg_prov_table(); if (is.null(d)) return(NULL); .tx_gsea_datatable(d)
    })

    output$tx_drug_magma_evidence <- renderUI({
      if (!isTRUE(has_magma_evidence(gwas_data(), selected_gwas()))) return(NULL)   # older bundle: no block
      sel <- dg_selected()
      if (sel$over_cap)
        return(tagList(hr(), tags$p(tags$b(style = "color:#b00;", sprintf(
          "Select at most %d drugs (you selected %d). Deselect some rows to see the figure.",
          DRUG_MAGMA_MAX_DRUGS, sel$n)))))
      if (!length(sel$names))
        return(tags$p(tags$em("Select one or more drug rows above (up to 6) to see how their target genes link to the gene-level evidence.")))
      .dg_evidence_taglist(ns, "dg", dg_fig_data(), dg_plot_dim(),
        heading = sprintf("Target-gene evidence for %s", paste(sel$names, collapse = ", ")),
        intro = "The drug-target strip on the left links each gene to the selected drug(s); the remaining facets show that gene's molecular associations across GenoDisc (information only — the panels are not summarised into a score).")
    })

    .dg_register_downloads("dg", dg_fig_data, dg_prov_table, dg_plot_dim, dg_gtable_fn)

    # ---- ATC MAGMA class -> drug-gene evidence figure for its top drugs ----
    # Selecting one ATC class shows the same figure for the ATC_MAGMA_TOP_DRUGS
    # most-significant drugs (by MAGMA drug-set P) in that class.
    .dg_register_selectors("adg")

    adg_drugs <- reactive({
      sel <- input$tx_atc_magma_table_rows_selected
      if (is.null(sel) || !length(sel)) return(NULL)
      df <- atc_magma_tbl(); if (is.null(df) || sel[1] > nrow(df)) return(NULL)
      row <- df[sel[1], ]
      lvl <- if ("Level" %in% names(row)) row$Level else "L3"
      d <- get_atc_class_drugs(gwas_data(), selected_gwas(), code = row$`ATC Code`,
                               level = lvl, panel = NULL, engine = "magma")
      if (is.null(d) || !nrow(d)) return(NULL)
      d <- as.data.frame(d)
      if ("P" %in% names(d)) d <- d[order(d$P), ]
      drugs <- unique(d$Name)
      list(names = head(drugs, ATC_MAGMA_TOP_DRUGS), class = row$Name,
           level = lvl, n_class = length(drugs))
    })

    adg_fig_data <- reactive({
      dd <- adg_drugs(); if (is.null(dd) || !length(dd$names)) return(NULL)
      mol <- dg_mol_all(); req(mol)
      la <- .dg_links_for_drugs(gwas_data(), selected_gwas(), dd$names)
      .dg_assemble_fig(la, dd$names, isTRUE(input$adg_show_pert), mol,
                       input$adg_methods, input$adg_expr_panels, input$adg_protein_panels)
    })
    adg_plot_dim  <- reactive(.dg_dim(adg_fig_data(), input$adg_plot_font_size))
    adg_gtable_fn <- function(fd, dim) .dg_gtable(fd, dim, input$adg_plot_font_size,
      input$adg_plot_point_size, input$adg_plot_theme, input$adg_plot_title, input$adg_caldera_hc_thresh)
    adg_prov_table <- reactive(.dg_prov_df(adg_fig_data()$prov))

    output$adg_plot <- renderPlot({
      fd <- adg_fig_data(); req(fd, fd$mol)
      if (adg_plot_dim()[["height"]] >= 10000) return(NULL)
      gt <- adg_gtable_fn(fd, adg_plot_dim()); if (!is.null(gt)) grid::grid.draw(gt)
    })
    output$adg_evidence_table <- DT::renderDataTable({
      d <- adg_prov_table(); if (is.null(d)) return(NULL); .tx_gsea_datatable(d)
    })

    output$tx_atc_magma_evidence <- renderUI({
      if (!isTRUE(has_magma_evidence(gwas_data(), selected_gwas())))
        return(tags$p(tags$em("Per-drug target-gene evidence is not available in this bundle.")))
      dd <- adg_drugs()
      if (is.null(dd) || !length(dd$names))
        return(tags$p(tags$em("Select an ATC class row above to see its most-significant drugs' target-gene evidence.")))
      shown_n <- length(dd$names)
      topnote <- if (dd$n_class > shown_n)
        sprintf(" (top %d of %d drugs by MAGMA P)", shown_n, dd$n_class)
      else sprintf(" (%d drug%s)", shown_n, if (shown_n == 1) "" else "s")
      .dg_evidence_taglist(ns, "adg", adg_fig_data(), adg_plot_dim(),
        heading = sprintf("Target-gene evidence — %s%s", dd$class, topnote),
        intro = "The strip links each gene to the most-significant drugs in this ATC class; the remaining facets show that gene's molecular associations across GenoDisc (information only — the panels are not summarised into a score).")
    })
    .dg_register_downloads("adg", adg_fig_data, adg_prov_table, adg_plot_dim, adg_gtable_fn)

  })
}
