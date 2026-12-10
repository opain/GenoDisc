#' Column-guide legend for a Molecular Associations results table.
#'
#' @param which One of "magma", "fusion", "smr_expr", "smr_protein", "panel".
#' @return A gd_legend() tag describing that table's columns.
mol_table_legend <- function(which) {
  lg_pfdr  <- "Benjamini-Hochberg FDR-adjusted p-value; < 0.05 is the usual significance threshold."
  lg_coloc <- paste0(
    "Colocalisation posterior probabilities: PP3 = expression and trait have distinct causal ",
    "variants; PP4 = they share one causal variant (high PP4 supports a genuine link).")
  items <- switch(which,
    magma = list(
      "CHR" = "Chromosome.",
      "START / STOP" = "Gene start and stop position (base pairs).",
      "ID" = "Gene symbol.",
      "P" = "MAGMA gene-based association p-value.",
      "P.FDR" = lg_pfdr),
    fusion = list(
      "PANEL" = "Expression/protein reference panel (tissue or dataset) used.",
      "CHR" = "Chromosome.",
      "P0 / P1" = "Gene start and end position (base pairs).",
      "Ensembl ID / Gene Symbol" = "Gene identifiers.",
      "Z" = "TWAS/PWAS Z-score: sign gives the direction and magnitude the strength of the molecular-trait association.",
      "P" = "TWAS/PWAS association p-value.",
      "P.FDR" = lg_pfdr,
      "COLOC.PP3 / COLOC.PP4" = lg_coloc,
      "High Confidence" = "TRUE = FDR-significant (P.FDR < 0.05) and colocalised (PP4-supported)."),
    smr_expr = list(
      "PANEL" = "Expression reference panel (eQTL dataset) used.",
      "CHR / BP" = "Chromosome and position of the probe/variant.",
      "Ensembl ID / Gene Symbol" = "Gene identifiers.",
      "BETA / SE" = "SMR effect estimate and its standard error.",
      "P" = "SMR association p-value.",
      "P.FDR" = lg_pfdr,
      "P (HEIDI)" = "HEIDI test p-value; > 0.05 favours a single shared causal variant over linkage.",
      "High Confidence" = "TRUE = FDR-significant SMR and HEIDI not rejected (P (HEIDI) > 0.05)."),
    smr_protein = list(
      "PANEL" = "Protein reference panel (pQTL dataset) used.",
      "CHR / BP" = "Chromosome and position of the probe/variant.",
      "Ensembl ID / Gene Symbol" = "Gene identifiers.",
      "BETA / SE" = "SMR effect estimate and its standard error.",
      "P" = "SMR association p-value.",
      "P.FDR" = lg_pfdr,
      "P (HEIDI)" = "HEIDI test p-value; > 0.05 favours a single shared causal variant over linkage."),
    panel = list(
      "Panel" = "Reference-panel name.",
      "Software" = "Method the panel is used with (FUSION or SMR).",
      "Type" = "Molecular feature type (expression, splicing or protein).",
      "Ancestry" = "Genetic ancestry of the panel's reference dataset.",
      "N Individuals" = "Number of individuals in the panel's reference dataset.",
      "N Genes" = "Number of genes/features available in the panel.")
  )
  gd_legend(items, heading = "Column guide")
}

`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

#' Resolve the "Plot options" theme dropdown value to a ggplot theme function.
mol_theme_fn <- function(name) {
  switch(name %||% "bw",
    bw = ggplot2::theme_bw,
    minimal = ggplot2::theme_minimal,
    classic = ggplot2::theme_classic,
    light = ggplot2::theme_light,
    ggplot2::theme_bw
  )
}

#' Build the Molecular Associations summary heatmap as a gtable
#'
#' Mirrors the drug/atc enrichment plot pattern (`build_tx_drug_gtable`):
#' returns a gtable that renderPlot draws via grid.draw, per-facet widths
#' scaled by a min-2 panel-count floor, and legend space reserved via
#' `reserve_legend_space` so the colourbar stays visible for short plots.
#'
#' @param all_func_res Filtered summary data (from `mol_assoc_summary_data_filtered()`).
#' @param locus_mode `TRUE` for the by-locus layout, `FALSE` for alphabetical.
#' @param locus_map Data frame with `ID`, `BP`, `Locus`, `locus_order` used
#'   in locus mode (ignored otherwise).
#' @param font_size Base font size in pt (default 14).
#' @param point_size Base point size for the main Z-score dots (default 4).
#' @param theme_fn A ggplot theme function (e.g. `ggplot2::theme_bw`).
#' @param title Optional plot title; empty string draws no title.
#' @param panel_h_pt Panel-row height (pt) from `plot_dim_mol()[["panel_h_pt"]]`;
#'   passed to `reserve_legend_space` so the colourbar stays visible on
#'   short plots.
#' @param left_pad_pt Left `plot.margin` in pt from
#'   `plot_dim_mol()[["left_pad_pt"]]` — absorbs rotated x-tick overflow of
#'   the leftmost facet so long panel names don't run off the screen.
#' @param drug_links Optional data frame adding a leading "Drug targets" facet
#'   (the drug-gene evidence drill-down). Columns `ID` (gene), `drug` (→ a Panel
#'   column), `link_class` ("pharmacological" | "expression-signature") and
#'   `direction` ("up" | "down" | NA). Drawn with fixed-aesthetic markers only, so
#'   the Z / CALDERA scales are untouched. `NULL` (default) leaves the Molecular
#'   Associations output unchanged.
build_mol_assoc_gtable <- function(all_func_res, locus_mode, locus_map,
                                    font_size = 14, point_size = 4,
                                    theme_fn = ggplot2::theme_bw, title = "",
                                    panel_h_pt = NULL, left_pad_pt = 0,
                                    caldera_hc_thresh = 0.5, drug_links = NULL) {
  if (is.null(all_func_res) || nrow(all_func_res) == 0) return(NULL)

  # Fill missing Panel × Method × ID combos so every facet is present even
  # when the current gene subset has no data for it. Panel/Method slots
  # come from the ORIGINAL data (including Placeholder rows added upstream
  # in mol_assoc_summary_data_filtered), so a Panel/Method whose only
  # matching row is a Placeholder still shows up as an empty facet.
  dt <- data.table::as.data.table(all_func_res)
  if (nrow(dt) == 0) return(NULL)
  # PoPS/CALDERA carry a `Prio` column (point-size encoding); absent when those
  # analyses are off, so default it so the select + join below are uniform.
  if (!"Prio" %in% names(dt)) dt[, Prio := NA_real_]
  slots   <- unique(dt[, .(Panel, Method, Type)])
  # Union in any drug-target genes so every target gene gets a row even if it
  # has no molecular-association data (blank cells + a strip marker).
  all_ids <- unique(c(dt$ID[dt$ID != 'Placeholder'],
                      if (!is.null(drug_links) && nrow(drug_links) > 0) as.character(drug_links$ID)))
  if (length(all_ids) == 0) return(NULL)
  grid_dt <- slots[, .(ID = all_ids), by = .(Panel, Method, Type)]
  vals    <- dt[ID != 'Placeholder', .(Panel, Method, ID, Z, Sig, Coloc, Prio)]
  all_func_res_all <- vals[grid_dt, on = c("Panel", "Method", "ID")]
  all_func_res_all[is.na(Sig),   Sig   := 0]
  all_func_res_all[is.na(Coloc), Coloc := 0]

  all_func_res_all$Group <- make_group_labels(all_func_res_all$Method, all_func_res_all$Type)

  # Optional drug-target link strip: a leading "Drug targets" facet with one
  # Panel column per selected drug and a marker where the gene is a target of
  # that drug. Built as ordinary rows (Group set directly, so make_group_labels
  # above never sees them) and drawn later with fixed-aesthetic geoms.
  drug_group <- "Drug\ntargets"   # two lines so the facet strip label isn't cramped
  has_drug_strip <- !is.null(drug_links) && nrow(drug_links) > 0
  if (has_drug_strip) {
    dl <- data.table::as.data.table(drug_links)[, .(
      ID = as.character(ID), Panel = as.character(drug),
      link_class = as.character(link_class), direction = as.character(direction))]
    strip_grid <- data.table::CJ(ID = all_ids, Panel = unique(dl$Panel), unique = TRUE)
    strip <- dl[strip_grid, on = c("ID", "Panel")]          # link info only where the gene is a target
    strip[, `:=`(Method = "Drug\nTargets", Type = "", Z = NA_real_,
                 Sig = 0, Coloc = 0, Prio = NA_real_, Group = drug_group)]
    all_func_res_all <- data.table::rbindlist(list(all_func_res_all, strip),
                                              use.names = TRUE, fill = TRUE)
  }

  groups <- get_group_order()
  if (has_drug_strip) groups <- c(drug_group, groups)
  groups <- groups[groups %in% all_func_res_all$Group]
  all_func_res_all$Group <- factor(all_func_res_all$Group, levels = groups)

  # Locus mode requires positioned features; caller ensures locus_map is valid.
  if (locus_mode) {
    all_func_res_all <- merge(
      all_func_res_all, locus_map[, c("ID", "BP", "Locus", "locus_order")],
      by = "ID", all.x = TRUE)
    unplaced <- is.na(all_func_res_all$locus_order)
    max_order <- suppressWarnings(max(all_func_res_all$locus_order, na.rm = TRUE))
    if (!is.finite(max_order)) max_order <- 0
    all_func_res_all$Locus[unplaced] <- "Unplaced"
    all_func_res_all$locus_order[unplaced] <- max_order + 1
    all_func_res_all$BP[unplaced] <- Inf

    # NB `dt[i, "ID"]` on a data.table returns a data.table (not a vector),
    # so use `$ID[order]` to keep this compatible with the data.table pipeline.
    ord <- order(all_func_res_all$locus_order,
                 all_func_res_all$BP,
                 as.character(all_func_res_all$ID))
    gene_order <- unique(all_func_res_all$ID[ord])
    all_func_res_all$ID <- factor(all_func_res_all$ID, levels = rev(gene_order))
    locus_levels <- unique(all_func_res_all$Locus[order(all_func_res_all$locus_order)])
    all_func_res_all$Locus <- factor(all_func_res_all$Locus, levels = locus_levels)
  } else {
    all_func_res_all <- all_func_res_all[order(as.character(all_func_res_all$ID)), ]
    all_func_res_all$ID <- factor(all_func_res_all$ID, levels = rev(unique(as.character(all_func_res_all$ID))))
  }

  # Per-facet width scaling — mirrors build_tx_drug_gtable: min-2 floor on
  # panel count so 1-panel facets (MAGMA / SuSiE / Nearest Gene) keep enough
  # room for their multi-line strip titles.
  group_siz <- do.call(rbind, lapply(groups, function(g)
    data.frame(Group = g, Size = length(unique(all_func_res_all$Panel[all_func_res_all$Group == g])))))
  group_siz$Size[group_siz$Size < 2] <- 2
  group_siz$Prop  <- group_siz$Size / sum(group_siz$Size)
  group_siz$Width <- 4 * group_siz$Prop

  all_func_res_all <- data.table::data.table(all_func_res_all)

  # Three independent colour legends, horizontal across the top:
  #  * TWAS / PWAS / SMR are directional (signed Z) -> blue→white→red.
  #  * MAGMA is non-directional (unsigned magnitude) -> its OWN white→green scale
  #    (a second `colour` scale via ggnewscale, since base ggplot allows only one).
  #  * CALDERA prioritiser -> purple `fill`.
  # SuSiE fine-mapping / Nearest gene become a solid BLACK presence marker.
  signed_rows <- all_func_res_all[!grepl('^SuSiE', Method) & Method != 'Nearest\nGene' &
                                  !grepl('^CALDERA', Method) & Method != 'MAGMA' & Group != drug_group, ]
  magma_rows  <- all_func_res_all[Method == 'MAGMA', ]
  mz <- suppressWarnings(max(abs(signed_rows$Z), na.rm = TRUE)); if (!is.finite(mz) || mz == 0) mz <- 1
  mm <- suppressWarnings(max(magma_rows$Z,       na.rm = TRUE)); if (!is.finite(mm) || mm == 0) mm <- 1
  x  <- c(0, 0.5, 1)   # white sits at Z = 0 on the symmetric blue→red ramp

  cbar <- function(ord) ggplot2::guide_colourbar(order = ord, direction = "horizontal",
                                                 title.position = "top", barwidth = grid::unit(90, "pt"))
  # Only add a colour/fill scale when rows that use it survive the filter, so a
  # deselected method doesn't leave an empty legend (and new_scale_colour is only
  # inserted when there is a prior colour scale to close off).
  has_signed  <- nrow(signed_rows) > 0
  has_magma   <- nrow(magma_rows) > 0
  has_caldera <- any(grepl('^CALDERA', all_func_res_all$Method) & !is.na(all_func_res_all$Prio))

  heatmap <- ggplot2::ggplot(data = all_func_res_all, ggplot2::aes(x = Panel, y = ID)) +
    theme_fn() +
    # geom_blank on the full data ensures every facet's x-scale is trained,
    # so empty facets (Panel/Method combos with no matching gene data) still
    # show their panel background, x-tick labels, and gridlines.
    ggplot2::geom_blank() +
    # Solid black circle behind FDR-significant (and CALDERA top-ranked) genes.
    ggplot2::geom_point(data = all_func_res_all[all_func_res_all$Sig == TRUE, ], ggplot2::aes(x = Panel, y = ID), colour = 'black', size = point_size + 1) +
    # Solid black square behind genes with colocalisation (+ FDR-sig)...
    ggplot2::geom_point(data = all_func_res_all[all_func_res_all$Coloc == TRUE & all_func_res_all$Sig == TRUE, ], ggplot2::aes(x = Panel, y = ID), colour = 'black', shape = 15, size = point_size + 2) +
    # ...and behind CALDERA genes whose probability exceeds the HC threshold
    # (same solid-square-behind treatment as colocalised genes).
    ggplot2::geom_point(data = all_func_res_all[grepl('^CALDERA', all_func_res_all$Method) & !is.na(all_func_res_all$Prio) & all_func_res_all$Prio > caldera_hc_thresh, ], ggplot2::aes(x = Panel, y = ID), colour = 'black', shape = 15, size = point_size + 2) +
    # SuSiE fine-mapping / Nearest gene: a solid BLACK presence marker.
    ggplot2::geom_point(data = all_func_res_all[(grepl('^SuSiE', all_func_res_all$Method) | all_func_res_all$Method == 'Nearest\nGene') & !is.na(all_func_res_all$Z), ], ggplot2::aes(x = Panel, y = ID), colour = 'black', size = point_size + 1)

  # TWAS / PWAS / SMR: directional Z, blue→white→red.
  if (has_signed) heatmap <- heatmap +
    ggplot2::geom_point(data = signed_rows, ggplot2::aes(colour = Z), size = point_size) +
    ggplot2::scale_colour_gradientn(colours = c("#0066FF", "#0099FF", "#FFFFFF", "#FF6666", "#FF0000"), na.value = NA, name = "TWAS/PWAS Z-score", limits = c(-mz, mz), values = x, guide = cbar(1))
  # MAGMA: non-directional magnitude, white→green on its own colour scale.
  if (has_magma) {
    if (has_signed) heatmap <- heatmap + ggnewscale::new_scale_colour()
    heatmap <- heatmap +
      ggplot2::geom_point(data = magma_rows, ggplot2::aes(colour = Z), size = point_size) +
      ggplot2::scale_colour_gradientn(colours = c("#FFFFFF", "#00CC66"), na.value = NA, name = "MAGMA Z score", limits = c(0, mm), guide = cbar(2))
  }
  # CALDERA facet: a PURPLE circle shaded by the gene's maximum CALDERA probability,
  # drawn ON TOP of the black top-gene circle / HC square so those read as a ring /
  # square behind it (mirrors FDR-sig + coloc TWAS/PWAS).
  if (has_caldera) heatmap <- heatmap +
    ggplot2::geom_point(data = all_func_res_all[grepl('^CALDERA', all_func_res_all$Method) & !is.na(all_func_res_all$Prio), ], ggplot2::aes(x = Panel, y = ID, fill = Prio), shape = 21, colour = 'grey35', stroke = 0.3, size = point_size) +
    ggplot2::scale_fill_gradient(low = '#efe6f7', high = '#5b2d91', limits = c(0, 1), breaks = c(0, 0.5, 1), na.value = 'grey90', name = "CALDERA probability", guide = cbar(3))

  heatmap <- heatmap +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   plot.title = ggplot2::element_text(hjust = 0.5),
                   legend.position = "top", legend.box = "horizontal", legend.title = ggplot2::element_text(size = font_size - 3)) +
    ggplot2::labs(x = '', y = '', title = if (nzchar(title)) title else NULL) +
    ggplot2::theme(text = ggplot2::element_text(size = font_size),
                   plot.margin = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                                 l = left_pad_pt, unit = "pt"))

  # Drug-target strip markers (fixed aesthetics — no mapped scale). Colour encodes
  # the link class (dark = pharmacological response; grey = drug-induced expression
  # signature); shape encodes direction (circle = none; ▼ shape 25 = down; ▲ shape
  # 24 = up — inhibition/down-regulation vs activation/up-regulation per the class).
  if (has_drug_strip) {
    sdat <- all_func_res_all[all_func_res_all$Group == drug_group & !is.na(all_func_res_all$link_class), ]
    sub  <- function(cls, dir) if (identical(dir, 'none'))
      sdat[sdat$link_class == cls & !(sdat$direction %in% c('up', 'down')), ]
      else sdat[sdat$link_class == cls & sdat$direction %in% dir, ]
    DK <- '#1A1A1A'; GY <- '#9E9E9E'
    heatmap <- heatmap +
      ggplot2::geom_point(data = sub('pharmacological',     'none'), ggplot2::aes(x = Panel, y = ID), shape = 16, colour = DK, size = point_size) +
      ggplot2::geom_point(data = sub('pharmacological',     'down'), ggplot2::aes(x = Panel, y = ID), shape = 25, colour = DK, fill = DK, size = point_size) +
      ggplot2::geom_point(data = sub('pharmacological',     'up'),   ggplot2::aes(x = Panel, y = ID), shape = 24, colour = DK, fill = DK, size = point_size) +
      ggplot2::geom_point(data = sub('expression-signature', 'none'), ggplot2::aes(x = Panel, y = ID), shape = 16, colour = GY, size = point_size) +
      ggplot2::geom_point(data = sub('expression-signature', 'down'), ggplot2::aes(x = Panel, y = ID), shape = 25, colour = GY, fill = GY, size = point_size) +
      ggplot2::geom_point(data = sub('expression-signature', 'up'),   ggplot2::aes(x = Panel, y = ID), shape = 24, colour = GY, fill = GY, size = point_size)
  }

  if (locus_mode) {
    # `space = "free_y"` gives each locus row a height proportional to its
    # gene count, while leaving x-widths at 1null each — that lets the
    # `group_siz$Width` multiplier below apply proportional widths (with
    # the min-2 floor) exactly as it does in gene mode. Using `space =
    # "free"` here would pre-scale x-widths by arity and the multiplier
    # would double-scale.
    heatmap <- heatmap +
      ggplot2::facet_grid(Locus ~ Group, scales = "free", space = "free_y") +
      ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0),
                     panel.spacing.y = grid::unit(4, "pt"))
  } else {
    heatmap <- heatmap +
      ggplot2::facet_wrap(~ Group, nrow = 1, scales = "free_x") +
      ggplot2::scale_y_discrete(limits = unique(rev(all_func_res_all$ID)))
  }

  gt <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(heatmap))
  # Multiply per-facet width by group_siz$Width so 1-panel facets get the
  # min-2 floor. Panel naming is `panel-<x_facet_index>-<y_facet_index>`
  # for both facet_wrap (y_index always 1) and facet_grid, so the same
  # regex targets column i in both modes.
  for (i in seq_len(nrow(group_siz))) {
    panel_l <- unique(gt$layout$l[grep(paste0('^panel-', i, '-\\d+$'), gt$layout$name)])
    if (length(panel_l) > 0) {
      gt$widths[panel_l] <- group_siz$Width[i] * gt$widths[panel_l]
    }
  }
  # Legends are horizontal across the top, so no right-hand reservation is needed
  # (reserve_legend_space handled the old vertical right-side colourbars).
  gt
}

#' Single-GWAS Summary body for the Molecular Associations tab.
#'
#' Extracted from the tab body so both the single-GWAS and compare
#' bodies can live in the DOM permanently under conditionalPanel gates
#' (see `molAssocUI`). Keeping the widgets bound at all times avoids
#' the plot-disappearance and download-routing breakage that happened
#' when this content was swapped in via `renderUI`.
mol_assoc_single_ui <- function(ns) {
  tagList(
    p("This tab shows a heatmap summarising, for each gene, whether it is associated with the trait across every method and reference panel included in the analysis. Use ", tags$b("Filter data"), " to control which results appear and ", tags$b("Plot options"), " to customise or download the figure."),
    hr(),
    tags$details(class = "gd-details",
      tags$summary("Filter data"),
      tags$div(class = "gd-details-body",
        tags$p(class = "gd-details-intro",
          "Choose which molecular-association results appear in the heatmap, ",
          "restrict the view to specific genes, and decide how a gene is ",
          "labelled ", tags$em("high-confidence"), "."),
        fluidRow(
          # These four selectInputs live behind `output$mol_body` renderUI
          # (built server-side in molAssocServer), so their client-side
          # binding doesn't exist until the user visits the tab. Populating
          # via updateSelectInput races with binding — messages sent before
          # the widget is bound are silently dropped, leaving empty
          # dropdowns. Render each widget via its own renderUI so choices
          # are baked in at widget-creation time.
          column(4,
            uiOutput(ns("selected_methods_mol_ui")),
            uiOutput(ns("mol_nearest_pc_ui")),
            uiOutput(ns("selected_expr_panels_mol_ui")),
            uiOutput(ns("selected_protein_panels_mol_ui"))
          ),
          column(4,
            textInput(ns("geneInput_mol"), "Show only these genes (comma- or space-separated):"),
            uiOutput(ns("selected_group_hc_mol_ui"))
          ),
          column(4,
            radioButtons(ns("mol_layout"), "Feature ordering:",
                         choices = c("Alphabetical" = "alphabetical",
                                     "By locus (genomic position)" = "locus"),
                         selected = "alphabetical"),
            radioButtons(ns("conf_only_mol"), "Show high-confidence genes only :",
                         choices = c("True" = T, "False" = F), selected = T),
            numericInput(ns("caldera_hc_thresh"),
                         "CALDERA high-confidence threshold:",
                         value = 0.5, min = 0, max = 1, step = 0.05)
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
            textInput(ns("plot_title"), "Plot title (optional):", value = ""),
            selectInput(ns("plot_theme"), "Theme:",
                        choices = c("Black & white" = "bw",
                                    "Minimal" = "minimal",
                                    "Classic" = "classic",
                                    "Light" = "light"),
                        selected = "bw")
          ),
          column(4,
            sliderInput(ns("plot_font_size"), "Font size (pt):",
                        min = 10, max = 20, value = 14, step = 1),
            sliderInput(ns("plot_point_size"), "Point size:",
                        min = 2, max = 8, value = 4, step = 1)
          ),
          column(4,
            selectInput(ns("dl_format"), "Download format:",
                        choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                        selected = "png"),
            selectInput(ns("dl_units"), "Units:",
                        choices = .dl_units_choices, selected = "in"),
            numericInput(ns("dl_width"), "Width:",
                         value = 12, min = 0.1, max = 20000, step = 0.5),
            numericInput(ns("dl_height"), "Height:",
                         value = 8, min = 0.1, max = 20000, step = 0.5),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'png'", ns("dl_format")),
              numericInput(ns("dl_dpi"), "Resolution (DPI, PNG only):",
                           value = 300, min = 72, max = 600, step = 25)
            ),
            downloadButton(ns("download_plot"), "Download plot")
          )
        )
      )
    ),
    br(),
    uiOutput(ns("message_too_large_mol")),
    uiOutput(ns("message_no_genes_mol")),
    uiOutput(ns("message_no_positions_mol")),
    uiOutput(ns("mol_assoc_plot.ui"), class = "gd-busy")  # spinner while the plot data are prepared (app.R)
  )
}

#' Molecular Associations module UI
#'
#' @param id Module namespace id
#' @return UI elements for the Molecular Associations tab
# Helper: the per-method tabPanel list, used inside both the flat
# (single-GWAS) and nested (multi-GWAS) mol_assoc structures. Method
# tabs live in a tabsetPanel with id `mol_method_tabs` in both cases
# so the config-flag visibility observer can target them consistently.
.mol_method_tab_panels <- function(ns) list(
  tabPanel(title = "Summary", value = "summary",
    br(),
    mol_assoc_single_ui(ns)
  ),
  tabPanel(title = "MAGMA", value = "magma",
    br(),
    p("MAGMA gene association results for the selected GWAS."), hr(), br(),
    fluidRow(column(width = 6, dataTableOutput(ns("mol_assoc_magma_table")))),
    mol_table_legend("magma"), br()
  ),
  tabPanel(title = "Expression - FUSION", value = "expr_fusion",
    br(),
    p("Differential expression association results from FUSION for the selected GWAS."), hr(), br(),
    fluidRow(column(width = 9, dataTableOutput(ns("mol_assoc_fusion_expr_table")))),
    mol_table_legend("fusion"), br()
  ),
  tabPanel(title = "Protein - FUSION", value = "prot_fusion",
    br(),
    p("Differential protein level association results from FUSION for the selected GWAS."), hr(), br(),
    fluidRow(column(width = 9, dataTableOutput(ns("mol_assoc_fusion_protein_table")))),
    mol_table_legend("fusion"), br()
  ),
  tabPanel(title = "Expression - SMR", value = "expr_smr",
    br(),
    p("Differential expression association results from SMR for the selected GWAS."), hr(), br(),
    fluidRow(column(width = 9, dataTableOutput(ns("mol_assoc_smr_expr_table")))),
    mol_table_legend("smr_expr"), br()
  ),
  tabPanel(title = "Protein - SMR", value = "prot_smr",
    br(),
    p("Differential protein level association results from SMR for the selected GWAS."), hr(), br(),
    fluidRow(column(width = 9, dataTableOutput(ns("mol_assoc_smr_protein_table")))),
    mol_table_legend("smr_protein"), br()
  )
)

.mol_panel_info_tab <- function(ns) tabPanel(
  title = "Panel Info.", value = "panel_info",
  br(),
  p("Number of features and individuals for each reference panel used by the pipeline (bundle-level; identical for every GWAS). ",
    "Training population and publication for each panel: ",
    tags$a(href = "https://opain.github.io/GenoDisc/pipeline_technical.html#reference-panels",
           target = "_blank", rel = "noopener", "Reference panels \u2197"), "."),
  hr(), br(),
  fluidRow(column(width = 7, dataTableOutput(ns("panel_info_table")))),
  mol_table_legend("panel"), br()
)

molAssocUI <- function(id) {
  ns <- NS(id)

  tabPanel(
    title = "Molecular Associations",
    br(),
    p("Molecular association results. On multi-GWAS bundles the per-trait content (Summary + MAGMA / FUSION / SMR tables) lives under the Single GWAS sub-tab, Multi-GWAS shows the cross-GWAS gene comparison, and Panel Info is bundle-level. On single-GWAS bundles the per-trait tabs and Panel Info sit at the top level directly."),
    uiOutput(ns("mol_cross_ancestry_note")),
    hr(),
    # Dynamic tab structure — flat for single-GWAS bundles, nested
    # (Single GWAS / Multi-GWAS / Panel Info) for multi-GWAS bundles.
    # Built server-side via renderUI in molAssocServer.
    uiOutput(ns("mol_body"))
  )
}

#' Molecular Associations module server
#'
#' @param id Module namespace id
#' @param gwas_data Reactive returning the loaded GWAS data list
#' @param selected_gwas Reactive returning the currently selected GWAS name
#' @param config_flags Reactive returning a list from parse_config_flags()
molAssocServer <- function(id, gwas_data, selected_gwas, config_flags,
                            selected_gwas_multi = NULL,
                            comparison_mode = NULL,
                            comparison_long = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Cross-GWAS gene compare sub-module. Registered unconditionally so its
    # outputs exist even when we're in single-GWAS mode; it self-guards via
    # its own reactives.
    if (!is.null(selected_gwas_multi) && !is.null(comparison_long)) {
      gene_compare_server("gene_compare",
                            gwas_data, selected_gwas_multi, comparison_long)
    }

    # Per-tab GWAS picker for the Single GWAS sub-tab. Renders every
    # per-GWAS view (Summary heatmap, MAGMA table, FUSION tables,
    # SMR tables) for the picked GWAS. renderUI so choices are baked
    # in at widget creation.
    # Dynamic tab-body structure. Rebuilt only when comparison_mode()
    # changes (bundle-fixed), so the method-tab dataTable outputs are
    # created once per bundle load and their bindings stay stable.
    #
    #   single-GWAS: flat tabsetPanel(Summary, MAGMA, FUSION, SMR, Panel Info)
    #   multi-GWAS:  outer tabsetPanel(Single GWAS [nested method tabs +
    #                                    GWAS picker], Multi-GWAS, Panel Info)
    #
    # `mol_method_tabs` is the id of the tabsetPanel containing the
    # per-method tabs in either mode, so apply_mol_assoc_visibility can
    # target it consistently.
    output$mol_body <- renderUI({
      ns_local <- session$ns
      method_tabs <- .mol_method_tab_panels(ns_local)
      # Effector-gene prioritisation (PoPS / CALDERA / credible-set coding) is
      # mounted as a method tab here rather than a top-level tab (feedback x).
      # effectorUI uses its own absolute "effector" namespace, matched by the
      # top-level effectorServer("effector", ...) call in app.R; DOM nesting
      # does not affect that binding. Shown only when effector analyses ran.
      if (isTRUE(config_flags()$effector))
        method_tabs <- c(method_tabs, list(effectorUI("effector")))
      panel_info <- .mol_panel_info_tab(ns_local)
      is_multi <- !is.null(selected_gwas_multi) &&
                    length(selected_gwas_multi()) > 1L

      if (is_multi) {
        tabsetPanel(
          id = ns_local("mol_assoc_tabset"),
          tabPanel(
            title = "Single GWAS", value = "single_gwas",
            uiOutput(ns_local("mol_single_gwas_ui")),
            do.call(tabsetPanel,
                     c(list(id = ns_local("mol_method_tabs")), method_tabs))
          ),
          tabPanel(
            title = "Multi-GWAS", value = "multi_gwas",
            gene_compare_ui(NS(ns_local("gene_compare")))
          ),
          panel_info
        )
      } else {
        do.call(tabsetPanel,
                 c(list(id = ns_local("mol_method_tabs")),
                   method_tabs,
                   list(panel_info)))
      }
    })

    # Picker rendered lazily inside the Single-GWAS sub-tab body
    # (multi-mode only). Style is embedded here rather than in a
    # UI-side wrapper div, so a NULL return in single-mode leaves no
    # residual margin.
    if (!is.null(selected_gwas_multi)) {
      output$mol_single_gwas_ui <- renderUI({
        gwas_vec <- selected_gwas_multi()
        req(length(gwas_vec) >= 1)
        cur <- isolate(input$mol_single_gwas)
        keep <- if (!is.null(cur) && cur %in% gwas_vec) cur else gwas_vec[1L]
        choices <- gwas_choices(gwas_data(), gwas_vec)
        widest <- max(nchar(names(choices)), 12L, na.rm = TRUE)
        w_px   <- max(320L, as.integer(round(widest * 8.5)) + 60L)
        div(style = sprintf("width: %dpx; margin-bottom: 10px;", w_px),
          selectInput(session$ns("mol_single_gwas"), "GWAS:",
                       choices = choices, selected = keep,
                       multiple = FALSE, width = "100%"))
      })
    }

    # Fallback for outputs that fire before the picker widget has been
    # bound on the client.
    .pick_mol_gwas <- function() {
      v <- input$mol_single_gwas
      if (is.null(v) || !nzchar(v)) selected_gwas() else v
    }

    # TRUE when the picked GWAS was analysed with ancestry-mismatched (European)
    # FUSION/SMR weight panels. package_results sets gwas_qc$cross_ancestry_weights
    # and NA-outs the COLOC (PP3/PP4) and HEIDI columns in that case, because those
    # colocalisation tests are not valid across ancestries. Used to flag this in the
    # UI and to drop the (all-NA) COLOC/HEIDI columns from the FUSION/SMR tables.
    .mol_cross_ancestry <- function() {
      g <- .pick_mol_gwas()
      if (is.null(gwas_data()) || is.null(g)) return(FALSE)
      qc <- tryCatch(gd_read(gwas_data(), g, "gwas_qc"), error = function(e) NULL)
      isTRUE(qc$cross_ancestry_weights)
    }

    # Per-panel ancestry status across the molecular-method tables for the picked
    # GWAS. has_anc = a new bundle carrying per-panel metadata; any_mismatch = at
    # least one selected panel is cross-ancestry with this GWAS.
    .mol_ancestry_status <- function() {
      g <- .pick_mol_gwas()
      out <- list(has_anc = FALSE, any_mismatch = FALSE)
      if (is.null(gwas_data()) || is.null(g)) return(out)
      for (b in c("mol_assoc/exp/fusion", "mol_assoc/protein/fusion",
                  "mol_assoc/exp/smr", "mol_assoc/protein/smr")) {
        o <- tryCatch(gd_read(gwas_data(), g, b), error = function(e) NULL)
        r <- if (is.null(o)) NULL else if (!is.null(o$res)) o$res else o$results
        if (!is.null(r) && "ancestry_match" %in% names(r)) {
          out$has_anc <- TRUE
          if (any(r$ancestry_match == "mismatch", na.rm = TRUE)) out$any_mismatch <- TRUE
        }
      }
      out
    }

    .mol_note_div <- function(...) div(style = paste0(
            "border: 1px solid var(--gd-border); ",
            "border-left: 4px solid var(--gd-accent-2); ",
            "background: var(--gd-panel-2); color: var(--gd-text-mute); ",
            "border-radius: var(--gd-r-card, 12px); ",
            "padding: 10px 14px; margin-top: 8px; font-size: 0.9em;"), ...)

    output$mol_cross_ancestry_note <- renderUI({
      req(gwas_data())
      st <- .mol_ancestry_status()
      if (st$has_anc) {
        # New bundle: ancestry is per panel. Only flag it when a selected panel is
        # actually cross-ancestry, and point to the Ancestry / Match columns rather
        # than declaring the whole GWAS cross-ancestry.
        if (!st$any_mismatch) return(NULL)
        .mol_note_div(
          tags$strong(style = "color: var(--gd-text);", "Some panels are cross-ancestry. "),
          "One or more selected panels do not match this GWAS's ancestry (see the ",
          "Ancestry / Match columns below). For those panels the effect estimate ",
          "(Z / BETA) is still shown, but colocalisation (COLOC) and the SMR HEIDI ",
          "test are omitted and the results are not high-confidence. Ancestry-matched ",
          "panels are unaffected, as is MAGMA."
        )
      } else {
        # Old bundle (no per-panel metadata): legacy GWAS-level note.
        if (!.mol_cross_ancestry()) return(NULL)
        .mol_note_div(
          tags$strong(style = "color: var(--gd-text);", "Cross-ancestry analysis. "),
          "This GWAS is non-European, while the FUSION and SMR weight panels are ",
          "European-ancestry. The TWAS/SMR effect estimates (Z / BETA) on the FUSION ",
          "and SMR tabs below are still informative, but colocalisation (COLOC ",
          "PP3/PP4) and the SMR HEIDI test are not valid across ancestries, so those ",
          "columns are omitted. MAGMA is ancestry-matched and unaffected."
        )
      }
    })

    ########
    # Show/hide method sub-tabs based on config
    ########

    # Hide method sub-tabs when the pipeline didn't run the corresponding
    # analysis. `mol_method_tabs` is the id of the tabsetPanel containing
    # the method tabs in both single- and multi-GWAS modes (see the
    # renderUI above), so this observer works for either.
    apply_mol_assoc_visibility <- function() {
      cf <- config_flags()
      if (is.null(cf)) return()
      tab_id <- "mol_method_tabs"
      if (cf$magma_gene) showTab(tab_id, "magma") else hideTab(tab_id, "magma")
      if (cf$twas) showTab(tab_id, "expr_fusion") else hideTab(tab_id, "expr_fusion")
      if (any(cf$pwas_panel_rosmap, cf$pwas_panel_banner))
        showTab(tab_id, "prot_fusion") else hideTab(tab_id, "prot_fusion")
      if (cf$smr_expression) showTab(tab_id, "expr_smr") else hideTab(tab_id, "expr_smr")
      if (cf$smr_protein_panel_rosmap) showTab(tab_id, "prot_smr") else hideTab(tab_id, "prot_smr")
    }

    # Fire on config_flags(), but also after mol_body renders so the
    # target tabsetPanel exists on the client. `input$mol_method_tabs`
    # only fires once the tabsetPanel is bound — using it as a
    # dependency guarantees the messages aren't dropped.
    observe({
      req(input$mol_method_tabs)
      apply_mol_assoc_visibility()
    })

    ########
    # Filter-widget choice population
    ########

    # Bundle-anchored summary reactive: reads the first GWAS in the bundle
    # (methods and panels are bundle-level via config flags, so choices are
    # stable across GWAS-picker changes in multi-mode). Using this instead
    # of `mol_assoc_summary_data()` avoids the filter widgets being torn
    # down and rebuilt every time the user switches the per-tab GWAS picker.
    bundle_mol_summary_data <- reactive({
      req(gwas_data(), config_flags())
      g0 <- gd_gwas(gwas_data())[1L]
      build_mol_assoc_data(gwas_data(), g0, config_flags())
    })

    output$selected_methods_mol_ui <- renderUI({
      req(bundle_mol_summary_data())
      methods <- unique(bundle_mol_summary_data()$Method)
      # Default to the L=1 SuSiE/CALDERA results; the L=10 variants are available
      # to add (feedback 2).
      default <- methods[!methods %in% c("SuSiE (L=10)", "CALDERA (L=10)")]
      selectInput(session$ns("selected_methods_mol"),
                  "Include results from these methods:",
                  choices = methods, selected = default, multiple = TRUE)
    })

    # Protein-coding toggle for the Nearest-gene facet — shown only when the
    # bundle carries the protein-coding nearest list (clump_pc) and the Nearest
    # facet is present.
    output$mol_nearest_pc_ui <- renderUI({
      req(gwas_data())
      nb <- tryCatch(gd_read(gwas_data(), gd_gwas(gwas_data())[1L], "mol_assoc/nearest"),
                     error = function(e) NULL)
      pc <- safe_access(nb, "clump_pc")
      if (is.null(pc) || length(pc) == 0) return(NULL)
      checkboxInput(session$ns("mol_nearest_pc"),
                    "Nearest gene: protein-coding only", value = FALSE)
    })

    output$selected_expr_panels_mol_ui <- renderUI({
      req(bundle_mol_summary_data())
      d <- bundle_mol_summary_data()
      panels <- unique(d$Panel[d$Type == 'Expr.' | d$Type == 'Splice'])
      selectInput(session$ns("selected_expr_panels_mol"),
                  "Include expression / splicing panels:",
                  choices = panels, selected = panels, multiple = TRUE)
    })

    output$selected_protein_panels_mol_ui <- renderUI({
      req(bundle_mol_summary_data())
      d <- bundle_mol_summary_data()
      panels <- unique(d$Panel[d$Type == 'Protein'])
      selectInput(session$ns("selected_protein_panels_mol"),
                  "Include protein panels:",
                  choices = panels, selected = panels, multiple = TRUE)
    })

    output$selected_group_hc_mol_ui <- renderUI({
      req(bundle_mol_summary_data())
      d <- bundle_mol_summary_data()
      # HC units keep the L distinction for SuSiE/CALDERA (so L=1 vs L=10 can be
      # chosen separately); FUSION/SMR keep their Method+Type group label.
      res_group <- paste0(d$Method, '\n', d$Type)
      res_group[res_group == 'MAGMA\n']             <- 'MAGMA'
      res_group[res_group == 'Nearest\nGene\n']     <- 'Nearest\nGene'
      res_group <- sub('\n$', '', res_group)   # "SuSiE (L=1)\n" -> "SuSiE (L=1)"
      ord <- c('SuSiE (L=1)', 'SuSiE (L=10)', 'FUSION\nExpr.', 'FUSION\nSplice',
               'SMR\nExpr.', 'FUSION\nProtein', 'SMR\nProtein',
               'CALDERA (L=1)', 'CALDERA (L=10)', 'CALDERA')
      hc_groups <- ord[ord %in% res_group]
      # Default: L=1 criteria; L=10 variants available to add.
      default <- setdiff(hc_groups, c('SuSiE (L=10)', 'CALDERA (L=10)'))
      selectInput(session$ns("selected_group_hc_mol"),
                  "Define 'high-confidence' as significant in any of:",
                  choices = hc_groups, selected = default, multiple = TRUE)
    })

    ########
    # Individual method tables
    ########

    output$mol_assoc_magma_table <- renderDataTable({
      req(gwas_data()); req(.pick_mol_gwas())
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[4];",
        "  $('td:eq(4)', row).html(x.toExponential(2));",
        "  var y = data[5];",
        "  $('td:eq(5)', row).html(y.toExponential(2));",
        "}"
      )

      tmp <- gd_read(gwas_data(), .pick_mol_gwas(), "mol_assoc/magma")

      datatable(tmp, rownames = F, selection = "none", options = list(
        rowCallback = JS(js),
        columnDefs = list(list(className = 'dt-center', targets = 0:5))))
    })

    output$mol_assoc_fusion_expr_table <- renderDataTable({
      req(gwas_data()); req(.pick_mol_gwas())
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[7];",
        "  $('td:eq(7)', row).html(x.toExponential(2));",
        "  var y = data[8];",
        "  $('td:eq(8)', row).html(y.toExponential(2));",
        "}"
      )

      tmp <- gd_read(gwas_data(), .pick_mol_gwas(), "mol_assoc/exp/fusion")$res
      tmp$TWAS.Z <- round(tmp$TWAS.Z, 3)
      has_anc <- "ancestry_match" %in% names(tmp)   # new bundles carry per-panel ancestry
      # High confidence = FDR-significant + colocalised AND the panel is ancestry-
      # matched to the GWAS. For a cross-ancestry panel COLOC is NA (suppressed in
      # packaging), so it's excluded anyway; the match gate makes it explicit.
      match_ok <- if (has_anc) tmp$ancestry_match == "match" else !.mol_cross_ancestry()
      tmp$`High Confidence` <- tmp$TWAS.P.FDR < 0.05 & tmp$COLOC_logical & match_ok
      tmp$COLOC_logical <- NULL

      names(tmp)[names(tmp) == 'TWAS.Z'] <- 'Z'
      names(tmp)[names(tmp) == 'TWAS.P'] <- 'P'
      names(tmp)[names(tmp) == 'TWAS.P.FDR'] <- 'P.FDR'

      keep <- c("PANEL","CHR","P0","P1","Ensembl ID","Gene Symbol","Z","P","P.FDR")
      if (has_anc) {
        # Per-panel ancestry: keep COLOC for every panel (NA where cross-ancestry)
        # and add Ancestry + Match columns, rather than dropping COLOC GWAS-wide.
        tmp$Ancestry <- tmp$panel_ancestry
        tmp$Match <- ifelse(tmp$ancestry_match == "match", "matched", "cross-ancestry")
        keep <- c(keep, "COLOC.PP3","COLOC.PP4","High Confidence","Ancestry","Match")
      } else if (!.mol_cross_ancestry()) {
        # Old bundle (no per-panel metadata): legacy blanket behaviour - COLOC is
        # not valid across ancestries, so drop it for a non-EUR GWAS.
        keep <- c(keep, "COLOC.PP3","COLOC.PP4","High Confidence")
      }
      tmp[is.na(tmp)] <- 'NA'
      tmp <- tmp[, keep, with = F]

      datatable(tmp, rownames = F, selection = "none", options = list(
        rowCallback = JS(js),
        columnDefs = list(list(className = 'dt-center', targets = 0:(ncol(tmp) - 1)))))
    })

    output$mol_assoc_fusion_protein_table <- renderDataTable({
      req(gwas_data()); req(.pick_mol_gwas())
      js <- c(
        "function(row, data, displayNum, index){",
        "  var x = data[7];",
        "  $('td:eq(7)', row).html(x.toExponential(2));",
        "  var y = data[8];",
        "  $('td:eq(8)', row).html(y.toExponential(2));",
        "}"
      )

      tmp <- gd_read(gwas_data(), .pick_mol_gwas(), "mol_assoc/protein/fusion")$res
      tmp$pwas_all.Z <- round(tmp$pwas_all.Z, 3)
      has_anc <- "ancestry_match" %in% names(tmp)
      match_ok <- if (has_anc) tmp$ancestry_match == "match" else !.mol_cross_ancestry()
      tmp$`High Confidence` <- tmp$pwas_all.P.FDR < 0.05 & tmp$COLOC_logical & match_ok
      tmp$COLOC_logical <- NULL

      names(tmp)[names(tmp) == 'pwas_all.Z'] <- 'Z'
      names(tmp)[names(tmp) == 'pwas_all.P'] <- 'P'
      names(tmp)[names(tmp) == 'pwas_all.P.FDR'] <- 'P.FDR'

      keep <- c("PANEL","CHR","P0","P1","Ensembl ID","Gene Symbol","Z","P","P.FDR")
      if (has_anc) {
        tmp$Ancestry <- tmp$panel_ancestry
        tmp$Match <- ifelse(tmp$ancestry_match == "match", "matched", "cross-ancestry")
        keep <- c(keep, "COLOC.PP3","COLOC.PP4","High Confidence","Ancestry","Match")
      } else if (!.mol_cross_ancestry()) {
        keep <- c(keep, "COLOC.PP3","COLOC.PP4","High Confidence")
      }
      tmp[is.na(tmp)] <- 'NA'
      tmp <- tmp[, keep, with = F]

      datatable(tmp, rownames = F, selection = "none", options = list(
        rowCallback = JS(js),
        columnDefs = list(list(className = 'dt-center', targets = 0:(ncol(tmp) - 1)))))
    })

    output$mol_assoc_smr_expr_table <- renderDataTable({
      req(gwas_data()); req(.pick_mol_gwas())
      tmp <- gd_read(gwas_data(), .pick_mol_gwas(), "mol_assoc/exp/smr")$res
      has_anc <- "ancestry_match" %in% names(tmp)
      match_ok <- if (has_anc) tmp$ancestry_match == "match" else !.mol_cross_ancestry()
      # HEIDI (col 9) shown whenever kept: new bundles always keep it (NA for a
      # cross-ancestry panel); old bundles only for a matched (EUR) GWAS.
      keep_heidi <- has_anc || !.mol_cross_ancestry()
      expo <- if (keep_heidi) "[7,8,9]" else "[7,8]"
      js <- c(
        "function(row, data, displayNum, index){",
        paste0("  ", expo, ".forEach(function(i){ var v = data[i];"),
        "    if (v !== null && v !== '' && v !== 'NA' && !isNaN(v)) {",
        "      $('td:eq('+i+')', row).html(Number(v).toExponential(2)); }",
        "  });",
        "}"
      )

      keep <- c("PANEL","CHR","BP","Ensembl ID","Gene Symbol","b_SMR","se_SMR","p_SMR","p_SMR.FDR")
      if (keep_heidi) {
        # HC also requires an ancestry-matched panel (HEIDI is NA cross-ancestry).
        tmp$`High Confidence` <- tmp$p_SMR.FDR < 0.05 & tmp$p_HEIDI > 0.05 & match_ok
        keep <- c(keep, "p_HEIDI", "High Confidence")
      }
      if (has_anc) {
        tmp$Ancestry <- tmp$panel_ancestry
        tmp$Match <- ifelse(tmp$ancestry_match == "match", "matched", "cross-ancestry")
        keep <- c(keep, "Ancestry", "Match")
      }
      tmp <- tmp[, keep, with = F]
      tmp$b_SMR <- round(tmp$b_SMR, 3)
      tmp$se_SMR <- round(tmp$se_SMR, 3)

      names(tmp)[names(tmp) == 'b_SMR'] <- 'BETA'
      names(tmp)[names(tmp) == 'se_SMR'] <- 'SE'
      names(tmp)[names(tmp) == 'p_SMR'] <- 'P'
      names(tmp)[names(tmp) == 'p_SMR.FDR'] <- 'P.FDR'
      names(tmp)[names(tmp) == 'p_HEIDI'] <- "P (HEIDI)"

      datatable(tmp, rownames = F, selection = "none", options = list(
        rowCallback = JS(js),
        columnDefs = list(list(className = 'dt-center', targets = 0:(ncol(tmp) - 1)))))
    })

    output$mol_assoc_smr_protein_table <- renderDataTable({
      req(gwas_data()); req(.pick_mol_gwas())
      tmp <- gd_read(gwas_data(), .pick_mol_gwas(), "mol_assoc/protein/smr")$res
      has_anc <- "ancestry_match" %in% names(tmp)
      keep_heidi <- has_anc || !.mol_cross_ancestry()
      expo <- if (keep_heidi) "[7,8,9]" else "[7,8]"
      js <- c(
        "function(row, data, displayNum, index){",
        paste0("  ", expo, ".forEach(function(i){ var v = data[i];"),
        "    if (v !== null && v !== '' && v !== 'NA' && !isNaN(v)) {",
        "      $('td:eq('+i+')', row).html(Number(v).toExponential(2)); }",
        "  });",
        "}"
      )

      keep <- c("PANEL","CHR","BP","Ensembl ID","Gene Symbol","b_SMR","se_SMR","p_SMR","p_SMR.FDR")
      if (keep_heidi) keep <- c(keep, "p_HEIDI")   # NA for a cross-ancestry panel
      if (has_anc) {
        tmp$Ancestry <- tmp$panel_ancestry
        tmp$Match <- ifelse(tmp$ancestry_match == "match", "matched", "cross-ancestry")
        keep <- c(keep, "Ancestry", "Match")
      }
      tmp <- tmp[, keep, with = F]
      tmp$b_SMR <- round(tmp$b_SMR, 3)
      tmp$se_SMR <- round(tmp$se_SMR, 3)

      names(tmp)[names(tmp) == 'b_SMR'] <- 'BETA'
      names(tmp)[names(tmp) == 'se_SMR'] <- 'SE'
      names(tmp)[names(tmp) == 'p_SMR'] <- 'P'
      names(tmp)[names(tmp) == 'p_SMR.FDR'] <- 'P.FDR'
      names(tmp)[names(tmp) == 'p_HEIDI'] <- "P (HEIDI)"

      datatable(tmp, rownames = F, selection = "none", options = list(
        rowCallback = JS(js),
        columnDefs = list(list(className = 'dt-center', targets = 0:(ncol(tmp) - 1)))))
    })

    ########
    # Panel info table
    ########

    # Add an Ancestry column to a block's $panels table, read from the block's
    # result rows (PANEL + panel_ancestry, which share the panel names). Bundles
    # from before per-panel ancestry tagging carry only European panels -> EUR;
    # a panel absent from the results of a tagged bundle shows NA.
    .with_panel_ancestry <- function(blk) {
      pan <- blk$panels
      if (is.null(pan) || nrow(pan) == 0) return(pan)
      res <- Filter(function(x) is.data.frame(x) && "PANEL" %in% names(x), blk)
      tagged <- Filter(function(x) "panel_ancestry" %in% names(x), res)
      anc <- if (length(tagged) == 0) {
        rep("EUR", nrow(pan))
      } else {
        m <- unique(do.call(rbind, lapply(tagged, function(x) x[, c("PANEL", "panel_ancestry")])))
        m$panel_ancestry[match(pan$Panel, m$PANEL)]
      }
      pan$Ancestry <- anc
      pan[, append(setdiff(names(pan), "Ancestry"), "Ancestry", after = match("Panel", names(pan)))]
    }

    output$panel_info_table <- renderDataTable({
      req(gwas_data(), selected_gwas(), config_flags())
      cf <- config_flags()

      all_panel_info <- NULL

      if (cf$twas) {
        blk <- gd_read(gwas_data(), selected_gwas(), "mol_assoc/exp/fusion")
        all_panel_info <- rbind(all_panel_info, .with_panel_ancestry(blk))
      }

      if (cf$smr_expression) {
        blk <- gd_read(gwas_data(), selected_gwas(), "mol_assoc/exp/smr")
        all_panel_info <- rbind(all_panel_info, .with_panel_ancestry(blk))
      }

      if (any(cf$pwas_panel_rosmap, cf$pwas_panel_banner)) {
        blk <- gd_read(gwas_data(), selected_gwas(), "mol_assoc/protein/fusion")
        all_panel_info <- rbind(all_panel_info, .with_panel_ancestry(blk))
      }

      if (cf$smr_protein_panel_rosmap) {
        blk <- gd_read(gwas_data(), selected_gwas(), "mol_assoc/protein/smr")
        all_panel_info <- rbind(all_panel_info, .with_panel_ancestry(blk))
      }

      # No TWAS/PWAS/SMR panels selected (or older bundle with no $panels) leaves
      # all_panel_info NULL; guard so order()/datatable() don't error (feedback i).
      if (is.null(all_panel_info) || nrow(all_panel_info) == 0) {
        return(datatable(
          data.frame(`Panel information` = "No TWAS / PWAS / SMR reference panels were used in this analysis.",
                     check.names = FALSE),
          rownames = FALSE, selection = "none", options = list(dom = "t")))
      }

      all_panel_info <- all_panel_info[order(all_panel_info$Software, all_panel_info$Type, all_panel_info$Panel), ]

      names(all_panel_info)[names(all_panel_info) == 'N_indiv'] <- 'N Individuals'
      names(all_panel_info)[names(all_panel_info) == 'N_gene'] <- 'N Genes'

      datatable(all_panel_info, rownames = F, selection = "none", options = list(
        columnDefs = list(list(className = 'dt-center', targets = '_all'))))
    })

    ########
    # Summary data reactive
    ########

    mol_assoc_summary_data <- reactive({
      req(gwas_data(), config_flags()); g <- .pick_mol_gwas(); req(g)
      build_mol_assoc_data(gwas_data(), g, config_flags(),
                           nearest_pc = isTRUE(input$mol_nearest_pc))
    })

    # Positions for every gene that can appear, resolved ONCE per GWAS (this
    # reactive depends on the unfiltered summary data, not the filter inputs, so
    # it doesn't recompute when methods / HC / font change). Prefers the bundle's
    # precomputed "mol_assoc/gene_positions" harvest map so the reference+harvest
    # merge never re-reads the method blocks on the re-plot hot path; falls back
    # to the live harvest on older bundles that predate the block.
    mol_positions_all <- reactive({
      req(gwas_data(), config_flags(), mol_assoc_summary_data()); g <- .pick_mol_gwas(); req(g)
      ids <- unique(as.character(mol_assoc_summary_data()$ID))
      hm <- tryCatch(gd_read(gwas_data(), g, "mol_assoc/gene_positions"),
                     error = function(e) NULL)
      resolve_feature_positions(ids, gwas_data(), g, config_flags(), harvest_map = hm)
    })

    # Gene -> locus lookup for the per-locus layout, scoped to the DISPLAYED genes
    # only (so loci are tight clusters of the shown features). Just a subset of
    # the cached positions + assign_loci on each filter change — cheap.
    mol_locus_map <- reactive({
      req(mol_assoc_summary_data_filtered())
      ids <- unique(as.character(mol_assoc_summary_data_filtered()$ID))
      ids <- ids[ids != "Placeholder"]
      pos <- mol_positions_all()
      assign_loci(pos[pos$ID %in% ids, , drop = FALSE])
    })

    ########
    # Filtered summary data with debounce
    ########

    mol_assoc_summary_data_filtered <- reactive({
      req(mol_assoc_summary_data(), input$selected_methods_mol)
      all_func_res <- mol_assoc_summary_data()

      # Determine HC genes from the FULL, unfiltered data using the
      # "high-confidence" method selection. This way a gene identified by
      # SuSiE fine-mapping still counts as HC even if SNP fine-mapping is
      # not in the "Include results from these methods:" selection.
      hc_genes <- NULL
      if (input$conf_only_mol) {
        res_group <- paste0(all_func_res$Method, '\n', all_func_res$Type)
        res_group[res_group == 'MAGMA\n']         <- 'MAGMA'
        res_group[res_group == 'Nearest\nGene\n'] <- 'Nearest\nGene'
        res_group <- sub('\n$', '', res_group)   # keep the SuSiE/CALDERA L label
        # A CALDERA gene is high-confidence when its causal probability exceeds
        # the threshold (default 0.5); SuSiE genes by being in a credible set;
        # other methods by FDR-significance + colocalisation. The selected HC
        # groups gate each (carrying the L distinction for SuSiE/CALDERA).
        thr <- input$caldera_hc_thresh %||% 0.5
        caldera_hc <- if ("Prio" %in% names(all_func_res))
            grepl('^CALDERA', all_func_res$Method) & !is.na(all_func_res$Prio) &
              all_func_res$Prio > thr
          else rep(FALSE, nrow(all_func_res))
        susie_hc <- grepl('^SuSiE', all_func_res$Panel)
        hc_genes <- all_func_res$ID[which(
          (((all_func_res$Sig == T & all_func_res$Coloc == T) | susie_hc) | caldera_hc) &
          res_group %in% input$selected_group_hc_mol)]
      }

      # Filter results table by user specified methods (for DISPLAY only —
      # HC status was already determined above from the full data).
      all_func_res <- all_func_res[all_func_res$Method %in% input$selected_methods_mol, ]

      # Filter results table by user specified expression and protein panels
      if (any(all_func_res$Type == 'Expr.' | all_func_res$Type == 'Splice')) {
        all_func_res <- all_func_res[!((all_func_res$Type == 'Expr.' | all_func_res$Type == 'Splice') & !(all_func_res$Panel %in% input$selected_expr_panels_mol)), ]
      }
      if (any(all_func_res$Type == 'Protein')) {
        all_func_res <- all_func_res[!(all_func_res$Type == 'Protein' & !(all_func_res$Panel %in% input$selected_protein_panels_mol)), ]
      }

      # Insert NA rows for all panels and methods so when filtering by gene, all selected panels and methods remain
      na_rows <- all_func_res[!(duplicated(paste0(all_func_res$Panel, all_func_res$Method))), ]
      na_rows$ID <- 'Placeholder'
      na_rows$Z <- NA
      na_rows$Sig <- NA
      na_rows$Coloc <- NA

      all_func_res <- rbind(na_rows, all_func_res)

      # Restrict rows to HC genes (if the toggle was on).
      if (input$conf_only_mol) {
        all_func_res <- all_func_res[all_func_res$ID %in% c(hc_genes, 'Placeholder'), ]
      }

      input_genes <- unlist(strsplit(input$geneInput_mol, "[, ]"))
      selected_genes <- input_genes[input_genes != ""]

      if (length(selected_genes) > 0) {
        if (sum(grepl(paste(selected_genes, collapse = '|'), all_func_res$ID, ignore.case = T)) > 0) {
          selected_genes <- c(selected_genes, 'Placeholder')
          all_func_res <- all_func_res[grepl(paste(selected_genes, collapse = '|'), all_func_res$ID, ignore.case = T) & !is.na(all_func_res$ID), ]
        } else {
          all_func_res <- data.frame(matrix(nrow = 0, ncol = 5))
        }
      }

      # When more high-confidence genes remain than can fit under the plot-size
      # cap, auto-restrict to the top X by strength of evidence (rather than the
      # old "plot too large" no-plot). X is the gene count whose plot height
      # lands just under the cap; the note rendered in message_too_large_mol
      # tells the user it was restricted and how to narrow further.
      real <- all_func_res$ID != 'Placeholder' & !is.na(all_func_res$ID)
      genes <- unique(all_func_res$ID[real])
      max_genes <- .mol_max_genes(all_func_res,
                                  font_size = input$plot_font_size %||% 14,
                                  locus_mode = identical(input$mol_layout, "locus"))
      if (length(genes) > max_genes) {
        d <- data.table::as.data.table(all_func_res[real, , drop = FALSE])
        has_prio <- "Prio" %in% names(d)
        scores <- d[, .(
          coloc = as.integer(any(Sig %in% TRUE & Coloc %in% TRUE)),
          sig   = as.integer(any(Sig %in% TRUE)),
          absZ  = max(c(0, abs(suppressWarnings(as.numeric(Z)))), na.rm = TRUE),
          prio  = if (has_prio) max(c(0, suppressWarnings(as.numeric(Prio))), na.rm = TRUE) else 0
        ), by = ID]
        data.table::setorder(scores, -coloc, -sig, -absZ, -prio)
        keep <- scores$ID[seq_len(max_genes)]
        all_func_res <- all_func_res[all_func_res$ID %in% c(keep, 'Placeholder'), ]
        attr(all_func_res, "mol_restricted") <- list(shown = length(keep),
                                                      total = length(genes))
      }

      return(all_func_res)
    }) %>% debounce(1000)

    ########
    # Plot dimensions
    ########

    plot_dim_mol <- reactive({
      all_func_res <- mol_assoc_summary_data_filtered()
      # Filtering to a gene with no HC data returns a 0-row placeholder
      # frame with no Method/Type columns; short-circuit before touching them.
      if (is.null(all_func_res) || nrow(all_func_res) == 0) {
        return(list(height = 100, width = 100, panel_h_pt = 0, left_pad_pt = 0))
      }
      all_func_res$Group <- make_group_labels(all_func_res$Method, all_func_res$Type)
      # Similar to plot_dim_drug, but with smaller mins: mol_assoc has a
      # single Z-score colourbar (drug stacks two), so it needs less
      # reserved panel height for the legend.
      dims <- calc_plot_dims(all_func_res, y_col = "ID", x_col = "Panel", facet_col = "Group",
                             facet_order = get_group_order(),
                             font_size = input$plot_font_size %||% 14,
                             min_height = 200, min_panel_h_pt = 120, legend = "top")

      # Locus mode adds a right-hand Locus strip plus panel spacing between
      # locus bands (4pt gaps).
      if (identical(input$mol_layout, "locus")) {
        genes <- unique(all_func_res$ID[all_func_res$ID != 'Placeholder'])
        lmap <- mol_locus_map()
        n_loci <- length(unique(lmap$Locus[lmap$ID %in% genes]))
        if (any(!(genes %in% lmap$ID))) n_loci <- n_loci + 1
        dims$height <- dims$height + 4 * max(n_loci - 1, 0)
        dims$width  <- dims$width + 120
      }
      dims
    })

    ########
    # Heatmap plot
    ########

    output$mol_assoc_plot <- renderPlot({
      all_func_res <- mol_assoc_summary_data_filtered()
      if (plot_dim_mol()[['height']] >= 10000 || nrow(all_func_res) == 0) return(NULL)
      gt <- build_mol_assoc_gtable(
        all_func_res = all_func_res,
        locus_mode = identical(input$mol_layout, "locus") && nrow(mol_locus_map()) > 0,
        locus_map = mol_locus_map(),
        font_size = input$plot_font_size %||% 14,
        point_size = input$plot_point_size %||% 4,
        theme_fn = mol_theme_fn(input$plot_theme),
        title = input$plot_title %||% "",
        panel_h_pt = plot_dim_mol()[['panel_h_pt']],
        left_pad_pt = plot_dim_mol()[['left_pad_pt']],
        caldera_hc_thresh = input$caldera_hc_thresh %||% 0.5
      )
      if (!is.null(gt)) grid::grid.draw(gt)
    })

    ########
    # UI outputs for plot and messages
    ########

    output$mol_assoc_plot.ui <- renderUI({
      ns <- session$ns
      filtered <- mol_assoc_summary_data_filtered()
      has_real_genes <- any(filtered$ID != 'Placeholder')
      if (plot_dim_mol()[['height']] < 10000 && nrow(filtered) > 0 && has_real_genes) {
        legend_items <- list(
          "Rows / columns" = "Each row is a gene; each column is an expression or protein reference panel, grouped by method (shown in the facet headers).",
          "TWAS/PWAS Z-score (blue→red)" = "Directional association Z for TWAS / PWAS / SMR: blue = the molecular feature is lower with the trait-increasing allele, red = higher, white is approximately no association.",
          "MAGMA Z score (white→green)" = "MAGMA's gene-based test is non-directional, so it has its own magnitude scale: white ≈ no association, green = stronger. The sign of MAGMA's Z is not a direction of effect.",
          "Black outline" = "The association is FDR-significant in that panel and method.",
          "Black square" = "FDR-significant AND supported by colocalisation.",
          "Black dot" = "Gene highlighted by SuSiE fine-mapping or as the nearest gene to a lead variant.",
          "CALDERA (purple)" = "Effector-gene prioritiser, not an association test (no Z-score): each gene is a purple circle shaded by its maximum CALDERA causal probability. A solid black circle behind it marks the top-ranked gene in the credible set; a solid black square behind it marks genes whose probability exceeds the high-confidence threshold (set under Filter data) — the same convention as FDR-significant / colocalised genes. L=1 and L=10 CALDERA (and SuSiE) are separate columns, added/removed via 'Include results from these methods' (L=1 by default). See the Effector genes sub-tab for the full per-locus figures."
        )
        if (identical(input$mol_layout, "locus")) {
          legend_items <- c(list(
            "Locus bands" = "Genes are grouped into loci (features within 500 kb, labelled by coordinate range) and ordered by genomic position; genes with no known position appear in a trailing 'Unplaced' band."
          ), legend_items)
        }
        tagList(
          plotOutput(ns("mol_assoc_plot"), height = plot_dim_mol()[['height']], width = plot_dim_mol()[['width']]),
          gd_legend(legend_items, heading = "How to read this plot")
        )
      } else {
        NULL
      }
    })

    output$message_too_large_mol <- renderUI({
      r <- attr(mol_assoc_summary_data_filtered(), "mol_restricted")
      if (is.null(r)) return(NULL)
      HTML(sprintf(
        paste0("<div style='color:#8a6d00; background:#fff8e1; border:1px solid #ffe082; ",
               "padding:8px 12px; border-radius:4px; margin:10px 0;'>",
               "Showing the top <b>%d</b> of %d genes by strength of evidence ",
               "(colocalised &amp; significant first, then significant, then association ",
               "strength). Narrow the selection criteria — restrict to high-confidence genes, ",
               "raise the CALDERA threshold, or enter a specific gene list — to explore the rest.",
               "</div>"),
        r$shown, r$total
      ))
    })

    output$message_no_positions_mol <- renderUI({
      req(config_flags())
      if (identical(input$mol_layout, "locus") && nrow(mol_locus_map()) == 0) {
        HTML(paste0(
          "<div style='color: #666; font-style: italic; margin: 10px 0;'>",
          "No genomic positions are available for these results (position-bearing ",
          "methods such as MAGMA, FUSION or SMR were not run), so the plot is shown ",
          "alphabetically instead of by locus.",
          "</div>"
        ))
      }
    })

    output$message_no_genes_mol <- renderUI({
      filtered <- mol_assoc_summary_data_filtered()
      real_genes <- filtered$ID[filtered$ID != 'Placeholder']
      if (length(real_genes) == 0 && as.logical(input$conf_only_mol)) {
        HTML(paste0(
          "<div style='color: #666; font-style: italic; margin: 10px 0;'>",
          "No high-confidence genes were identified. ",
          "Set <b>Show high-confidence only</b> to <b>False</b>, ",
          "and specify gene symbols using <b>Enter gene symbols</b> to visualise results for those genes.",
          "</div>"
        ))
      } else if (nrow(filtered) == 0) {
        HTML(sprintf(
          "<div style='color: red;'>%s</div>",
          "No genes are present."
        ))
      }
    })

    ########
    # Plot download: keep width/height in sync with the on-screen plot so
    # the default download matches what the user is currently looking at.
    # User overrides get replaced whenever the on-screen dims change.
    ########

    # Sync on-screen dims -> width/height, converting into the current
    # unit. Dims from plot_dim_mol() are in pt (72 pt = 1 in); convert to
    # in and then to the picked unit.
    observeEvent(plot_dim_mol(), {
      dims <- plot_dim_mol()
      if (!is.list(dims) || is.null(dims$width) || is.null(dims$height)) return()
      if (!(dims$width > 100 && dims$height < 10000)) return()
      u   <- input$dl_units %||% "in"
      dpi <- input$dl_dpi   %||% 300
      w   <- .convert_dim(dims$width  / 72, "in", u, dpi = dpi)
      h   <- .convert_dim(dims$height / 72, "in", u, dpi = dpi)
      rd  <- if (identical(u, "px")) 0 else 1
      if (is.finite(w)) updateNumericInput(session, "dl_width",  value = round(w, rd))
      if (is.finite(h)) updateNumericInput(session, "dl_height", value = round(h, rd))
    })

    dl_units_prev <- reactiveVal("in")
    dl_units_auto_convert(input, session,
                           units_id = "dl_units",
                           width_id = "dl_width",
                           height_id = "dl_height",
                           prev_val = dl_units_prev,
                           dpi_id   = "dl_dpi",
                           default_dpi = 300)

    output$download_plot <- downloadHandler(
      filename = function() {
        sprintf("mol_assoc_summary_%s.%s",
                format(Sys.time(), "%Y%m%d_%H%M%S"),
                input$dl_format %||% "png")
      },
      content = function(file) {
        all_func_res <- mol_assoc_summary_data_filtered()
        if (is.null(all_func_res) || nrow(all_func_res) == 0) {
          # Write a small placeholder so the file isn't empty on error.
          grDevices::png(file, width = 4, height = 1, units = "in", res = 96)
          grid::grid.text("No data to plot.")
          grDevices::dev.off()
          return(invisible())
        }
        gt <- build_mol_assoc_gtable(
          all_func_res = all_func_res,
          locus_mode = identical(input$mol_layout, "locus") && nrow(mol_locus_map()) > 0,
          locus_map = mol_locus_map(),
          font_size = input$plot_font_size %||% 14,
          point_size = input$plot_point_size %||% 4,
          theme_fn = mol_theme_fn(input$plot_theme),
          title = input$plot_title %||% "",
          panel_h_pt = plot_dim_mol()[['panel_h_pt']],
          left_pad_pt = plot_dim_mol()[['left_pad_pt']],
          caldera_hc_thresh = input$caldera_hc_thresh %||% 0.5
        )
        open_plot_device(file,
          fmt   = input$dl_format %||% "png",
          w     = input$dl_width  %||% 12,
          h     = input$dl_height %||% 8,
          units = input$dl_units  %||% "in",
          dpi   = input$dl_dpi    %||% 300)
        if (!is.null(gt)) grid::grid.draw(gt)
        grDevices::dev.off()
      }
    )
  })
}
