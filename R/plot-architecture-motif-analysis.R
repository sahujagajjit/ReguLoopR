# =============================================================================
# ReguLoopR
# Visualization of regulatory architecture motif composition and enrichment
#
# Main wrapper:
#   plotArchitectureMotifAnalysis()
#
# Individual plotting functions:
#   plotMotifFamilyCoOccurrence()
#   plotMotifFamilyAssociationNetwork()
#   plotArchitectureClassMotifEnrichment()
#   plotArchitectureMotifCombination()
#   plotArchitectureMotifFrequency()
#
# Required inputs:
#   composition : output of analyzeArchitectureMotifComposition()
#   enrichment  : output of analyzeArchitectureMotifEnrichment()
#
# Dependency:
#   ggplot2
#
# Notes:
#   - Motif families can co-occur in one architecture. Family-frequency plots
#     therefore show prevalence, not mutually exclusive composition.
#   - Motif-combination categories are mutually exclusive and are suitable for
#     stacked proportional bars.
#   - The association network is drawn with ggplot2 and does not require
#     igraph/ggraph.
# =============================================================================


# -----------------------------------------------------------------------------
# Internal utilities
# -----------------------------------------------------------------------------

.validate_architecture_motif_plot_inputs <- function(
    composition = NULL,
    enrichment = NULL
) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required. Please install it before plotting.",
      call. = FALSE
    )
  }

  if (!is.null(composition)) {

    if (!is.list(composition) ||
        is.null(composition$ArchitectureComposition) ||
        !is.data.frame(composition$ArchitectureComposition)) {
      stop(
        "'composition' must be the output of ",
        "analyzeArchitectureMotifComposition().",
        call. = FALSE
      )
    }

    RequiredCompositionColumns <- c(
      "ArchitectureID",
      "ArchitectureSets",
      "MotifFamilyCombination"
    )

    Missing <- setdiff(
      RequiredCompositionColumns,
      names(composition$ArchitectureComposition)
    )

    if (length(Missing) > 0) {
      stop(
        "ArchitectureComposition is missing: ",
        paste(Missing, collapse = ", "),
        call. = FALSE
      )
    }
  }

  if (!is.null(enrichment)) {

    if (!is.list(enrichment) ||
        is.null(enrichment$PairwiseEnrichment) ||
        is.null(enrichment$ClassEnrichment) ||
        is.null(enrichment$FamilyClassSummary)) {
      stop(
        "'enrichment' must be the output of ",
        "analyzeArchitectureMotifEnrichment().",
        call. = FALSE
      )
    }

    if (!is.data.frame(enrichment$PairwiseEnrichment) ||
        !is.data.frame(enrichment$ClassEnrichment) ||
        !is.data.frame(enrichment$FamilyClassSummary)) {
      stop(
        "The enrichment result components must be data.frames.",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}


.get_motif_family_columns <- function(ArchitectureTable) {

  FamilyColumns <- grep(
    "^N_",
    names(ArchitectureTable),
    value = TRUE
  )

  if (length(FamilyColumns) == 0) {
    stop(
      "No motif-family count columns (N_*) were found.",
      call. = FALSE
    )
  }

  FamilyColumns
}


.get_architecture_class_order <- function(x) {

  PreferredOrder <- c(
    "Arch2x2",
    "Arch2x3Connected",
    "Arch3x2Connected",
    "Arch3x3Connected"
  )

  Observed <- unique(as.character(x))
  c(
    PreferredOrder[PreferredOrder %in% Observed],
    setdiff(Observed, PreferredOrder)
  )
}


.get_motif_family_order <- function(x) {

  PreferredOrder <- c(
    "Cascade",
    "Convergent",
    "Divergent",
    "FBL",
    "FFL"
  )

  Observed <- unique(as.character(x))
  c(
    PreferredOrder[PreferredOrder %in% Observed],
    setdiff(Observed, PreferredOrder)
  )
}


.motif_plot_theme <- function(baseSize = 12, baseFamily = "") {

  ggplot2::theme_bw(
    base_size = baseSize,
    base_family = baseFamily
  ) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        linewidth = 0.25,
        colour = "grey88"
      ),
      axis.title = ggplot2::element_text(
        face = "bold",
        colour = "grey20"
      ),
      axis.text = ggplot2::element_text(
        colour = "grey20"
      ),
      plot.title = ggplot2::element_text(
        face = "bold",
        size = baseSize + 2,
        colour = "grey10"
      ),
      plot.subtitle = ggplot2::element_text(
        colour = "grey35",
        margin = ggplot2::margin(b = 8)
      ),
      legend.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(
        fill = "grey94",
        colour = "grey75"
      ),
      strip.text = ggplot2::element_text(
        face = "bold",
        colour = "grey20"
      ),
      plot.margin = ggplot2::margin(10, 14, 10, 10)
    )
}


.save_architecture_motif_plot <- function(
    Plot,
    filename,
    path = ".",
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
) {

  if (is.null(filename)) {
    return(invisible(NULL))
  }

  if (!is.character(filename) || length(filename) != 1 ||
      is.na(filename) || !nzchar(filename)) {
    stop("'filename' must be NULL or a non-empty string.", call. = FALSE)
  }

  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }

  if (!dir.exists(path)) {
    stop("Could not create output directory: ", path, call. = FALSE)
  }

  ggplot2::ggsave(
    filename = file.path(path, filename),
    plot = Plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = bg,
    limitsize = FALSE
  )

  invisible(file.path(path, filename))
}


# -----------------------------------------------------------------------------
# A. Motif-family co-occurrence heatmap
# -----------------------------------------------------------------------------

plotMotifFamilyCoOccurrence <- function(
    composition,
    value = c("Jaccard", "NArchitecturesWithBoth"),
    showValues = TRUE,
    baseSize = 12,
    filename = NULL,
    path = ".",
    width = 7,
    height = 6,
    dpi = 300,
    bg = "white"
) {

  .validate_architecture_motif_plot_inputs(composition = composition)
  value <- match.arg(value)

  CoOccurrence <- composition$MotifCoOccurrence

  Required <- c(
    "MotifFamily1",
    "MotifFamily2",
    "Jaccard",
    "NArchitecturesWithBoth"
  )

  if (!all(Required %in% names(CoOccurrence))) {
    stop(
      "MotifCoOccurrence is missing required columns.",
      call. = FALSE
    )
  }

  Families <- .get_motif_family_order(c(
    CoOccurrence$MotifFamily1,
    CoOccurrence$MotifFamily2
  ))

  PlotData <- expand.grid(
    MotifFamily1 = Families,
    MotifFamily2 = Families,
    stringsAsFactors = FALSE
  )

  PlotData$Value <- NA_real_

  for (i in seq_len(nrow(CoOccurrence))) {

    F1 <- as.character(CoOccurrence$MotifFamily1[i])
    F2 <- as.character(CoOccurrence$MotifFamily2[i])
    V <- CoOccurrence[[value]][i]

    Index1 <- PlotData$MotifFamily1 == F1 &
      PlotData$MotifFamily2 == F2

    Index2 <- PlotData$MotifFamily1 == F2 &
      PlotData$MotifFamily2 == F1

    PlotData$Value[Index1 | Index2] <- V
  }

  Diagonal <- PlotData$MotifFamily1 == PlotData$MotifFamily2
  PlotData$Value[Diagonal] <- if (value == "Jaccard") 1 else {
    vapply(Families, function(Family) {
      FamilyColumn <- paste0("N_", Family)
      sum(
        composition$ArchitectureComposition[[FamilyColumn]] > 0,
        na.rm = TRUE
      )
    }, numeric(1))
  }

  PlotData$MotifFamily1 <- factor(
    PlotData$MotifFamily1,
    levels = rev(Families)
  )
  PlotData$MotifFamily2 <- factor(
    PlotData$MotifFamily2,
    levels = Families
  )

  Plot <- ggplot2::ggplot(
    PlotData,
    ggplot2::aes(
      x = MotifFamily2,
      y = MotifFamily1,
      fill = Value
    )
  ) +
    ggplot2::geom_tile(
      colour = "white",
      linewidth = 0.8
    ) +
    ggplot2::scale_fill_gradient(
      low = "#F7FBFF",
      high = "#08519C",
      na.value = "grey95",
      name = if (value == "Jaccard") "Jaccard\nsimilarity" else {
        "Shared\narchitectures"
      }
    ) +
    ggplot2::labs(
      title = "Regulatory motif-family co-occurrence",
      subtitle = if (value == "Jaccard") {
        "Pairwise Jaccard similarity across unique architectures"
      } else {
        "Number of architectures containing both motif families"
      },
      x = NULL,
      y = NULL
    ) +
    .motif_plot_theme(baseSize) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 35,
        hjust = 1,
        vjust = 1
      ),
      panel.grid = ggplot2::element_blank()
    )

  if (showValues) {
    Plot <- Plot +
      ggplot2::geom_text(
        ggplot2::aes(
          label = ifelse(
            is.na(Value),
            "",
            if (value == "Jaccard") {
              sprintf("%.2f", Value)
            } else {
              as.character(as.integer(Value))
            }
          )
        ),
        size = 3.5,
        colour = "grey10"
      )
  }

  .save_architecture_motif_plot(
    Plot, filename, path, width, height,
    dpi = dpi,
    bg = bg
  )

  Plot
}


# -----------------------------------------------------------------------------
# B. Motif-family association network
# -----------------------------------------------------------------------------

plotMotifFamilyAssociationNetwork <- function(
    enrichment,
    significanceThreshold = 0.05,
    effectSize = c("OddsRatioCorrected", "OddsRatio"),
    layout = c("circle", "stress"),
    showLabels = TRUE,
    baseSize = 12,
    filename = NULL,
    path = ".",
    width = 8,
    height = 7,
    dpi = 300,
    bg = "white"
) {

  .validate_architecture_motif_plot_inputs(enrichment = enrichment)
  effectSize <- match.arg(effectSize)
  layout <- match.arg(layout)

  if (!is.numeric(significanceThreshold) ||
      length(significanceThreshold) != 1 ||
      is.na(significanceThreshold) ||
      significanceThreshold <= 0 ||
      significanceThreshold >= 1) {
    stop(
      "'significanceThreshold' must be between 0 and 1.",
      call. = FALSE
    )
  }

  Pairwise <- enrichment$PairwiseEnrichment

  Required <- c(
    "MotifFamily1",
    "MotifFamily2",
    "PAdjusted",
    "OddsRatio",
    "OddsRatioCorrected"
  )

  if (!all(Required %in% names(Pairwise))) {
    stop(
      "PairwiseEnrichment is missing required columns.",
      call. = FALSE
    )
  }

  Edges <- Pairwise[
    !is.na(Pairwise$PAdjusted) &
      Pairwise$PAdjusted < significanceThreshold,
    ,
    drop = FALSE
  ]

  if (nrow(Edges) == 0) {
    stop(
      "No significant motif-family associations at the selected threshold.",
      call. = FALSE
    )
  }

  Families <- .get_motif_family_order(c(
    Pairwise$MotifFamily1,
    Pairwise$MotifFamily2
  ))

  # Node positions.
  if (layout == "circle") {

    Angles <- seq(
      from = pi / 2,
      to = pi / 2 - 2 * pi,
      length.out = length(Families) + 1
    )[-(length(Families) + 1)]

    Nodes <- data.frame(
      MotifFamily = Families,
      X = cos(Angles),
      Y = sin(Angles),
      stringsAsFactors = FALSE
    )

  } else {

    # Deterministic force-like layout without external graph dependencies.
    Angles <- seq(
      from = 0,
      to = 2 * pi,
      length.out = length(Families) + 1
    )[-(length(Families) + 1)]

    Nodes <- data.frame(
      MotifFamily = Families,
      X = cos(Angles),
      Y = sin(Angles),
      stringsAsFactors = FALSE
    )

    for (Iteration in seq_len(100)) {

      for (i in seq_len(nrow(Nodes))) {

        Others <- setdiff(seq_len(nrow(Nodes)), i)

        DX <- Nodes$X[i] - Nodes$X[Others]
        DY <- Nodes$Y[i] - Nodes$Y[Others]
        Distance <- sqrt(DX^2 + DY^2) + 1e-6

        Nodes$X[i] <- Nodes$X[i] +
          0.002 * sum(DX / Distance^2)

        Nodes$Y[i] <- Nodes$Y[i] +
          0.002 * sum(DY / Distance^2)
      }

      Radius <- sqrt(Nodes$X^2 + Nodes$Y^2)
      Nodes$X <- Nodes$X / pmax(Radius, 1e-6)
      Nodes$Y <- Nodes$Y / pmax(Radius, 1e-6)
    }
  }

  Node1 <- Nodes[
    match(Edges$MotifFamily1, Nodes$MotifFamily),
    c("X", "Y"),
    drop = FALSE
  ]

  Node2 <- Nodes[
    match(Edges$MotifFamily2, Nodes$MotifFamily),
    c("X", "Y"),
    drop = FALSE
  ]

  Edges$X1 <- Node1$X
  Edges$Y1 <- Node1$Y
  Edges$X2 <- Node2$X
  Edges$Y2 <- Node2$Y

  OR <- Edges[[effectSize]]
  Edges$Log2OR <- log2(OR)
  Edges$AssociationDirection <- ifelse(
    OR > 1,
    "Enriched",
    ifelse(OR < 1, "Depleted", "Neutral")
  )

  # Associations are symmetric statistical relationships, not directed edges.
  Edges$AssociationLineType <- ifelse(
    Edges$AssociationDirection == "Enriched",
    "solid",
    ifelse(Edges$AssociationDirection == "Depleted", "dashed", "dotted")
  )
  Edges$EdgeWidth <- pmin(
    2.5,
    pmax(0.6, abs(Edges$Log2OR))
  )
  Edges$EdgeLabel <- paste0(
    "OR=", formatC(OR, digits = 2, format = "fg"),
    "\nFDR=", formatC(
      Edges$PAdjusted,
      digits = 2,
      format = "g"
    )
  )

  Plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = Edges,
      ggplot2::aes(
        x = X1,
        y = Y1,
        xend = X2,
        yend = Y2,
        colour = AssociationDirection,
        linetype = AssociationLineType,
        linewidth = EdgeWidth
      ),
      alpha = 0.8,
      lineend = "round"
    ) +
    ggplot2::scale_colour_manual(
      values = c(
        Enriched = "#0072B2",
        Depleted = "#D55E00",
        Neutral = "grey65"
      ),
      breaks = c("Enriched", "Depleted", "Neutral"),
      name = "Association"
    ) +
    ggplot2::scale_linetype_identity() +
    ggplot2::scale_linewidth_identity() +
    ggplot2::geom_point(
      data = Nodes,
      ggplot2::aes(x = X, y = Y),
      size = 8,
      shape = 21,
      fill = "white",
      colour = "grey15",
      stroke = 1
    ) +
    ggplot2::geom_text(
      data = Nodes,
      ggplot2::aes(x = X, y = Y, label = MotifFamily),
      fontface = "bold",
      size = 3.2
    ) +
    ggplot2::coord_equal(
      xlim = c(-1.55, 1.55),
      ylim = c(-1.55, 1.55),
      clip = "off"
    ) +
    ggplot2::labs(
      title = "Motif-family association network",
      subtitle = paste0(
        "Significant pairwise associations (BH-adjusted P < ",
        significanceThreshold,
        "); solid = enriched, dashed = depleted; width reflects |log2(OR)|"
      ),
      x = NULL,
      y = NULL
    ) +
    .motif_plot_theme(baseSize) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank()
    )

  if (showLabels) {
    Plot <- Plot +
      ggplot2::geom_label(
        data = Edges,
        ggplot2::aes(
          x = (X1 + X2) / 2,
          y = (Y1 + Y2) / 2,
          label = EdgeLabel
        ),
        size = 2.6,
        linewidth = 0.15,
        fill = "white",
        alpha = 0.9,
        inherit.aes = FALSE
      )
  }

  .save_architecture_motif_plot(
    Plot, filename, path, width, height,
    dpi = dpi,
    bg = bg
  )

  Plot
}


# -----------------------------------------------------------------------------
# C. Motif enrichment across architecture classes
# -----------------------------------------------------------------------------

plotArchitectureClassMotifEnrichment <- function(
    enrichment,
    significanceThreshold = 0.05,
    useCorrectedOR = TRUE,
    showOnlySignificant = FALSE,
    baseSize = 12,
    filename = NULL,
    path = ".",
    width = 9,
    height = 6.5,
    dpi = 300,
    bg = "white"
) {

  .validate_architecture_motif_plot_inputs(enrichment = enrichment)

  ClassData <- enrichment$ClassEnrichment

  ORColumn <- if (
    useCorrectedOR &&
      "OddsRatioCorrected" %in% names(ClassData)
  ) {
    "OddsRatioCorrected"
  } else {
    "OddsRatio"
  }

  Required <- c(
    "MotifFamily",
    "ArchitectureClass",
    "PAdjusted",
    "PropFamilyInClass"
  )

  if (!all(Required %in% names(ClassData))) {
    stop(
      "ClassEnrichment is missing required columns.",
      call. = FALSE
    )
  }

  ClassData$PlotOR <- ClassData[[ORColumn]]
  ClassData$PlotOR[!is.finite(ClassData$PlotOR)] <- NA_real_

  ClassData$Log2OR <- log2(ClassData$PlotOR)
  ClassData$Significance <- ifelse(
    !is.na(ClassData$PAdjusted) &
      ClassData$PAdjusted < significanceThreshold,
    "Significant",
    "Not significant"
  )

  if (showOnlySignificant) {
    ClassData <- ClassData[
      ClassData$Significance == "Significant",
      ,
      drop = FALSE
    ]
  }

  if (nrow(ClassData) == 0) {
    stop(
      "No rows remain for plotting. Check the significance threshold.",
      call. = FALSE
    )
  }

  ClassData$MotifFamily <- factor(
    ClassData$MotifFamily,
    levels = rev(.get_motif_family_order(ClassData$MotifFamily))
  )

  ClassData$ArchitectureClass <- factor(
    ClassData$ArchitectureClass,
    levels = .get_architecture_class_order(
      ClassData$ArchitectureClass
    )
  )

  Plot <- ggplot2::ggplot(
    ClassData,
    ggplot2::aes(
      x = ArchitectureClass,
      y = MotifFamily
    )
  ) +
    ggplot2::geom_vline(
      xintercept = seq(
        1.5,
        length(levels(ClassData$ArchitectureClass)) - 0.5,
        by = 1
      ),
      colour = "grey92",
      linewidth = 0.3
    ) +
    ggplot2::geom_point(
      ggplot2::aes(
        size = PropFamilyInClass,
        colour = Log2OR,
        shape = Significance
      ),
      stroke = 0.8
    ) +
    ggplot2::scale_colour_gradient2(
      low = "#D55E00",
      mid = "white",
      high = "#0072B2",
      midpoint = 0,
      na.value = "grey75",
      name = "log2(corrected OR)"
    ) +
    ggplot2::scale_size_continuous(
      range = c(2.5, 9),
      limits = c(0, 1),
      name = "Family prevalence"
    ) +
    ggplot2::scale_shape_manual(
      values = c(
        "Significant" = 16,
        "Not significant" = 1
      ),
      name = "BH-adjusted test"
    ) +
    ggplot2::labs(
      title = "Motif-family enrichment across architecture classes",
      subtitle = paste0(
        "Blue indicates enrichment; orange indicates depletion. ",
        "Significance threshold: BH-adjusted P < ",
        significanceThreshold
      ),
      x = "Architecture class",
      y = "Motif family"
    ) +
    .motif_plot_theme(baseSize) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 25,
        hjust = 1
      ),
      panel.grid.major.x = ggplot2::element_blank()
    )

  .save_architecture_motif_plot(
    Plot, filename, path, width, height,
    dpi = dpi,
    bg = bg
  )

  Plot
}


# -----------------------------------------------------------------------------
# D. Motif-family combination distribution by architecture class
# -----------------------------------------------------------------------------

plotArchitectureMotifCombination <- function(
    composition,
    topN = 8,
    includeNone = TRUE,
    proportion = TRUE,
    baseSize = 12,
    filename = NULL,
    path = ".",
    width = 10,
    height = 6.5,
    dpi = 300,
    bg = "white"
) {

  .validate_architecture_motif_plot_inputs(composition = composition)

  if (!is.numeric(topN) || length(topN) != 1 ||
      is.na(topN) || topN < 1) {
    stop("'topN' must be a positive number.", call. = FALSE)
  }

  ArchitectureTable <- composition$ArchitectureComposition

  Required <- c(
    "ArchitectureClass",
    "MotifFamilyCombination"
  )

  if (!all(Required %in% names(ArchitectureTable))) {
    # Derive class from the set field only when it is unambiguous.
    if (!"ArchitectureSets" %in% names(ArchitectureTable)) {
      stop(
        "Architecture class information is unavailable.",
        call. = FALSE
      )
    }

    ClassParts <- strsplit(
      as.character(ArchitectureTable$ArchitectureSets),
      ";",
      fixed = TRUE
    )

    if (any(lengths(ClassParts) != 1)) {
      stop(
        "Architecture sets overlap. A single ArchitectureClass column ",
        "is required for this plot.",
        call. = FALSE
      )
    }

    ArchitectureTable$ArchitectureClass <- vapply(
      ClassParts,
      `[`,
      character(1),
      1
    )
  }

  if (!includeNone) {
    ArchitectureTable <- ArchitectureTable[
      ArchitectureTable$MotifFamilyCombination != "None",
      ,
      drop = FALSE
    ]
  }

  CombinationCounts <- as.data.frame(
    table(
      ArchitectureTable$ArchitectureClass,
      ArchitectureTable$MotifFamilyCombination
    ),
    stringsAsFactors = FALSE
  )

  names(CombinationCounts) <- c(
    "ArchitectureClass",
    "MotifFamilyCombination",
    "NArchitectures"
  )

  CombinationCounts <- CombinationCounts[
    CombinationCounts$NArchitectures > 0,
    ,
    drop = FALSE
  ]

  OverallCounts <- aggregate(
    NArchitectures ~ MotifFamilyCombination,
    data = CombinationCounts,
    FUN = sum
  )

  OverallCounts <- OverallCounts[
    order(OverallCounts$NArchitectures, decreasing = TRUE),
    ,
    drop = FALSE
  ]

  TopCombinations <- head(
    OverallCounts$MotifFamilyCombination,
    as.integer(topN)
  )

  CombinationCounts$CombinationGroup <- ifelse(
    CombinationCounts$MotifFamilyCombination %in% TopCombinations,
    CombinationCounts$MotifFamilyCombination,
    "Other combinations"
  )

  PlotData <- aggregate(
    NArchitectures ~ ArchitectureClass + CombinationGroup,
    data = CombinationCounts,
    FUN = sum
  )

  ClassTotals <- aggregate(
    NArchitectures ~ ArchitectureClass,
    data = PlotData,
    FUN = sum
  )

  PlotData <- merge(
    PlotData,
    ClassTotals,
    by = "ArchitectureClass",
    suffixes = c("", "Total")
  )

  names(PlotData)[names(PlotData) == "NArchitecturesTotal"] <-
    "ClassTotal"

  PlotData$Value <- if (proportion) {
    100 * PlotData$NArchitectures / PlotData$ClassTotal
  } else {
    PlotData$NArchitectures
  }

  ClassOrder <- .get_architecture_class_order(
    PlotData$ArchitectureClass
  )

  CombinationOrder <- c(
    TopCombinations[TopCombinations %in% PlotData$CombinationGroup],
    "Other combinations"
  )
  CombinationOrder <- unique(
    CombinationOrder[CombinationOrder %in% PlotData$CombinationGroup]
  )

  PlotData$ArchitectureClass <- factor(
    PlotData$ArchitectureClass,
    levels = ClassOrder
  )

  PlotData$CombinationGroup <- factor(
    PlotData$CombinationGroup,
    levels = CombinationOrder
  )

  Plot <- ggplot2::ggplot(
    PlotData,
    ggplot2::aes(
      x = ArchitectureClass,
      y = Value,
      fill = CombinationGroup
    )
  ) +
    ggplot2::geom_col(
      width = 0.78,
      colour = "white",
      linewidth = 0.25
    ) +
    ggplot2::labs(
      title = "Motif-family combinations across architecture classes",
      subtitle = if (proportion) {
        "Within-class distribution of mutually exclusive motif-family combinations"
      } else {
        "Number of architectures in each motif-family combination"
      },
      x = "Architecture class",
      y = if (proportion) "Architectures (%)" else "Number of architectures",
      fill = "Motif-family combination"
    ) +
    .motif_plot_theme(baseSize) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 25,
        hjust = 1
      ),
      legend.position = "right"
    )

  if (proportion) {
    Plot <- Plot +
      ggplot2::scale_y_continuous(
        labels = function(x) paste0(x, "%"),
        expand = ggplot2::expansion(mult = c(0, 0.03))
      )
  }

  .save_architecture_motif_plot(
    Plot, filename, path, width, height,
    dpi = dpi,
    bg = bg
  )

  Plot
}


# -----------------------------------------------------------------------------
# E. Motif-family prevalence heatmap across architecture classes
# -----------------------------------------------------------------------------

plotArchitectureMotifFrequency <- function(
    enrichment,
    value = c("PropArchitecturesWithFamily",
              "NArchitecturesWithFamily"),
    showValues = TRUE,
    baseSize = 12,
    filename = NULL,
    path = ".",
    width = 8,
    height = 5.5,
    dpi = 300,
    bg = "white"
) {

  .validate_architecture_motif_plot_inputs(enrichment = enrichment)
  value <- match.arg(value)

  FrequencyData <- enrichment$FamilyClassSummary

  if (!all(c(
    "MotifFamily",
    "ArchitectureClass",
    value
  ) %in% names(FrequencyData))) {
    stop(
      "FamilyClassSummary is missing required columns.",
      call. = FALSE
    )
  }

  FrequencyData$PlotValue <- FrequencyData[[value]]

  FrequencyData$MotifFamily <- factor(
    FrequencyData$MotifFamily,
    levels = rev(.get_motif_family_order(
      FrequencyData$MotifFamily
    ))
  )

  FrequencyData$ArchitectureClass <- factor(
    FrequencyData$ArchitectureClass,
    levels = .get_architecture_class_order(
      FrequencyData$ArchitectureClass
    )
  )

  IsProportion <- value == "PropArchitecturesWithFamily"

  Plot <- ggplot2::ggplot(
    FrequencyData,
    ggplot2::aes(
      x = ArchitectureClass,
      y = MotifFamily,
      fill = PlotValue
    )
  ) +
    ggplot2::geom_tile(
      colour = "white",
      linewidth = 0.8
    ) +
    ggplot2::scale_fill_gradient(
      low = "#F7FCF5",
      high = "#238B45",
      limits = if (IsProportion) c(0, 1) else NULL,
      labels = if (IsProportion) {
        function(x) paste0(round(x * 100), "%")
      } else {
        ggplot2::waiver()
      },
      name = if (IsProportion) "Prevalence" else "Architecture\ncount"
    ) +
    ggplot2::labs(
      title = "Motif-family prevalence across architecture classes",
      subtitle = if (IsProportion) {
        "Proportion of architectures in each class containing each motif family"
      } else {
        "Number of architectures in each class containing each motif family"
      },
      x = "Architecture class",
      y = "Motif family"
    ) +
    .motif_plot_theme(baseSize) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 25,
        hjust = 1
      ),
      panel.grid = ggplot2::element_blank()
    )

  if (showValues) {
    Plot <- Plot +
      ggplot2::geom_text(
        ggplot2::aes(
          label = if (IsProportion) {
            sprintf("%.0f%%", PlotValue * 100)
          } else {
            as.character(as.integer(PlotValue))
          }
        ),
        size = 3.5,
        colour = "grey15"
      )
  }

  .save_architecture_motif_plot(
    Plot, filename, path, width, height,
    dpi = dpi,
    bg = bg
  )

  Plot
}


# -----------------------------------------------------------------------------
# F. Wrapper: generate all five visualizations
# -----------------------------------------------------------------------------

plotArchitectureMotifAnalysis <- function(
    composition,
    enrichment,
    significanceThreshold = 0.05,
    topNCombinations = 8,
    outputDir = NULL,
    filePrefix = "ArchitectureMotif",
    widthScale = 1,
    heightScale = 1,
    baseSize = 12,
    outputFormat = c("svg", "pdf", "png", "jpg", "tiff"),
    plotDimensions = NULL,
    dpi = 300,
    bg = "white",
    associationLayout = c("circle", "stress"),
    associationEffectSize = c("OddsRatioCorrected", "OddsRatio"),
    showAssociationLabels = TRUE
) {

  .validate_architecture_motif_plot_inputs(
    composition = composition,
    enrichment = enrichment
  )

  outputFormat <- match.arg(outputFormat)
  associationLayout <- match.arg(associationLayout)
  associationEffectSize <- match.arg(associationEffectSize)

  if (!is.null(outputDir) &&
      (!is.character(outputDir) || length(outputDir) != 1 ||
       is.na(outputDir) || !nzchar(outputDir))) {
    stop("'outputDir' must be NULL or a non-empty path.", call. = FALSE)
  }
  if (!is.character(filePrefix) || length(filePrefix) != 1 ||
      is.na(filePrefix) || !nzchar(filePrefix)) {
    stop("'filePrefix' must be a non-empty string.", call. = FALSE)
  }
  if (!is.numeric(widthScale) || length(widthScale) != 1 ||
      is.na(widthScale) || widthScale <= 0 ||
      !is.numeric(heightScale) || length(heightScale) != 1 ||
      is.na(heightScale) || heightScale <= 0) {
    stop("'widthScale' and 'heightScale' must be positive numbers.", call. = FALSE)
  }
  if (!is.numeric(dpi) || length(dpi) != 1 || is.na(dpi) || dpi <= 0) {
    stop("'dpi' must be a positive number.", call. = FALSE)
  }
  if (!is.character(bg) || length(bg) != 1 || is.na(bg) || !nzchar(bg)) {
    stop("'bg' must be a non-empty colour value.", call. = FALSE)
  }
  if (outputFormat == "svg" && !requireNamespace("svglite", quietly = TRUE)) {
    stop(
      "Package 'svglite' is required for SVG output. Install it with ",
      "install.packages('svglite'), or select outputFormat = 'pdf'/'png'.",
      call. = FALSE
    )
  }

  DefaultDimensions <- list(
    MotifCoOccurrence = c(width = 7, height = 6),
    MotifAssociationNetwork = c(width = 8, height = 7),
    ArchitectureClassEnrichment = c(width = 9, height = 6.5),
    MotifCombinationDistribution = c(width = 10, height = 6.5),
    MotifFamilyFrequency = c(width = 8, height = 5.5)
  )

  if (!is.null(plotDimensions)) {
    if (!is.list(plotDimensions) || is.null(names(plotDimensions)) ||
        any(!names(plotDimensions) %in% names(DefaultDimensions))) {
      stop(
        "'plotDimensions' must be a named list using: ",
        paste(names(DefaultDimensions), collapse = ", "), ".",
        call. = FALSE
      )
    }
    for (PlotName in names(plotDimensions)) {
      Dimension <- plotDimensions[[PlotName]]
      if (!is.numeric(Dimension) ||
          !all(c("width", "height") %in% names(Dimension)) ||
          any(!is.finite(Dimension[c("width", "height")])) ||
          any(Dimension[c("width", "height")] <= 0)) {
        stop(
          "Each plotDimensions entry must contain positive numeric ",
          "width and height values.", call. = FALSE
        )
      }
      DefaultDimensions[[PlotName]] <- Dimension[c("width", "height")]
    }
  }

  for (PlotName in names(DefaultDimensions)) {
    DefaultDimensions[[PlotName]] <- DefaultDimensions[[PlotName]] *
      c(widthScale, heightScale)
  }

  SavePath <- if (is.null(outputDir)) "." else outputDir
  SaveFile <- !is.null(outputDir)
  GetFilename <- function(Suffix) {
    if (!SaveFile) return(NULL)
    paste0(filePrefix, "_", Suffix, ".", outputFormat)
  }
  GetDimensions <- function(PlotName) DefaultDimensions[[PlotName]]

  PlotList <- list(
    MotifCoOccurrence = plotMotifFamilyCoOccurrence(
      composition = composition, value = "Jaccard", baseSize = baseSize,
      filename = GetFilename("A_MotifCoOccurrence"), path = SavePath,
      width = GetDimensions("MotifCoOccurrence")[["width"]],
      height = GetDimensions("MotifCoOccurrence")[["height"]], dpi = dpi, bg = bg
    ),
    MotifAssociationNetwork = plotMotifFamilyAssociationNetwork(
      enrichment = enrichment, significanceThreshold = significanceThreshold,
      effectSize = associationEffectSize, layout = associationLayout,
      showLabels = showAssociationLabels, baseSize = baseSize,
      filename = GetFilename("B_MotifAssociationNetwork"), path = SavePath,
      width = GetDimensions("MotifAssociationNetwork")[["width"]],
      height = GetDimensions("MotifAssociationNetwork")[["height"]], dpi = dpi, bg = bg
    ),
    ArchitectureClassEnrichment = plotArchitectureClassMotifEnrichment(
      enrichment = enrichment, significanceThreshold = significanceThreshold,
      useCorrectedOR = TRUE, showOnlySignificant = FALSE, baseSize = baseSize,
      filename = GetFilename("C_ArchitectureClassEnrichment"), path = SavePath,
      width = GetDimensions("ArchitectureClassEnrichment")[["width"]],
      height = GetDimensions("ArchitectureClassEnrichment")[["height"]], dpi = dpi, bg = bg
    ),
    MotifCombinationDistribution = plotArchitectureMotifCombination(
      composition = composition, topN = topNCombinations,
      includeNone = TRUE, proportion = TRUE, baseSize = baseSize,
      filename = GetFilename("D_MotifCombinationDistribution"), path = SavePath,
      width = GetDimensions("MotifCombinationDistribution")[["width"]],
      height = GetDimensions("MotifCombinationDistribution")[["height"]], dpi = dpi, bg = bg
    ),
    MotifFamilyFrequency = plotArchitectureMotifFrequency(
      enrichment = enrichment, value = "PropArchitecturesWithFamily",
      showValues = TRUE, baseSize = baseSize,
      filename = GetFilename("E_MotifFamilyFrequency"), path = SavePath,
      width = GetDimensions("MotifFamilyFrequency")[["width"]],
      height = GetDimensions("MotifFamilyFrequency")[["height"]], dpi = dpi, bg = bg
    )
  )

  class(PlotList) <- c("reguloop_architecture_motif_plots", "list")
  attr(PlotList, "exportSettings") <- list(
    outputFormat = outputFormat, outputDir = SavePath,
    dpi = dpi, bg = bg, dimensions = DefaultDimensions
  )
  PlotList
}
