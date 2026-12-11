# ReguLoopR: static regulatory network and motif visualization
#
# Edge geometry (straight/curved) is independent of biological semantics.
# Biological semantics are encoded as:
#   activation   : arrowhead
#   inhibition   : T-bar
#   unspecified  : dotted line, no endpoint
#   non-regulatory interaction (binding/PPI/coexpression/correlation/other):
#                  solid line, no endpoint
#
# Motif participation is encoded independently by edge colour:
#   FFL = blue; FBL = orange; shared FFL/FBL = purple; context = grey.
#
# Source network-edge-semantics.R before this file.

.reguloop_bind_rows <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  if (!length(x)) return(NULL)
  do.call(rbind, x)
}

.reguloop_edge_keys <- function(motifs, label = "motifs") {
  if (is.null(motifs)) return(character())
  if (!is.data.frame(motifs)) {
    stop(label, " must be a data.frame returned by its motif detector.",
         call. = FALSE)
  }
  if (!nrow(motifs)) return(character())
  if (!"Edges" %in% names(motifs)) {
    stop(label, " result must contain an Edges column.", call. = FALSE)
  }
  z <- unlist(strsplit(as.character(motifs$Edges), ";", fixed = TRUE),
              use.names = FALSE)
  z <- gsub("\\s*->\\s*", "->", trimws(z))
  unique(z[!is.na(z) & nzchar(z)])
}

.reguloop_filter_motifs <- function(
    motifs, classes = NULL, types = NULL, cycle_lengths = NULL,
    class_column = "SignClass", type_column = NULL
) {
  if (is.null(motifs) || !nrow(motifs)) return(motifs)
  keep <- rep(TRUE, nrow(motifs))

  if (!is.null(classes)) {
    if (!class_column %in% names(motifs)) {
      stop("Motif result has no '", class_column, "' column.", call. = FALSE)
    }
    keep <- keep & tolower(as.character(motifs[[class_column]])) %in%
      tolower(as.character(classes))
  }

  if (!is.null(types)) {
    if (is.null(type_column)) {
      candidates <- intersect(c("FFLType", "MotifType", "CycleLength"),
                               names(motifs))
      if (!length(candidates)) {
        stop("No motif type column is available for this filter.",
             call. = FALSE)
      }
      type_column <- candidates[1L]
    }
    if (!type_column %in% names(motifs)) {
      stop("Motif result has no '", type_column, "' column.", call. = FALSE)
    }
    keep <- keep & as.character(motifs[[type_column]]) %in% as.character(types)
  }

  if (!is.null(cycle_lengths)) {
    if (!"CycleLength" %in% names(motifs)) {
      stop("FBL result has no 'CycleLength' column.", call. = FALSE)
    }
    keep <- keep & as.integer(motifs$CycleLength) %in% as.integer(cycle_lengths)
  }

  motifs[keep, , drop = FALSE]
}

#' Plot an input regulatory network and optionally highlight FFLs/FBLs
#'
#' The complete input network remains visible by default. Motif selection only
#' controls which detected motifs are highlighted; it does not crop the network.
#'
#' @param network A reguloop_network returned by readReguNetwork().
#' @param ffl Optional findFFL() result. If NULL, no FFLs can be highlighted.
#' @param fbl Optional findFBL() result. If NULL, no FBLs can be highlighted.
#' @param motif_selection One of "all", "ffl", "fbl", "none". Default "all".
#' @param ffl_classes Optional SignClass values, e.g. c("coherent", "incoherent").
#' @param ffl_types Optional FFLType values, e.g. c("C1", "I2").
#' @param fbl_classes Optional SignClass values, e.g. c("positive", "negative").
#' @param fbl_cycle_lengths Optional FBL cycle lengths to highlight.
#' @param show_context_edges Keep non-selected network edges visible (default TRUE).
#' @param edge_geometry "curved", "straight", or "mixed". Mixed curves
#'   reciprocal/parallel edges and keeps other edges straight.
#' @param layout Layout algorithm: "stress", "fr", "kk", "circle", "dh",
#'   or "tree". "stress" uses igraph's Kamada-Kawai layout as a portable
#'   stress-oriented layout.
#' @param title Plot title.
#' @param vertex_size Node size in mm.
#' @param label_size Node-label size.
#' @param layout_iterations Number of iterations used by the Fruchterman-Reingold
#'   layout.
#' @param layout_spacing Spacing multiplier used to initialize the
#'   Fruchterman-Reingold layout.
#' @param edge_width Base edge width.
#' @param aggregate_edges Whether to aggregate compatible parallel edge records.
#' @param edge_weight Optional edge-weight column used during aggregation or
#'   visualization.
#' @param weight_aggregation Aggregation method for edge weights: "sum",
#'   "mean", "max", or "first".
#' @param node_weight Optional node-table column used to scale node sizes.
#' @param plot_mode Either "semantic" (biological edge semantics) or "raw"
#'   (neutral display of input connections).
#' @param curve_scale Curvature multiplier for curved edges.
#' @param context_alpha Opacity of non-selected context edges.
#' @param statistics Selected network statistics, or FALSE.
#' @param show_isolates Include isolated nodes stored in network metadata.
#' @param show_legend Display edge and motif legends.
#' @param seed Random seed for reproducible layouts.
#' @return A ggplot object with network data stored in its attributes.
#' @export
plotReguNetwork <- function(
    network,
    ffl = NULL,
    fbl = NULL,
    motif_selection = c("all", "ffl", "fbl", "none"),
    ffl_classes = NULL,
    ffl_types = NULL,
    fbl_classes = NULL,
    fbl_cycle_lengths = NULL,
    show_context_edges = TRUE,
    edge_geometry = c("curved", "straight", "mixed"),
    layout = c("stress", "fr", "kk", "circle", "dh", "tree"),
    title = "Regulatory Network",
    vertex_size = 4.8,
    label_size = 3.1,
    layout_iterations = 3000,
    layout_spacing = 3.0,
    edge_width = 0.70,
    curve_scale = 1,
    context_alpha = 0.20,
    aggregate_edges = TRUE,
    edge_weight = NULL,
    weight_aggregation = c("sum", "mean", "max", "first"),
    node_weight = NULL,
    plot_mode = c("semantic", "raw"),
    statistics = FALSE,
    show_isolates = TRUE,
    show_legend = TRUE,
    seed = 123
) {
  if (!requireNamespace("igraph", quietly = TRUE))
    stop("Package 'igraph' is required.", call. = FALSE)
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required.", call. = FALSE)
  if (!requireNamespace("ggrepel", quietly = TRUE))
    stop(
      "Package 'ggrepel' is required for non-overlapping node labels. ",
      "Install it with install.packages('ggrepel').",
      call. = FALSE
    )
  if (!inherits(network, "reguloop_network"))
    stop("network must be a reguloop_network object. Use readReguNetwork() first.",
         call. = FALSE)
  if (!exists("prepareNetworkVisualization", mode = "function"))
    stop("Source network-edge-semantics.R before plotReguNetwork.R.",
         call. = FALSE)

  motif_selection <- match.arg(motif_selection)
  edge_geometry <- match.arg(edge_geometry)
  layout <- match.arg(layout)
  plot_mode <- match.arg(plot_mode)
  weight_aggregation <- match.arg(weight_aggregation)

  # Filter motif records, not the network itself.
  FFLSelected <- .reguloop_filter_motifs(
    ffl, classes = ffl_classes, types = ffl_types,
    class_column = "SignClass", type_column = "FFLType"
  )
  FBLSelected <- .reguloop_filter_motifs(
    fbl, classes = fbl_classes, cycle_lengths = fbl_cycle_lengths,
    class_column = "SignClass"
  )

  if (motif_selection == "ffl") FBLSelected <- NULL
  if (motif_selection == "fbl") FFLSelected <- NULL
  if (motif_selection == "none") {
    FFLSelected <- NULL
    FBLSelected <- NULL
  }

  FFLKeys <- .reguloop_edge_keys(FFLSelected, "ffl")
  FBLKeys <- .reguloop_edge_keys(FBLSelected, "fbl")
  SelectedMotifKeys <- unique(c(FFLKeys, FBLKeys))

  # Standardize semantics once, using the shared central implementation.
  E <- prepareNetworkVisualization(network)
  if (identical(plot_mode, "raw")) {
    E$RegulatoryEffect <- "unknown"
    E$EdgeEndpoint <- "none"
    E$EdgeLineType <- "solid"
    E$EdgeStyle <- "raw"
  } else if (isTRUE(aggregate_edges)) {
    E <- aggregateVisualEdges(
      E, edge_weight = edge_weight, aggregation = weight_aggregation
    )
  } else if (!is.null(edge_weight)) {
    if (!edge_weight %in% names(E)) stop("Unknown edge_weight column: ", edge_weight)
    E$EdgeWeight <- suppressWarnings(as.numeric(E[[edge_weight]]))
  } else if (!"EdgeWeight" %in% names(E)) {
    E$EdgeWeight <- if ("Confidence" %in% names(E)) as.numeric(E$Confidence) else 1
  }
  if (plot_mode == "raw") {
    E$EdgeWeight <- if ("EdgeWeight" %in% names(E)) E$EdgeWeight else 1
    E$EdgeRecordCount <- 1L
  }
  Required <- c("Source", "Target", "InteractionType", "RegulatoryEffect",
                "EdgeEndpoint", "EdgeLineType", "EdgeStyle")
  Missing <- setdiff(Required, names(E))
  if (length(Missing)) {
    stop("Standardized edge metadata is missing: ",
         paste(Missing, collapse = ", "), call. = FALSE)
  }

  E$EdgeKey <- paste0(E$Source, "->", E$Target)
  E$InFFL <- E$EdgeKey %in% FFLKeys
  E$InFBL <- E$EdgeKey %in% FBLKeys
  E$MotifClass <- ifelse(E$InFFL & E$InFBL, "FFL + FBL",
    ifelse(E$InFFL, "FFL", ifelse(E$InFBL, "FBL", "Context")))
  E$IsSelectedMotif <- E$EdgeKey %in% SelectedMotifKeys

  if (!isTRUE(show_context_edges)) {
    E <- E[E$IsSelectedMotif, , drop = FALSE]
    if (!nrow(E)) {
      stop("No network edges match the selected motif filters.", call. = FALSE)
    }
  }

  # Preserve the original rows for provenance. In raw mode there is no
  # direction/effect encoding, so reciprocal and repeated records are drawn
  # as one neutral undirected connection rather than misleading double lines.
  RawInputEdges <- E
  if (identical(plot_mode, "raw") && nrow(E)) {
    PairA <- pmin(as.character(E$Source), as.character(E$Target))
    PairB <- pmax(as.character(E$Source), as.character(E$Target))
    PairKeyRaw <- paste(PairA, PairB, sep = "\\r")
    RawGroups <- split(seq_len(nrow(E)), factor(PairKeyRaw,
      levels = unique(PairKeyRaw)))
    E <- do.call(rbind, lapply(RawGroups, function(ii) {
      z <- E[ii[1L], , drop = FALSE]
      z$Source <- PairA[ii[1L]]
      z$Target <- PairB[ii[1L]]
      z$EdgeRecordCount <- length(ii)
      z$UnderlyingEdges <- I(list(RawInputEdges[ii, , drop = FALSE]))
      z
    }))
    rownames(E) <- NULL
  }

  # Layout uses a simple undirected graph to prevent reciprocal or repeated
  # edge records from exerting disproportionate attraction in the layout.
  NodeNames <- unique(c(E$Source, E$Target))
  if (isTRUE(show_isolates) && isTRUE(show_context_edges)) {
    NodeNames <- unique(c(NodeNames, attr(network, "node_labels")))
  }
  NodeNames <- NodeNames[!is.na(NodeNames) & nzchar(NodeNames)]
  LayoutEdges <- data.frame(
    Source = pmin(as.character(E$Source), as.character(E$Target)),
    Target = pmax(as.character(E$Source), as.character(E$Target)),
    stringsAsFactors = FALSE
  )
  LayoutEdges <- unique(LayoutEdges)
  GLayout <- igraph::graph_from_data_frame(
    LayoutEdges, directed = FALSE,
    vertices = data.frame(name = NodeNames, stringsAsFactors = FALSE)
  )
  # G retains the directed displayed network for statistics and metadata.
  G <- igraph::graph_from_data_frame(
    E[, c("Source", "Target"), drop = FALSE], directed = TRUE,
    vertices = data.frame(name = NodeNames, stringsAsFactors = FALSE)
  )

  # Preserve the user's random-number state.
  OldRNGKind <- RNGkind()
  
  HadRandomSeed <- exists(
    ".Random.seed",
    envir = .GlobalEnv,
    inherits = FALSE
  )
  
  if (HadRandomSeed) {
    OldRandomSeed <- get(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )
  }
  
  on.exit({
    
    do.call(RNGkind, as.list(OldRNGKind))
    
    if (HadRandomSeed) {
      assign(
        ".Random.seed",
        OldRandomSeed,
        envir = .GlobalEnv
      )
    } else if (exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    
  }, add = TRUE)
  
  set.seed(seed)
  
  L <- switch(
    layout,
    stress = igraph::layout_with_kk(GLayout),
    fr = {
      Initial <- igraph::layout_with_kk(GLayout)
      igraph::layout_with_fr(
        GLayout, coords = Initial, niter = as.integer(layout_iterations),
        start.temp = sqrt(max(igraph::vcount(GLayout), 2)) * layout_spacing,
        grid = "nogrid"
      )
    },
    kk = igraph::layout_with_kk(GLayout),
    circle = igraph::layout_in_circle(GLayout),
    dh = igraph::layout_with_dh(GLayout),
    tree = igraph::layout_as_tree(GLayout)
  )
  if (is.null(dim(L))) L <- matrix(L, ncol = 2L)
  V <- data.frame(Node = igraph::V(G)$name, X = L[, 1], Y = L[, 2],
                  stringsAsFactors = FALSE)

  ScaleCoordinates <- function(x) {
    r <- range(x, finite = TRUE)
    if (!all(is.finite(r)) || diff(r) < 1e-10) return(rep(0, length(x)))
    (x - mean(r)) / diff(r) * 5.8
  }
  V$X <- ScaleCoordinates(V$X)
  V$Y <- ScaleCoordinates(V$Y)

  E$X0 <- V$X[match(E$Source, V$Node)]
  E$Y0 <- V$Y[match(E$Source, V$Node)]
  E$X1 <- V$X[match(E$Target, V$Node)]
  E$Y1 <- V$Y[match(E$Target, V$Node)]

  UnorderedPairKey <- paste(
    pmin(E$Source, E$Target), pmax(E$Source, E$Target), sep = "\\r"
  )
  DirectedPairKey <- paste(E$Source, E$Target, sep = "\\r")
  PairN <- ave(seq_len(nrow(E)), UnorderedPairKey, FUN = length)
  WithinDirectionIndex <- ave(
    seq_len(nrow(E)), DirectedPairKey, FUN = seq_along
  )
  Direction <- ifelse(E$Source <= E$Target, 1, -1)
  # Reciprocal directions bend to opposite sides of the node-to-node axis.
  # Multiple typed/evidence edges in the same direction receive separate lanes.
  E$Bend <- Direction * (
    0.19 + (WithinDirectionIndex - 1) * 0.17
  ) * curve_scale

  if (edge_geometry == "straight") {
    E$Bend <- 0
  } else if (edge_geometry == "mixed") {
    E$Bend[PairN == 1] <- 0
  }

  E$EdgeColourGroup <- if (plot_mode == "raw") "Context" else E$MotifClass
  E$Alpha <- ifelse(E$IsSelectedMotif, 1, context_alpha)
  E$EdgeWeight[!is.finite(E$EdgeWeight) | is.na(E$EdgeWeight)] <- 1
  WeightRange <- range(E$EdgeWeight, finite = TRUE)
  if (!all(is.finite(WeightRange)) || diff(WeightRange) < 1e-12) {
    E$WeightScaled <- rep(1, nrow(E))
  } else {
    E$WeightScaled <- 0.65 + 1.35 *
      (E$EdgeWeight - WeightRange[1]) / diff(WeightRange)
  }
  E$Width <- edge_width * E$WeightScaled *
    ifelse(E$IsSelectedMotif, 1.8, 1)
  if (!length(SelectedMotifKeys)) {
    E$Alpha <- 0.9
    E$Width <- edge_width
    E$EdgeColourGroup <- "Context"
  }

  # Generate straight or quadratic Bezier edge paths. The path geometry does
  # not encode activation/inhibition; endpoint and line type do that.
  PathList <- vector("list", nrow(E))
  ArrowList <- vector("list", nrow(E))
  BarList <- vector("list", nrow(E))
  NCurve <- 40L
  NodeGap <- 0.075

  for (i in seq_len(nrow(E))) {
    x0 <- E$X0[i]; y0 <- E$Y0[i]
    x1 <- E$X1[i]; y1 <- E$Y1[i]
    dx <- x1 - x0; dy <- y1 - y0
    d <- sqrt(dx^2 + dy^2)

    if (!is.finite(d) || d < 1e-8) {
      theta <- seq(pi * 0.15, pi * 1.85, length.out = NCurve)
      cx <- x0 + 0.13 * cos(theta)
      cy <- y0 + 0.13 + 0.13 * sin(theta)
      tx <- cx[NCurve] - cx[NCurve - 1L]
      ty <- cy[NCurve] - cy[NCurve - 1L]
      ex <- cx[NCurve]; ey <- cy[NCurve]
    } else if (abs(E$Bend[i]) < 1e-10) {
      ux <- dx / d; uy <- dy / d
      startX <- x0 + ux * NodeGap
      startY <- y0 + uy * NodeGap
      ex <- x1 - ux * NodeGap
      ey <- y1 - uy * NodeGap
      cx <- c(startX, ex)
      cy <- c(startY, ey)
      tx <- ex - startX
      ty <- ey - startY
    } else {
      px <- -dy / d; py <- dx / d
      offset <- E$Bend[i] * min(1, d / 1.2)
      qx <- (x0 + x1) / 2 + px * offset
      qy <- (y0 + y1) / 2 + py * offset
      t <- seq(0, 1, length.out = NCurve)
      bx <- (1 - t)^2 * x0 + 2 * (1 - t) * t * qx + t^2 * x1
      by <- (1 - t)^2 * y0 + 2 * (1 - t) * t * qy + t^2 * y1
      startDist <- sqrt((bx - x0)^2 + (by - y0)^2)
      endDist <- sqrt((bx - x1)^2 + (by - y1)^2)
      StartCandidates <- which(is.finite(startDist) & startDist >= NodeGap)
      EndCandidates <- which(is.finite(endDist) & endDist >= NodeGap)

      # A short or tightly curved edge may have no sampled point beyond the
      # requested node gap. Fall back to the available Bezier path indices.
      si <- if (length(StartCandidates)) StartCandidates[1L] else 1L
      ei <- if (length(EndCandidates)) tail(EndCandidates, 1L) else NCurve

      # Always retain at least two coordinates so the endpoint tangent can be
      # calculated safely. This also handles overlapping start/end trims.
      si <- max(1L, min(as.integer(si), NCurve - 1L))
      ei <- max(2L, min(as.integer(ei), NCurve))
      if (ei <= si) {
        si <- 1L
        ei <- NCurve
      }

      idx <- seq.int(si, ei)
      cx <- bx[idx]; cy <- by[idx]
      tx <- cx[length(cx)] - cx[length(cx) - 1L]
      ty <- cy[length(cy)] - cy[length(cy) - 1L]
      ex <- cx[length(cx)]; ey <- cy[length(cy)]
    }

    PathList[[i]] <- data.frame(
      Edge = i, X = cx, Y = cy,
      Colour = E$EdgeColourGroup[i], Alpha = E$Alpha[i],
      Width = E$Width[i], LineType = E$EdgeLineType[i]
    )

    tangentLength <- sqrt(tx^2 + ty^2)
    if (!is.finite(tangentLength) || tangentLength < 1e-9) tangentLength <- 1
    tx <- tx / tangentLength
    ty <- ty / tangentLength

    if (E$EdgeEndpoint[i] == "arrow") {
      ArrowList[[i]] <- data.frame(
        X = ex - tx * 0.035, Y = ey - ty * 0.035,
        XEnd = ex, YEnd = ey,
        Colour = E$EdgeColourGroup[i], Alpha = E$Alpha[i], Width = E$Width[i]
      )
    } else if (E$EdgeEndpoint[i] == "bar") {
      cap <- 0.045
      BarList[[i]] <- data.frame(
        X = ex - ty * cap, Y = ey + tx * cap,
        XEnd = ex + ty * cap, YEnd = ey - tx * cap,
        Colour = E$EdgeColourGroup[i], Alpha = E$Alpha[i], Width = E$Width[i]
      )
    }
  }

  Paths <- .reguloop_bind_rows(PathList)
  Arrows <- .reguloop_bind_rows(ArrowList)
  Bars <- .reguloop_bind_rows(BarList)

  # Mark nodes participating in the selected motifs.
  ParticipantNodes <- character()
  for (M in list(FFLSelected, FBLSelected)) {
    if (!is.null(M) && nrow(M) && "Nodes" %in% names(M)) {
      ParticipantNodes <- c(ParticipantNodes,
        unlist(strsplit(as.character(M$Nodes), " -> ", fixed = TRUE),
               use.names = FALSE))
    }
  }
  V$MotifParticipant <- V$Node %in% unique(ParticipantNodes)
  V$NodeWeight <- 1
  NodeData <- attr(network, "node_data")
  NodeID <- attr(network, "node_id")
  if (!is.null(node_weight)) {
    if (is.null(NodeData) || !node_weight %in% names(NodeData)) {
      stop("node_weight must name a column in the node table supplied to readReguNetwork().",
           call. = FALSE)
    }
    NodeData[[NodeID]] <- as.character(NodeData[[NodeID]])
    V$NodeWeight <- suppressWarnings(as.numeric(
      NodeData[[node_weight]][match(V$Node, NodeData[[NodeID]])]
    ))
    V$NodeWeight[!is.finite(V$NodeWeight) | is.na(V$NodeWeight)] <- 1
  }
  NodeRange <- range(V$NodeWeight, finite = TRUE)
  if (!all(is.finite(NodeRange)) || diff(NodeRange) < 1e-12) {
    V$NodeSize <- vertex_size
  } else {
    V$NodeSize <- vertex_size * (0.75 + 0.9 *
      (V$NodeWeight - NodeRange[1]) / diff(NodeRange))
  }

  p <- ggplot2::ggplot() +
    ggplot2::geom_path(
      data = Paths,
      ggplot2::aes(x = X, y = Y, group = Edge, colour = Colour,
                   alpha = Alpha, linewidth = Width, linetype = LineType),
      lineend = "round"
    )

  if (!is.null(Arrows) && nrow(Arrows)) {
    p <- p + ggplot2::geom_segment(
      data = Arrows,
      ggplot2::aes(x = X, y = Y, xend = XEnd, yend = YEnd,
                   colour = Colour, alpha = Alpha, linewidth = Width),
      arrow = grid::arrow(length = grid::unit(2.8, "mm"), type = "closed"),
      lineend = "round"
    )
  }
  if (!is.null(Bars) && nrow(Bars)) {
    p <- p + ggplot2::geom_segment(
      data = Bars,
      ggplot2::aes(x = X, y = Y, xend = XEnd, yend = YEnd,
                   colour = Colour, alpha = Alpha, linewidth = Width),
      lineend = "butt"
    )
  }

  p <- p +
    ggplot2::geom_point(
      data = V, ggplot2::aes(x = X, y = Y, fill = MotifParticipant, size = NodeSize),
      shape = 21, colour = "grey15", stroke = 0.90
    ) +
    ggrepel::geom_label_repel(
      data = V, ggplot2::aes(x = X, y = Y, label = Node),
      size = label_size, fontface = "bold", colour = "grey15",
      fill = grDevices::adjustcolor("white", alpha.f = 0.94),
      label.size = 0.12,
      label.padding = grid::unit(0.10, "lines"),
      label.r = grid::unit(0.08, "lines"),
      box.padding = 0.38, point.padding = 0.38,
      force = 7, force_pull = 0.22,
      max.overlaps = Inf, max.time = 15, max.iter = 30000,
      min.segment.length = 0,
      segment.colour = "grey65", segment.size = 0.20,
      segment.alpha = 0.75, seed = seed,
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(
      values = c(Context = "grey55", FFL = "#0072B2", FBL = "#D55E00",
                 `FFL + FBL` = "#7A5195"),
      breaks = c("Context", "FFL", "FBL", "FFL + FBL"),
      name = "Motif participation", drop = FALSE
    ) +
    ggplot2::scale_linetype_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::scale_fill_manual(
      values = c(`FALSE` = "white", `TRUE` = "#F4D06F"),
      labels = c(`FALSE` = "Other node", `TRUE` = "Motif participant"),
      name = NULL
    ) +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_linewidth_identity() +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::labs(
      title = title,
      subtitle = if (plot_mode == "raw") {
        "Raw input network | Edge geometry only; no biological semantics applied"
      } else paste0(
        "Activation: arrow | Inhibition: T-bar | Unspecified: dotted, no endpoint | ",
        "Non-regulatory: solid, no endpoint"
      ),
      x = NULL, y = NULL
    ) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 17,
        hjust = 0.5, margin = ggplot2::margin(b = 5)),
      plot.subtitle = ggplot2::element_text(size = 10, hjust = 0.5,
        colour = "grey30", margin = ggplot2::margin(b = 10)),
      legend.position = if (show_legend) "bottom" else "none",
      legend.box = "horizontal",
      plot.margin = ggplot2::margin(28, 42, 26, 42),
      legend.text = ggplot2::element_text(size = 9),
      legend.title = ggplot2::element_text(size = 9, face = "bold"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA)
    )

  if (!identical(statistics, FALSE) && length(statistics)) {
    ValidStats <- c("nodes", "edges", "averageDegree", "maximumDegree",
      "density", "components", "ffl", "fbl")
    if (isTRUE(statistics)) statistics <- ValidStats
    BadStats <- setdiff(statistics, ValidStats)
    if (length(BadStats)) {
      stop("Unknown statistics values: ", paste(BadStats, collapse = ", "),
           call. = FALSE)
    }
    Degree <- igraph::degree(G, mode = "all", loops = TRUE)
    Stats <- c(
      nodes = igraph::vcount(G), edges = igraph::ecount(G),
      averageDegree = mean(Degree), maximumDegree = max(c(0, Degree)),
      density = igraph::edge_density(G, loops = TRUE),
      components = igraph::components(G, mode = "weak")$no,
      ffl = if (is.null(FFLSelected)) 0 else nrow(FFLSelected),
      fbl = if (is.null(FBLSelected)) 0 else nrow(FBLSelected)
    )
    Labels <- c(nodes = "Nodes", edges = "Edges", averageDegree = "Average degree",
      maximumDegree = "Maximum degree", density = "Density",
      components = "Weak components", ffl = "Selected FFLs", fbl = "Selected FBLs")
    Values <- vapply(statistics, function(nm) {
      if (nm == "density") sprintf("%.3f", Stats[[nm]])
      else if (nm == "averageDegree") sprintf("%.2f", Stats[[nm]])
      else as.character(Stats[[nm]])
    }, character(1))
    StatText <- paste(paste0(Labels[statistics], ": ", Values), collapse = "\n")
    p <- p + ggplot2::annotate("label", x = Inf, y = Inf, label = StatText,
      hjust = 1.05, vjust = 1.05, size = 2.8, linewidth = 0.25,
      fill = "white", alpha = 0.92)
  }

  attr(p, "network_graph") <- G
  attr(p, "network_coordinates") <- V
  attr(p, "network_edges") <- E
  attr(p, "raw_input_edges") <- RawInputEdges
  attr(p, "selected_ffl") <- FFLSelected
  attr(p, "selected_fbl") <- FBLSelected
  attr(p, "motif_selection") <- motif_selection
  attr(p, "edge_geometry") <- edge_geometry
  attr(p, "plot_mode") <- plot_mode
  p
}


#' Plot the untransformed input network
#'
#' This is a deliberately simple network view: all original edge records are
#' retained, edges are drawn straight/curved/mixed, and no biological edge
#' endpoints, line types, or motif colours are applied.
#' @param network A reguloop_network returned by readReguNetwork().
#' @param edge_geometry Straight, curved, or mixed edge geometry.
#' @param ... Additional layout and graphical parameters passed to plotReguNetwork().
#' @export
plotReguNetworkRaw <- function(
    network, edge_geometry = c("mixed", "curved", "straight"), ...
) {
  plotReguNetwork(
    network = network,
    motif_selection = "none",
    edge_geometry = match.arg(edge_geometry),
    show_context_edges = TRUE,
    show_legend = FALSE,
    statistics = FALSE,
    aggregate_edges = FALSE,
    plot_mode = "raw",
    ...
  )
}

#' Plot a semantically transformed network with FFL/FBL highlighting
#'
#' Convenience wrapper around plotReguNetwork(); all detected motif records
#' can be highlighted while preserving the full network context.
#' @param network A reguloop_network.
#' @param ffl Optional findFFL() result.
#' @param fbl Optional findFBL() result.
#' @param ... Additional parameters passed to plotReguNetwork().
#' @export
plotReguNetworkMotifs <- function(network, ffl = NULL, fbl = NULL, ...) {
  plotReguNetwork(
    network = network, ffl = ffl, fbl = fbl,
    motif_selection = "all", plot_mode = "semantic", ...
  )
}
