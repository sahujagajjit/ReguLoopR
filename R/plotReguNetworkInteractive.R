#' Interactive visualization of a signed regulatory network
#'
#' Interactive ReguLoopR network viewer with centralized edge semantics,
#' motif-aware filtering, visual controls and configurable raster export.
#'
#' @param network A reguloop_network object returned by readReguNetwork().
#' @param ffl Optional result from findFFL().
#' @param fbl Optional result from findFBL().
#' @param architectures Optional composite/higher-order architecture result
#'   containing an Edges column.
#' @param title Widget title.
#' @param motif_selection Motif subset: all, ffl, fbl, composite, shared, none.
#' @param ffl_classes Optional FFL class filter, e.g. coherent/incoherent.
#' @param ffl_types Optional FFL topology/type filter.
#' @param ffl_node_counts Optional number of nodes in an FFL.
#' @param fbl_classes Optional FBL class filter, e.g. positive/negative.
#' @param fbl_cycle_lengths Optional FBL cycle length filter.
#' @param architecture_types Optional composite architecture type/class filter.
#' @param highlight_motifs Highlight selected motif edges.
#' @param show_edge_labels Display regulatory effect labels.
#' @param deduplicate Remove exact duplicate annotated edge records.
#' @param physics Enable force-directed layout.
#' @param layout improved, hierarchical or circle.
#' @param height,width Widget dimensions.
#' @param seed Reproducible layout seed.
#' @param show_controls Add the visualization/export control panel.
#' @param edge_width Base context edge width.
#' @param motif_edge_width Highlighted motif edge width.
#' @param node_size Default node size.
#' @param label_size Default node label size.
#' @param show_legend Display a compact HTML legend.
#' @param allow_edge_edit Retained for compatibility; edge editing is disabled.
#' @param label_colour Node-label colour.
#' @param label_bold Whether node labels are bold.
#' @param node_fill Default node fill colour.
#' @param motif_node_fill Fill colour for motif-participating nodes.
#' @param node_border_colour Default node border colour.
#' @param motif_node_border_colour Border colour for motif-participating nodes.
#' @param node_border_width Node border width.
#' @param edge_context_colour Colour for context edges.
#' @param ffl_colour Colour for FFL edges.
#' @param fbl_colour Colour for FBL edges.
#' @param composite_colour Colour for composite-architecture edges.
#' @param shared_colour Colour for edges shared by motif classes.
#' @param size_by Network metric used to scale node size.
#' @param show_network_stats Display network statistics.
#' @param stats_weight Edge-weight column used for weighted statistics.
#' @param missing_weight How missing edge weights are handled.
#' @param label_column Optional node-table column used for displayed labels.
#' @return A visNetwork widget.
#' @export
plotReguNetworkInteractive <- function(
    network, ffl = NULL, fbl = NULL, architectures = NULL,
    title = "ReguLoopR | Interactive regulatory network",
    motif_selection = c("all", "ffl", "fbl", "composite", "shared", "none"),
    ffl_classes = NULL, ffl_types = NULL, ffl_node_counts = NULL,
    fbl_classes = NULL, fbl_cycle_lengths = NULL,
    architecture_types = NULL,
    highlight_motifs = TRUE, show_edge_labels = FALSE,
    deduplicate = TRUE, physics = TRUE,
    layout = c("improved", "hierarchical", "circle"),
    height = "820px", width = "100%", seed = 123,
    show_controls = TRUE, allow_edge_edit = FALSE,
    edge_width = 1.5, motif_edge_width = 3.4,
    node_size = 22, label_size = 16, show_legend = TRUE,
    label_colour = "#263238", label_bold = FALSE,
    node_fill = "#FFFFFF", motif_node_fill = "#F4D06F",
    node_border_colour = "#46515C", motif_node_border_colour = "#705B25",
    node_border_width = 1.8, edge_context_colour = "#AEB6BF",
    ffl_colour = "#0072B2", fbl_colour = "#D55E00",
    composite_colour = "#009E73", shared_colour = "#7A5195",
    size_by = c("none", "Degree", "WeightedDegree", "Weight", "InDegree",
                "OutDegree", "InWeightedDegree", "OutWeightedDegree"),
    show_network_stats = TRUE, stats_weight = "Confidence",
    missing_weight = "one", label_column = NULL
 ) {
  if (isTRUE(allow_edge_edit)) {
    warning(
      "allow_edge_edit is retained only for backward compatibility; ",
      "interactive edge editing is currently disabled.",
      call. = FALSE
    )
  }

  # Check optional interactive visualisation dependencies
  
  RequiredPackages <- c(
    "visNetwork",
    "htmlwidgets",
    "htmltools",
    "jsonlite"
  )
  
  MissingPackages <- RequiredPackages[
    !vapply(
      RequiredPackages,
      requireNamespace,
      quietly = TRUE,
      FUN.VALUE = logical(1)
    )
  ]
  
  if (length(MissingPackages)) {
    stop(
      "The following packages are required for interactive visualisation: ",
      paste(MissingPackages, collapse = ", "),
      ". Install them using install.packages().",
      call. = FALSE
    )
  }
  if (!inherits(network, "reguloop_network"))
    stop("network must be a reguloop_network object. Use readReguNetwork() first.",
         call. = FALSE)
  if (!exists("prepareNetworkVisualization", mode = "function"))
    stop("Source network-edge-semantics.R before this script.",
         call. = FALSE)

  layout <- match.arg(layout)
  motif_selection <- match.arg(motif_selection)
  size_by <- match.arg(size_by)
  E <- as.data.frame(network, stringsAsFactors = FALSE)
  if (!all(c("Source", "Target") %in% names(E)))
    stop("network must contain Source and Target columns.", call. = FALSE)

  # Use the exact same semantics resolver as static network plotting.
  E <- prepareNetworkVisualization(E)
  E$Source <- as.character(E$Source)
  E$Target <- as.character(E$Target)
  E <- E[!is.na(E$Source) & nzchar(E$Source) &
           !is.na(E$Target) & nzchar(E$Target), , drop = FALSE]
  if (!"Confidence" %in% names(E)) E$Confidence <- NA_real_
  if (!"Condition" %in% names(E)) E$Condition <- NA_character_
  E$Confidence <- suppressWarnings(as.numeric(E$Confidence))
  E$Condition <- as.character(E$Condition)

  if (!all(E$EdgeEndpoint %in% c("arrow", "bar", "none")))
    stop("Unexpected EdgeEndpoint values from prepareNetworkVisualization().",
         call. = FALSE)
  if (!all(E$EdgeLineType %in% c("solid", "dotted")))
    stop("Unexpected EdgeLineType values from prepareNetworkVisualization().",
         call. = FALSE)

  RawEdges <- E
  # Evidence records are retained and consolidated for display below.

  NormalizeEdgeKey <- function(x) {
    x <- gsub("[[:space:]]*->[[:space:]]*", "->", trimws(as.character(x)))
    x[is.na(x)] <- ""
    x
  }

  SplitNodes <- function(x) {
    if (is.null(x) || !length(x)) return(character())
    x <- gsub("[[:space:]]*->[[:space:]]*", "->", as.character(x))
    z <- unlist(strsplit(x, "->", fixed = TRUE), use.names = FALSE)
    unique(trimws(z[!is.na(z) & nzchar(z)]))
  }

  GetColumn <- function(D, candidates) {
    hit <- candidates[candidates %in% names(D)]
    if (length(hit)) as.character(D[[hit[1]]]) else rep(NA_character_, nrow(D))
  }

  # Extract filtered motif records while tolerating versioned result schemas.
  FilterMotifTable <- function(D, kind) {
    if (is.null(D) || !nrow(D)) return(NULL)
    if (!is.data.frame(D) || !"Edges" %in% names(D))
      stop(kind, " must be a data.frame containing an Edges column.",
           call. = FALSE)
    Keep <- rep(TRUE, nrow(D))
    if (kind == "FFL") {
      cls <- GetColumn(D, c("SignClass", "FFLClass", "Class", "Coherence"))
      typ <- GetColumn(D, c("FFLType", "MotifType", "Type", "Topology"))
      nodes <- if ("Nodes" %in% names(D)) {
        vapply(strsplit(gsub("[[:space:]]*->[[:space:]]*", "->", as.character(D$Nodes)), "->", fixed = TRUE),
               function(z) length(unique(z[nzchar(z)])), integer(1))
      } else if ("NodeCount" %in% names(D)) {
        suppressWarnings(as.integer(D$NodeCount))
      } else rep(NA_integer_, nrow(D))
      if (!is.null(ffl_classes)) {
        if (all(is.na(cls))) warning("No recognized FFL class column; ffl_classes ignored.")
        else Keep <- Keep & cls %in% ffl_classes
      }
      if (!is.null(ffl_types)) {
        if (all(is.na(typ))) warning("No recognized FFL type column; ffl_types ignored.")
        else Keep <- Keep & typ %in% ffl_types
      }
      if (!is.null(ffl_node_counts)) {
        if (all(is.na(nodes))) warning("Could not infer FFL node counts; ffl_node_counts ignored.")
        else Keep <- Keep & nodes %in% as.integer(ffl_node_counts)
      }
    } else if (kind == "FBL") {
      cls <- GetColumn(D, c("SignClass", "FBLClass", "Class", "CycleClass"))
      cyc <- GetColumn(D, c("CycleLength", "CycleSize", "NodeCount", "Length"))
      if (!is.null(fbl_classes)) {
        if (all(is.na(cls))) warning("No recognized FBL class column; fbl_classes ignored.")
        else Keep <- Keep & cls %in% fbl_classes
      }
      if (!is.null(fbl_cycle_lengths)) {
        if (all(is.na(cyc))) warning("No recognized FBL cycle-length column; fbl_cycle_lengths ignored.")
        else Keep <- Keep & suppressWarnings(as.integer(cyc)) %in%
          as.integer(fbl_cycle_lengths)
      }
    } else {
      typ <- GetColumn(D, c("ArchitectureType", "CompositeType",
                            "ArchitectureClass", "Class", "Type"))
      if (!is.null(architecture_types)) {
        if (all(is.na(typ))) warning("No recognized architecture type column; architecture_types ignored.")
        else Keep <- Keep & typ %in% architecture_types
      }
    }
    D[Keep, , drop = FALSE]
  }

  FFL <- FilterMotifTable(ffl, "FFL")
  FBL <- FilterMotifTable(fbl, "FBL")
  CMP <- FilterMotifTable(architectures, "COMPOSITE")

  MotifRecords <- list(FFL = FFL, FBL = FBL, Composite = CMP)
  MotifEdges <- list(FFL = character(), FBL = character(),
                     Composite = character())
  MotifNodes <- list(FFL = character(), FBL = character(),
                     Composite = character())

  for (nm in names(MotifRecords)) {
    D <- MotifRecords[[nm]]
    if (!is.null(D) && nrow(D)) {
      MotifEdges[[nm]] <- unique(unlist(
        strsplit(as.character(D$Edges), ";", fixed = TRUE),
        use.names = FALSE
      ))
      MotifEdges[[nm]] <- NormalizeEdgeKey(MotifEdges[[nm]])
      if ("Nodes" %in% names(D))
        MotifNodes[[nm]] <- SplitNodes(D$Nodes)
    }
  }

  FFLKeys <- MotifEdges$FFL
  FBLKeys <- MotifEdges$FBL
  CMPKeys <- MotifEdges$Composite
  E$EdgeKey <- paste0(E$Source, "->", E$Target)
  E$InFFL <- E$EdgeKey %in% FFLKeys
  E$InFBL <- E$EdgeKey %in% FBLKeys
  E$InComposite <- E$EdgeKey %in% CMPKeys
  E$InMotif <- E$InFFL | E$InFBL | E$InComposite
  E$InShared <- (E$InFFL & E$InFBL) |
    (E$InFFL & E$InComposite) | (E$InFBL & E$InComposite)

  E$MotifClass <- ifelse(
    E$InShared, "Shared",
    ifelse(E$InFFL, "FFL",
      ifelse(E$InFBL, "FBL",
        ifelse(E$InComposite, "Composite", "Context")))
  )

  SelectedGroups <- switch(
    motif_selection,
    all = c("FFL", "FBL", "Composite", "Shared"),
    ffl = c("FFL", "Shared"),
    fbl = c("FBL", "Shared"),
    composite = c("Composite", "Shared"),
    shared = "Shared",
    none = character()
  )
  E$SelectedMotif <- E$MotifClass %in% SelectedGroups
  if (motif_selection == "none") E$SelectedMotif <- FALSE

  MotifColours <- c(
    FFL = ffl_colour, FBL = fbl_colour,
    Composite = edge_context_colour, Shared = ffl_colour,
    Context = edge_context_colour
  )
  if (isTRUE(highlight_motifs) && any(E$SelectedMotif)) {
    E$EdgeColour <- unname(MotifColours[E$MotifClass])
    E$EdgeWidth <- ifelse(E$SelectedMotif, motif_edge_width, edge_width)
    E$EdgeOpacity <- ifelse(E$SelectedMotif, 0.96, 0.20)
  } else {
    E$EdgeColour <- edge_context_colour
    E$EdgeWidth <- edge_width
    E$EdgeOpacity <- 0.78
  }

  # Map shared semantics to vis.js. Unknown effect is NOT an arrow.
  E$Arrows <- ifelse(E$EdgeEndpoint == "arrow", "to",
    ifelse(E$EdgeEndpoint == "bar", "to;bar", ""))
  E$Dashes <- E$EdgeLineType == "dotted"
  E$Label <- if (isTRUE(show_edge_labels)) {
    ifelse(E$RegulatoryEffect == "positive", "+",
      ifelse(E$RegulatoryEffect == "negative", "\u2212", ""))
  } else ""

  EscapeHTML <- function(x) {
    x <- as.character(x)
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x <- gsub('"', "&quot;", x, fixed = TRUE)
    x <- gsub("'", "&#39;", x, fixed = TRUE)
    x[is.na(x)] <- ""
    x
  }
  Interaction <- if ("InteractionTypeRaw" %in% names(E))
    E$InteractionTypeRaw else if ("InteractionType" %in% names(E))
      E$InteractionType else rep(NA_character_, nrow(E))

  E$Title <- paste0(
    "<b>", EscapeHTML(E$Source), " \u2192 ", EscapeHTML(E$Target), "</b>",
    "<br>Interaction: ", EscapeHTML(Interaction),
    "<br>Regulatory effect: ", EscapeHTML(E$RegulatoryEffect),
    "<br>Endpoint: ", ifelse(E$EdgeEndpoint == "arrow", "Arrow",
      ifelse(E$EdgeEndpoint == "bar", "T-bar", "None")),
    "<br>Line: ", ifelse(E$Dashes, "Dotted", "Solid"),
    ifelse(is.na(E$Confidence), "",
      paste0("<br>Confidence: ", signif(E$Confidence, 3))),
    ifelse(is.na(E$Condition) | !nzchar(E$Condition), "",
      paste0("<br>Condition: ", EscapeHTML(E$Condition))),
    ifelse(E$InMotif, paste0("<br>Motif: ", E$MotifClass), "")
  )

  # Consolidate repeated evidence records that would render identically.
  # Distinct interactions/effects/endpoints/motif memberships remain separate.
  if (nrow(E)) {
    AggregateFields <- c(
      "Source", "Target", "InteractionTypeRaw", "InteractionType",
      "RegulatoryEffect", "EdgeEndpoint", "EdgeLineType",
      "MotifClass", "EdgeColour"
    )
    AggregateKey <- do.call(paste, c(lapply(E[AggregateFields], function(z) {
      z <- as.character(z)
      z[is.na(z)] <- "<NA>"
      z
    }), sep = "\r"))
    GroupIndex <- split(seq_len(nrow(E)), factor(
      AggregateKey, levels = unique(AggregateKey)
    ))
    CollapseText <- function(x) {
      x <- unique(as.character(x))
      x <- x[!is.na(x) & nzchar(x)]
      if (length(x)) paste(x, collapse = "; ") else ""
    }
    E <- do.call(rbind, lapply(GroupIndex, function(ii) {
      z <- E[ii[1], , drop = FALSE]
      z$EvidenceCount <- length(ii)
      z$EvidenceInteractions <- CollapseText(Interaction[ii])
      z$EvidenceConditions <- CollapseText(E$Condition[ii])
      cv <- E$Confidence[ii]
      cv <- cv[is.finite(cv)]
      z$EvidenceConfidence <- if (!length(cv)) "" else
        if (length(unique(cv)) == 1) as.character(signif(cv[1], 4)) else
          paste0(signif(min(cv), 4), "\\u2013", signif(max(cv), 4))
      z$Title <- paste0(
        z$Title, "<br><b>Evidence records:</b> ", length(ii),
        if (nzchar(z$EvidenceInteractions))
          paste0("<br><b>Annotations:</b> ", EscapeHTML(z$EvidenceInteractions)) else "",
        if (nzchar(z$EvidenceConditions))
          paste0("<br><b>Conditions:</b> ", EscapeHTML(z$EvidenceConditions)) else "",
        if (nzchar(z$EvidenceConfidence))
          paste0("<br><b>Confidence:</b> ", EscapeHTML(z$EvidenceConfidence)) else ""
      )
      z
    }))
    rownames(E) <- NULL
  } else {
    E$EvidenceCount <- integer()
  }

  EdgeTable <- data.frame(
    id = paste0("edge_", seq_len(nrow(E))),
    from = E$Source, to = E$Target,
    dashes = E$Dashes,
    width = E$EdgeWidth,
    label = E$Label, title = E$Title,
    stringsAsFactors = FALSE
  )
  EdgeTable$color <- I(lapply(seq_len(nrow(E)), function(i) {
    list(color = E$EdgeColour[i], highlight = E$EdgeColour[i],
         hover = E$EdgeColour[i], opacity = E$EdgeOpacity[i],
         inherit = FALSE)
  }))
  # vis.js endpoint-specific mapping: arrow, T-bar, or no endpoint.
  EdgeTable$arrows <- I(lapply(E$EdgeEndpoint, function(ep) {
    if (identical(ep, "arrow")) {
      list(to = list(enabled = TRUE, type = "arrow"))
    } else if (identical(ep, "bar")) {
      list(to = list(enabled = TRUE, type = "bar"))
    } else {
      list(to = list(enabled = FALSE))
    }
  }))
  EdgeTable$evidenceCount <- E$EvidenceCount
  EdgeTable$hidden <- FALSE
  EdgeTable$motifClass <- E$MotifClass
  EdgeTable$inFFL <- E$InFFL
  EdgeTable$inFBL <- E$InFBL
  EdgeTable$inComposite <- E$InComposite
  EdgeTable$regulatoryEffect <- E$RegulatoryEffect
  EdgeTable$edgeEndpoint <- E$EdgeEndpoint
  EdgeTable$edgeLineType <- E$EdgeLineType

  # Separate remaining parallel edges with individual curved lanes.
  PairKey <- paste(EdgeTable$from, EdgeTable$to, sep = "\r")
  PairGroups <- split(seq_len(nrow(EdgeTable)), factor(
    PairKey, levels = unique(PairKey)
  ))
  EdgeTable$smooth.enabled <- TRUE
  EdgeTable$smooth.type <- "curvedCW"
  EdgeTable$smooth.roundness <- 0.18
  for (ii in PairGroups) {
    if (length(ii) > 1) {
      for (j in seq_along(ii)) {
        EdgeTable$smooth.type[ii[j]] <- if (j %% 2) "curvedCW" else "curvedCCW"
        EdgeTable$smooth.roundness[ii[j]] <-
          min(0.48, 0.14 + 0.10 * ceiling(j / 2))
      }
    }
  }

  NodeNames <- unique(c(E$Source, E$Target, attr(network, "node_labels")))
  NodeNames <- as.character(NodeNames)
  NodeNames <- NodeNames[!is.na(NodeNames) & nzchar(NodeNames)]
  AllMotifNodes <- unique(unlist(MotifNodes, use.names = FALSE))

  NodeData <- attr(network, "node_data")
  NodeIdColumn <- attr(network, "node_id")
  # Display biological labels when node metadata supplies them; retain IDs as
  # the underlying visNetwork IDs so edge connectivity remains unchanged.
  NodeLabels <- NodeNames
  if (is.data.frame(NodeData) && !is.null(NodeIdColumn) &&
      NodeIdColumn %in% names(NodeData)) {
    LabelCandidates <- c("NodeLabel", "Label", "DisplayName", "NodeName",
                         "GeneName", "GeneID", "GeneId", "Gene", "Node",
                         "NodeName", "Symbol", "Locus", "Name", "Description")
    if (!is.null(label_column)) {
      if (!label_column %in% names(NodeData))
        stop("label_column was not found in node metadata: ", label_column,
             call. = FALSE)
      LabelCandidates <- c(label_column, LabelCandidates)
    }
    LabelCandidates <- setdiff(LabelCandidates, NodeIdColumn)
    LabelColumn <- unique(LabelCandidates[LabelCandidates %in% names(NodeData)])
    if (length(LabelColumn)) {
      CandidateLabels <- as.character(NodeData[[LabelColumn[1]]][
        match(NodeNames, as.character(NodeData[[NodeIdColumn]]))])
      UseLabel <- !is.na(CandidateLabels) & nzchar(trimws(CandidateLabels))
      NodeLabels[UseLabel] <- CandidateLabels[UseLabel]
    }
  }
  NodeLabels[is.na(NodeLabels) | !nzchar(trimws(NodeLabels))] <-
    NodeNames[is.na(NodeLabels) | !nzchar(trimws(NodeLabels))]
  NodeLabels <- as.character(NodeLabels)
  NodeType <- rep("Other", length(NodeNames))
  if (is.data.frame(NodeData) && !is.null(NodeIdColumn) &&
      NodeIdColumn %in% names(NodeData)) {
    TypeColumn <- intersect(c("NodeType", "Type", "Biotype", "Class"),
                            names(NodeData))
    if (length(TypeColumn)) {
      NodeType <- as.character(
        NodeData[[TypeColumn[1]]][match(NodeNames, NodeData[[NodeIdColumn]])]
      )
      NodeType[is.na(NodeType) | !nzchar(NodeType)] <- "Other"
    }
  }
  # Node-type-specific glyphs are intentionally disabled for this release.
  NodeShape <- rep("dot", length(NodeNames))
  NodeTable <- data.frame(
    id = NodeNames, label = NodeLabels, labelOriginal = NodeLabels,
    group = ifelse(NodeNames %in% AllMotifNodes,
                   "Motif participant", "Other node"),
    nodeType = NodeType,
    title = paste0("<b>", EscapeHTML(NodeNames), "</b>",
                   "<br>Node type: ", EscapeHTML(NodeType),
                   ifelse(NodeNames %in% AllMotifNodes,
                          "<br>Motif participant", "")),
    shape = NodeShape,
    size = ifelse(NodeNames %in% AllMotifNodes,
                  node_size * 1.12, node_size),
    borderWidth = node_border_width,
    stringsAsFactors = FALSE
  )
  NodeTable$color.background <- ifelse(
    NodeTable$group == "Motif participant", motif_node_fill, node_fill)
  NodeTable$color.border <- ifelse(
    NodeTable$group == "Motif participant",
    motif_node_border_colour, node_border_colour)

  if (!exists("calculateReguNetworkProperties", mode = "function"))
    stop("Source network-properties.R before plotReguNetworkInteractive().",
         call. = FALSE)
  NetworkProperties <- calculateReguNetworkProperties(
    network, weight = stats_weight, missing_weight = missing_weight
  )
  NodeMetrics <- NetworkProperties$Nodes
  NodeTable <- merge(NodeTable, NodeMetrics, by.x = "id", by.y = "Node",
                     all.x = TRUE, sort = FALSE)
  NodeTable <- NodeTable[match(NodeNames, NodeTable$id), , drop = FALSE]
  # Weight is a convenient node-sizing alias: use a supplied node Weight
  # attribute when available; otherwise use weighted degree from edge weights.
  NodeTable$Weight <- NodeTable$WeightedDegree
  if (is.data.frame(NodeData) && !is.null(NodeIdColumn) &&
      NodeIdColumn %in% names(NodeData) && "Weight" %in% names(NodeData)) {
    NodeTable$Weight <- suppressWarnings(as.numeric(
      NodeData$Weight[match(NodeTable$id, as.character(NodeData[[NodeIdColumn]]))]
    ))
    NodeTable$Weight[!is.finite(NodeTable$Weight)] <- NodeTable$WeightedDegree[
      !is.finite(NodeTable$Weight)]
  }
  # Include per-node topology and weight metrics in the native hover tooltip.
  MetricCols <- c("Degree", "InDegree", "OutDegree", "Weight",
                  "WeightedDegree", "InWeightedDegree", "OutWeightedDegree")
  MetricText <- vapply(seq_len(nrow(NodeTable)), function(i) {
    vals <- vapply(MetricCols, function(k) {
      v <- NodeTable[[k]][i]
      if (!length(v) || !is.finite(v)) "NA" else
        if (grepl("Weighted", k)) format(round(v, 3), trim = TRUE) else
          as.character(as.integer(v))
    }, character(1))
    paste0("<br>", c("Degree", "In-degree", "Out-degree", "Node weight",
                     "Weighted degree", "In-weighted degree",
                     "Out-weighted degree"), ": ", vals, collapse = "")
  }, character(1))
  NodeTable$title <- paste0(NodeTable$title, MetricText)
  NodeTable$label <- NodeTable$labelOriginal
  if (size_by != "none") {
    V <- NodeTable[[size_by]]
    V[!is.finite(V)] <- 0
    if (length(unique(V)) > 1) {
      Scaled <- 12 + 30 * (V - min(V)) / (max(V) - min(V))
    } else Scaled <- rep(node_size, length(V))
    NodeTable$size <- Scaled
  }
  if (isTRUE(label_bold)) NodeTable$label <- paste0("<b>", NodeTable$labelOriginal, "</b>")
  NodeTable$font <- I(lapply(seq_len(nrow(NodeTable)), function(i) {
    list(size = label_size, face = "Arial", color = label_colour,
         multi = "html", strokeWidth = 0)
  }))

  W <- visNetwork::visNetwork(
    nodes = NodeTable, edges = EdgeTable,
    width = width, height = height, main = title
  )
  W <- visNetwork::visEdges(
    W,
    font = list(size = 12, face = "Arial", align = "middle",
                background = "rgba(255,255,255,0.92)",
                strokeWidth = 3, strokeColor = "#FFFFFF"),
    selectionWidth = 2, hoverWidth = 1.5
  )
  W <- visNetwork::visOptions(
    W,
    highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
    selectedBy = list(variable = "group", multiple = TRUE)
  )
  W <- visNetwork::visInteraction(
    W, navigationButtons = TRUE, keyboard = TRUE,
    hover = TRUE, multiselect = TRUE,
    dragNodes = TRUE, dragView = TRUE, zoomView = TRUE,
    selectable = TRUE, selectConnectedEdges = TRUE, tooltipDelay = 120
  )
  W <- visNetwork::visPhysics(
    W, enabled = isTRUE(physics) && layout != "hierarchical",
    solver = "forceAtlas2Based",
    forceAtlas2Based = list(
      gravitationalConstant = -55, centralGravity = 0.012,
      springLength = 155, springConstant = 0.075,
      damping = 0.48, avoidOverlap = 0.9
    ),
    stabilization = list(enabled = TRUE, iterations = 1200)
  )
  if (layout == "hierarchical") {
    W <- visNetwork::visHierarchicalLayout(
      W, direction = "UD", sortMethod = "directed",
      levelSeparation = 190, nodeSpacing = 190,
      treeSpacing = 220, blockShifting = TRUE,
      edgeMinimization = TRUE, parentCentralization = TRUE
    )
  } else if (layout == "circle") {
    W <- visNetwork::visLayout(W, randomSeed = seed, improvedLayout = FALSE)
  } else {
    W <- visNetwork::visLayout(W, randomSeed = seed, improvedLayout = TRUE)
  }

  # Built-in visExport is intentionally not used: its screenshot dimensions
  # follow the widget viewport and can crop legends/content. The custom export
  # panel copies the visible network canvas into a fitted output canvas.
  PanelId <- paste0("reguloop-panel-", as.integer(Sys.time()), "-", sample.int(99999, 1))
  Panel <- htmltools::tags$div(
    id = PanelId, class = "reguloop-control-panel",
    style = paste(
      "display:flex;flex-wrap:wrap;gap:9px;align-items:stretch;",
      "padding:10px;margin:0 0 10px 0;",
      "border:1px solid #D9E0E7;border-radius:10px;",
      "background:#F7F9FB;color:#263238;font:13px Arial,sans-serif;"
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-motif"),
                            "Motif view"),
      htmltools::tags$select(
        id = paste0(PanelId, "-motif"), class = "rl-control",
        style = "display:block;min-width:145px;padding:6px;",
        lapply(c("All motifs", "FFL", "FBL", "Composite", "Shared", "Context only"),
          function(x) htmltools::tags$option(x, value = x))
      )
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-labels"), "Node labels"),
      htmltools::tags$select(
        id = paste0(PanelId, "-labels"), style = "display:block;padding:6px;",
        htmltools::tags$option("Show", value = "show"),
        htmltools::tags$option("Hide", value = "hide")
      )
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-sizeby"), "Size by"),
      htmltools::tags$select(
        id = paste0(PanelId, "-sizeby"), style = "display:block;padding:6px;",
        lapply(c("None", "Degree", "WeightedDegree", "Weight", "InDegree",
                 "OutDegree", "InWeightedDegree", "OutWeightedDegree"),
               function(x) htmltools::tags$option(x, value = x))
      )
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-node"), "Node size"),
      htmltools::tags$input(id = paste0(PanelId, "-node"), type = "range",
        min = 8, max = 48, value = node_size, step = 1)
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-edge"), "Edge thickness"),
      htmltools::tags$input(id = paste0(PanelId, "-edge"), type = "range",
        min = 0.5, max = 8, value = edge_width, step = 0.1)
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-font"), "Label size"),
      htmltools::tags$input(id = paste0(PanelId, "-font"), type = "range",
        min = 8, max = 32, value = label_size, step = 1)
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-labelcolour"), "Label colour"),
      htmltools::tags$input(id = paste0(PanelId, "-labelcolour"), type = "color",
        value = label_colour, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-bold"), "Bold labels"),
      htmltools::tags$input(id = paste0(PanelId, "-bold"), type = "checkbox",
        checked = isTRUE(label_bold))
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-nodefill"), "Node fill"),
      htmltools::tags$input(id = paste0(PanelId, "-nodefill"), type = "color",
        value = node_fill, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-nodeborder"), "Node border"),
      htmltools::tags$input(id = paste0(PanelId, "-nodeborder"), type = "color",
        value = node_border_colour, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-motiffill"), "Motif fill"),
      htmltools::tags$input(id = paste0(PanelId, "-motiffill"), type = "color",
        value = motif_node_fill, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-motifborder"), "Motif border"),
      htmltools::tags$input(id = paste0(PanelId, "-motifborder"), type = "color",
        value = motif_node_border_colour, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-fflcolour"), "FFL colour"),
      htmltools::tags$input(id = paste0(PanelId, "-fflcolour"), type = "color",
        value = ffl_colour, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-fblcolour"), "FBL colour"),
      htmltools::tags$input(id = paste0(PanelId, "-fblcolour"), type = "color",
        value = fbl_colour, style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectednode"), "Selected nodes (Ctrl/Shift for multiple)"),
      htmltools::tags$select(id = paste0(PanelId, "-selectednode"), multiple = TRUE, size = 4,
        style = "display:block;min-width:130px;padding:6px;",
        htmltools::tags$option("Select node", value = ""),
        lapply(NodeNames, function(x) htmltools::tags$option(x, value = x))
      )
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectedfill"), "Selected fill"),
      htmltools::tags$input(id = paste0(PanelId, "-selectedfill"), type = "color",
        value = "#FFD166", style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectedborder"), "Selected border"),
      htmltools::tags$input(id = paste0(PanelId, "-selectedborder"), type = "color",
        value = "#7A4E00", style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectedshape"), "Selected node shape"),
      htmltools::tags$select(id = paste0(PanelId, "-selectedshape"), style = "display:block;padding:6px;",
        lapply(c("dot", "ellipse", "circle", "box", "diamond", "star", "triangle", "triangleDown", "hexagon", "square"),
               function(x) htmltools::tags$option(x, value = x)))
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectededge"), "Selected edges (Ctrl/Shift for multiple)"),
      htmltools::tags$select(id = paste0(PanelId, "-selectededge"), multiple = TRUE, size = 4,
        style = "display:block;min-width:150px;padding:6px;",
        htmltools::tags$option("Select edge", value = ""),
        lapply(seq_len(nrow(EdgeTable)), function(i)
          htmltools::tags$option(paste0(EdgeTable$from[i], " \\u2192 ", EdgeTable$to[i],
            " [", i, "]"), value = EdgeTable$id[i]))
      )
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectededgecolour"), "Selected edge colour"),
      htmltools::tags$input(id = paste0(PanelId, "-selectededgecolour"), type = "color",
        value = "#CC79A7", style = "display:block;width:42px;height:30px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-selectededgewidth"), "Selected edge thickness"),
      htmltools::tags$input(id = paste0(PanelId, "-selectededgewidth"), type = "range",
        min = 0.5, max = 10, value = 3, step = 0.1)
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-shape"), "Node shape"),
      htmltools::tags$select(id = paste0(PanelId, "-shape"), style = "display:block;padding:6px;",
        lapply(c("dot", "ellipse", "circle", "box", "diamond", "star", "triangle", "triangleDown", "hexagon", "square"),
               function(x) htmltools::tags$option(x, value = x)))
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-resetall"), "Visualization"),
      htmltools::tags$button(id = paste0(PanelId, "-resetall"), type = "button",
        "Reset all", style = "display:block;padding:7px;cursor:pointer;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-stats"), "Network stats"),
      htmltools::tags$input(id = paste0(PanelId, "-stats"), type = "checkbox",
        checked = isTRUE(show_network_stats))
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-borderwidth"), "Border width"),
      htmltools::tags$input(id = paste0(PanelId, "-borderwidth"), type = "range",
        min = 0.5, max = 6, value = node_border_width, step = 0.1)
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-format"), "Export format"),
      htmltools::tags$select(
        id = paste0(PanelId, "-format"), style = "display:block;padding:6px;",
        htmltools::tags$option("PNG", value = "png"),
        htmltools::tags$option("JPEG", value = "jpeg")
      )
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-width"), "Width (in)"),
      htmltools::tags$input(id = paste0(PanelId, "-width"), type = "number",
        value = 8, min = 2, max = 30, step = 0.5,
        style = "display:block;width:90px;padding:5px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-height"), "Height (in)"),
      htmltools::tags$input(id = paste0(PanelId, "-height"), type = "number",
        value = 6, min = 2, max = 30, step = 0.5,
        style = "display:block;width:90px;padding:5px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-dpi"), "Resolution (DPI)"),
      htmltools::tags$input(id = paste0(PanelId, "-dpi"), type = "number",
        value = 300, min = 72, max = 1200, step = 50,
        style = "display:block;width:82px;padding:5px;")
    ),
    htmltools::tags$div(
      htmltools::tags$label(`for` = paste0(PanelId, "-bg"), "Background"),
      htmltools::tags$input(id = paste0(PanelId, "-bg"), type = "color",
        value = "#FFFFFF", style = "display:block;width:48px;height:32px;")
    ),
    htmltools::tags$button(
      id = paste0(PanelId, "-export"), type = "button",
      "Export current view",
      style = paste("padding:8px 13px;border:0;border-radius:6px;",
                    "background:#245B78;color:white;font-weight:600;cursor:pointer;")
    ),
    htmltools::tags$span(
      id = paste0(PanelId, "-status"),
      style = "color:#52616B;font-size:12px;",
      "Select nodes/edges with Ctrl/Shift-click; custom colours persist after deselection."
    )
  )

  if (isTRUE(show_controls)) W <- htmlwidgets::prependContent(W, Panel)

  if (isTRUE(show_legend)) {
    Legend <- htmltools::tags$div(
      class = "reguloop-legend",
      style = paste(
        "display:flex;flex-wrap:wrap;gap:14px;align-items:center;",
        "padding:8px 12px;margin:8px 0;",
        "border-top:1px solid #E2E7EC;color:#3D4852;",
        "font:12px Arial,sans-serif;"
      ),
      lapply(list(
        c(ffl_colour, "FFL", "ffl"),
        c(fbl_colour, "FBL", "fbl"),
        c(edge_context_colour, "Composite / context", "context")
      ), function(z) htmltools::tags$span(
        `data-reguloop-legend` = z[3],
        style = "display:inline-flex;align-items:center;gap:5px;",
        htmltools::tags$span(`data-reguloop-swatch` = z[3],
          style = paste0("display:inline-block;width:20px;height:4px;background:", z[1], ";")),
        htmltools::tags$span(`data-reguloop-label` = z[3], z[2])
      )),
      htmltools::tags$span(`data-reguloop-legend` = "nodes",
        style = "display:inline-flex;align-items:center;gap:5px;",
        htmltools::tags$span(`data-reguloop-swatch` = "nodes",
          style = paste0("display:inline-block;width:11px;height:11px;border-radius:50%;background:", node_fill, ";border:2px solid ", node_border_colour, ";")),
        htmltools::tags$span("Nodes")),
      htmltools::tags$span(`data-reguloop-legend` = "selected-nodes",
        style = "display:inline-flex;align-items:center;gap:5px;",
        htmltools::tags$span(`data-reguloop-swatch` = "selected-nodes",
          style = "display:inline-block;width:11px;height:11px;border-radius:50%;background:#FFD166;border:2px solid #7A4E00;"),
        htmltools::tags$span("Selected nodes")),
      htmltools::tags$span("\\u2192 activation"),
      htmltools::tags$span("\\u22a3 inhibition"),
      htmltools::tags$span("\\u00b7\\u00b7\\u00b7 unspecified")
    )
    W <- htmlwidgets::appendContent(W, Legend)
  }

  StatsText <- paste0(
    "Nodes: ", NetworkProperties$Summary$Value[NetworkProperties$Summary$Metric == "Nodes"],
    "\nEdges: ", NetworkProperties$Summary$Value[NetworkProperties$Summary$Metric == "Edges"],
    "\nAverage degree: ", round(NetworkProperties$Summary$Value[NetworkProperties$Summary$Metric == "Average degree"], 3),
    "\nAverage weighted degree: ", round(NetworkProperties$Summary$Value[NetworkProperties$Summary$Metric == "Average weighted degree"], 3)
  )

  # Client-side controls. Export uses the network canvas only and fits it
  # inside the requested aspect ratio, avoiding the prior cropped viewport.
  RenderJS <- '
function(el, x) {
  var panel = el.parentElement.querySelector("#%s");
  var graph = document.getElementById("graph" + el.id);
  if (!panel || !graph) return;
  var network = graph.chart, nodes = graph.nodes, edges = graph.edges;
  if (!network || !nodes || !edges) return;
  var ids = {
    motif:"%s-motif", labels:"%s-labels", node:"%s-node", shape:"%s-shape",
    sizeby:"%s-sizeby", edge:"%s-edge", font:"%s-font", labelcolour:"%s-labelcolour",
    bold:"%s-bold", nodefill:"%s-nodefill",
    nodeborder:"%s-nodeborder", motiffill:"%s-motiffill",
    motifborder:"%s-motifborder", borderwidth:"%s-borderwidth",
    fflcolour:"%s-fflcolour", fblcolour:"%s-fblcolour",
    selectednode:"%s-selectednode", selectedfill:"%s-selectedfill",
    selectedborder:"%s-selectedborder", selectedshape:"%s-selectedshape",
    selectededge:"%s-selectededge", selectededgecolour:"%s-selectededgecolour",
    selectededgewidth:"%s-selectededgewidth", resetall:"%s-resetall",
    stats:"%s-stats", format:"%s-format", width:"%s-width", height:"%s-height",
    dpi:"%s-dpi", bg:"%s-bg", export:"%s-export", status:"%s-status"
  };
  function get(k) { return panel.querySelector("#" + ids[k]); }
  function status(msg) { get("status").textContent = msg; }

  // Presentation-only grouping of existing controls.
  // Control IDs and handlers are preserved; no analysis or network logic is changed.
  (function groupControlPanel() {
    var groups = [
      {
        title: "View & layout", span: 4,
        ids: ["motif", "labels", "sizeby", "stats", "motiffill",
              "motifborder", "fflcolour", "fblcolour", "bg", "resetall", "status"]
      },
      {
        title: "Node appearance", span: 3,
        ids: ["node", "font", "labelcolour", "bold", "nodefill",
              "nodeborder", "shape", "borderwidth"]
      },
      {
        title: "Custom styling", span: 5,
        subsections: [
          {title: "Node styling",
           ids: ["selectednode", "selectedfill", "selectedborder", "selectedshape"]},
          {title: "Edge styling",
           ids: ["edge", "selectededge", "selectededgecolour", "selectededgewidth"]}
        ]
      },
      {
        title: "Export", span: 12,
        ids: ["format", "width", "height", "dpi", "export"]
      }
    ];

    var originalChildren = Array.from(panel.children);
    var cards = {};
    var controlGroup = {};
    groups.forEach(function(group) {
      (group.ids || []).forEach(function(id) { controlGroup[id] = group.title; });
      (group.subsections || []).forEach(function(sub) {
        sub.ids.forEach(function(id) { controlGroup[id] = group.title; });
      });
    });

    groups.forEach(function(group) {
      var card = document.createElement("section");
      card.className = "reguloop-control-card";
      card.style.cssText =
        "display:flex;flex-wrap:wrap;align-content:flex-start;align-items:flex-start;" +
        "gap:10px 13px;padding:11px 12px 12px;margin:0;" +
        "border:1px solid #D2DAE2;border-radius:9px;background:#EEF2F5;" +
        "box-sizing:border-box;min-width:0;grid-column:span " + group.span + ";";

      var heading = document.createElement("div");
      heading.textContent = group.title;
      heading.style.cssText =
        "flex:0 0 100%;box-sizing:border-box;font:600 12px Arial,sans-serif;" +
        "letter-spacing:.25px;color:#40515E;padding:0 0 7px;" +
        "border-bottom:1px solid #D4DCE3;margin:0 0 1px;";
      card.appendChild(heading);

      if (group.subsections) {
        card.style.display = "grid";
        card.style.gridTemplateColumns = "repeat(2,minmax(0,1fr))";
        card.style.alignItems = "start";
        card.style.gap = "10px";
        heading.style.gridColumn = "1 / -1";

        group.subsections.forEach(function(sub) {
          var subpanel = document.createElement("div");
          subpanel.className = "reguloop-control-subpanel";
          subpanel.style.cssText =
            "display:flex;flex-wrap:wrap;align-content:flex-start;align-items:flex-start;" +
            "gap:9px 11px;min-width:0;padding:8px;" +
            "border:1px solid #DCE2E7;border-radius:7px;background:#F7F9FA;" +
            "box-sizing:border-box;";
          var subheading = document.createElement("div");
          subheading.textContent = sub.title;
          subheading.style.cssText =
            "flex:0 0 100%;font:600 11px Arial,sans-serif;color:#52616B;" +
            "padding-bottom:5px;border-bottom:1px solid #E0E5E9;margin-bottom:1px;";
          subpanel.appendChild(subheading);
          sub._container = subpanel;
          card.appendChild(subpanel);
        });
      }
      cards[group.title] = card;
    });

    originalChildren.forEach(function(child) {
      var control = (child.matches && child.matches("[id]")) ?
        child : child.querySelector("[id]");
      var controlId = control ? control.id.replace(panel.id + "-", "") : "";
      var groupName = controlGroup[controlId];
      if (!groupName) return;

      var group = groups.find(function(g) { return g.title === groupName; });
      if (group.subsections) {
        var subsection = group.subsections.find(function(sub) {
          return sub.ids.indexOf(controlId) >= 0;
        });
        subsection._container.appendChild(child);
      } else {
        cards[groupName].appendChild(child);
      }
    });

    panel.innerHTML = "";
    groups.forEach(function(group) { panel.appendChild(cards[group.title]); });

    // Unequal card widths create a balanced dashboard rather than five equal boxes.
    // Export occupies the final full-width row.
    panel.style.cssText =
      "display:grid;grid-template-columns:repeat(12,minmax(0,1fr));" +
      "gap:9px;align-items:start;padding:10px;margin:0 0 10px 0;" +
      "background:#F7F8FA;border:1px solid #D9E0E7;border-radius:10px;" +
      "box-sizing:border-box;color:#263238;font:13px Arial,sans-serif;";

    panel.querySelectorAll("label").forEach(function(label) {
      label.style.cssText +=
        "display:block;font:600 11px Arial,sans-serif;color:#52616B;" +
        "margin:0 0 4px;line-height:1.25;";
    });
    panel.querySelectorAll("input,select,button").forEach(function(control) {
      control.style.boxSizing = "border-box";
      if (control.type !== "checkbox" && control.type !== "range" &&
          control.type !== "color") {
        control.style.borderRadius = "5px";
        control.style.border = "1px solid #BBC5CE";
        control.style.backgroundColor = "#FFFFFF";
      }
    });
    panel.querySelectorAll("button").forEach(function(button) {
      button.style.borderRadius = "6px";
      button.style.fontWeight = "600";
    });

    var responsiveStyle = document.createElement("style");
    responsiveStyle.textContent =
      "#" + panel.id + " .reguloop-control-card{align-self:start;}" +
      "@media(max-width:1100px){" +
      "#" + panel.id + " .reguloop-control-card{grid-column:span 6!important;}" +
      "#" + panel.id + " .reguloop-control-card:last-child{grid-column:1/-1!important;}" +
      "}" +
      "@media(max-width:700px){" +
      "#" + panel.id + " .reguloop-control-card{grid-column:1/-1!important;}" +
      "#" + panel.id + " .reguloop-control-subpanel{grid-column:1/-1;}" +
      "}";
    panel.appendChild(responsiveStyle);

    var exportButton = get("export");
    if (exportButton) exportButton.style.cssText =
      "padding:8px 13px;border:1px solid #1F5875;border-radius:6px;" +
      "background:#245B78;color:white;font-weight:600;cursor:pointer;";
    var resetButton = get("resetall");
    if (resetButton) resetButton.style.cssText =
      "display:block;padding:7px 12px;border:1px solid #B8C4CE;" +
      "border-radius:6px;background:#FFFFFF;color:#344550;font-weight:600;cursor:pointer;";
  })();

  // Replace the Show/Hide dropdown with a compact segmented button control.
  (function makeLabelToggle() {
    var select = get("labels");
    if (!select || select.dataset.buttonized) return;
    select.dataset.buttonized = "true";
    select.style.display = "none";
    var wrap = document.createElement("div");
    wrap.style.cssText = "display:flex;gap:3px;padding:3px;background:#E1E7EC;" +
      "border-radius:7px;width:max-content;";
    ["show","hide"].forEach(function(value) {
      var button = document.createElement("button");
      button.type = "button";
      button.textContent = value === "show" ? "Show" : "Hide";
      button.dataset.value = value;
      button.style.cssText = "padding:5px 11px;border:1px solid transparent;border-radius:5px;" +
        "font:600 11px Arial,sans-serif;cursor:pointer;";
      button.addEventListener("click", function() {
        select.value = value;
        select.dispatchEvent(new Event("change", {bubbles:true}));
        refresh();
      });
      wrap.appendChild(button);
    });
    function refresh() {
      Array.from(wrap.children).forEach(function(button) {
        var active = button.dataset.value === select.value;
        button.style.background = active ? "#FFFFFF" : "transparent";
        button.style.borderColor = active ? "#B8C4CE" : "transparent";
        button.style.color = active ? "#245B78" : "#52616B";
        button.style.boxShadow = active ? "0 1px 2px rgba(0,0,0,.08)" : "none";
      });
    }
    select.parentNode.appendChild(wrap);
    select.addEventListener("change", refresh);
    refresh();
  })();

  var originalNodes = nodes.get(), originalEdges = edges.get();
  // Persistent custom styles are stored independently of current selection.
  // Deselecting a node/edge therefore never removes its manual styling.
  var nodeOverrides = Object.create(null), edgeOverrides = Object.create(null);
  var selectedNodeIds = [], selectedEdgeIds = [];
  function uniqueValid(ids, valid) {
    return Array.from(new Set((ids || []).filter(function(id){return valid.indexOf(id) >= 0;})));
  }
  var validNodeIds = originalNodes.map(function(n){return n.id;});
  var validEdgeIds = originalEdges.map(function(e){return e.id;});
  function readPanelNodeSelection() {
    return Array.from(get("selectednode").selectedOptions).map(function(o){return o.value;}).filter(Boolean);
  }
  function readPanelEdgeSelection() {
    return Array.from(get("selectededge").selectedOptions).map(function(o){return o.value;}).filter(Boolean);
  }
  function syncPanelSelection(selectId, ids) {
    var select = get(selectId);
    Array.from(select.options).forEach(function(o){o.selected = ids.indexOf(o.value) >= 0;});
  }
  function updateLegend() {
    var legend = el.parentElement.querySelector(".reguloop-legend");
    if (!legend) return;
    function findSwatch(key) {
      return Array.from(legend.querySelectorAll("[data-reguloop-swatch]")).find(
        function(item) { return item.getAttribute("data-reguloop-swatch") === key; }
      );
    }
    [["ffl","fflcolour","FFL"],["fbl","fblcolour","FBL"]].forEach(function(z){
      var sw = findSwatch(z[0]);
      if (sw) sw.style.background = get(z[1]).value;
    });
    var cx = findSwatch("context");
    if (cx) cx.style.background = "#AEB6BF";
    var ns = findSwatch("nodes");
    if (ns) {
      ns.style.background = get("nodefill").value;
      ns.style.borderColor = get("nodeborder").value;
      ns.style.borderRadius = ["dot","circle"].indexOf(get("shape").value) >= 0 ? "50%" : "2px";
    }
    var ss = findSwatch("selected-nodes");
    if (ss) {
      ss.style.background = get("selectedfill").value;
      ss.style.borderColor = get("selectedborder").value;
      ss.style.borderRadius = ["dot","circle"].indexOf(get("selectedshape").value) >= 0 ? "50%" : "2px";
    }
  }
  function updateNodes() {
    var show = get("labels").value === "show";
    var fs = Number(get("font").value), lc = get("labelcolour").value;
    var bold = get("bold").checked, fill = get("nodefill").value;
    var border = get("nodeborder").value;
    var motifFill = get("motiffill").value;
    var motifBorder = get("motifborder").value;
    var bw = Number(get("borderwidth").value);
    var metric = get("sizeby").value;
    var nodeShape = get("shape").value;
    var selected = selectedNodeIds;
    var selectedFill = get("selectedfill").value;
    var selectedBorder = get("selectedborder").value;
    var selectedShape = get("selectedshape").value;
    nodes.update(originalNodes.map(function(n) {
      var motif = n.group === "Motif participant";
      var value = Number(n[metric]);
      var size = Number(get("node").value) * (motif ? 1.12 : 1);
      if (metric !== "None" && Number.isFinite(value))
        size = 12 + 30 * (value - metricMin[metric]) /
          ((metricMax[metric] - metricMin[metric]) || 1);
      var override = nodeOverrides[n.id] || {};
      var chosen = selected.indexOf(n.id) >= 0;
      var nodeLabel = bold ? "<b>" + n.labelOriginal + "</b>" : n.labelOriginal;
      return {
        id:n.id, label:show ? nodeLabel : "", size:size,
        shape:override.shape || (chosen ? selectedShape : nodeShape),
        color:{background:override.fill || (chosen ? selectedFill : (motif ? motifFill : fill)),
               border:override.border || (chosen ? selectedBorder : (motif ? motifBorder : border))},
        borderWidth:override.borderWidth || bw,
        font:{size:fs, color:lc, face:"Arial", multi:"html", bold:{size:fs, color:lc, face:"Arial"}, strokeWidth:0}
      };
    }));
    network.redraw();
  }
  var metricMin = {}, metricMax = {};
  ["Degree","WeightedDegree","Weight","InDegree","OutDegree",
   "InWeightedDegree","OutWeightedDegree"].forEach(function(k) {
    var v = originalNodes.map(function(n){ return Number(n[k])||0; });
    metricMin[k] = Math.min.apply(null,v);
    metricMax[k] = Math.max.apply(null,v);
  });
  function updateEdges() {
    var mode = get("motif").value, ew = Number(get("edge").value);
    var fflColour = get("fflcolour").value, fblColour = get("fblcolour").value;
    edges.update(originalEdges.map(function(e) {
      var visible = true;
      if (mode === "FFL") visible = !!e.inFFL;
      else if (mode === "FBL") visible = !!e.inFBL;
      else if (mode === "Composite") visible = !!e.inComposite;
      else if (mode === "Shared") visible = e.motifClass === "Shared";
      else if (mode === "Context only") visible = e.motifClass === "Context";
      var col = e.inFFL ? fflColour : (e.inFBL ? fblColour : "#AEB6BF");
      var override = edgeOverrides[e.id] || {};
      if (override.color) col = override.color;
      return {id:e.id, hidden:!visible,
        color:{color:col, highlight:col, hover:col,
          opacity:e.motifClass === "Context" ? 0.25 : 0.96, inherit:false},
        width:override.width || (selectedEdgeIds.indexOf(e.id) >= 0 ?
          Number(get("selectededgewidth").value) :
          (e.motifClass === "Context" ? ew : Math.max(ew, ew*1.8)))};
    }));
    network.redraw();
  }
  function applyNodeSelection(ids) {
    selectedNodeIds = uniqueValid(ids, validNodeIds);
    syncPanelSelection("selectednode", selectedNodeIds);
    updateNodes();
  }
  function applyEdgeSelection(ids) {
    selectedEdgeIds = uniqueValid(ids, validEdgeIds);
    syncPanelSelection("selectededge", selectedEdgeIds);
    updateEdges();
  }
  // Panel selection supports native multi-select; graph selection uses vis.js
  // multiselect (Ctrl/Shift-click) and synchronizes back to these controls.
  get("selectednode").addEventListener("change", function(){
    applyNodeSelection(readPanelNodeSelection());
    if (network.selectNodes) network.selectNodes(selectedNodeIds, false);
  });
  get("selectededge").addEventListener("change", function(){
    applyEdgeSelection(readPanelEdgeSelection());
    if (network.selectEdges) network.selectEdges(selectedEdgeIds);
  });
  network.on("selectNode", function(params){
    applyNodeSelection(params.nodes || network.getSelectedNodes());
  });
  network.on("deselectNode", function(){
    applyNodeSelection(network.getSelectedNodes());
  });
  network.on("selectEdge", function(params){
    applyEdgeSelection(params.edges || network.getSelectedEdges());
  });
  network.on("deselectEdge", function(){
    applyEdgeSelection(network.getSelectedEdges());
  });
  function persistSelectedNodeColours() {
    var f = get("selectedfill").value, b = get("selectedborder").value;
    selectedNodeIds.forEach(function(id){
      nodeOverrides[id] = Object.assign({}, nodeOverrides[id] || {}, {fill:f, border:b});
    });
    updateNodes();
    status("Applied custom fill and border to " + selectedNodeIds.length + " selected node(s).");
  }
  function persistSelectedNodeShape() {
    var shape = get("selectedshape").value;
    selectedNodeIds.forEach(function(id){
      nodeOverrides[id] = Object.assign({}, nodeOverrides[id] || {}, {shape:shape});
    });
    updateNodes();
    status("Applied custom shape to " + selectedNodeIds.length + " selected node(s).");
  }
  function persistSelectedEdgeColour() {
    var c = get("selectededgecolour").value;
    var w = Number(get("selectededgewidth").value);
    selectedEdgeIds.forEach(function(id){
      edgeOverrides[id] = Object.assign({}, edgeOverrides[id] || {}, {color:c, width:w});
    });
    updateEdges();
    status("Applied custom colour to " + selectedEdgeIds.length + " selected edge(s).");
  }
  ["selectedfill","selectedborder"].forEach(function(k){
    get(k).addEventListener("input", persistSelectedNodeColours);
    get(k).addEventListener("change", persistSelectedNodeColours);
  });
  ["selectededgecolour","selectededgewidth"].forEach(function(k){
    get(k).addEventListener("input", persistSelectedEdgeColour);
    get(k).addEventListener("change", persistSelectedEdgeColour);
  });
  ["selectedshape"].forEach(function(k){
    get(k).addEventListener("change", persistSelectedNodeShape);
  });
  // Snapshot all control defaults once; Reset all restores the complete
  // visualization state, including custom styles, selections and controls.
  var initialControlValues = {};
  Object.keys(ids).forEach(function(k) {
    var elc = get(k);
    if (!elc || k === "status" || k === "export" || k === "resetall") return;
    initialControlValues[k] = elc.type === "checkbox" ? elc.checked : elc.value;
  });
  get("resetall").addEventListener("click", function(){
    nodeOverrides = Object.create(null); edgeOverrides = Object.create(null);
    selectedNodeIds = []; selectedEdgeIds = [];
    if (network.unselectAll) network.unselectAll();
    Object.keys(initialControlValues).forEach(function(k) {
      var elc = get(k); if (!elc) return;
      if (elc.type === "checkbox") elc.checked = initialControlValues[k];
      else if (elc.multiple) Array.from(elc.options).forEach(function(o){o.selected = false;});
      else elc.value = initialControlValues[k];
    });
    updateNodes(); updateEdges(); updateBackground(); updateStatsVisibility();
    syncPanelSelection("selectednode", []); syncPanelSelection("selectededge", []);
    status("All visualization settings and manual styles have been reset.");
  });
  ["motif","edge","fflcolour","fblcolour"].forEach(function(k) {
    get(k).addEventListener("input", function(){updateEdges(); updateLegend();});
    get(k).addEventListener("change", function(){updateEdges(); updateLegend();});
  });
  ["labels","node","shape","sizeby","font","labelcolour","bold","nodefill","nodeborder",
   "motiffill","motifborder","borderwidth"].forEach(function(k) {
    get(k).addEventListener("input", updateNodes);
    get(k).addEventListener("change", updateNodes);
  });
  updateNodes(); updateEdges(); updateLegend();
  ["nodefill","nodeborder","shape","selectedfill","selectedborder","selectedshape"].forEach(function(k){
    get(k).addEventListener("input", updateLegend);
    get(k).addEventListener("change", updateLegend);
  });

  function updateBackground() {
    var bg = get("bg").value;
    graph.style.backgroundColor = bg;
    graph.querySelectorAll("canvas").forEach(function(canvas) {
      canvas.style.backgroundColor = bg;
    });
    network.redraw();
  }
  get("bg").addEventListener("input", updateBackground);
  get("bg").addEventListener("change", updateBackground);
  updateBackground();

  var statsBox = document.createElement("div");
  statsBox.style.cssText = "position:absolute;right:16px;top:16px;z-index:10;" +
    "background:rgba(255,255,255,0.92);border:1px solid #9AA7B2;" +
    "border-radius:7px;padding:8px 11px;font:12px Arial;color:#263238;" +
    "line-height:1.45;pointer-events:none;white-space:pre-line;";
  statsBox.textContent = %s;
  graph.style.position = "relative";
  graph.appendChild(statsBox);
  function updateStatsVisibility() {
    statsBox.style.display = get("stats").checked ? "block" : "none";
  }
  get("stats").addEventListener("change", updateStatsVisibility);
  updateStatsVisibility();

  get("export").addEventListener("click", function() {
    var inchW = Math.max(2, Number(get("width").value)||8);
    var inchH = Math.max(2, Number(get("height").value)||6);
    var dpi = Math.max(72, Math.min(1200, Number(get("dpi").value)||300));
    var pxW = Math.round(inchW*dpi), pxH = Math.round(inchH*dpi);
    var fmt = get("format").value, bg = get("bg").value || "#FFFFFF";
    var positions = network.getPositions();
    var posIds = Object.keys(positions || {});
    if (!posIds.length) { status("Export failed: network positions are unavailable."); return; }

    // Fit every node into the live viewport before capturing. This avoids
    // exporting only the currently visible portion of a zoomed/panned graph.
    network.fit({nodes:posIds, animation:false});
    // Re-render using the current panel settings before taking the snapshot.
    // This ensures label visibility, node styling, edge styling and sizes are
    // reflected in the exported image.
    network.redraw();
    status("Preparing an export using the current visualization settings...");
    window.setTimeout(function() {
      try {
        var source = graph.querySelector("canvas");
        if (!source) throw new Error("Network canvas was not found.");
        var rect = source.getBoundingClientRect();
        var currentPositions = network.getPositions(posIds);
        var minX=Infinity, minY=Infinity, maxX=-Infinity, maxY=-Infinity;
        posIds.forEach(function(id) {
          var d=network.canvasToDOM(currentPositions[id]);
          // canvasToDOM returns coordinates relative to the network canvas;
          // do not subtract the page-level canvas rectangle origin.
          var x=d.x*source.width/rect.width;
          var y=d.y*source.height/rect.height;
          minX=Math.min(minX,x); maxX=Math.max(maxX,x);
          minY=Math.min(minY,y); maxY=Math.max(maxY,y);
        });
        var cropPad=Math.max(90,Math.round(Math.min(source.width,source.height)*0.075));
        var sx=Math.max(0,Math.floor(minX-cropPad));
        var sy=Math.max(0,Math.floor(minY-cropPad));
        var ex=Math.min(source.width,Math.ceil(maxX+cropPad));
        var ey=Math.min(source.height,Math.ceil(maxY+cropPad));
        var sw=Math.max(1,ex-sx), sh=Math.max(1,ey-sy);

        var out=document.createElement("canvas");
        out.width=pxW; out.height=pxH;
        var ctx=out.getContext("2d");
        ctx.fillStyle=bg; ctx.fillRect(0,0,pxW,pxH);

        // Wider information column prevents long legend labels from being
        // clipped. The graph gets the remaining area and is aspect-fitted.
        var pad=Math.round(0.24*dpi), panelW=Math.round(pxW*0.36);
        var networkW=pxW-panelW-3*pad, networkH=pxH-2*pad;
        var ratio=Math.min(networkW/sw,networkH/sh);
        var dw=sw*ratio, dh=sh*ratio;
        ctx.drawImage(source,sx,sy,sw,sh,
          pad+(networkW-dw)/2,pad+(networkH-dh)/2,dw,dh);

        var pt=dpi/72, boxX=pxW-panelW-pad, boxY=pad;
        var boxW=panelW, boxH=pxH-2*pad;
        ctx.fillStyle="rgba(255,255,255,0.98)";
        ctx.fillRect(boxX,boxY,boxW,boxH);
        ctx.strokeStyle="#9AA7B2"; ctx.lineWidth=Math.max(1,pt*0.45);
        ctx.strokeRect(boxX,boxY,boxW,boxH);
        var tx=boxX+20*pt, y=boxY+30*pt, lineH=22*pt;
        var textMax=boxW-40*pt;
        ctx.textAlign="left"; ctx.fillStyle="#263238";

        // Network statistics are conditional: an unchecked panel option
        // removes the statistics block from the exported image entirely.
        // The legend remains available in either state.
        if (get("stats").checked) {
          ctx.font="bold "+(14*pt)+"px Arial";
          ctx.fillText("Network properties",tx,y); y+=30*pt;
          ctx.font=(11*pt)+"px Arial";
          [
            "Nodes: "+originalNodes.length,
            "Edges: "+originalEdges.length,
            "Average degree: "+(Number(__AVG_DEGREE__)||0).toFixed(3),
            "Average weighted degree: "+(Number(__AVG_WEIGHTED_DEGREE__)||0).toFixed(3)
          ].forEach(function(t){ctx.fillText(t,tx,y);y+=lineH;});
          y+=15*pt;
        }
        ctx.font="bold "+(13*pt)+"px Arial";
        ctx.fillText("Colour and edge legend",tx,y); y+=28*pt;
        ctx.font=(11*pt)+"px Arial";
        function wrappedText(text,x0,y0,maxWidth,fontSize) {
          var words=String(text).split(/\\s+/), line="", lines=[];
          words.forEach(function(word) {
            var test=line ? line+" "+word : word;
            if (line && ctx.measureText(test).width>maxWidth) {
              lines.push(line); line=word;
            } else line=test;
          });
          if (line) lines.push(line);
          lines.forEach(function(part,i){ctx.fillText(part,x0,y0+i*fontSize*1.28);});
          return Math.max(1,lines.length)*fontSize*1.28;
        }
        function legendLine(label,colour,style,endpoint) {
          var x1=tx,x2=tx+38*pt,cy=y-5*pt;
          ctx.save(); ctx.strokeStyle=colour;
          ctx.lineWidth=(style==="thick"?3.4:2)*pt;
          ctx.setLineDash(style==="dotted"?[3*pt,3*pt]:[]);
          ctx.beginPath();ctx.moveTo(x1,cy);ctx.lineTo(x2,cy);ctx.stroke();
          ctx.setLineDash([]);
          if(endpoint==="arrow"){
            ctx.fillStyle=colour;ctx.beginPath();ctx.moveTo(x2,cy);
            ctx.lineTo(x2-8*pt,cy-4.5*pt);ctx.lineTo(x2-8*pt,cy+4.5*pt);
            ctx.closePath();ctx.fill();
          } else if(endpoint==="bar"){
            ctx.beginPath();ctx.moveTo(x2-2*pt,cy-6*pt);
            ctx.lineTo(x2-2*pt,cy+6*pt);ctx.stroke();
          }
          ctx.restore();ctx.fillStyle="#263238";
          var used=wrappedText(label,tx+50*pt,y,textMax-50*pt,11*pt);
          y+=Math.max(lineH,used+3*pt);
        }
        function legendNode(label,fill,border) {
          ctx.fillStyle=fill;ctx.strokeStyle=border;ctx.lineWidth=2*pt;
          ctx.beginPath();ctx.arc(tx+18*pt,y-5*pt,6*pt,0,Math.PI*2);
          ctx.fill();ctx.stroke();ctx.fillStyle="#263238";
          ctx.fillText(label,tx+50*pt,y);y+=lineH;
        }
        legendLine("FFL edges",get("fflcolour").value,"thick","arrow");
        legendLine("FBL edges",get("fblcolour").value,"thick","arrow");
        legendLine("Composite / context", "#AEB6BF","solid","none");
        legendLine("Activation", "#52616B","solid","arrow");
        legendLine("Inhibition", "#52616B","solid","bar");
        legendLine("Unspecified interaction", "#52616B","dotted","none");
        legendLine("Non-regulatory interaction", "#52616B","solid","none");
        y+=7*pt;
        legendNode("Nodes",get("nodefill").value,get("nodeborder").value);
        legendNode("Selected nodes",get("selectedfill").value,get("selectedborder").value);

        var mime=fmt==="jpeg"?"image/jpeg":"image/png";
        var a=document.createElement("a");
        a.href=out.toDataURL(mime,0.96);
        a.download="ReguLoopR_network_"+pxW+"x"+pxH+"_"+dpi+"dpi."+
          (fmt==="jpeg"?"jpg":"png");
        document.body.appendChild(a);a.click();a.remove();
        status("Exported fitted network: "+pxW+" \\u00d7 "+pxH+" pixels at "+dpi+" DPI.");
      } catch(err) { status("Export failed: "+err.message); }
    }, 550);
  });

  network.setOptions({interaction:{
    selectable:true, selectConnectedEdges:false, hover:true,
    multiselect:true, keyboard:{enabled:true, bindToWindow:false}
  }});
  network.on("selectEdge", function(p) {
    if (p.edges && p.edges.length) status("Selected " + p.edges.length + " edge(s).");
  });
  network.on("deselectEdge", function() { status("Edge selection cleared."); });
  status("Select nodes/edges with Ctrl/Shift-click; custom colours persist after deselection.");
}'
  # Replace each %s token sequentially instead of relying on sprintf().
  # This avoids fragile positional-argument mismatches as controls are added.
  RenderPlaceholderCount <- lengths(
    gregexpr("%s", RenderJS, fixed = TRUE)
  )
  RenderValues <- c(
    rep(PanelId, max(0L, RenderPlaceholderCount - 1L)),
    as.character(jsonlite::toJSON(StatsText, auto_unbox = TRUE))
  )
  for (RenderValue in RenderValues) {
    RenderJS <- sub("%s", RenderValue, RenderJS, fixed = TRUE)
  }
  RenderJS <- sub("__AVG_DEGREE__", as.character(
    NetworkProperties$Summary$Value[NetworkProperties$Summary$Metric == "Average degree"]),
    RenderJS, fixed = TRUE)
  RenderJS <- sub("__AVG_WEIGHTED_DEGREE__", as.character(
    NetworkProperties$Summary$Value[NetworkProperties$Summary$Metric == "Average weighted degree"]),
    RenderJS, fixed = TRUE)
  if (grepl("%s|__AVG_", RenderJS)) {
    stop("Interactive renderer contains unreplaced template placeholders.")
  }
  W <- htmlwidgets::onRender(W, RenderJS)

  attr(W, "ReguLoopR_edges") <- E
  attr(W, "ReguLoopR_raw_edges") <- RawEdges
  attr(W, "ReguLoopR_nodes") <- NodeTable
  attr(W, "ReguLoopR_motif_edges") <- MotifEdges
  attr(W, "ReguLoopR_network_properties") <- NetworkProperties
  W
}
