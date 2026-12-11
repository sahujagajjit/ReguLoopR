#' Convert an edge table to a ReguLoopR network
#'
#' @param x An edge data.frame, adjacency matrix, igraph object, or path to
#'   CSV, TSV, GraphML, or GML file.
#' @param source,target Column names identifying directed edge endpoints.
#' @param sign Optional legacy sign/effect annotation column.
#' @param confidence Optional confidence column.
#' @param condition Optional condition column.
#' @param interaction_type Optional interaction-type/effect annotation column.
#' @param edge_weight Optional column containing numeric edge weights.
#' @param nodes Optional node table or CSV/TSV path.
#' @param node_id Column identifying nodes in `nodes`.
#' @param sep Field separator for delimited text files.
#' @return A normalized edge table with class `reguloop_network`.
#' @export
readReguNetwork <- function(
    x, source = "Source", target = "Target", sign = "Sign",
    confidence = "Confidence", condition = "Condition",
    interaction_type = "InteractionType", edge_weight = NULL, nodes = NULL,
    node_id = "Node", sep = NULL
) {
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) {
      stop("File does not exist: ", x, call. = FALSE)
    }

    Ext <- tolower(tools::file_ext(x))

    if (Ext %in% c("graphml", "gml")) {
      G <- igraph::read_graph(x, format = Ext)
      x <- igraph::as_data_frame(G, what = "edges")

      if (!all(c("from", "to") %in% names(x))) {
        stop("Could not extract source and target from graph file.",
             call. = FALSE)
      }

      names(x)[match(c("from", "to"), names(x))] <- c("Source", "Target")
      source <- "Source"
      target <- "Target"

      if ("Sign" %in% names(x)) sign <- "Sign"
      if ("Confidence" %in% names(x)) confidence <- "Confidence"
      if ("Condition" %in% names(x)) condition <- "Condition"
      if ("InteractionType" %in% names(x)) {
        interaction_type <- "InteractionType"
      }
    } else if (Ext %in% c("csv", "tsv", "txt")) {
      if (is.null(sep)) sep <- if (Ext == "csv") "," else "\t"

      x <- utils::read.table(
        x, header = TRUE, sep = sep, quote = "\"",
        comment.char = "", stringsAsFactors = FALSE,
        check.names = FALSE
      )
    } else {
      stop(
        "Unsupported file extension. Use CSV, TSV, GraphML, or GML.",
        call. = FALSE
      )
    }
  }

  if (inherits(x, "igraph")) {
    x <- igraph::as_data_frame(x, what = "edges")
    source <- "from"
    target <- "to"
  }

  if (is.matrix(x) && is.numeric(x)) {
    if (is.null(rownames(x)) || is.null(colnames(x))) {
      stop("Adjacency matrices must have row and column names.",
           call. = FALSE)
    }

    IJ <- which(x != 0, arr.ind = TRUE)

    x <- data.frame(
      Source = rownames(x)[IJ[, 1]],
      Target = colnames(x)[IJ[, 2]],
      Sign = ifelse(x[IJ] > 0, "activation", "repression"),
      stringsAsFactors = FALSE
    )

    source <- "Source"
    target <- "Target"
    sign <- "Sign"
  }

  if (!is.data.frame(x)) {
    stop(
      "x must be a data.frame, matrix, igraph, or supported file.",
      call. = FALSE
    )
  }

  if (!all(c(source, target) %in% names(x))) {
    stop("Source and target columns were not found.", call. = FALSE)
  }

  # Preserve every original input column. Canonical fields are added without
  # deleting or replacing the user's original annotation columns.
  Out <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)

  Out$Source <- trimws(as.character(x[[source]]))
  Out$Target <- trimws(as.character(x[[target]]))

  if (source != "Source" && source %in% names(Out)) {
    Out[[source]] <- NULL
  }
  if (target != "Target" && target %in% names(Out)) {
    Out[[target]] <- NULL
  }

  RawSign <- if (sign %in% names(x)) {
    as.character(x[[sign]])
  } else {
    rep(NA_character_, nrow(x))
  }

  # Preserve the user's original sign annotation and store a canonical sign.
  if (sign %in% names(x) && sign != "Sign") {
    Out$SignRaw <- RawSign
  } else if (sign == "Sign" && "Sign" %in% names(x)) {
    Out$SignRaw <- RawSign
  } else {
    Out$SignRaw <- RawSign
  }

  Out$Sign <- if (exists(".normalise_edge_effect", mode = "function")) {
    .normalise_edge_effect(RawSign)
  } else if (exists(".normalise_sign", mode = "function")) {
    .normalise_sign(RawSign)
  } else {
    rep("unknown", length(RawSign))
  }

  if (confidence %in% names(x)) {
    Out$Confidence <- suppressWarnings(as.numeric(x[[confidence]]))

    if (any(
      !is.na(Out$Confidence) &
        (Out$Confidence < 0 | Out$Confidence > 1)
    )) {
      stop("Confidence values must be between 0 and 1.", call. = FALSE)
    }
  } else {
    Out$Confidence <- NA_real_
  }

  if (condition %in% names(x)) {
    Out$Condition <- as.character(x[[condition]])
  }

  if (!is.null(edge_weight)) {
    if (length(edge_weight) != 1L || !edge_weight %in% names(x)) {
      stop("edge_weight column was not found: ", edge_weight, call. = FALSE)
    }
    Out$EdgeWeight <- suppressWarnings(as.numeric(x[[edge_weight]]))
    if (any(!is.na(Out$EdgeWeight) & !is.finite(Out$EdgeWeight))) {
      stop("Edge weights must be finite numeric values.", call. = FALSE)
    }
  } else if ("EdgeWeight" %in% names(x)) {
    Out$EdgeWeight <- suppressWarnings(as.numeric(x$EdgeWeight))
  }

  RawInteraction <- if (interaction_type %in% names(x)) {
    as.character(x[[interaction_type]])
  } else {
    rep(NA_character_, nrow(x))
  }

  # Preserve original interaction annotation in a dedicated field.
  Out$InteractionTypeRaw <- RawInteraction

  if (exists("standardizeEdgeTypes", mode = "function")) {
    SemanticsInput <- data.frame(
      InteractionTypeInput = RawInteraction,
      SignInput = Out$Sign,
      stringsAsFactors = FALSE
    )

    Semantics <- standardizeEdgeTypes(
      SemanticsInput,
      interaction_type = "InteractionTypeInput",
      sign = "SignInput"
    )

    Out$InteractionType <- Semantics$InteractionType

    # Synchronize canonical Sign only when an explicit positive/negative
    # regulatory effect has been resolved. Keep original annotation in SignRaw.
    Out$Sign <- ifelse(
      Semantics$InteractionType == "activation", "activation",
      ifelse(
        Semantics$InteractionType == "inhibition", "repression", "unknown"
      )
    )
  } else {
    # Fallback when scripts are sourced without the semantics module.
    Out$InteractionType <- ifelse(
      Out$Sign == "activation", "activation",
      ifelse(Out$Sign == "repression", "inhibition",
             ifelse(
               is.na(RawInteraction) | !nzchar(trimws(RawInteraction)),
               "unspecified", "other"
             ))
    )
  }

  if (anyNA(Out$Source) || anyNA(Out$Target) ||
      any(!nzchar(Out$Source)) || any(!nzchar(Out$Target))) {
    stop("Source and Target cannot be missing or empty.", call. = FALSE)
  }

  NodeData <- NULL

  if (!is.null(nodes)) {
    if (is.character(nodes) && length(nodes) == 1L) {
      if (!file.exists(nodes)) {
        stop("Node file does not exist: ", nodes, call. = FALSE)
      }

      NodeExt <- tolower(tools::file_ext(nodes))

      if (!NodeExt %in% c("csv", "tsv", "txt")) {
        stop("Node file must be CSV, TSV, or TXT.", call. = FALSE)
      }

      NodeSep <- if (NodeExt == "csv") "," else "\t"

      nodes <- utils::read.table(
        nodes, header = TRUE, sep = NodeSep, quote = "\"",
        comment.char = "", stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }

    if (!is.data.frame(nodes)) {
      stop("nodes must be a data.frame or CSV/TSV path.", call. = FALSE)
    }

    if (!node_id %in% names(nodes)) {
      stop("Node identifier column was not found: ", node_id,
           call. = FALSE)
    }

    NodeData <- nodes
    NodeData[[node_id]] <- as.character(NodeData[[node_id]])

    if (anyNA(NodeData[[node_id]]) ||
        any(!nzchar(NodeData[[node_id]]))) {
      stop("Node identifiers cannot be missing or empty.", call. = FALSE)
    }

    if (anyDuplicated(NodeData[[node_id]])) {
      stop("Node identifiers in the node table must be unique.",
           call. = FALSE)
    }
  }

  # Keep canonical fields first and retain all remaining user metadata.
  First <- c(
    "Source", "Target", "Sign", "SignRaw",
    "InteractionType", "InteractionTypeRaw", "Confidence"
  )

  if ("Condition" %in% names(Out)) {
    First <- c(First, "Condition")
  }

  Out <- Out[, unique(c(First, setdiff(names(Out), First))),
             drop = FALSE]

  class(Out) <- c("reguloop_network", "data.frame")

  attr(Out, "node_labels") <- unique(c(
    Out$Source, Out$Target,
    if (!is.null(NodeData)) NodeData[[node_id]]
  ))
  attr(Out, "node_data") <- NodeData
  attr(Out, "node_id") <- node_id
  attr(Out, "edge_weight_column") <- if (!is.null(edge_weight)) "EdgeWeight" else
    if ("EdgeWeight" %in% names(Out)) "EdgeWeight" else
      if ("Confidence" %in% names(Out)) "Confidence" else NULL

  Out
}

#' Convert a supported network object or edge table
#' @inheritParams readReguNetwork
#' @param ... Additional arguments passed to `readReguNetwork()`.
#' @return A `reguloop_network` edge table.
#' @export
asReguLoopNetwork <- function(x, ...) {
  if (inherits(x, "reguloop_network")) {
    if (exists(".validate_network", mode = "function")) {
      .validate_network(x)
    }
    return(x)
  }

  readReguNetwork(x, ...)
}
