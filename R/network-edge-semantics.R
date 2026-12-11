# ReguLoopR: centralized network edge semantics
#
# Source after 00-utils.R and before import.R / plotting scripts.
#
# Interpretation hierarchy:
# 1. Explicit activation/inhibition interaction types determine the effect.
# 2. Explicit non-regulatory interaction types (binding, PPI, coexpression,
#    correlation) are not assigned a regulatory effect.
# 3. A generic/other interaction annotation may use an explicit legacy Sign.
# 4. Missing interaction annotation with no explicit Sign is unspecified.
#
# Visual convention:
#   positive effect       -> arrow endpoint, solid line
#   negative effect       -> hammerhead endpoint, solid line
#   known association     -> no endpoint, solid line
#   generic/other         -> no endpoint, solid line
#   genuinely unspecified -> no endpoint, dotted line

.standardize_interaction_type <- function(x) {
  Raw <- tolower(trimws(as.character(x)))
  Raw[is.na(Raw)] <- ""
  Raw <- gsub("[[:space:]]+", " ", Raw)

  Out <- rep("unspecified", length(Raw))

  Map <- list(
    activation = c(
      "activation", "activate", "activating", "positive regulation",
      "positive_regulation", "stimulation", "stimulates", "stimulate",
      "upregulation", "up-regulation", "up regulation", "activator",
      "initiation", "initiates", "promotes", "positive", "+", "+1", "1"
    ),
    inhibition = c(
      "inhibition", "inhibitory", "inhibit", "inhibits", "repression",
      "repress", "repressing", "repressor", "negative regulation",
      "negative_regulation", "downregulation", "down-regulation",
      "down regulation", "suppression", "suppresses", "negative", "-", "-1"
    ),
    binding = c(
      "binding", "binds", "bind", "physical binding", "physical interaction"
    ),
    ppi = c(
      "ppi", "protein-protein interaction", "protein protein interaction",
      "protein_interaction", "protein interaction"
    ),
    coexpression = c(
      "coexpression", "co-expression", "co_expression",
      "expression correlation"
    ),
    correlation = c(
      "correlation", "correlated", "correlates", "association"
    ),
    unspecified = c(
      "", "na", "n/a", "unknown", "unspecified", "none",
      "not specified", "not_specified", "unannotated", "0"
    )
  )

  for (Nm in names(Map)) Out[Raw %in% Map[[Nm]]] <- Nm

  Known <- unlist(Map, use.names = FALSE)
  Other <- !(Raw %in% Known)
  Out[Other] <- "other"
  Out
}

.normalise_edge_effect <- function(x) {
  Raw <- tolower(trimws(as.character(x)))
  Raw[is.na(Raw)] <- ""
  Raw <- gsub("[[:space:]]+", " ", Raw)

  Out <- rep("unknown", length(Raw))
  Out[Raw %in% c(
    "+", "+1", "1", "activation", "activate", "activating",
    "positive", "positive regulation", "positive_regulation",
    "up", "upregulation", "up-regulation", "stimulation",
    "stimulates", "activator", "promotes", "initiation", "initiates"
  )] <- "activation"

  Out[Raw %in% c(
    "-", "-1", "repression", "repress", "repressing", "repressor",
    "negative", "negative regulation", "negative_regulation",
    "down", "downregulation", "down-regulation", "inhibition",
    "inhibitory", "suppression", "suppresses"
  )] <- "inhibition"

  Out
}

standardizeEdgeTypes <- function(
    x, interaction_type = "InteractionType", sign = "Sign"
) {
  if (!is.data.frame(x)) {
    return(.standardize_interaction_type(x))
  }

  Out <- as.data.frame(x, stringsAsFactors = FALSE)

  RawType <- if (interaction_type %in% names(Out)) {
    as.character(Out[[interaction_type]])
  } else {
    rep(NA_character_, nrow(Out))
  }

  # Preserve the exact user-supplied annotation in this field.
  Out$InteractionTypeRaw <- RawType
  Type <- .standardize_interaction_type(RawType)

  RawSign <- if (sign %in% names(Out)) {
    as.character(Out[[sign]])
  } else {
    rep(NA_character_, nrow(Out))
  }
  SignEffect <- .normalise_edge_effect(RawSign)

  # A recognized interaction type takes precedence over a legacy Sign field.
  # Explicitly non-regulatory interaction types must never become activation
  # or inhibition merely because an unrelated sign value is present.
  ExplicitNonRegulatory <- Type %in% c(
    "binding", "ppi", "coexpression", "correlation"
  )
  ExplicitEffect <- Type %in% c("activation", "inhibition")

  UseSign <- !ExplicitNonRegulatory & !ExplicitEffect &
    SignEffect %in% c("activation", "inhibition")

  Type[UseSign] <- ifelse(
    SignEffect[UseSign] == "activation", "activation", "inhibition"
  )

  Out$InteractionType <- Type
  Out$SignEffect <- SignEffect
  Out
}

getEdgeRegulatoryEffect <- function(
    x, interaction_type = "InteractionType", sign = "Sign"
) {
  IsTable <- is.data.frame(x)

  if (IsTable) {
    D <- standardizeEdgeTypes(x, interaction_type, sign)
  } else {
    D <- data.frame(
      InteractionType = .standardize_interaction_type(x),
      stringsAsFactors = FALSE
    )
  }

  Type <- D$InteractionType
  D$RegulatoryEffect <- ifelse(
    Type == "activation", "positive",
    ifelse(
      Type == "inhibition", "negative",
      ifelse(
        Type %in% c("binding", "ppi", "coexpression", "correlation"),
        "not_applicable", "unknown"
      )
    )
  )

  if (IsTable) D else D$RegulatoryEffect
}

getEdgeVisualProperties <- function(
    x, interaction_type = "InteractionType", sign = "Sign",
    edge_colour = "grey45"
) {
  D <- getEdgeRegulatoryEffect(x, interaction_type, sign)

  if (!is.data.frame(x)) {
    D <- data.frame(
      InteractionTypeRaw = as.character(x),
      InteractionType = .standardize_interaction_type(x),
      RegulatoryEffect = D,
      stringsAsFactors = FALSE
    )
  }

  D$EdgeEndpoint <- ifelse(
    D$RegulatoryEffect == "positive", "arrow",
    ifelse(D$RegulatoryEffect == "negative", "bar", "none")
  )

  # Only genuinely absent/unannotated interactions are dotted.
  D$EdgeLineType <- ifelse(
    D$InteractionType == "unspecified", "dotted", "solid"
  )

  D$EdgeColour <- rep(edge_colour, nrow(D))
  D$EdgeStyle <- ifelse(
    D$RegulatoryEffect == "positive", "activation",
    ifelse(
      D$RegulatoryEffect == "negative", "inhibition",
      ifelse(D$InteractionType == "unspecified", "unspecified", "association")
    )
  )

  D
}

prepareNetworkVisualization <- function(
    network, interaction_type = "InteractionType", sign = "Sign",
    edge_colour = "grey45"
) {
  if (!is.data.frame(network) ||
      !all(c("Source", "Target") %in% names(network))) {
    stop(
      "network must be an edge data.frame with Source and Target columns.",
      call. = FALSE
    )
  }

  Out <- as.data.frame(network, stringsAsFactors = FALSE)
  Out$Source <- trimws(as.character(Out$Source))
  Out$Target <- trimws(as.character(Out$Target))

  if (anyNA(Out$Source) || anyNA(Out$Target) ||
      any(!nzchar(Out$Source)) || any(!nzchar(Out$Target))) {
    stop("Source and Target cannot be missing or empty.", call. = FALSE)
  }

  # Prefer the original annotation when available. This avoids normalizing an
  # already-normalized "other" value and losing the user's original label.
  TypeColumn <- if ("InteractionTypeRaw" %in% names(Out)) {
    "InteractionTypeRaw"
  } else {
    interaction_type
  }

  VisualInput <- data.frame(
    InteractionTypeInput = if (TypeColumn %in% names(Out)) {
      as.character(Out[[TypeColumn]])
    } else {
      rep(NA_character_, nrow(Out))
    },
    SignInput = if (sign %in% names(Out)) {
      as.character(Out[[sign]])
    } else {
      rep(NA_character_, nrow(Out))
    },
    stringsAsFactors = FALSE
  )

  Visual <- getEdgeVisualProperties(
    VisualInput,
    interaction_type = "InteractionTypeInput",
    sign = "SignInput",
    edge_colour = edge_colour
  )

  # Do not overwrite InteractionTypeRaw: it must remain the original input.
  Out$InteractionType <- Visual$InteractionType
  Out$RegulatoryEffect <- Visual$RegulatoryEffect
  Out$EdgeEndpoint <- Visual$EdgeEndpoint
  Out$EdgeLineType <- Visual$EdgeLineType
  Out$EdgeColour <- Visual$EdgeColour
  Out$EdgeStyle <- Visual$EdgeStyle

  if (inherits(network, "reguloop_network")) {
    OldAttributes <- attributes(network)
    class(Out) <- class(network)
    for (Nm in setdiff(
      names(OldAttributes), c("names", "row.names", "class")
    )) {
      attr(Out, Nm) <- OldAttributes[[Nm]]
    }
  }

  Out
}

.edge_endpoint_map <- function(x, renderer = c("ggplot", "visNetwork")) {
  renderer <- match.arg(renderer)

  if (renderer == "ggplot") {
    return(ifelse(
      x == "arrow", "arrow",
      ifelse(x == "bar", "hammerhead", "none")
    ))
  }

  ifelse(x == "arrow", "to", ifelse(x == "bar", "to;bar", ""))
}


#' Aggregate semantically equivalent edge records for visualization
#'
#' Original records are retained in the EdgeRecords list-column. Edges are
#' merged only when source, target, standardized interaction class, regulatory
#' effect, endpoint and line type are identical. Provenance fields therefore
#' do not create redundant visual edges.
#'
#' @param x Output of prepareNetworkVisualization().
#' @param edge_weight Optional column to use as the edge weight.
#' @param aggregation How numeric weights are combined: sum, mean, max, or first.
#' @return A visual edge table, one row per semantically distinct relationship.
aggregateVisualEdges <- function(
    x, edge_weight = NULL, aggregation = c("sum", "mean", "max", "first")
) {
  aggregation <- match.arg(aggregation)
  if (!is.data.frame(x) || !all(c("Source", "Target", "InteractionType",
      "RegulatoryEffect", "EdgeEndpoint", "EdgeLineType") %in% names(x))) {
    stop("x must be prepared by prepareNetworkVisualization().", call. = FALSE)
  }
  if (!nrow(x)) return(x)

  D <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!is.null(edge_weight)) {
    if (length(edge_weight) != 1L || !edge_weight %in% names(D)) {
      stop("edge_weight must name one existing numeric edge column.", call. = FALSE)
    }
    D$EdgeWeight <- suppressWarnings(as.numeric(D[[edge_weight]]))
  } else if (!"EdgeWeight" %in% names(D)) {
    if ("Confidence" %in% names(D)) {
      D$EdgeWeight <- suppressWarnings(as.numeric(D$Confidence))
    } else {
      D$EdgeWeight <- 1
    }
  }
  D$EdgeWeight[!is.finite(D$EdgeWeight) | is.na(D$EdgeWeight)] <- 1

  KeyFields <- c("Source", "Target", "InteractionType", "RegulatoryEffect",
                 "EdgeEndpoint", "EdgeLineType")
  Key <- do.call(paste, c(lapply(D[KeyFields], function(z) {
    z <- as.character(z); z[is.na(z)] <- "<NA>"; z
  }), sep = "\r"))
  Groups <- split(seq_len(nrow(D)), factor(Key, levels = unique(Key)))

  Out <- lapply(Groups, function(I) {
    Z <- D[I, , drop = FALSE]
    First <- Z[1L, , drop = FALSE]
    W <- Z$EdgeWeight
    First$EdgeWeight <- switch(aggregation,
      sum = sum(W, na.rm = TRUE),
      mean = mean(W, na.rm = TRUE),
      max = max(W, na.rm = TRUE),
      first = W[1L]
    )
    First$EdgeRecordCount <- nrow(Z)
    First$OriginalEdgeIndices <- I(list(I))
    First$EdgeRecords <- I(list(Z))
    First
  })
  Result <- do.call(rbind, Out)
  rownames(Result) <- NULL
  Result
}
