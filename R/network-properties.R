#' Calculate basic topological properties of a regulatory network
#'
#' @param network A reguloop_network object or edge data.frame with Source/Target.
#' @param weight Edge-weight column name. Defaults to "Confidence".
#' @param directed Whether to calculate directed in/out degree.
#' @param missing_weight How missing/non-numeric weights are handled:
#'   "one" assigns unit weight; "zero" assigns zero; "omit" excludes those
#'   edges from weighted-degree calculations.
#' @return A list with Summary and Nodes data.frames.
#' @export
calculateReguNetworkProperties <- function(
    network, weight = "Confidence", directed = TRUE,
    missing_weight = c("one", "zero", "omit")
) {
  missing_weight <- match.arg(missing_weight)
  NodeData <- attr(network, "node_data")
  NodeId <- attr(network, "node_id")
  E <- as.data.frame(network, stringsAsFactors = FALSE)
  if (!all(c("Source", "Target") %in% names(E)))
    stop("network must contain Source and Target columns.", call. = FALSE)

  E$Source <- as.character(E$Source)
  E$Target <- as.character(E$Target)
  E <- E[!is.na(E$Source) & nzchar(E$Source) &
           !is.na(E$Target) & nzchar(E$Target), , drop = FALSE]

  Nodes <- unique(c(E$Source, E$Target))
  if (is.data.frame(NodeData) && !is.null(NodeId) && NodeId %in% names(NodeData))
    Nodes <- unique(c(Nodes, as.character(NodeData[[NodeId]])))
  Nodes <- Nodes[!is.na(Nodes) & nzchar(Nodes)]

  N <- length(Nodes)
  M <- nrow(E)
  if (weight %in% names(E)) {
    W <- suppressWarnings(as.numeric(E[[weight]]))
  } else {
    W <- rep(NA_real_, M)
  }
  Missing <- !is.finite(W)
  if (missing_weight == "one") W[Missing] <- 1
  if (missing_weight == "zero") W[Missing] <- 0
  if (missing_weight == "omit") W[Missing] <- NA_real_

  OutDegree <- setNames(integer(N), Nodes)
  InDegree <- setNames(integer(N), Nodes)
  OutWeighted <- setNames(numeric(N), Nodes)
  InWeighted <- setNames(numeric(N), Nodes)

  if (M) {
    for (i in seq_len(M)) {
      a <- E$Source[i]; b <- E$Target[i]
      OutDegree[a] <- OutDegree[a] + 1L
      InDegree[b] <- InDegree[b] + 1L
      if (is.finite(W[i])) {
        OutWeighted[a] <- OutWeighted[a] + W[i]
        InWeighted[b] <- InWeighted[b] + W[i]
      }
      if (!isTRUE(directed)) {
        OutDegree[b] <- OutDegree[b] + 1L
        InDegree[a] <- InDegree[a] + 1L
        if (is.finite(W[i])) {
          OutWeighted[b] <- OutWeighted[b] + W[i]
          InWeighted[a] <- InWeighted[a] + W[i]
        }
      }
    }
  }

  Degree <- if (isTRUE(directed)) OutDegree + InDegree else OutDegree
  WeightedDegree <- if (isTRUE(directed)) OutWeighted + InWeighted else OutWeighted
  NodeTable <- data.frame(
    Node = Nodes,
    InDegree = as.integer(InDegree[Nodes]),
    OutDegree = as.integer(OutDegree[Nodes]),
    Degree = as.integer(Degree[Nodes]),
    InWeightedDegree = as.numeric(InWeighted[Nodes]),
    OutWeightedDegree = as.numeric(OutWeighted[Nodes]),
    WeightedDegree = as.numeric(WeightedDegree[Nodes]),
    stringsAsFactors = FALSE
  )

  Summary <- data.frame(
    Metric = c("Nodes", "Edges", "Average degree", "Average weighted degree",
               "Mean in-degree", "Mean out-degree"),
    Value = c(N, M,
      if (N) mean(NodeTable$Degree) else 0,
      if (N) mean(NodeTable$WeightedDegree) else 0,
      if (N) mean(NodeTable$InDegree) else 0,
      if (N) mean(NodeTable$OutDegree) else 0),
    stringsAsFactors = FALSE
  )
  list(
    Summary = Summary,
    Nodes = NodeTable,
    Parameters = list(
      Directed = isTRUE(directed), WeightColumn = weight,
      MissingWeight = missing_weight,
      MissingWeightCount = sum(Missing),
      EdgeCountIncludesParallelRecords = TRUE
    )
  )
}

#' Summarize basic regulatory-network properties
#' @param network A reguloop_network object or edge data.frame.
#' @param ... Arguments passed to calculateReguNetworkProperties().
#' @return The Summary data.frame.
#' @export
summarizeReguNetworkProperties <- function(network, ...) {
  calculateReguNetworkProperties(network, ...)$Summary
}
