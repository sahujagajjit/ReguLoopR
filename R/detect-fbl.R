# Feedback loop detection -------------------------------------------------

#' Identify directed feedback cycles
#'
#' Enumerates simple directed cycles. Cycle identity is invariant to rotation,
#' but not reversal. Duplicate evidence rows with the same sign do not create
#' duplicate motif rows; opposite signs create distinct signed variants.
#'
#' @param network A ReguLoopR network.
#' @param min_length Minimum number of nodes in a cycle (default 2).
#' @param max_length Maximum number of nodes in a cycle (default 4).
#' @return One row per distinct signed directed cycle, including stable
#'   MotifKey and CycleLength.
#' @export
findFBL <- function(network, min_length = 2L, max_length = 4L) {
  network <- .validate_network(network)

  ValidLimit <- function(x) {
    length(x) == 1L && !is.na(x) && is.finite(x) &&
      x == as.integer(x)
  }
  if (!ValidLimit(min_length) || !ValidLimit(max_length) ||
      min_length < 1L || max_length < min_length) {
    stop(
      "Require integer limits satisfying 1 <= min_length <= max_length.",
      call. = FALSE
    )
  }
  min_length <- as.integer(min_length)
  max_length <- as.integer(max_length)

  e <- as.data.frame(network)
  Empty <- .empty_motifs()
  Empty$CycleLength <- integer()
  if (!nrow(e)) return(Empty)

  e$Sign <- .normalise_sign(e$Sign)
  Nodes <- sort(unique(c(e$Source, e$Target)))

  Adjacency <- lapply(Nodes, function(v) {
    sort(unique(e$Target[e$Source == v]))
  })
  names(Adjacency) <- Nodes

  Rows <- list()
  SeenCycles <- character()
  SeenMotifs <- character()
  k <- 0L

  AddCycleVariants <- function(CycleNodes) {
    CycleEdges <- .canonical_cycle_edges(CycleNodes)
    EdgeParts <- strsplit(CycleEdges, "->", fixed = TRUE)

    SignOptions <- lapply(EdgeParts, function(edge) {
      sort(unique(e$Sign[e$Source == edge[1L] &
                           e$Target == edge[2L]]))
    })
    if (any(lengths(SignOptions) == 0L)) return(invisible(NULL))

    Combinations <- expand.grid(
      SignOptions, KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )

    for (i in seq_len(nrow(Combinations))) {
      Signs <- as.character(Combinations[i, , drop = TRUE])

      if (any(Signs == "unknown")) {
        Class <- "unknown"
      } else {
        Class <- if (prod(.sign_value(Signs)) > 0) {
          "positive"
        } else {
          "negative"
        }
      }

      Motif <- .make_motif_row(
        id = "pending", type = "FBL",
        nodes = CycleNodes, edges = CycleEdges,
        signs = Signs, sign_class = Class
      )
      Motif$MotifID <- paste0("FBL_", substr(Motif$MotifKey, 2L, 11L))
      Motif$CycleLength <- length(CycleNodes)

      if (Motif$MotifKey[1L] %in% SeenMotifs) next
      SeenMotifs <<- c(SeenMotifs, Motif$MotifKey[1L])
      k <<- k + 1L
      Rows[[k]] <<- Motif
    }
    invisible(NULL)
  }

  Walk <- function(Start, Path) {
    Current <- Path[length(Path)]
    NextNodes <- Adjacency[[Current]]
    if (!length(NextNodes)) return(invisible(NULL))

    for (Next in NextNodes) {
      if (identical(Next, Start)) {
        CycleLength <- length(Path)
        if (CycleLength >= min_length && CycleLength <= max_length) {
          Canonical <- .canonical_cycle(Path)
          if (!(Canonical %in% SeenCycles)) {
            SeenCycles <<- c(SeenCycles, Canonical)
            CanonicalNodes <- strsplit(
              Canonical, "\r", fixed = TRUE
            )[[1L]]
            AddCycleVariants(CanonicalNodes)
          }
        }
        next
      }

      if (Next %in% Path) next
      if (length(Path) >= max_length) next
      Walk(Start, c(Path, Next))
    }
    invisible(NULL)
  }

  for (Start in Nodes) {
    Walk(Start, Start)
  }

  if (!length(Rows)) return(Empty)
  Result <- do.call(rbind, Rows)
  rownames(Result) <- NULL
  Result[, c(
    "MotifID", "MotifKey", "MotifType", "Nodes", "Edges",
    "SignPattern", "SignClass", "NNodes", "NEdges", "CycleLength"
  ), drop = FALSE]
}
