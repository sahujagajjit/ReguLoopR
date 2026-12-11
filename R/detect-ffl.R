# Feed-forward loop detection ---------------------------------------------

#' Identify signed three-node feed-forward loops
#'
#' Detects X -> Y, X -> Z, and Y -> Z. SignPattern is ordered as
#' X -> Y, X -> Z, Y -> Z. Node labels are arbitrary identifiers.
#'
#' @param network A ReguLoopR network.
#' @return One row per distinct signed FFL configuration, including stable
#'   MotifKey, FFLType, SignClass, and explicit node roles.
#' @export
findFFL <- function(network) {
  network <- .validate_network(network)
  e <- as.data.frame(network)
  Empty <- .empty_motifs()
  Empty$FFLType <- character()
  Empty$SourceRegulator <- character()
  Empty$IntermediateRegulator <- character()
  Empty$CommonTarget <- character()

  if (!nrow(e)) return(Empty)
  e$Sign <- .normalise_sign(e$Sign)
  Nodes <- unique(c(e$Source, e$Target))
  Rows <- list()
  SeenKeys <- character()
  k <- 0L

  FFLMap <- c(
    "+++" = "C1", "+--" = "C2", "--+" = "C3", "-+-" = "C4",
    "++-" = "I1", "+-+" = "I2", "---" = "I3", "-++" = "I4"
  )

  for (x in Nodes) {
    ys <- unique(e$Target[e$Source == x & e$Target != x])
    if (length(ys) < 2L) next

    for (y in ys) {
      zs <- unique(e$Target[e$Source == x & e$Target != x &
                              e$Target != y])
      if (!length(zs)) next

      for (z in zs) {
        if (y == z || y == x || z == x) next

        e1 <- e[e$Source == x & e$Target == y, , drop = FALSE]
        e2 <- e[e$Source == x & e$Target == z, , drop = FALSE]
        e3 <- e[e$Source == y & e$Target == z, , drop = FALSE]
        if (!nrow(e1) || !nrow(e2) || !nrow(e3)) next

        # Repeated evidence with the same sign does not duplicate a motif.
        # Opposite signs remain separate possible signed configurations.
        SignOptions <- list(
          sort(unique(e1$Sign)),
          sort(unique(e2$Sign)),
          sort(unique(e3$Sign))
        )
        Combinations <- expand.grid(
          SignOptions, KEEP.OUT.ATTRS = FALSE,
          stringsAsFactors = FALSE
        )

        for (i in seq_len(nrow(Combinations))) {
          Signs <- as.character(Combinations[i, , drop = TRUE])
          Pattern <- paste(.sign_symbol(Signs), collapse = "")

          if (any(Signs == "unknown")) {
            Class <- "unknown"
            Type <- NA_character_
          } else {
            Values <- .sign_value(Signs)
            Class <- if (Values[2L] == Values[1L] * Values[3L]) {
              "coherent"
            } else {
              "incoherent"
            }
            Type <- unname(FFLMap[Pattern])
          }

          Edges <- c(
            paste(x, y, sep = "->"),
            paste(x, z, sep = "->"),
            paste(y, z, sep = "->")
          )

          Motif <- .make_motif_row(
            id = "pending", type = "FFL",
            nodes = c(x, y, z), edges = Edges,
            signs = Signs, sign_class = Class
          )
          Motif$MotifID <- paste0("FFL_", substr(Motif$MotifKey, 2L, 11L))
          Motif$FFLType <- Type
          Motif$SourceRegulator <- x
          Motif$IntermediateRegulator <- y
          Motif$CommonTarget <- z

          if (Motif$MotifKey[1L] %in% SeenKeys) next
          SeenKeys <- c(SeenKeys, Motif$MotifKey[1L])
          k <- k + 1L
          Rows[[k]] <- Motif
        }
      }
    }
  }

  if (!length(Rows)) return(Empty)
  Result <- do.call(rbind, Rows)
  rownames(Result) <- NULL
  Result[, c(
    "MotifID", "MotifKey", "MotifType", "Nodes", "Edges",
    "SignPattern", "SignClass", "NNodes", "NEdges", "FFLType",
    "SourceRegulator", "IntermediateRegulator", "CommonTarget"
  ), drop = FALSE]
}


#' Identify multi-output feed-forward architectures
#'
#' Groups FFLs sharing a source and intermediate regulator with at least two
#' distinct common targets.
#'
#' @param network A ReguLoopR network.
#' @return A data.frame describing multi-output FFL architectures.
#' @export
findMultiOutputFFL <- function(network) {
  f <- findFFL(network)

  Empty <- data.frame(
    ArchitectureID = character(), Upstream = character(),
    Intermediate = character(), Outputs = character(),
    NOutputs = integer(), NFFLs = integer(), MotifIDs = character(),
    stringsAsFactors = FALSE
  )
  if (!nrow(f)) return(Empty)

  GroupKey <- paste(f$SourceRegulator, f$IntermediateRegulator, sep = "\r")
  Groups <- split(f, GroupKey)
  Keep <- Groups[vapply(
    Groups,
    function(d) length(unique(d$CommonTarget)) >= 2L,
    logical(1)
  )]
  if (!length(Keep)) return(Empty)

  Result <- do.call(rbind, lapply(Keep, function(d) {
    Outputs <- sort(unique(d$CommonTarget))
    Key <- .stable_hash(list(
      Source = d$SourceRegulator[1L],
      Intermediate = d$IntermediateRegulator[1L],
      Outputs = Outputs
    ))
    data.frame(
      ArchitectureID = paste0("MOFFL_", substr(Key, 1L, 10L)),
      Upstream = d$SourceRegulator[1L],
      Intermediate = d$IntermediateRegulator[1L],
      Outputs = paste(Outputs, collapse = ";"),
      NOutputs = length(Outputs),
      NFFLs = nrow(d),
      MotifIDs = paste(sort(unique(d$MotifID)), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }))
  rownames(Result) <- NULL
  Result
}
