# Additional elementary regulatory motif detection -----------------------

#' Detect elementary regulatory motifs beyond FFLs and feedback cycles
#'
#' @param network A ReguLoopR network.
#' @param families Motif families to detect: Cascade, Divergent, Convergent,
#'   and Mutual.
#' @return A data.frame using the common motif result schema.
#' @export
findRegulatoryMotifs <- function(
    network,
    families = c("Cascade", "Divergent", "Convergent", "Mutual")
) {
  network <- .validate_network(network)
  Allowed <- c("Cascade", "Divergent", "Convergent", "Mutual")
  families <- unique(as.character(families))
  if (!length(families) || anyNA(families) ||
      any(!families %in% Allowed)) {
    stop("families must be selected from: ",
         paste(Allowed, collapse = ", "), call. = FALSE)
  }

  Empty <- .empty_motifs()
  Empty$MotifClass <- character()
  Empty$NodeRoles <- character()
  e <- as.data.frame(network)
  if (!nrow(e)) return(Empty)
  e$Sign <- .normalise_sign(e$Sign)
  e <- unique(e[, c("Source", "Target", "Sign"), drop = FALSE])
  Nodes <- sort(unique(c(e$Source, e$Target)))
  Rows <- list()
  Seen <- character()
  k <- 0L

  Add <- function(Type, NodeSet, EdgePairs, RoleText) {
    SignOptions <- lapply(seq_len(nrow(EdgePairs)), function(i) {
      sort(unique(e$Sign[e$Source == EdgePairs$Source[i] &
                           e$Target == EdgePairs$Target[i]]))
    })
    if (any(lengths(SignOptions) == 0L)) return(invisible(NULL))
    Comb <- expand.grid(SignOptions, KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
    for (j in seq_len(nrow(Comb))) {
      Signs <- as.character(Comb[j, , drop = TRUE])
      Class <- if (any(Signs == "unknown")) "unknown" else {
        if (Type == "Mutual") {
          if (prod(.sign_value(Signs)) > 0) "positive" else "negative"
        } else "not_applicable"
      }
      Edges <- paste(EdgePairs$Source, EdgePairs$Target, sep = "->")
      M <- .make_motif_row("pending", Type, NodeSet, Edges, Signs, Class)
      M$MotifID <- paste0(Type, "_", substr(M$MotifKey, 2L, 11L))
      M$MotifClass <- Type
      M$NodeRoles <- RoleText
      Key <- paste(Type, M$MotifKey, sep = "|")
      if (Key %in% Seen) next
      Seen <<- c(Seen, Key)
      k <<- k + 1L
      Rows[[k]] <<- M
    }
    invisible(NULL)
  }

  if ("Cascade" %in% families) {
    for (a in Nodes) for (b in unique(e$Target[e$Source == a])) {
      if (b == a) next
      for (c in unique(e$Target[e$Source == b])) {
        if (c %in% c(a, b)) next
        P <- data.frame(Source = c(a, b), Target = c(b, c))
        Add("Cascade", c(a, b, c), P,
            paste0("Upstream=", a, ";Intermediate=", b, ";Downstream=", c))
      }
    }
  }

  if ("Divergent" %in% families) {
    for (a in Nodes) {
      Targets <- sort(unique(e$Target[e$Source == a & e$Target != a]))
      if (length(Targets) < 2L) next
      for (ij in utils::combn(Targets, 2L, simplify = FALSE)) {
        P <- data.frame(Source = rep(a, 2L), Target = ij)
        Add("Divergent", c(a, ij), P,
            paste0("Source=", a, ";Targets=", paste(ij, collapse = ",")))
      }
    }
  }

  if ("Convergent" %in% families) {
    for (a in Nodes) {
      Sources <- sort(unique(e$Source[e$Target == a & e$Source != a]))
      if (length(Sources) < 2L) next
      for (ij in utils::combn(Sources, 2L, simplify = FALSE)) {
        P <- data.frame(Source = ij, Target = rep(a, 2L))
        Add("Convergent", c(ij, a), P,
            paste0("Sources=", paste(ij, collapse = ","), ";Target=", a))
      }
    }
  }

  if ("Mutual" %in% families) {
    Pairs <- unique(e[, c("Source", "Target"), drop = FALSE])
    for (i in seq_len(nrow(Pairs))) {
      a <- Pairs$Source[i]; b <- Pairs$Target[i]
      if (a == b || !any(e$Source == b & e$Target == a)) next
      if (a > b) next
      P <- data.frame(Source = c(a, b), Target = c(b, a))
      Add("Mutual", c(a, b), P,
          paste0("ReciprocalNodes=", a, ",", b))
    }
  }

  if (!length(Rows)) return(Empty)
  Out <- do.call(rbind, Rows)
  rownames(Out) <- NULL
  Out
}


#' Discover a selected collection of regulatory motifs
#'
#' @param network A ReguLoopR network.
#' @param families Motif families. Supported: FFL, FBL, Cascade, Divergent,
#'   Convergent, Mutual.
#' @param max_cycle_length Maximum FBL cycle length.
#' @param min_cycle_length Minimum FBL cycle length.
#' @return A list of family-specific motif tables and a combined Motifs table.
#' @export
discoverMotifs <- function(
    network,
    families = c("FFL", "FBL", "Cascade", "Divergent",
                 "Convergent", "Mutual"),
    min_cycle_length = 2L,
    max_cycle_length = 4L
) {
  network <- .validate_network(network)
  Allowed <- c("FFL", "FBL", "Cascade", "Divergent",
               "Convergent", "Mutual")
  families <- unique(as.character(families))
  if (!length(families) || anyNA(families) ||
      any(!families %in% Allowed)) {
    stop("Unsupported motif family. Choose from: ",
         paste(Allowed, collapse = ", "), call. = FALSE)
  }

  Out <- list()
  if ("FFL" %in% families) Out$FFL <- findFFL(network)
  if ("FBL" %in% families) {
    Out$FBL <- findFBL(network, min_length = min_cycle_length,
                       max_length = max_cycle_length)
  }
  Other <- intersect(families, c("Cascade", "Divergent",
                                 "Convergent", "Mutual"))
  if (length(Other)) {
    D <- findRegulatoryMotifs(network, families = Other)
    for (Family in Other) {
      Out[[Family]] <- D[D$MotifType == Family, , drop = FALSE]
    }
  }

  Common <- lapply(names(Out), function(nm) {
    d <- Out[[nm]]
    # Empty motif families are valid outcomes. Assign a zero-length vector
    # rather than a scalar so that zero-row data.frames remain valid.
    d$MotifFamily <- rep(nm, nrow(d))
    d
  })
  if (length(Common)) {
    AllColumns <- unique(unlist(lapply(Common, names)))
    Common <- lapply(Common, function(d) {
      MissingColumns <- setdiff(AllColumns, names(d))
      for (Column in MissingColumns) {
        # Match the row count, including zero-row motif families.
        d[[Column]] <- rep(NA, nrow(d))
      }
      d[AllColumns]
    })
    Motifs <- do.call(rbind, Common)
  } else {
    Motifs <- .empty_motifs()
  }
  rownames(Motifs) <- NULL
  structure(list(Motifs = Motifs, ByFamily = Out,
                 Parameters = list(Families = families,
                                   MinCycleLength = min_cycle_length,
                                   MaxCycleLength = max_cycle_length)),
            class = "reguloop_motif_collection")
}
