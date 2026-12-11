# Shared architecture representation and utilities ------------------------
#
# This script provides the common representation layer used by the future
# composite-architecture detectors. It does not impose a biological node-type
# hierarchy and does not itself classify arbitrary subgraphs into families.
# Source after 00-utils.R and after the motif detectors that create the input
# motif tables.

#' Prepare elementary motif instances for architecture analysis
#'
#' Convert the string-based motif result table returned by discoverMotifs()
#' into structured node and directed-edge tables. Node identifiers are kept
#' exactly as supplied. Edge signs are taken from bracketed edge annotations
#' when present, otherwise from SignPattern in edge order.
#'
#' @param motifs A motif collection from discoverMotifs(), or a data.frame
#'   containing MotifID, Nodes and Edges.
#' @return An object of class `reguloop_architecture_instances`, containing
#'   `Instances`, `Nodes`, `Edges` and optional `RoleAnnotations` tables.
#' @export
prepareArchitectureInstances <- function(motifs) {
  if (inherits(motifs, "reguloop_motif_collection")) {
    motifs <- motifs$Motifs
  }
  if (!is.data.frame(motifs) ||
      !all(c("MotifID", "Nodes", "Edges") %in% names(motifs))) {
    stop("motifs must contain MotifID, Nodes and Edges.", call. = FALSE)
  }
  if (anyNA(motifs$MotifID) ||
      any(!nzchar(trimws(as.character(motifs$MotifID))))) {
    stop("MotifID values must be non-missing and non-empty.",
         call. = FALSE)
  }
  if (anyDuplicated(as.character(motifs$MotifID))) {
    stop("MotifID values must be unique.", call. = FALSE)
  }

  EmptyNodes <- data.frame(
    MotifID=character(), Node=character(), NodeOrder=integer(),
    stringsAsFactors=FALSE
  )
  EmptyEdges <- data.frame(
    MotifID=character(), EdgeIndex=integer(), Source=character(),
    Target=character(), Sign=character(), SignSymbol=character(),
    EdgeKey=character(), SignedEdgeKey=character(),
    stringsAsFactors=FALSE
  )
  EmptyInstances <- data.frame(
    MotifID=character(), MotifFamily=character(), NNodes=integer(),
    NEdges=integer(), stringsAsFactors=FALSE
  )
  EmptyRoles <- data.frame(
    MotifID=character(), Node=character(), Role=character(),
    stringsAsFactors=FALSE
  )
  if (!nrow(motifs)) {
    return(structure(
      list(Instances=EmptyInstances, Nodes=EmptyNodes, Edges=EmptyEdges,
           RoleAnnotations=EmptyRoles),
      class="reguloop_architecture_instances"
    ))
  }

  ParseNodes <- function(x) {
    if (length(x) == 0L || is.na(x) || !nzchar(trimws(as.character(x)))) {
      return(character())
    }
    z <- trimws(as.character(x))
    if (grepl(" -> ", z, fixed=TRUE)) {
      out <- trimws(strsplit(z, " -> ", fixed=TRUE)[[1L]])
    } else {
      out <- trimws(strsplit(z, ";", fixed=TRUE)[[1L]])
    }
    unique(out[nzchar(out)])
  }

  ParseEdges <- function(x) {
    if (length(x) == 0L || is.na(x) || !nzchar(trimws(as.character(x)))) {
      return(data.frame(Source=character(), Target=character(),
                        EmbeddedSign=character(), stringsAsFactors=FALSE))
    }
    Parts <- trimws(strsplit(as.character(x), ";", fixed=TRUE)[[1L]])
    Parts <- Parts[nzchar(Parts)]
    Out <- lapply(Parts, function(Part) {
      EmbeddedSign <- NA_character_
      Match <- regexec("\\[([+?\\-])\\]$", Part, perl=TRUE)
      Hit <- regmatches(Part, Match)[[1L]]
      if (length(Hit) == 2L) {
        EmbeddedSign <- Hit[2L]
        Part <- sub("\\[([+?\\-])\\]$", "", Part, perl=TRUE)
      }
      Split <- strsplit(Part, "->", fixed=TRUE)[[1L]]
      if (length(Split) != 2L) {
        stop("Could not parse directed edge: ", Part, call. = FALSE)
      }
      Source <- trimws(Split[1L])
      Target <- trimws(Split[2L])
      if (!nzchar(Source) || !nzchar(Target)) {
        stop("Edge endpoints must be non-empty: ", Part, call. = FALSE)
      }
      data.frame(Source=Source, Target=Target,
                 EmbeddedSign=EmbeddedSign, stringsAsFactors=FALSE)
    })
    do.call(rbind, Out)
  }

  RowsNodes <- vector("list", nrow(motifs))
  RowsEdges <- vector("list", nrow(motifs))
  RowsInstances <- vector("list", nrow(motifs))
  RowsRoles <- vector("list", nrow(motifs))

  for (i in seq_len(nrow(motifs))) {
    MotifID <- as.character(motifs$MotifID[i])
    NodeSet <- ParseNodes(motifs$Nodes[i])
    EdgeTable <- ParseEdges(motifs$Edges[i])

    # Include endpoints even if the Nodes field is incomplete.
    NodeSet <- unique(c(NodeSet, EdgeTable$Source, EdgeTable$Target))
    NodeSet <- NodeSet[!is.na(NodeSet) & nzchar(NodeSet)]

    if (nrow(EdgeTable)) {
      Pattern <- if ("SignPattern" %in% names(motifs)) {
        as.character(motifs$SignPattern[i])
      } else {
        NA_character_
      }
      PatternSigns <- if (!is.na(Pattern) && nzchar(Pattern)) {
        Symbols <- strsplit(Pattern, "", fixed=TRUE)[[1L]]
        .normalise_sign(Symbols)
      } else {
        rep("unknown", nrow(EdgeTable))
      }
      Signs <- ifelse(
        !is.na(EdgeTable$EmbeddedSign),
        .normalise_sign(EdgeTable$EmbeddedSign),
        if (length(PatternSigns) == nrow(EdgeTable)) PatternSigns else
          rep("unknown", nrow(EdgeTable))
      )
      EdgeTable$Sign <- Signs
      EdgeTable$SignSymbol <- .sign_symbol(Signs)
      EdgeTable$MotifID <- MotifID
      EdgeTable$EdgeIndex <- seq_len(nrow(EdgeTable))
      EdgeTable$EdgeKey <- .edge_key(EdgeTable$Source, EdgeTable$Target)
      EdgeTable$SignedEdgeKey <- paste(
        EdgeTable$Source, EdgeTable$Target, EdgeTable$Sign, sep="\r"
      )
      EdgeTable <- EdgeTable[, c(
        "MotifID", "EdgeIndex", "Source", "Target", "Sign",
        "SignSymbol", "EdgeKey", "SignedEdgeKey"
      ), drop=FALSE]
    } else {
      EdgeTable <- EmptyEdges
    }

    NodeTable <- if (length(NodeSet)) {
      data.frame(
        MotifID=MotifID, Node=NodeSet,
        NodeOrder=seq_along(NodeSet), stringsAsFactors=FALSE
      )
    } else {
      EmptyNodes
    }

    Family <- if ("MotifFamily" %in% names(motifs) &&
                  !is.na(motifs$MotifFamily[i])) {
      as.character(motifs$MotifFamily[i])
    } else if ("MotifType" %in% names(motifs) &&
               !is.na(motifs$MotifType[i])) {
      as.character(motifs$MotifType[i])
    } else {
      "Unspecified"
    }

    RoleTable <- EmptyRoles
    if ("NodeRoles" %in% names(motifs) &&
        !is.na(motifs$NodeRoles[i]) &&
        nzchar(trimws(as.character(motifs$NodeRoles[i])))) {
      RoleParts <- trimws(strsplit(
        as.character(motifs$NodeRoles[i]), ";", fixed=TRUE
      )[[1L]])
      RoleRows <- lapply(RoleParts[nzchar(RoleParts)], function(Part) {
        Pair <- strsplit(Part, "=", fixed=TRUE)[[1L]]
        if (length(Pair) < 2L) return(NULL)
        RoleName <- trimws(Pair[1L])
        RoleNodes <- trimws(paste(Pair[-1L], collapse="="))
        RoleNodes <- trimws(strsplit(RoleNodes, ",", fixed=TRUE)[[1L]])
        RoleNodes <- RoleNodes[nzchar(RoleNodes)]
        if (!length(RoleNodes)) return(NULL)
        data.frame(
          MotifID=MotifID, Node=RoleNodes, Role=RoleName,
          stringsAsFactors=FALSE
        )
      })
      RoleRows <- Filter(Negate(is.null), RoleRows)
      if (length(RoleRows)) RoleTable <- do.call(rbind, RoleRows)
    }

    RowsNodes[[i]] <- NodeTable
    RowsEdges[[i]] <- EdgeTable
    RowsRoles[[i]] <- RoleTable
    RowsInstances[[i]] <- data.frame(
      MotifID=MotifID, MotifFamily=Family,
      NNodes=as.integer(length(NodeSet)),
      NEdges=as.integer(nrow(EdgeTable)),
      stringsAsFactors=FALSE
    )
  }

  Nodes <- do.call(rbind, RowsNodes)
  Edges <- do.call(rbind, RowsEdges)
  Instances <- do.call(rbind, RowsInstances)
  RoleAnnotations <- do.call(rbind, RowsRoles)
  rownames(Nodes) <- NULL
  rownames(Edges) <- NULL
  rownames(Instances) <- NULL
  rownames(RoleAnnotations) <- NULL

  structure(
    list(Instances=Instances, Nodes=Nodes, Edges=Edges,
         RoleAnnotations=RoleAnnotations),
    class="reguloop_architecture_instances"
  )
}


#' Compare node and edge overlap between motif instances
#'
#' @param instances An object returned by prepareArchitectureInstances().
#' @param include_disjoint Logical; return pairs with no shared nodes as well.
#' @return A data.frame with pairwise shared-node, shared-edge and
#'   shared-signed-edge information.
#' @export
compareArchitectureInstances <- function(instances,
                                          include_disjoint=TRUE) {
  if (!inherits(instances, "reguloop_architecture_instances")) {
    stop("instances must be created by prepareArchitectureInstances().",
         call. = FALSE)
  }
  if (length(include_disjoint) != 1L || is.na(include_disjoint) ||
      !is.logical(include_disjoint)) {
    stop("include_disjoint must be TRUE or FALSE.", call. = FALSE)
  }

  Empty <- data.frame(
    Motif1=character(), Motif2=character(), SharedNodes=character(),
    SharedEdges=character(), SharedSignedEdges=character(),
    NSharedNodes=integer(), NSharedEdges=integer(),
    NSharedSignedEdges=integer(), RelationshipClass=character(),
    stringsAsFactors=FALSE
  )
  M <- instances$Instances
  if (nrow(M) < 2L) return(Empty)

  NodeSets <- lapply(M$MotifID, function(ID) {
    instances$Nodes$Node[instances$Nodes$MotifID == ID]
  })
  EdgeSets <- lapply(M$MotifID, function(ID) {
    instances$Edges$EdgeKey[instances$Edges$MotifID == ID]
  })
  SignedEdgeSets <- lapply(M$MotifID, function(ID) {
    instances$Edges$SignedEdgeKey[instances$Edges$MotifID == ID]
  })

  Rows <- list()
  k <- 0L
  for (i in seq_len(nrow(M)-1L)) {
    for (j in seq.int(i+1L, nrow(M))) {
      SharedNodes <- sort(intersect(NodeSets[[i]], NodeSets[[j]]))
      SharedEdges <- sort(intersect(EdgeSets[[i]], EdgeSets[[j]]))
      SharedSignedEdges <- sort(intersect(
        SignedEdgeSets[[i]], SignedEdgeSets[[j]]
      ))
      if (!include_disjoint && !length(SharedNodes)) next
      RelationshipClass <- if (length(SharedEdges)) {
        "Edge-sharing"
      } else if (length(SharedNodes) >= 2L) {
        "Multi-node overlap"
      } else if (length(SharedNodes) == 1L) {
        "Single-node overlap"
      } else {
        "Disjoint"
      }
      k <- k + 1L
      Rows[[k]] <- data.frame(
        Motif1=M$MotifID[i], Motif2=M$MotifID[j],
        SharedNodes=paste(SharedNodes, collapse=";"),
        SharedEdges=paste(SharedEdges, collapse=";"),
        SharedSignedEdges=paste(SharedSignedEdges, collapse=";"),
        NSharedNodes=length(SharedNodes),
        NSharedEdges=length(SharedEdges),
        NSharedSignedEdges=length(SharedSignedEdges),
        RelationshipClass=RelationshipClass,
        stringsAsFactors=FALSE
      )
    }
  }
  if (!length(Rows)) return(Empty)
  Out <- do.call(rbind, Rows)
  rownames(Out) <- NULL
  Out
}


#' Build the union representation of selected motif instances
#'
#' @param instances An object returned by prepareArchitectureInstances().
#' @param motif_ids Character vector of motif identifiers to combine.
#' @return A list containing the selected motif IDs, union Nodes and Edges,
#'   plus edge-to-component-motif membership.
#' @export
buildArchitectureUnion <- function(instances, motif_ids) {
  if (!inherits(instances, "reguloop_architecture_instances")) {
    stop("instances must be created by prepareArchitectureInstances().",
         call. = FALSE)
  }
  motif_ids <- unique(as.character(motif_ids))
  if (!length(motif_ids) || anyNA(motif_ids) || any(!nzchar(motif_ids))) {
    stop("motif_ids must contain non-empty motif identifiers.",
         call. = FALSE)
  }
  Missing <- setdiff(motif_ids, instances$Instances$MotifID)
  if (length(Missing)) {
    stop("Unknown motif ID(s): ", paste(Missing, collapse=", "),
         call. = FALSE)
  }

  Nodes <- unique(instances$Nodes[
    instances$Nodes$MotifID %in% motif_ids, , drop=FALSE
  ])
  Edges <- instances$Edges[
    instances$Edges$MotifID %in% motif_ids, , drop=FALSE
  ]

  if (nrow(Edges)) {
    GroupKey <- paste(Edges$Source, Edges$Target, Edges$Sign, sep="\r")
    Groups <- split(seq_len(nrow(Edges)), GroupKey)
    EdgeMembership <- do.call(rbind, lapply(Groups, function(idx) {
      D <- Edges[idx[1L], c(
        "Source", "Target", "Sign", "SignSymbol", "EdgeKey",
        "SignedEdgeKey"
      ), drop=FALSE]
      D$ComponentMotifs <- paste(sort(unique(Edges$MotifID[idx])),
                                 collapse=";")
      D$NComponentMotifs <- length(unique(Edges$MotifID[idx]))
      D
    }))
    rownames(EdgeMembership) <- NULL
    UnionEdges <- EdgeMembership[, c(
      "Source", "Target", "Sign", "SignSymbol", "EdgeKey",
      "SignedEdgeKey"
    ), drop=FALSE]
  } else {
    EdgeMembership <- data.frame(
      Source=character(), Target=character(), Sign=character(),
      SignSymbol=character(), EdgeKey=character(),
      SignedEdgeKey=character(), ComponentMotifs=character(),
      NComponentMotifs=integer(), stringsAsFactors=FALSE
    )
    UnionEdges <- EdgeMembership[, c(
      "Source", "Target", "Sign", "SignSymbol", "EdgeKey",
      "SignedEdgeKey"
    ), drop=FALSE]
  }

  Nodes <- unique(Nodes[, c("Node"), drop=FALSE])
  Nodes <- Nodes[order(Nodes$Node), , drop=FALSE]
  rownames(Nodes) <- NULL
  list(
    ComponentMotifs=motif_ids,
    Nodes=Nodes,
    Edges=UnionEdges,
    EdgeMembership=EdgeMembership,
    NNodes=nrow(Nodes),
    NEdges=nrow(UnionEdges)
  )
}


#' Generate an order-independent key for a node-labelled architecture
#'
#' The key is invariant to row ordering, but retains node identifiers. It is
#' therefore a node-labelled architecture key, not a graph-isomorphism key.
#' A future topology-only canonicalizer can be added without changing this
#' representation layer.
#'
#' @param nodes Character vector of node identifiers, or a data.frame with a
#'   Node column.
#' @param edges A data.frame containing Source and Target, and optionally Sign.
#' @param architecture_family Optional architecture-family label included in
#'   the key.
#' @param include_signs Logical; include signs in architecture identity.
#' @return A list with ArchitectureKey and its canonical serialization.
#' @export
makeArchitectureKey <- function(nodes, edges, architecture_family=NULL,
                                 include_signs=TRUE) {
  if (is.data.frame(nodes)) {
    if (!"Node" %in% names(nodes)) {
      stop("nodes data.frame must contain a Node column.", call. = FALSE)
    }
    NodeSet <- as.character(nodes$Node)
  } else {
    NodeSet <- as.character(nodes)
  }
  NodeSet <- sort(unique(NodeSet[!is.na(NodeSet) & nzchar(NodeSet)]))
  if (!is.data.frame(edges) ||
      !all(c("Source", "Target") %in% names(edges))) {
    stop("edges must be a data.frame containing Source and Target.",
         call. = FALSE)
  }
  if (length(include_signs) != 1L || is.na(include_signs) ||
      !is.logical(include_signs)) {
    stop("include_signs must be TRUE or FALSE.", call. = FALSE)
  }
  if (nrow(edges)) {
    if (anyNA(edges$Source) || anyNA(edges$Target) ||
        any(!nzchar(as.character(edges$Source))) ||
        any(!nzchar(as.character(edges$Target)))) {
      stop("Edge endpoints must be non-missing and non-empty.",
           call. = FALSE)
    }
    EdgeTable <- data.frame(
      Source=as.character(edges$Source),
      Target=as.character(edges$Target),
      stringsAsFactors=FALSE
    )
    if (include_signs) {
      if ("Sign" %in% names(edges)) {
        EdgeTable$Sign <- .normalise_sign(edges$Sign)
      } else {
        EdgeTable$Sign <- rep("unknown", nrow(edges))
      }
    }
    EdgeTable <- unique(EdgeTable)
    EdgeTable <- EdgeTable[do.call(order, EdgeTable), , drop=FALSE]
    # Canonicalise row names as well as row order. Subsetting an input table
    # can retain its original row names, which would otherwise leak into the
    # serialized object and make equivalent edge sets hash differently.
    rownames(EdgeTable) <- NULL
    NodeSet <- sort(unique(c(NodeSet, EdgeTable$Source, EdgeTable$Target)))
  } else {
    EdgeTable <- data.frame(
      Source=character(), Target=character(),
      stringsAsFactors=FALSE
    )
    if (include_signs) EdgeTable$Sign <- character()
  }
  rownames(EdgeTable) <- NULL

  Family <- if (is.null(architecture_family)) "Unspecified" else {
    if (length(architecture_family) != 1L || is.na(architecture_family) ||
        !nzchar(as.character(architecture_family))) {
      stop("architecture_family must be NULL or one non-empty value.",
           call. = FALSE)
    }
    as.character(architecture_family)
  }
  Serialization <- list(
    ArchitectureFamily=Family,
    Nodes=NodeSet,
    Edges=EdgeTable
  )
  list(
    ArchitectureKey=.stable_hash(Serialization),
    Serialization=Serialization,
    IdentityType=if (include_signs) "node_labelled_signed" else
      "node_labelled_topology"
  )
}
