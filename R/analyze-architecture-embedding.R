# Motif-to-architecture embedding analysis ---------------------------------
# Source after 00-utils.R, detect-architecture.R and
# detect-regulatory-architectures.R.
#
# The analysis maps elementary/composite motif instances onto discovered
# regulator-regulon architectures. It distinguishes exact signed-edge
# containment from unsigned directed-edge containment and node-only overlap.
# It does not infer biological causality or impose node-type restrictions.

.validate_embedding_architectures <- function(x) {
  if (!inherits(x, "reguloop_regulatory_architectures"))
    stop("Each architecture input must be returned by findRegulatoryArchitectures().",
         call.=FALSE)
  ReqA <- c("ArchitectureID", "NRegulators", "NRegulons")
  ReqN <- c("ArchitectureID", "Node", "NodeRole")
  ReqE <- c("ArchitectureID", "Source", "Target", "Sign")
  if (!all(ReqA %in% names(x$Architectures)) ||
      !all(ReqN %in% names(x$Nodes)) ||
      !all(ReqE %in% names(x$Edges)))
    stop("An architecture result is missing required columns.", call.=FALSE)
  invisible(TRUE)
}

.bind_embedding_architectures <- function(architectures) {
  if (inherits(architectures, "reguloop_regulatory_architectures"))
    architectures <- list(architectures)
  if (!is.list(architectures) || !length(architectures))
    stop("architectures must be one discovery result or a non-empty list of results.",
         call.=FALSE)
  invisible(lapply(architectures, .validate_embedding_architectures))
  BindRows <- function(z) {
    z <- Filter(is.data.frame, z)
    if (!length(z)) return(data.frame())
    All <- unique(unlist(lapply(z, names), use.names=FALSE))
    z <- lapply(z, function(d) {
      for (nm in setdiff(All, names(d))) d[[nm]] <- NA
      d <- d[, All, drop=FALSE]
      rownames(d) <- NULL
      d
    })
    do.call(rbind, z)
  }
  A <- BindRows(lapply(architectures, `[[`, "Architectures"))
  N <- BindRows(lapply(architectures, `[[`, "Nodes"))
  E <- BindRows(lapply(architectures, `[[`, "Edges"))
  A <- A[!duplicated(A$ArchitectureID), , drop=FALSE]
  N <- N[N$ArchitectureID %in% A$ArchitectureID, , drop=FALSE]
  E <- E[E$ArchitectureID %in% A$ArchitectureID, , drop=FALSE]
  list(Architectures=A, Nodes=N, Edges=E)
}

.normalise_embedding_sign <- function(x) {
  if (exists(".normalise_sign", mode="function", inherits=TRUE))
    return(.normalise_sign(x))
  x <- tolower(trimws(as.character(x)))
  x[x %in% c("+", "activate", "activating", "positive")] <- "activation"
  x[x %in% c("-", "repress", "repressing", "negative")] <- "repression"
  x[x %in% c("?", "unknown", "unspecified", "na", "")] <- "unknown"
  x[is.na(x)] <- "unknown"
  x
}

.embedding_edge_keys <- function(edges, signed=TRUE) {
  if (!nrow(edges)) return(character())
  if (signed) {
    paste(as.character(edges$Source), as.character(edges$Target),
          .normalise_embedding_sign(edges$Sign), sep="\r")
  } else {
    paste(as.character(edges$Source), as.character(edges$Target), sep="\r")
  }
}

.embedding_key_labels <- function(keys, signed=TRUE) {
  if (!length(keys)) return("")
  paste(vapply(strsplit(keys, "\r", fixed=TRUE), function(z) {
    if (signed) paste0(z[1], "->", z[2], "[", z[3], "]") else
      paste0(z[1], "->", z[2])
  }, character(1)), collapse=";")
}

#' Analyze motif embedding within discovered regulatory architectures
#'
#' @param motifs A reguloop_motif_collection, a motif data.frame containing
#'   MotifID, Nodes and Edges, or a reguloop_architecture_instances object.
#' @param architectures One result from findRegulatoryArchitectures(), or a
#'   list of such results (e.g. results from multiple k-by-m searches).
#' @param compareSigns Logical; when TRUE, full embedding requires signed
#'   directed-edge containment. When FALSE, directed endpoints are compared.
#' @param includePartial Logical; retain motif/architecture pairs with node
#'   overlap even when the motif is not fully embedded. Default TRUE.
#' @return An object with MotifEmbeddings, ArchitectureSummary,
#'   ArchitectureMotifMap, MotifSummary and Parameters.
#' @export
analyzeArchitectureEmbedding <- function(
    motifs,
    architectures,
    compareSigns=TRUE,
    includePartial=TRUE
) {
  if (inherits(motifs, "reguloop_architecture_instances")) {
    Instances <- motifs
  } else {
    Instances <- prepareArchitectureInstances(motifs)
  }
  if (!inherits(Instances, "reguloop_architecture_instances") ||
      !all(c("Instances", "Nodes", "Edges") %in% names(Instances)))
    stop("motifs must be prepared motif instances or accepted by prepareArchitectureInstances().",
         call.=FALSE)
  if (!is.logical(compareSigns) || length(compareSigns) != 1L || is.na(compareSigns))
    stop("compareSigns must be TRUE or FALSE.", call.=FALSE)
  if (!is.logical(includePartial) || length(includePartial) != 1L || is.na(includePartial))
    stop("includePartial must be TRUE or FALSE.", call.=FALSE)

  AX <- .bind_embedding_architectures(architectures)
  MI <- Instances$Instances
  MN <- Instances$Nodes
  ME <- Instances$Edges
  A <- AX$Architectures
  AN <- AX$Nodes
  AE <- AX$Edges

  EmptyEmbeddings <- data.frame(
    MotifID=character(), MotifFamily=character(), ArchitectureID=character(),
    MotifNNodes=integer(), MotifNEdges=integer(), ArchitectureNNodes=integer(),
    ArchitectureNEdges=integer(), NSharedNodes=integer(), SharedNodes=character(),
    NSharedDirectedEdges=integer(), NSharedSignedEdges=integer(),
    SharedDirectedEdges=character(), SharedSignedEdges=character(),
    NodeCoverage=numeric(), EdgeCoverage=numeric(), SignedEdgeCoverage=numeric(),
    IsNodeContained=logical(), IsDirectedEdgeContained=logical(),
    IsSignedEdgeContained=logical(), IsEmbedded=logical(),
    NRoleMatchedNodes=integer(), NRoleMismatchedNodes=integer(),
    MotifRoleComposition=character(), ArchitectureRoleComposition=character(),
    EmbeddingClass=character(), stringsAsFactors=FALSE)

  Rows <- list()
  if (nrow(MI) && nrow(A)) {
    for (i in seq_len(nrow(MI))) {
      MID <- as.character(MI$MotifID[i])
      MNodes <- unique(as.character(MN$Node[MN$MotifID == MID]))
      MEdges <- ME[ME$MotifID == MID, , drop=FALSE]
      MDir <- unique(.embedding_edge_keys(MEdges, signed=FALSE))
      MSigned <- unique(.embedding_edge_keys(MEdges, signed=TRUE))
      MFamily <- if ("MotifFamily" %in% names(MI)) as.character(MI$MotifFamily[i]) else "Unknown"
      MRole <- Instances$RoleAnnotations
      MRole <- MRole[MRole$MotifID == MID, , drop=FALSE]

      for (j in seq_len(nrow(A))) {
        AID <- as.character(A$ArchitectureID[j])
        ANodes <- unique(as.character(AN$Node[AN$ArchitectureID == AID]))
        AEdges <- AE[AE$ArchitectureID == AID, , drop=FALSE]
        ADir <- unique(.embedding_edge_keys(AEdges, signed=FALSE))
        ASigned <- unique(.embedding_edge_keys(AEdges, signed=TRUE))
        SharedNodes <- sort(intersect(MNodes, ANodes))
        SharedDir <- sort(intersect(MDir, ADir))
        SharedSigned <- sort(intersect(MSigned, ASigned))
        NodeContained <- all(MNodes %in% ANodes)
        DirContained <- all(MDir %in% ADir)
        SignedContained <- all(MSigned %in% ASigned)
        Embedded <- NodeContained && if (compareSigns) SignedContained else DirContained
        if (!includePartial && !Embedded) next
        if (!length(SharedNodes) && !Embedded) next

        MNodeRole <- if (nrow(MRole)) setNames(as.character(MRole$Role), MRole$Node) else character()
        ANodeRole <- setNames(as.character(AN$NodeRole[AN$ArchitectureID == AID]),
                              as.character(AN$Node[AN$ArchitectureID == AID]))
        RoleNodes <- intersect(names(MNodeRole), names(ANodeRole))
        RoleMatch <- if (length(RoleNodes)) sum(vapply(RoleNodes, function(z) {
          MR <- tolower(MNodeRole[[z]])
          AR <- tolower(ANodeRole[[z]])
          if (grepl("regulator", MR, fixed=TRUE)) AR == "regulator" else
            if (grepl("regulon|target", MR)) AR == "regulon" else NA
        }, logical(1)), na.rm=TRUE) else 0L
        RoleCompare <- if (length(RoleNodes)) vapply(RoleNodes, function(z) {
          MR <- tolower(MNodeRole[[z]])
          AR <- tolower(ANodeRole[[z]])
          if (grepl("regulator", MR, fixed=TRUE)) AR == "regulator" else
            if (grepl("regulon|target", MR)) AR == "regulon" else NA
        }, logical(1)) else logical()
        RoleCompare <- RoleCompare[!is.na(RoleCompare)]
        RoleMismatch <- sum(!RoleCompare)

        NodeCoverage <- if (length(MNodes)) length(SharedNodes) / length(MNodes) else 0
        EdgeCoverage <- if (length(MDir)) length(SharedDir) / length(MDir) else
          as.numeric(DirContained && NodeContained)
        SignedCoverage <- if (length(MSigned)) length(SharedSigned) / length(MSigned) else
          as.numeric(SignedContained && NodeContained)
        MRoleText <- if (nrow(MRole)) paste(sort(paste(MRole$Node, MRole$Role, sep=":")), collapse=";") else ""
        ARoleText <- paste(sort(paste(AN$Node[AN$ArchitectureID == AID],
          AN$NodeRole[AN$ArchitectureID == AID], sep=":")), collapse=";")
        EClass <- if (Embedded && compareSigns) "fully_embedded_signed" else
          if (Embedded) "fully_embedded_directed" else
          if (NodeContained && DirContained && !SignedContained) "embedded_with_sign_mismatch" else
          if (NodeContained && DirContained) "embedded_directed" else
          if (length(SharedSigned)) "shared_signed_edges" else
          if (length(SharedDir)) "shared_directed_edges" else
          if (length(SharedNodes) >= 2L) "multi_node_overlap" else
          if (length(SharedNodes) == 1L) "single_node_overlap" else "no_overlap"

        Rows[[length(Rows)+1L]] <- data.frame(
          MotifID=MID, MotifFamily=MFamily, ArchitectureID=AID,
          MotifNNodes=length(MNodes), MotifNEdges=nrow(MEdges),
          ArchitectureNNodes=length(ANodes), ArchitectureNEdges=nrow(AEdges),
          NSharedNodes=length(SharedNodes), SharedNodes=paste(SharedNodes, collapse=";"),
          NSharedDirectedEdges=length(SharedDir), NSharedSignedEdges=length(SharedSigned),
          SharedDirectedEdges=.embedding_key_labels(SharedDir, signed=FALSE),
          SharedSignedEdges=.embedding_key_labels(SharedSigned, signed=TRUE),
          NodeCoverage=NodeCoverage, EdgeCoverage=EdgeCoverage,
          SignedEdgeCoverage=SignedCoverage,
          IsNodeContained=NodeContained, IsDirectedEdgeContained=DirContained,
          IsSignedEdgeContained=SignedContained, IsEmbedded=Embedded,
          NRoleMatchedNodes=as.integer(RoleMatch),
          NRoleMismatchedNodes=as.integer(RoleMismatch),
          MotifRoleComposition=MRoleText, ArchitectureRoleComposition=ARoleText,
          EmbeddingClass=EClass, stringsAsFactors=FALSE)
      }
    }
  }
  Embeddings <- if (length(Rows)) do.call(rbind, Rows) else EmptyEmbeddings
  if (nrow(Embeddings)) {
    Embeddings <- Embeddings[order(Embeddings$ArchitectureID,
      !Embeddings$IsEmbedded, -Embeddings$SignedEdgeCoverage,
      -Embeddings$NodeCoverage, Embeddings$MotifID), , drop=FALSE]
    rownames(Embeddings) <- NULL
  }

  if (nrow(Embeddings)) {
    MapRows <- lapply(split(Embeddings, Embeddings$ArchitectureID), function(z) {
      Embedded <- z[z$IsEmbedded, , drop=FALSE]
      data.frame(ArchitectureID=z$ArchitectureID[1],
        NOverlappingMotifs=nrow(z), NEmbeddedMotifs=nrow(Embedded),
        EmbeddedMotifs=paste(sort(unique(Embedded$MotifID)), collapse=";"),
        EmbeddedMotifFamilies=paste(sort(unique(Embedded$MotifFamily)), collapse=";"),
        NEmbeddedMotifFamilies=length(unique(Embedded$MotifFamily)),
        NDistinctEmbeddedMotifNodes=length(unique(unlist(strsplit(
          Embedded$SharedNodes[nzchar(Embedded$SharedNodes)], ";", fixed=TRUE)))),
        stringsAsFactors=FALSE)
    })
    ArchitectureMotifMap <- do.call(rbind, MapRows)
    rownames(ArchitectureMotifMap) <- NULL
  } else {
    ArchitectureMotifMap <- data.frame(ArchitectureID=character(),
      NOverlappingMotifs=integer(), NEmbeddedMotifs=integer(),
      EmbeddedMotifs=character(), EmbeddedMotifFamilies=character(),
      NEmbeddedMotifFamilies=integer(), NDistinctEmbeddedMotifNodes=integer(),
      stringsAsFactors=FALSE)
  }

  if (nrow(Embeddings)) {
    FamRows <- lapply(split(Embeddings, Embeddings$MotifFamily), function(z) {
      data.frame(MotifFamily=z$MotifFamily[1], NMotifs=length(unique(z$MotifID)),
        NArchitecturesOverlapped=length(unique(z$ArchitectureID)),
        NArchitecturesEmbedded=sum(vapply(split(z, z$MotifID), function(q)
          any(q$IsEmbedded), logical(1))),
        stringsAsFactors=FALSE)
    })
    MotifSummary <- do.call(rbind, FamRows)
    rownames(MotifSummary) <- NULL
    MotifSummary <- MotifSummary[order(-MotifSummary$NArchitecturesEmbedded,
      -MotifSummary$NMotifs, MotifSummary$MotifFamily), , drop=FALSE]
  } else {
    MotifSummary <- data.frame(MotifFamily=character(), NMotifs=integer(),
      NArchitecturesOverlapped=integer(), NArchitecturesEmbedded=integer(),
      stringsAsFactors=FALSE)
  }

  if (nrow(Embeddings)) {
    ArchitectureSummary <- do.call(rbind, lapply(split(Embeddings,
      Embeddings$ArchitectureID), function(z) {
        Full <- z[z$IsEmbedded, , drop=FALSE]
        data.frame(ArchitectureID=z$ArchitectureID[1],
          NMotifsOverlapping=nrow(z), NMotifsEmbedded=nrow(Full),
          EmbeddedFFL=sum(Full$MotifFamily %in% c("FFL", "FeedForwardLoop")),
          EmbeddedFBL=sum(Full$MotifFamily %in% c("FBL", "FeedbackLoop")),
          NEmbeddedMotifFamilies=length(unique(Full$MotifFamily)),
          NDistinctEmbeddedMotifNodes=length(unique(unlist(strsplit(
            Full$SharedNodes[nzchar(Full$SharedNodes)], ";", fixed=TRUE)))),
          stringsAsFactors=FALSE)
      }))
    rownames(ArchitectureSummary) <- NULL
  } else {
    ArchitectureSummary <- data.frame(ArchitectureID=character(),
      NMotifsOverlapping=integer(), NMotifsEmbedded=integer(),
      EmbeddedFFL=integer(), EmbeddedFBL=integer(),
      NEmbeddedMotifFamilies=integer(), NDistinctEmbeddedMotifNodes=integer(),
      stringsAsFactors=FALSE)
  }

  structure(list(MotifEmbeddings=Embeddings,
    ArchitectureSummary=ArchitectureSummary,
    ArchitectureMotifMap=ArchitectureMotifMap,
    MotifSummary=MotifSummary,
    Parameters=list(compareSigns=compareSigns, includePartial=includePartial,
      NMotifInstances=nrow(MI), NArchitectures=nrow(A))),
    class="reguloop_architecture_embedding")
}

#' Summarize motif embedding classes
#' @param embedding Result from analyzeArchitectureEmbedding().
#' @export
summarizeArchitectureEmbedding <- function(embedding) {
  if (!inherits(embedding, "reguloop_architecture_embedding"))
    stop("embedding must be returned by analyzeArchitectureEmbedding().", call.=FALSE)
  x <- embedding$MotifEmbeddings
  if (!nrow(x)) return(data.frame(EmbeddingClass=character(), NPairs=integer(),
                                  stringsAsFactors=FALSE))
  Out <- as.data.frame(table(x$EmbeddingClass), stringsAsFactors=FALSE)
  names(Out) <- c("EmbeddingClass", "NPairs")
  Out <- Out[Out$NPairs > 0, , drop=FALSE]
  Out[order(-Out$NPairs, Out$EmbeddingClass), , drop=FALSE]
}

#' Extract motif embeddings for one architecture
#' @param embedding Result from analyzeArchitectureEmbedding().
#' @param architectureID One architecture identifier.
#' @param embeddedOnly Return only fully embedded motifs; default FALSE.
#' @export
getArchitectureMotifs <- function(embedding, architectureID,
                                  embeddedOnly=FALSE) {
  if (!inherits(embedding, "reguloop_architecture_embedding"))
    stop("embedding must be returned by analyzeArchitectureEmbedding().", call.=FALSE)
  if (length(architectureID) != 1L || is.na(architectureID) ||
      !nzchar(as.character(architectureID)))
    stop("architectureID must be one non-empty identifier.", call.=FALSE)
  if (!is.logical(embeddedOnly) || length(embeddedOnly) != 1L || is.na(embeddedOnly))
    stop("embeddedOnly must be TRUE or FALSE.", call.=FALSE)
  x <- embedding$MotifEmbeddings
  x <- x[x$ArchitectureID == as.character(architectureID), , drop=FALSE]
  if (embeddedOnly) x <- x[x$IsEmbedded, , drop=FALSE]
  x
}
