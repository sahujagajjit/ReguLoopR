# Pairwise relationships among discovered regulatory architectures.
# Source after 00-utils.R and detect-regulatory-architectures.R.

.validate_architecture_result <- function(x) {
  if (!inherits(x, "reguloop_regulatory_architectures"))
    stop("Each input must be returned by findRegulatoryArchitectures().", call.=FALSE)
  if (!all(c("ArchitectureID", "NRegulators", "NRegulons") %in% names(x$Architectures)) ||
      !all(c("ArchitectureID", "Node", "NodeRole") %in% names(x$Nodes)) ||
      !all(c("ArchitectureID", "Source", "Target", "Sign", "EdgeClass") %in% names(x$Edges)))
    stop("An architecture result is missing required columns.", call.=FALSE)
  invisible(TRUE)
}

.bind_architecture_results <- function(architectures) {
  if (inherits(architectures, "reguloop_regulatory_architectures")) architectures <- list(architectures)
  if (!is.list(architectures) || !length(architectures))
    stop("architectures must be one discovery result or a non-empty list of results.", call.=FALSE)
  invisible(lapply(architectures, .validate_architecture_result))
  BindRowsByName <- function(tables) {
    tables <- Filter(is.data.frame, tables)
    if (!length(tables)) return(data.frame())
    AllColumns <- unique(unlist(lapply(tables, names), use.names=FALSE))
    Aligned <- lapply(tables, function(z) {
      for (nm in setdiff(AllColumns, names(z))) z[[nm]] <- NA
      z <- z[, AllColumns, drop=FALSE]; rownames(z) <- NULL; z
    })
    Out <- do.call(rbind, Aligned); rownames(Out) <- NULL; Out
  }
  A <- BindRowsByName(lapply(architectures, `[[`, "Architectures"))
  N <- BindRowsByName(lapply(architectures, `[[`, "Nodes"))
  E <- BindRowsByName(lapply(architectures, `[[`, "Edges"))
  A <- A[!duplicated(A$ArchitectureID), , drop=FALSE]
  N <- N[N$ArchitectureID %in% A$ArchitectureID, , drop=FALSE]
  E <- E[E$ArchitectureID %in% A$ArchitectureID, , drop=FALSE]
  list(Architectures=A, Nodes=N, Edges=E)
}

.architecture_edge_keys <- function(edges, includeSigns=TRUE) {
  if (!nrow(edges)) return(character())
  Sign <- if (includeSigns) .normalise_sign(edges$Sign) else rep("*", nrow(edges))
  unique(paste(as.character(edges$Source), as.character(edges$Target), Sign, sep="\r"))
}

.edge_sign_sets <- function(edges) {
  if (!nrow(edges)) return(list())
  Pair <- paste(as.character(edges$Source), as.character(edges$Target), sep="\r")
  Sign <- .normalise_sign(edges$Sign)
  Keys <- unique(Pair)
  Out <- lapply(Keys, function(k) sort(unique(Sign[Pair == k])))
  names(Out) <- Keys
  Out
}

.edge_pair_labels <- function(keys) {
  if (!length(keys)) return("")
  paste(vapply(strsplit(keys, "\r", fixed=TRUE), function(z) paste(z[1:2], collapse="->"), character(1)), collapse=";")
}

.signed_edge_labels <- function(keys) {
  if (!length(keys)) return("")
  paste(vapply(strsplit(keys, "\r", fixed=TRUE), function(z) paste0(z[1], "->", z[2], "[", z[3], "]"), character(1)), collapse=";")
}

#' Analyze pairwise relationships among regulatory architectures
#' @param architectures One result from findRegulatoryArchitectures(), or a list of such results.
#' @param nodeAnnotations Optional data.frame with Node and NodeType columns.
#' @param includeDisjoint Include pairs with no shared nodes; default FALSE.
#' @param compareSigns Distinguish activation and repression in identity/nesting comparisons.
#' @return Pairwise Relationships, ArchitectureAnnotations, and Parameters.
#' @export
analyzeArchitectureRelationships <- function(architectures, nodeAnnotations=NULL,
                                             includeDisjoint=FALSE, compareSigns=TRUE) {
  X <- .bind_architecture_results(architectures)
  if (length(includeDisjoint) != 1L || is.na(includeDisjoint) || !is.logical(includeDisjoint))
    stop("includeDisjoint must be TRUE or FALSE.", call.=FALSE)
  if (length(compareSigns) != 1L || is.na(compareSigns) || !is.logical(compareSigns))
    stop("compareSigns must be TRUE or FALSE.", call.=FALSE)
  if (!is.null(nodeAnnotations)) {
    if (!is.data.frame(nodeAnnotations) || !all(c("Node", "NodeType") %in% names(nodeAnnotations)))
      stop("nodeAnnotations must be a data.frame with Node and NodeType columns.", call.=FALSE)
    nodeAnnotations <- nodeAnnotations[, c("Node", "NodeType"), drop=FALSE]
    nodeAnnotations$Node <- as.character(nodeAnnotations$Node)
    nodeAnnotations$NodeType <- as.character(nodeAnnotations$NodeType)
    if (anyNA(nodeAnnotations$Node) || anyNA(nodeAnnotations$NodeType) ||
        any(!nzchar(nodeAnnotations$Node)) || any(!nzchar(nodeAnnotations$NodeType)))
      stop("Node and NodeType annotations must be non-missing and non-empty.", call.=FALSE)
    if (anyDuplicated(nodeAnnotations$Node))
      stop("Each node must have one NodeType annotation in this version.", call.=FALSE)
  }
  A <- X$Architectures; N <- X$Nodes; E <- X$Edges
  EmptyRel <- data.frame(
    Architecture1=character(), Architecture2=character(), NNodes1=integer(), NNodes2=integer(),
    NSharedNodes=integer(), SharedNodes=character(), NSharedEdges=integer(),
    NSharedSignedEdges=integer(), SharedEdges=character(), SharedSignedEdges=character(),
    NSharedEdgesSameSign=integer(), NSharedEdgesWithConflictingSigns=integer(),
    NSharedEdgesWithSignSetMismatch=integer(), ConflictingSignEdges=character(),
    SignSetMismatchEdges=character(), NRoleMatchedNodes=integer(), NRoleMismatchedNodes=integer(),
    IsArchitecture1SubgraphOf2=logical(), IsArchitecture2SubgraphOf1=logical(),
    RelationshipClass=character(), stringsAsFactors=FALSE)

  AnnotationRows <- list()
  if (!is.null(nodeAnnotations)) for (i in seq_len(nrow(A))) {
    ID <- A$ArchitectureID[i]; ni <- N[N$ArchitectureID == ID, , drop=FALSE]
    ai <- merge(ni, nodeAnnotations, by="Node", all.x=TRUE, sort=FALSE)
    ai <- ai[match(ni$Node, ai$Node), , drop=FALSE]
    Types <- ifelse(is.na(ai$NodeType), "Unannotated", ai$NodeType)
    AnnotationRows[[i]] <- data.frame(ArchitectureID=ID,
      RegulatorNodeTypes=paste(sort(unique(Types[ni$NodeRole == "Regulator"])), collapse=";"),
      RegulonNodeTypes=paste(sort(unique(Types[ni$NodeRole == "Regulon"])), collapse=";"),
      NodeTypeComposition=paste(sort(paste(ai$Node, Types, sep=":")), collapse=";"),
      NAnnotatedNodes=sum(!is.na(ai$NodeType)), NUnannotatedNodes=sum(is.na(ai$NodeType)),
      stringsAsFactors=FALSE)
  }
  ArchitectureAnnotations <- if (length(AnnotationRows)) do.call(rbind, AnnotationRows) else
    data.frame(ArchitectureID=character(), RegulatorNodeTypes=character(), RegulonNodeTypes=character(),
      NodeTypeComposition=character(), NAnnotatedNodes=integer(), NUnannotatedNodes=integer(), stringsAsFactors=FALSE)
  if (nrow(A) < 2L) return(structure(list(Relationships=EmptyRel,
    ArchitectureAnnotations=ArchitectureAnnotations,
    Parameters=list(includeDisjoint=includeDisjoint, compareSigns=compareSigns)),
    class="reguloop_architecture_relationships"))

  Pairs <- utils::combn(A$ArchitectureID, 2L, simplify=FALSE); Rows <- list()
  for (p in Pairs) {
    ID1 <- p[1L]; ID2 <- p[2L]
    N1 <- N[N$ArchitectureID == ID1, , drop=FALSE]; N2 <- N[N$ArchitectureID == ID2, , drop=FALSE]
    E1 <- E[E$ArchitectureID == ID1, , drop=FALSE]; E2 <- E[E$ArchitectureID == ID2, , drop=FALSE]
    Nodes1 <- unique(as.character(N1$Node)); Nodes2 <- unique(as.character(N2$Node))
    SharedNodes <- sort(intersect(Nodes1, Nodes2))
    if (!includeDisjoint && !length(SharedNodes)) next
    U1 <- .architecture_edge_keys(E1, FALSE); U2 <- .architecture_edge_keys(E2, FALSE)
    S1 <- .architecture_edge_keys(E1, TRUE); S2 <- .architecture_edge_keys(E2, TRUE)
    SharedU <- sort(intersect(U1, U2)); SharedS <- sort(intersect(S1, S2))
    SS1 <- .edge_sign_sets(E1); SS2 <- .edge_sign_sets(E2)
    SharedPairKeys <- intersect(names(SS1), names(SS2))
    SameSignKeys <- SharedPairKeys[vapply(SharedPairKeys, function(k) length(intersect(SS1[[k]], SS2[[k]])) > 0L, logical(1))]
    ConflictingKeys <- SharedPairKeys[vapply(SharedPairKeys, function(k) length(intersect(SS1[[k]], SS2[[k]])) == 0L, logical(1))]
    MismatchKeys <- SharedPairKeys[vapply(SharedPairKeys, function(k) !setequal(SS1[[k]], SS2[[k]]), logical(1))]
    Role1 <- as.character(N1$NodeRole[match(SharedNodes, N1$Node)])
    Role2 <- as.character(N2$NodeRole[match(SharedNodes, N2$Node)])
    NRoleMatched <- sum(Role1 == Role2, na.rm=TRUE); NRoleMismatch <- sum(Role1 != Role2, na.rm=TRUE)
    NodeSubset1 <- all(Nodes1 %in% Nodes2); NodeSubset2 <- all(Nodes2 %in% Nodes1)
    C1 <- if (compareSigns) S1 else U1; C2 <- if (compareSigns) S2 else U2
    EdgeSubset1 <- all(C1 %in% C2); EdgeSubset2 <- all(C2 %in% C1)
    Sub1 <- NodeSubset1 && EdgeSubset1 && (length(Nodes1) < length(Nodes2) || length(C1) < length(C2))
    Sub2 <- NodeSubset2 && EdgeSubset2 && (length(Nodes2) < length(Nodes1) || length(C2) < length(C1))
    SameNodeSet <- NodeSubset1 && NodeSubset2; SameEdgeSet <- EdgeSubset1 && EdgeSubset2
    SameRoles <- SameNodeSet && all(Role1 == Role2); Exact <- SameNodeSet && SameEdgeSet
    ExactMatch <- Exact && SameRoles
    RelClass <- if (ExactMatch && compareSigns) "exact_architecture_match" else
      if (ExactMatch) "exact_unsigned_architecture_match" else
      if (Exact && !SameRoles && compareSigns) "exact_subgraph_different_roles" else
      if (Exact && !SameRoles) "exact_unsigned_subgraph_different_roles" else
      if (Sub1) "architecture1_nested_in_2" else if (Sub2) "architecture2_nested_in_1" else
      if (compareSigns && length(MismatchKeys) && length(SharedS)) "shared_edges_mixed_sign_sets" else
      if (compareSigns && length(ConflictingKeys) && !length(SameSignKeys)) "shared_edges_different_signs" else
      if (compareSigns && length(SharedS)) "shared_signed_edges" else
      if (compareSigns && length(MismatchKeys)) "shared_edges_mixed_sign_sets" else
      if (length(SharedU)) "shared_directed_edges" else
      if (!length(SharedNodes)) "disjoint" else if (length(SharedNodes) >= 2L) "multi_node_overlap" else "single_node_overlap"
    Rows[[length(Rows)+1L]] <- data.frame(
      Architecture1=ID1, Architecture2=ID2, NNodes1=length(Nodes1), NNodes2=length(Nodes2),
      NSharedNodes=length(SharedNodes), SharedNodes=paste(SharedNodes, collapse=";"),
      NSharedEdges=length(SharedU), NSharedSignedEdges=length(SharedS),
      SharedEdges=.edge_pair_labels(SharedU), SharedSignedEdges=.signed_edge_labels(SharedS),
      NSharedEdgesSameSign=length(SameSignKeys),
      NSharedEdgesWithConflictingSigns=length(ConflictingKeys),
      NSharedEdgesWithSignSetMismatch=length(MismatchKeys),
      ConflictingSignEdges=.edge_pair_labels(ConflictingKeys),
      SignSetMismatchEdges=.edge_pair_labels(MismatchKeys),
      NRoleMatchedNodes=NRoleMatched, NRoleMismatchedNodes=NRoleMismatch,
      IsArchitecture1SubgraphOf2=Sub1, IsArchitecture2SubgraphOf1=Sub2,
      RelationshipClass=RelClass, stringsAsFactors=FALSE)
  }
  Relationships <- if (length(Rows)) do.call(rbind, Rows) else EmptyRel
  if (nrow(Relationships)) {
    Relationships <- Relationships[order(-Relationships$NSharedSignedEdges, -Relationships$NSharedEdges,
      -Relationships$NSharedNodes, Relationships$Architecture1, Relationships$Architecture2), , drop=FALSE]
    rownames(Relationships) <- NULL
  }
  structure(list(Relationships=Relationships, ArchitectureAnnotations=ArchitectureAnnotations,
    Parameters=list(includeDisjoint=includeDisjoint, compareSigns=compareSigns)),
    class="reguloop_architecture_relationships")
}

#' Summarize architecture relationship classes
#' @param relationships Result from analyzeArchitectureRelationships().
#' @export
summarizeArchitectureRelationships <- function(relationships) {
  if (!inherits(relationships, "reguloop_architecture_relationships"))
    stop("relationships must be returned by analyzeArchitectureRelationships().", call.=FALSE)
  x <- relationships$Relationships
  if (!nrow(x)) return(data.frame(RelationshipClass=character(), NPairs=integer(), stringsAsFactors=FALSE))
  Out <- as.data.frame(table(x$RelationshipClass), stringsAsFactors=FALSE)
  names(Out) <- c("RelationshipClass", "NPairs")
  Out <- Out[Out$NPairs > 0, , drop=FALSE]
  Out[order(-Out$NPairs, Out$RelationshipClass), , drop=FALSE]
}

#' Extract all pairwise relationships involving one architecture
#' @param relationships Result from analyzeArchitectureRelationships().
#' @param architectureID One architecture identifier.
#' @export
getArchitectureRelationships <- function(relationships, architectureID) {
  if (!inherits(relationships, "reguloop_architecture_relationships"))
    stop("relationships must be returned by analyzeArchitectureRelationships().", call.=FALSE)
  if (length(architectureID) != 1L || is.na(architectureID) || !nzchar(architectureID))
    stop("architectureID must be one non-empty identifier.", call.=FALSE)
  x <- relationships$Relationships
  x[x$Architecture1 == architectureID | x$Architecture2 == architectureID, , drop=FALSE]
}
