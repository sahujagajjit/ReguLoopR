# Generalized regulator-regulon architecture discovery --------------------
# Source after 00-utils.R, import.R and detect-architecture.R.
# The detector is node-type agnostic. If candidate node sets are omitted,
# all network nodes are considered for both roles, with disjoint role
# assignments within each architecture. Such roles are topological hypotheses,
# not biological annotations.

#' Discover generalized regulator-regulon architectures
#'
#' @param network A ReguLoopR network accepted by .validate_network().
#' @param nRegulators Optional exact number of regulators. If NULL, sizes
#'   from 1 through the candidate regulator pool are considered.
#' @param nRegulons Optional exact number of regulons. If NULL, sizes
#'   from 1 through the candidate regulon pool are considered.
#' @param regulators Optional candidate regulator-node IDs. NULL uses all
#'   network nodes as candidates.
#' @param regulons Optional candidate regulon-node IDs. NULL uses all
#'   network nodes as candidates.
#' @param minRegulatorDegree Minimum number of distinct regulons targeted by
#'   each regulator in relaxed mode.
#' @param minRegulonDegree Minimum number of distinct regulators targeting
#'   each regulon in relaxed mode.
#' @param includeAutoregulation Include self-loops on selected nodes.
#' @param includeRegulatorInteractions Include directed edges between
#'   distinct selected regulators.
#' @param includeRegulonInteractions Include directed edges between distinct
#'   selected regulons.
#' @param includeSigns Include signs in architecture identity.
#' @param architectureMode One of "complete", "connected", "participating"
#'   or "relaxed". complete requires all regulator-to-regulon edges;
#'   connected requires the full selected graph to be weakly connected;
#'   participating requires every selected node to have at least one
#'   regulator-to-regulon edge; relaxed applies the specified cross-group
#'   degree thresholds.
#' @param maxCandidates Maximum candidate regulator-set x regulon-set pairs
#'   to examine.
#' @return An object with Architecture, Nodes, Edges, Parameters and
#'   CandidateCount components.
#' @export
findRegulatoryArchitectures <- function(
    network,
    nRegulators=NULL,
    nRegulons=NULL,
    regulators=NULL,
    regulons=NULL,
    minRegulatorDegree=1L,
    minRegulonDegree=1L,
    includeAutoregulation=TRUE,
    includeRegulatorInteractions=TRUE,
    includeRegulonInteractions=TRUE,
    includeSigns=TRUE,
    architectureMode=c("complete", "connected", "participating", "relaxed"),
    maxCandidates=100000L
) {
  network <- .validate_network(network)
  architectureMode <- match.arg(architectureMode)

  CheckPositiveInteger <- function(x, name, allowNull=TRUE) {
    if (is.null(x) && allowNull) return(invisible(NULL))
    if (length(x) != 1L || is.na(x) || !is.numeric(x) ||
        x < 1 || x != as.integer(x)) {
      stop(name, " must be NULL or one positive integer.", call.=FALSE)
    }
    invisible(NULL)
  }
  CheckLogical <- function(x, name) {
    if (length(x) != 1L || is.na(x) || !is.logical(x)) {
      stop(name, " must be one non-missing logical value.", call.=FALSE)
    }
  }
  CheckPositiveInteger(nRegulators, "nRegulators")
  CheckPositiveInteger(nRegulons, "nRegulons")
  CheckPositiveInteger(minRegulatorDegree, "minRegulatorDegree", FALSE)
  CheckPositiveInteger(minRegulonDegree, "minRegulonDegree", FALSE)
  CheckPositiveInteger(maxCandidates, "maxCandidates", FALSE)
  CheckLogical(includeAutoregulation, "includeAutoregulation")
  CheckLogical(includeRegulatorInteractions, "includeRegulatorInteractions")
  CheckLogical(includeRegulonInteractions, "includeRegulonInteractions")
  CheckLogical(includeSigns, "includeSigns")

  e <- as.data.frame(network, stringsAsFactors=FALSE)
  if (!all(c("Source", "Target", "Sign") %in% names(e))) {
    stop("The network must contain Source, Target and Sign columns.",
         call.=FALSE)
  }
  e <- e[, c("Source", "Target", "Sign"), drop=FALSE]
  e$Source <- as.character(e$Source)
  e$Target <- as.character(e$Target)
  e$Sign <- .normalise_sign(e$Sign)
  e <- e[!is.na(e$Source) & !is.na(e$Target) &
           nzchar(e$Source) & nzchar(e$Target), , drop=FALSE]
  e <- unique(e)
  rownames(e) <- NULL

  EmptyArchitectures <- data.frame(
    ArchitectureID=character(), ArchitectureKey=character(),
    ArchitectureType=character(), Regulators=character(),
    Regulons=character(), Nodes=character(), NNodes=integer(),
    NEdges=integer(), NUniqueEdges=integer(), NRegulators=integer(),
    NRegulons=integer(), NCrossEdges=integer(),
    NRegulatorInteractions=integer(), NRegulonInteractions=integer(),
    NAutoregulatoryEdges=integer(), NComponents=integer(),
    IsWeaklyConnected=logical(), CrossEdgeDensity=numeric(),
    ArchitectureDensity=numeric(), SignClass=character(),
    stringsAsFactors=FALSE
  )
  EmptyNodes <- data.frame(ArchitectureID=character(), Node=character(),
    NodeRole=character(), stringsAsFactors=FALSE)
  EmptyEdges <- data.frame(ArchitectureID=character(), Source=character(),
    Target=character(), Sign=character(), SignSymbol=character(),
    EdgeClass=character(), stringsAsFactors=FALSE)
  EmptyResult <- function(CandidateCount=0L) structure(
    list(Architectures=EmptyArchitectures, Nodes=EmptyNodes, Edges=EmptyEdges,
      Parameters=list(nRegulators=nRegulators, nRegulons=nRegulons,
        regulators=regulators, regulons=regulons,
        minRegulatorDegree=minRegulatorDegree,
        minRegulonDegree=minRegulonDegree,
        includeAutoregulation=includeAutoregulation,
        includeRegulatorInteractions=includeRegulatorInteractions,
        includeRegulonInteractions=includeRegulonInteractions,
        includeSigns=includeSigns, architectureMode=architectureMode,
        maxCandidates=maxCandidates),
      CandidateCount=as.integer(CandidateCount)),
    class="reguloop_regulatory_architectures"
  )
  if (!nrow(e)) return(EmptyResult())

  AllNodes <- sort(unique(c(e$Source, e$Target)))
  ValidateNodeSet <- function(x, name) {
    if (is.null(x)) return(AllNodes)
    x <- unique(as.character(x))
    if (!length(x) || anyNA(x) || any(!nzchar(x))) {
      stop(name, " must be NULL or a non-empty vector of node IDs.",
           call.=FALSE)
    }
    Missing <- setdiff(x, AllNodes)
    if (length(Missing)) stop("Unknown ", name, " node(s): ",
      paste(Missing, collapse=", "), call.=FALSE)
    sort(x)
  }
  RegulatorCandidates <- ValidateNodeSet(regulators, "regulators")
  RegulonCandidates <- ValidateNodeSet(regulons, "regulons")

  RegSizes <- if (is.null(nRegulators)) seq_along(RegulatorCandidates) else
    as.integer(nRegulators)
  TargetSizes <- if (is.null(nRegulons)) seq_along(RegulonCandidates) else
    as.integer(nRegulons)
  RegSizes <- intersect(RegSizes, seq_along(RegulatorCandidates))
  TargetSizes <- intersect(TargetSizes, seq_along(RegulonCandidates))
  if (!length(RegSizes) || !length(TargetSizes)) return(EmptyResult())

  NRegSets <- sum(vapply(RegSizes, function(z)
    choose(length(RegulatorCandidates), z), numeric(1)))
  NTargetSets <- sum(vapply(TargetSizes, function(z)
    choose(length(RegulonCandidates), z), numeric(1)))
  EstimatedCandidates <- NRegSets * NTargetSets
  if (!is.finite(EstimatedCandidates) || EstimatedCandidates > maxCandidates) {
    stop("Estimated candidate combinations (", format(EstimatedCandidates,
      scientific=FALSE), ") exceed maxCandidates=", maxCandidates,
      ". Restrict candidate nodes or architecture sizes, or increase maxCandidates.",
      call.=FALSE)
  }

  RegSets <- unlist(lapply(RegSizes, function(z)
    utils::combn(RegulatorCandidates, z, simplify=FALSE)), recursive=FALSE)
  TargetSets <- unlist(lapply(TargetSizes, function(z)
    utils::combn(RegulonCandidates, z, simplify=FALSE)), recursive=FALSE)

  # Count weakly connected components using undirected reachability. This
  # avoids adding a mandatory igraph dependency to the detector.
  CountWeakComponents <- function(nodes, edges) {
    if (!length(nodes)) return(0L)
    Adj <- setNames(vector("list", length(nodes)), nodes)
    if (nrow(edges)) {
      for (i in seq_len(nrow(edges))) {
        a <- edges$Source[i]
        b <- edges$Target[i]
        if (a != b) {
          Adj[[a]] <- unique(c(Adj[[a]], b))
          Adj[[b]] <- unique(c(Adj[[b]], a))
        }
      }
    }
    Visited <- setNames(rep(FALSE, length(nodes)), nodes)
    NComp <- 0L
    for (start in nodes) {
      if (Visited[[start]]) next
      NComp <- NComp + 1L
      Queue <- start
      Visited[[start]] <- TRUE
      while (length(Queue)) {
        current <- Queue[1L]
        Queue <- Queue[-1L]
        Neighbours <- Adj[[current]]
        NewNodes <- Neighbours[!Visited[Neighbours]]
        if (length(NewNodes)) {
          Visited[NewNodes] <- TRUE
          Queue <- c(Queue, NewNodes)
        }
      }
    }
    NComp
  }

  ArchitectureRows <- list()
  NodeRows <- list()
  EdgeRows <- list()
  Seen <- character()
  ArchitectureIndex <- 0L
  CandidateCount <- 0L

  for (RegSet in RegSets) {
    for (TargetSet in TargetSets) {
      if (length(intersect(RegSet, TargetSet))) next
      CandidateCount <- CandidateCount + 1L
      Cross <- e[e$Source %in% RegSet & e$Target %in% TargetSet,
                 , drop=FALSE]
      if (!nrow(Cross)) next

      # Degree is based on distinct directed node pairs, not sign-specific
      # duplicate records.
      CrossPairs <- unique(Cross[, c("Source", "Target"), drop=FALSE])
      RegDegree <- vapply(RegSet, function(z)
        sum(CrossPairs$Source == z), integer(1))
      TargetDegree <- vapply(TargetSet, function(z)
        sum(CrossPairs$Target == z), integer(1))

      SelectedNodes <- c(RegSet, TargetSet)
      Internal <- e[e$Source %in% SelectedNodes &
                      e$Target %in% SelectedNodes, , drop=FALSE]
      IsLoop <- Internal$Source == Internal$Target
      IsRegReg <- Internal$Source %in% RegSet &
        Internal$Target %in% RegSet & !IsLoop
      IsTargetTarget <- Internal$Source %in% TargetSet &
        Internal$Target %in% TargetSet & !IsLoop
      Keep <- (!IsLoop | includeAutoregulation) &
        (!IsRegReg | includeRegulatorInteractions) &
        (!IsTargetTarget | includeRegulonInteractions)
      Internal <- Internal[Keep, , drop=FALSE]
      if (!nrow(Internal)) next

      Internal$EdgeClass <- ifelse(
        Internal$Source == Internal$Target, "Autoregulation",
        ifelse(Internal$Source %in% RegSet & Internal$Target %in% TargetSet,
          "RegulatorToRegulon",
          ifelse(Internal$Source %in% RegSet & Internal$Target %in% RegSet,
            "RegulatorInteraction",
            ifelse(Internal$Source %in% TargetSet &
                     Internal$Target %in% TargetSet,
              "RegulonInteraction", "Other")))
      )
      Internal <- unique(Internal)
      Internal <- Internal[order(Internal$Source, Internal$Target,
                                 Internal$Sign), , drop=FALSE]
      rownames(Internal) <- NULL

      # All modes require observed cross-group regulatory evidence.
      Pass <- switch(architectureMode,
        complete=all(RegDegree == length(TargetSet)) &&
          all(TargetDegree == length(RegSet)),
        connected=CountWeakComponents(SelectedNodes, Internal) == 1L,
        participating=all(RegDegree >= 1L) && all(TargetDegree >= 1L),
        relaxed=all(RegDegree >= minRegulatorDegree) &&
          all(TargetDegree >= minRegulonDegree)
      )
      if (!Pass) next

      UniquePairs <- unique(Internal[, c("Source", "Target"), drop=FALSE])
      NUniqueEdges <- nrow(UniquePairs)
      NComponents <- CountWeakComponents(SelectedNodes, Internal)
      IsWeaklyConnected <- NComponents == 1L
      NCrossPairs <- nrow(unique(Internal[
        Internal$EdgeClass == "RegulatorToRegulon",
        c("Source", "Target"), drop=FALSE]))
      NRegRegPairs <- nrow(unique(Internal[
        Internal$EdgeClass == "RegulatorInteraction",
        c("Source", "Target"), drop=FALSE]))
      NTargetTargetPairs <- nrow(unique(Internal[
        Internal$EdgeClass == "RegulonInteraction",
        c("Source", "Target"), drop=FALSE]))
      NLoopPairs <- nrow(unique(Internal[
        Internal$EdgeClass == "Autoregulation",
        c("Source", "Target"), drop=FALSE]))

      # Density denominator reflects the directed edge classes enabled by
      # the user's switches. Cross-group edges are regulator -> regulon only.
      PossibleEdges <- length(RegSet) * length(TargetSet)
      if (includeRegulatorInteractions)
        PossibleEdges <- PossibleEdges + length(RegSet) * (length(RegSet) - 1L)
      if (includeRegulonInteractions)
        PossibleEdges <- PossibleEdges + length(TargetSet) * (length(TargetSet) - 1L)
      if (includeAutoregulation) PossibleEdges <- PossibleEdges + length(SelectedNodes)
      ArchitectureDensity <- if (PossibleEdges > 0)
        NUniqueEdges / PossibleEdges else NA_real_
      CrossEdgeDensity <- NCrossPairs / (length(RegSet) * length(TargetSet))

      KeyResult <- makeArchitectureKey(nodes=SelectedNodes, edges=Internal,
        architecture_family="RegulatorRegulon", include_signs=includeSigns)
      Key <- .stable_hash(list(
        ArchitectureFamily="RegulatorRegulon",
        Regulators=sort(RegSet), Regulons=sort(TargetSet),
        Graph=KeyResult$Serialization
      ))
      if (Key %in% Seen) next
      Seen <- c(Seen, Key)
      ArchitectureIndex <- ArchitectureIndex + 1L
      ArchitectureID <- paste0("RRA_", substr(Key, 1L, 12L))

      Signs <- Internal$Sign
      SignClass <- if (any(Signs == "unknown")) "unknown" else if
        (all(Signs == "activation")) "all_positive" else if
        (all(Signs == "repression")) "all_negative" else "mixed"

      ArchitectureRows[[ArchitectureIndex]] <- data.frame(
        ArchitectureID=ArchitectureID, ArchitectureKey=Key,
        ArchitectureType="RegulatorRegulon",
        Regulators=paste(sort(RegSet), collapse=";"),
        Regulons=paste(sort(TargetSet), collapse=";"),
        Nodes=paste(sort(SelectedNodes), collapse=";"),
        NNodes=length(SelectedNodes), NEdges=nrow(Internal),
        NUniqueEdges=NUniqueEdges, NRegulators=length(RegSet),
        NRegulons=length(TargetSet), NCrossEdges=NCrossPairs,
        NRegulatorInteractions=NRegRegPairs,
        NRegulonInteractions=NTargetTargetPairs,
        NAutoregulatoryEdges=NLoopPairs, NComponents=NComponents,
        IsWeaklyConnected=IsWeaklyConnected,
        CrossEdgeDensity=CrossEdgeDensity,
        ArchitectureDensity=ArchitectureDensity,
        SignClass=SignClass, stringsAsFactors=FALSE
      )
      NodeRows[[ArchitectureIndex]] <- data.frame(
        ArchitectureID=ArchitectureID, Node=SelectedNodes,
        NodeRole=c(rep("Regulator", length(RegSet)),
                   rep("Regulon", length(TargetSet))),
        stringsAsFactors=FALSE
      )
      EdgeRows[[ArchitectureIndex]] <- data.frame(
        ArchitectureID=ArchitectureID, Source=Internal$Source,
        Target=Internal$Target, Sign=Internal$Sign,
        SignSymbol=.sign_symbol(Internal$Sign),
        EdgeClass=Internal$EdgeClass, stringsAsFactors=FALSE
      )
    }
  }

  if (!length(ArchitectureRows)) return(EmptyResult(CandidateCount))
  Architectures <- do.call(rbind, ArchitectureRows)
  Nodes <- do.call(rbind, NodeRows)
  Edges <- do.call(rbind, EdgeRows)
  rownames(Architectures) <- rownames(Nodes) <- rownames(Edges) <- NULL
  Architectures <- Architectures[order(Architectures$NRegulators,
    Architectures$NRegulons, Architectures$ArchitectureID), , drop=FALSE]
  rownames(Architectures) <- NULL

  structure(list(
    Architectures=Architectures, Nodes=Nodes, Edges=Edges,
    Parameters=list(nRegulators=nRegulators, nRegulons=nRegulons,
      regulators=RegulatorCandidates, regulons=RegulonCandidates,
      minRegulatorDegree=minRegulatorDegree,
      minRegulonDegree=minRegulonDegree,
      includeAutoregulation=includeAutoregulation,
      includeRegulatorInteractions=includeRegulatorInteractions,
      includeRegulonInteractions=includeRegulonInteractions,
      includeSigns=includeSigns, architectureMode=architectureMode,
      maxCandidates=maxCandidates),
    CandidateCount=as.integer(CandidateCount)
  ), class="reguloop_regulatory_architectures")
}


#' Extract one discovered architecture by its identifier
#' @param architectures An object returned by findRegulatoryArchitectures().
#' @param architecture_id One ArchitectureID.
#' @export
getRegulatoryArchitecture <- function(architectures, architecture_id) {
  if (!inherits(architectures, "reguloop_regulatory_architectures"))
    stop("architectures must be returned by findRegulatoryArchitectures().",
         call.=FALSE)
  if (length(architecture_id) != 1L || is.na(architecture_id) ||
      !nzchar(as.character(architecture_id)))
    stop("architecture_id must be one non-empty identifier.", call.=FALSE)
  architecture_id <- as.character(architecture_id)
  i <- match(architecture_id, architectures$Architectures$ArchitectureID)
  if (is.na(i)) stop("Unknown architecture_id: ", architecture_id,
                     call.=FALSE)
  list(
    Architecture=architectures$Architectures[i, , drop=FALSE],
    Nodes=architectures$Nodes[architectures$Nodes$ArchitectureID ==
      architecture_id, , drop=FALSE],
    Edges=architectures$Edges[architectures$Edges$ArchitectureID ==
      architecture_id, , drop=FALSE]
  )
}


#' Summarize discovered architectures by regulator and regulon group size
#' @param architectures An object returned by findRegulatoryArchitectures().
#' @export
summarizeRegulatoryArchitectures <- function(architectures) {
  if (!inherits(architectures, "reguloop_regulatory_architectures"))
    stop("architectures must be returned by findRegulatoryArchitectures().",
         call.=FALSE)
  x <- architectures$Architectures
  if (!nrow(x)) return(data.frame(
    NRegulators=integer(), NRegulons=integer(), NArchitectures=integer(),
    stringsAsFactors=FALSE
  ))
  Counts <- stats::aggregate(ArchitectureID ~ NRegulators + NRegulons,
    data=x, FUN=function(z) length(unique(z)))
  names(Counts)[names(Counts) == "ArchitectureID"] <- "NArchitectures"
  Counts[order(Counts$NRegulators, Counts$NRegulons), , drop=FALSE]
}
