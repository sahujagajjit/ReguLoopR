# Classification and topology identity for generalized regulator-regulon
# architectures. Source after 00-utils.R, detect-architecture.R and
# detect-regulatory-architectures.R.
#
# Topology identity is canonicalized by exhaustive permutations within the
# Regulator and Regulon partitions. This is exact for the tested permutation
# space; maxCanonicalPermutations prevents unexpectedly expensive searches.

.validate_regulatory_architectures <- function(x) {
  if (!inherits(x, "reguloop_regulatory_architectures")) {
    stop("architectures must be returned by findRegulatoryArchitectures().",
         call.=FALSE)
  }
  RequiredA <- c("ArchitectureID", "NRegulators", "NRegulons")
  RequiredN <- c("ArchitectureID", "Node", "NodeRole")
  RequiredE <- c("ArchitectureID", "Source", "Target", "Sign", "EdgeClass")
  if (!all(RequiredA %in% names(x$Architectures)) ||
      !all(RequiredN %in% names(x$Nodes)) ||
      !all(RequiredE %in% names(x$Edges))) {
    stop("The architecture object is missing required columns.", call.=FALSE)
  }
  invisible(TRUE)
}

.permutations_chr <- function(x) {
  x <- as.character(x)
  n <- length(x)
  if (n <= 1L) return(list(x))
  Out <- vector("list", factorial(n))
  Index <- 0L
  Recurse <- function(prefix, remaining) {
    if (!length(remaining)) {
      Index <<- Index + 1L
      Out[[Index]] <<- prefix
    } else {
      for (i in seq_along(remaining)) {
        Recurse(c(prefix, remaining[i]), remaining[-i])
      }
    }
  }
  Recurse(character(), x)
  Out
}

.canonical_architecture_signature <- function(nodes, edges,
                                               includeSigns=TRUE,
                                               maxCanonicalPermutations=100000L) {
  RegNodes <- sort(nodes$Node[nodes$NodeRole == "Regulator"])
  TargetNodes <- sort(nodes$Node[nodes$NodeRole == "Regulon"])
  if (length(intersect(RegNodes, TargetNodes))) {
    stop("A node cannot have both Regulator and Regulon roles.", call.=FALSE)
  }
  NPerm <- factorial(length(RegNodes)) * factorial(length(TargetNodes))
  if (!is.finite(NPerm) || NPerm > maxCanonicalPermutations) {
    return(list(Signature=NA_character_, IdentityStatus="permutation_limit",
                NPermutations=NPerm))
  }
  RegPerms <- .permutations_chr(RegNodes)
  TargetPerms <- .permutations_chr(TargetNodes)
  EdgeData <- edges[, c("Source", "Target", "Sign", "EdgeClass"), drop=FALSE]
  EdgeData$Source <- as.character(EdgeData$Source)
  EdgeData$Target <- as.character(EdgeData$Target)
  EdgeData$Sign <- .normalise_sign(EdgeData$Sign)
  EdgeData$EdgeClass <- as.character(EdgeData$EdgeClass)
  if (!includeSigns) EdgeData$Sign <- "*"
  if (!nrow(EdgeData)) {
    EdgeData <- data.frame(Source=character(), Target=character(),
      Sign=character(), EdgeClass=character(), stringsAsFactors=FALSE)
  }
  Best <- NULL
  for (RP in RegPerms) {
    RegMap <- setNames(seq_along(RP), RP)
    for (TP in TargetPerms) {
      TargetMap <- setNames(length(RP) + seq_along(TP), TP)
      Map <- c(RegMap, TargetMap)
      if (nrow(EdgeData)) {
        SI <- unname(Map[EdgeData$Source])
        TI <- unname(Map[EdgeData$Target])
        if (anyNA(SI) || anyNA(TI)) {
          stop("An architecture edge refers to a node absent from its node table.",
               call.=FALSE)
        }
        Parts <- data.frame(Source=SI, Target=TI, Sign=EdgeData$Sign,
          EdgeClass=EdgeData$EdgeClass, stringsAsFactors=FALSE)
        Parts <- Parts[order(Parts$Source, Parts$Target, Parts$Sign,
                             Parts$EdgeClass), , drop=FALSE]
        EdgeString <- if (nrow(Parts)) paste(apply(Parts, 1L, function(z)
          paste(z, collapse=":")), collapse=";") else ""
      } else EdgeString <- ""
      Candidate <- paste0("R", length(RegNodes), "|T", length(TargetNodes),
                          "|E", EdgeString)
      if (is.null(Best) || Candidate < Best) Best <- Candidate
    }
  }
  list(Signature=Best, IdentityStatus="canonicalized",
       NPermutations=as.numeric(NPerm))
}

#' Classify discovered regulator-regulon architectures
#'
#' Adds structural class labels, signed configuration summaries, and
#' role-preserving topology identities to every discovered architecture.
#'
#' @param architectures Object returned by findRegulatoryArchitectures().
#' @param includeSigns Include edge signs in topology identity. If FALSE,
#'   architectures with the same directed, role-partitioned topology share
#'   an identity regardless of signs.
#' @param maxCanonicalPermutations Maximum regulator-permutation x
#'   regulon-permutation combinations per architecture. Above this limit,
#'   topology identity is returned as NA and flagged.
#' @return The input object with an added Classification data.frame and
#'   classification columns in Architectures.
#' @export
classifyRegulatoryArchitectures <- function(
    architectures,
    includeSigns=TRUE,
    maxCanonicalPermutations=100000L
) {
  .validate_regulatory_architectures(architectures)
  if (length(includeSigns) != 1L || is.na(includeSigns) ||
      !is.logical(includeSigns)) stop("includeSigns must be TRUE or FALSE.",
                                      call.=FALSE)
  if (length(maxCanonicalPermutations) != 1L ||
      !is.numeric(maxCanonicalPermutations) ||
      is.na(maxCanonicalPermutations) || maxCanonicalPermutations < 1 ||
      maxCanonicalPermutations != as.integer(maxCanonicalPermutations)) {
    stop("maxCanonicalPermutations must be one positive integer.",
         call.=FALSE)
  }
  A <- architectures$Architectures
  EmptyClassification <- data.frame(
    ArchitectureID=character(), CrossGroupPattern=character(),
    RegulatorInteractionPattern=character(),
    RegulonInteractionPattern=character(), AutoregulationPattern=character(),
    ConnectivityClass=character(), DensityClass=character(),
    SignConfiguration=character(), TopologySignature=character(),
    TopologyKey=character(), IdentityStatus=character(),
    NCanonicalPermutations=numeric(), stringsAsFactors=FALSE)
  if (!nrow(A)) {
    architectures$Classification <- EmptyClassification
    architectures$ClassificationParameters <- list(
      includeSigns=includeSigns,
      maxCanonicalPermutations=maxCanonicalPermutations)
    return(architectures)
  }
  Rows <- vector("list", nrow(A))
  for (i in seq_len(nrow(A))) {
    ID <- A$ArchitectureID[i]
    N <- architectures$Nodes[architectures$Nodes$ArchitectureID == ID,
                             , drop=FALSE]
    E <- architectures$Edges[architectures$Edges$ArchitectureID == ID,
                             , drop=FALSE]
    Reg <- N$Node[N$NodeRole == "Regulator"]
    Target <- N$Node[N$NodeRole == "Regulon"]
    Cross <- E[E$EdgeClass == "RegulatorToRegulon", , drop=FALSE]
    RegInt <- E[E$EdgeClass == "RegulatorInteraction", , drop=FALSE]
    TargetInt <- E[E$EdgeClass == "RegulonInteraction", , drop=FALSE]
    Loops <- E[E$EdgeClass == "Autoregulation", , drop=FALSE]
    ExpectedCross <- length(Reg) * length(Target)
    CrossPairs <- unique(paste(Cross$Source, Cross$Target, sep="\r"))
    CrossPattern <- if (length(CrossPairs) == ExpectedCross) "complete" else
      if (length(CrossPairs) == 0L) "absent" else "partial"
    InteractionPattern <- function(x, group) {
      Possible <- length(group) * max(0L, length(group) - 1L)
      Count <- length(unique(paste(x$Source, x$Target, sep="\r")))
      if (!Possible || !Count) "none" else if (Count == Possible) "complete" else
        if (Count == 1L) "single_edge" else "partial"
    }
    LoopNodes <- unique(Loops$Source)
    AutoPattern <- if (!length(LoopNodes)) "none" else if
      (length(LoopNodes) == length(unique(N$Node))) "all_nodes" else
      if (length(LoopNodes) == 1L) "single_node" else "multiple_nodes"
    NComp <- if ("NComponents" %in% names(A)) A$NComponents[i] else NA_integer_
    Connectivity <- if (is.na(NComp)) "unknown" else if (NComp == 1L)
      "weakly_connected" else "disconnected"
    Density <- if ("ArchitectureDensity" %in% names(A))
      A$ArchitectureDensity[i] else NA_real_
    DensityClass <- if (is.na(Density)) "unknown" else if
      (Density >= 0.75) "dense" else if (Density >= 0.35) "intermediate" else "sparse"
    Signs <- unique(.normalise_sign(E$Sign))
    SignConfiguration <- if (!includeSigns) "not_considered" else if
      (!length(Signs)) "no_edges" else if (length(Signs) == 1L) Signs else if
      (all(c("activation", "repression") %in% Signs))
        "mixed_activation_repression" else "mixed_with_unknown"
    Canonical <- .canonical_architecture_signature(
      N, E, includeSigns=includeSigns,
      maxCanonicalPermutations=maxCanonicalPermutations)
    TopologyKey <- if (is.na(Canonical$Signature)) NA_character_ else
      .stable_hash(list(IdentityType=if (includeSigns)
        "role_partitioned_directed_signed" else
        "role_partitioned_directed_unsigned",
        Signature=Canonical$Signature))
    Rows[[i]] <- data.frame(
      ArchitectureID=ID, CrossGroupPattern=CrossPattern,
      RegulatorInteractionPattern=InteractionPattern(RegInt, Reg),
      RegulonInteractionPattern=InteractionPattern(TargetInt, Target),
      AutoregulationPattern=AutoPattern,
      ConnectivityClass=Connectivity, DensityClass=DensityClass,
      SignConfiguration=SignConfiguration,
      TopologySignature=Canonical$Signature,
      TopologyKey=TopologyKey, IdentityStatus=Canonical$IdentityStatus,
      NCanonicalPermutations=Canonical$NPermutations,
      stringsAsFactors=FALSE)
  }
  Classification <- do.call(rbind, Rows)
  rownames(Classification) <- NULL
  A <- merge(A, Classification, by="ArchitectureID", all.x=TRUE,
             sort=FALSE, suffixes=c("", ".Class"))
  A <- A[match(architectures$Architectures$ArchitectureID,
               A$ArchitectureID), , drop=FALSE]
  rownames(A) <- NULL
  architectures$Architectures <- A
  architectures$Classification <- Classification
  architectures$ClassificationParameters <- list(
    includeSigns=includeSigns,
    maxCanonicalPermutations=maxCanonicalPermutations)
  architectures
}

#' Summarize classified architecture configurations
#'
#' @param architectures Classified architecture object.
#' @param byTopology If TRUE, count unique topology keys; otherwise count
#'   architecture instances.
#' @return Summary data.frame grouped by size and structural classes.
#' @export
summarizeArchitectureClasses <- function(architectures, byTopology=FALSE) {
  .validate_regulatory_architectures(architectures)
  if (is.null(architectures$Classification)) {
    stop("Run classifyRegulatoryArchitectures() first.", call.=FALSE)
  }
  if (length(byTopology) != 1L || is.na(byTopology) ||
      !is.logical(byTopology)) stop("byTopology must be TRUE or FALSE.",
                                    call.=FALSE)
  A <- architectures$Architectures
  if (!nrow(A)) return(data.frame())
  Key <- if (byTopology) "TopologyKey" else "ArchitectureID"
  Use <- !is.na(A[[Key]])
  if (!any(Use)) return(data.frame())
  Fields <- c("NRegulators", "NRegulons", "CrossGroupPattern",
    "RegulatorInteractionPattern", "RegulonInteractionPattern",
    "AutoregulationPattern", "ConnectivityClass", "DensityClass",
    "SignConfiguration")
  Group <- A[Use, Fields, drop=FALSE]
  Group$NArchitectures <- A[[Key]][Use]
  Out <- stats::aggregate(NArchitectures ~ ., data=Group,
    FUN=function(x) length(unique(x)))
  Out[order(Out$NRegulators, Out$NRegulons,
            Out$CrossGroupPattern), , drop=FALSE]
}

#' Identify repeated role-preserving topology configurations
#'
#' @param architectures Classified architecture object.
#' @return Data frame of topology keys represented by multiple instances.
#' @export
findRepeatedArchitectureTopologies <- function(architectures) {
  .validate_regulatory_architectures(architectures)
  if (is.null(architectures$Classification)) {
    stop("Run classifyRegulatoryArchitectures() first.", call.=FALSE)
  }
  A <- architectures$Architectures
  if (!nrow(A)) return(data.frame(TopologyKey=character(),
    NInstances=integer(), ArchitectureIDs=character(),
    stringsAsFactors=FALSE))
  A <- A[!is.na(A$TopologyKey), , drop=FALSE]
  if (!nrow(A)) return(data.frame(TopologyKey=character(),
    NInstances=integer(), ArchitectureIDs=character(),
    stringsAsFactors=FALSE))
  Groups <- split(A$ArchitectureID, A$TopologyKey)
  Groups <- Groups[lengths(Groups) > 1L]
  if (!length(Groups)) return(data.frame(TopologyKey=character(),
    NInstances=integer(), ArchitectureIDs=character(),
    stringsAsFactors=FALSE))
  data.frame(TopologyKey=names(Groups),
    NInstances=as.integer(lengths(Groups)),
    ArchitectureIDs=vapply(Groups, paste, collapse=";", character(1)),
    stringsAsFactors=FALSE, row.names=NULL)
}
