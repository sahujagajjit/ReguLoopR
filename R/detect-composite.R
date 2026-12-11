# Explicit higher-order composite regulatory architectures ---------------

#' Detect two-regulator/two-regulon composite architectures
#'
#' Requires all four regulator-to-regulon edges R1->G1, R1->G2,
#' R2->G1 and R2->G2. Optionally includes zero, one, or both directed
#' interactions between G1 and G2. Each edge's signed evidence alternatives
#' are represented as distinct signed architecture configurations.
#'
#' @param network A ReguLoopR network.
#' @param regulon_edges Which regulon-to-regulon configurations to include:
#'   "none", "G1_to_G2", "G2_to_G1", "reciprocal", or "all". "none" detects
#'   the four-edge core and does not include regulon interactions in the
#'   returned architecture; it does not require that such interactions be
#'   absent from the input network. "all" enumerates every permitted
#'   configuration whose required edges are present.
#' @return One row per distinct signed composite architecture.
#' @export
findTwoByTwoArchitectures <- function(
    network,
    regulon_edges = c("none", "G1_to_G2", "G2_to_G1",
                      "reciprocal", "all")
) {
  network <- .validate_network(network)
  Allowed <- c("none", "G1_to_G2", "G2_to_G1", "reciprocal", "all")
  regulon_edges <- unique(match.arg(regulon_edges, several.ok = TRUE))
  if (!length(regulon_edges) || any(!regulon_edges %in% Allowed))
    stop("Invalid regulon_edges setting.", call. = FALSE)

  Empty <- data.frame(
    ArchitectureID = character(), ArchitectureKey = character(),
    ArchitectureType = character(), Regulators = character(),
    Regulons = character(), Nodes = character(), Edges = character(),
    SignPattern = character(), SignClass = character(),
    NNodes = integer(), NEdges = integer(), NRegulators = integer(),
    NRegulons = integer(), RegulonInteraction = character(),
    stringsAsFactors = FALSE
  )
  e <- as.data.frame(network)
  if (!nrow(e)) return(Empty)
  e$Sign <- .normalise_sign(e$Sign)
  e <- unique(e[, c("Source", "Target", "Sign"), drop = FALSE])
  Nodes <- sort(unique(c(e$Source, e$Target)))
  Regulators <- Nodes
  if (length(Regulators) < 2L) return(Empty)
  Rows <- list()
  Seen <- character()
  k <- 0L

  SignOptions <- function(Pairs) {
    lapply(seq_len(nrow(Pairs)), function(i) {
      sort(unique(e$Sign[e$Source == Pairs$Source[i] &
                           e$Target == Pairs$Target[i]]))
    })
  }

  for (ri in utils::combn(Regulators, 2L, simplify = FALSE)) {
    r1 <- ri[1L]; r2 <- ri[2L]
    CommonTargets <- intersect(
      unique(e$Target[e$Source == r1]),
      unique(e$Target[e$Source == r2])
    )
    CommonTargets <- setdiff(CommonTargets, c(r1, r2))
    if (length(CommonTargets) < 2L) next

    for (gi in utils::combn(sort(CommonTargets), 2L, simplify = FALSE)) {
      g1 <- gi[1L]; g2 <- gi[2L]
      Base <- data.frame(
        Source = c(r1, r1, r2, r2),
        Target = c(g1, g2, g1, g2),
        stringsAsFactors = FALSE
      )
      if (any(!vapply(seq_len(nrow(Base)), function(i) {
        any(e$Source == Base$Source[i] & e$Target == Base$Target[i])
      }, logical(1)))) next

      Configs <- list()
      if ("none" %in% regulon_edges || "all" %in% regulon_edges)
        Configs$none <- data.frame(Source=character(),Target=character())
      if ("G1_to_G2" %in% regulon_edges || "all" %in% regulon_edges)
        Configs$G1_to_G2 <- data.frame(Source=g1, Target=g2)
      if ("G2_to_G1" %in% regulon_edges || "all" %in% regulon_edges)
        Configs$G2_to_G1 <- data.frame(Source=g2, Target=g1)
      if ("reciprocal" %in% regulon_edges || "all" %in% regulon_edges)
        Configs$reciprocal <- data.frame(Source=c(g1,g2), Target=c(g2,g1))

      for (ConfigName in names(Configs)) {
        Extra <- Configs[[ConfigName]]
        if (nrow(Extra) && any(!vapply(seq_len(nrow(Extra)), function(i) {
          any(e$Source == Extra$Source[i] & e$Target == Extra$Target[i])
        }, logical(1)))) next
        Pairs <- rbind(Base, Extra)
        Options <- SignOptions(Pairs)
        Comb <- expand.grid(Options, KEEP.OUT.ATTRS=FALSE,
                            stringsAsFactors=FALSE)
        for (j in seq_len(nrow(Comb))) {
          Signs <- as.character(Comb[j,,drop=TRUE])
          Pattern <- paste(.sign_symbol(Signs), collapse="")
          Class <- if (any(Signs=="unknown")) "unknown" else {
            if (all(Signs=="activation")) "all_positive"
            else if (all(Signs=="repression")) "all_negative"
            else "mixed"
          }
          Edges <- paste(Pairs$Source, Pairs$Target, sep="->")
          Key <- .stable_hash(list(
            Architecture="TwoByTwo", Regulators=sort(c(r1,r2)),
            Regulons=sort(c(g1,g2)),
            Edges=sort(paste(Edges, Signs, sep="|"))
          ))
          if (Key %in% Seen) next
          Seen <- c(Seen, Key)
          k <- k + 1L
          Rows[[k]] <- data.frame(
            ArchitectureID=paste0("T2R2G_",substr(Key,1L,12L)),
            ArchitectureKey=Key,
            ArchitectureType="TwoRegulatorTwoRegulon",
            Regulators=paste(sort(c(r1,r2)),collapse=";"),
            Regulons=paste(sort(c(g1,g2)),collapse=";"),
            Nodes=paste(c(sort(c(r1,r2)),sort(c(g1,g2))),collapse=";"),
            Edges=paste(paste0(Edges,"[",.sign_symbol(Signs),"]"),
                        collapse=";"),
            SignPattern=Pattern, SignClass=Class,
            NNodes=4L, NEdges=nrow(Pairs), NRegulators=2L, NRegulons=2L,
            RegulonInteraction=ConfigName, stringsAsFactors=FALSE
          )
        }
      }
    }
  }
  if (!length(Rows)) return(Empty)
  Out <- do.call(rbind,Rows)
  rownames(Out) <- NULL
  Out
}


#' Detect connected components of overlapping elementary motifs
#'
#' This is a motif-overlap analysis, not the explicit composite architecture
#' grammar implemented by findTwoByTwoArchitectures(). All pairwise motif
#' relationships are returned, including disjoint pairs. Component membership
#' is determined separately using the requested overlap thresholds.
#'
#' @param motifs A motif collection from discoverMotifs(), or a data.frame
#'   containing MotifID, Nodes and Edges.
#' @param include_singletons Logical; include motifs with no qualifying
#'   relationship as one-member components.
#' @param min_shared_nodes Minimum number of shared nodes required for two
#'   motifs to be connected. Defaults to 1, preserving the previous behaviour.
#' @param min_shared_edges Minimum number of shared directed edges required
#'   for two motifs to be connected. Defaults to 0. Both thresholds must be
#'   satisfied; set min_shared_nodes = 0 to connect by shared edges alone.
#' @return A list containing Components, Membership and Relationships.
#'   Relationships includes RelationshipClass and IsConnected columns.
#' @export
findMotifOverlapComponents <- function(
    motifs,
    include_singletons = FALSE,
    min_shared_nodes = 1L,
    min_shared_edges = 0L
) {
  if (inherits(motifs, "reguloop_motif_collection")) motifs <- motifs$Motifs
  if (!is.data.frame(motifs) ||
      !all(c("MotifID", "Nodes", "Edges") %in% names(motifs))) {
    stop("motifs must contain MotifID, Nodes and Edges.", call. = FALSE)
  }
  if (length(include_singletons) != 1L || is.na(include_singletons) ||
      !is.logical(include_singletons)) {
    stop("include_singletons must be TRUE or FALSE.", call. = FALSE)
  }
  ValidateThreshold <- function(x, name) {
    if (length(x) != 1L || is.na(x) || !is.numeric(x) ||
        !is.finite(x) || x < 0 || x != as.integer(x)) {
      stop(name, " must be one non-negative integer.", call. = FALSE)
    }
    as.integer(x)
  }
  min_shared_nodes <- ValidateThreshold(min_shared_nodes, "min_shared_nodes")
  min_shared_edges <- ValidateThreshold(min_shared_edges, "min_shared_edges")

  EmptyRelationships <- data.frame(
    Motif1=character(), Motif2=character(), SharedNodes=character(),
    SharedEdges=character(), NSharedNodes=integer(), NSharedEdges=integer(),
    RelationshipClass=character(), IsConnected=logical(),
    stringsAsFactors=FALSE
  )
  EmptyComponents <- data.frame(
    ComponentID=character(), NMotifs=integer(), MotifIDs=character(),
    Nodes=character(), NNodes=integer(), stringsAsFactors=FALSE
  )
  EmptyMembership <- data.frame(
    ComponentID=character(), MotifID=character(), stringsAsFactors=FALSE
  )
  Empty <- list(
    Components=EmptyComponents,
    Membership=EmptyMembership,
    Relationships=EmptyRelationships
  )
  if (!nrow(motifs)) return(Empty)
  if (anyNA(motifs$MotifID) || any(!nzchar(as.character(motifs$MotifID)))) {
    stop("MotifID values must be non-missing and non-empty.", call. = FALSE)
  }
  if (anyDuplicated(as.character(motifs$MotifID))) {
    stop("MotifID values must be unique.", call. = FALSE)
  }

  Parse <- function(x, sep) {
    if (length(x) == 0L || is.na(x) || !nzchar(as.character(x))) {
      character()
    } else {
      trimws(strsplit(as.character(x), sep, fixed=TRUE)[[1L]])
    }
  }
  NodeSets <- lapply(motifs$Nodes, Parse, sep=" -> ")
  EdgeSets <- lapply(motifs$Edges, Parse, sep=";")
  Adj <- vector("list", nrow(motifs))
  Rel <- list()
  nr <- 0L

  if (nrow(motifs) >= 2L) {
    for (i in seq_len(nrow(motifs)-1L)) {
      for (j in seq.int(i+1L, nrow(motifs))) {
        sn <- sort(intersect(NodeSets[[i]], NodeSets[[j]]))
        se <- sort(intersect(EdgeSets[[i]], EdgeSets[[j]]))
        NNodes <- length(sn)
        NEdges <- length(se)
        RelationshipClass <- if (NEdges > 0L) {
          "Edge-sharing"
        } else if (NNodes >= 2L) {
          "Multi-node overlap"
        } else if (NNodes == 1L) {
          "Single-node overlap"
        } else {
          "Disjoint"
        }
        IsConnected <- NNodes >= min_shared_nodes &&
          NEdges >= min_shared_edges

        nr <- nr + 1L
        Rel[[nr]] <- data.frame(
          Motif1=as.character(motifs$MotifID[i]),
          Motif2=as.character(motifs$MotifID[j]),
          SharedNodes=paste(sn, collapse=";"),
          SharedEdges=paste(se, collapse=";"),
          NSharedNodes=NNodes,
          NSharedEdges=NEdges,
          RelationshipClass=RelationshipClass,
          IsConnected=IsConnected,
          stringsAsFactors=FALSE
        )
        if (IsConnected) {
          Adj[[i]] <- c(Adj[[i]], j)
          Adj[[j]] <- c(Adj[[j]], i)
        }
      }
    }
  }

  Seen <- rep(FALSE, nrow(motifs))
  Groups <- list()
  ng <- 0L
  for (i in seq_len(nrow(motifs))) {
    if (Seen[i]) next
    Queue <- i
    Seen[i] <- TRUE
    Members <- integer()
    while (length(Queue)) {
      v <- Queue[1L]
      Queue <- Queue[-1L]
      Members <- c(Members, v)
      Next <- setdiff(Adj[[v]], which(Seen))
      if (length(Next)) {
        Seen[Next] <- TRUE
        Queue <- c(Queue, Next)
      }
    }
    if (length(Members) > 1L || include_singletons) {
      ng <- ng + 1L
      Groups[[ng]] <- Members
    }
  }

  Membership <- if (length(Groups)) {
    do.call(rbind, lapply(seq_along(Groups), function(i) {
      data.frame(
        ComponentID=paste0("OV", sprintf("%04d", i)),
        MotifID=as.character(motifs$MotifID[Groups[[i]]]),
        stringsAsFactors=FALSE
      )
    }))
  } else {
    EmptyMembership
  }

  Components <- if (nrow(Membership)) {
    do.call(rbind, lapply(unique(Membership$ComponentID), function(id) {
      idx <- match(
        Membership$MotifID[Membership$ComponentID == id],
        as.character(motifs$MotifID)
      )
      ComponentNodes <- sort(unique(unlist(NodeSets[idx], use.names=FALSE)))
      data.frame(
        ComponentID=id,
        NMotifs=length(idx),
        MotifIDs=paste(as.character(motifs$MotifID[idx]), collapse=";"),
        Nodes=paste(ComponentNodes, collapse=";"),
        NNodes=length(ComponentNodes),
        stringsAsFactors=FALSE
      )
    }))
  } else {
    EmptyComponents
  }

  Relationships <- if (length(Rel)) do.call(rbind, Rel) else
    EmptyRelationships

  rownames(Components) <- NULL
  rownames(Membership) <- NULL
  rownames(Relationships) <- NULL
  list(
    Components=Components,
    Membership=Membership,
    Relationships=Relationships
  )
}
