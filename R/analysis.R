#' Identify overlapping and interconnected regulatory motifs
#'
#' @param ffl Output from `findFFL()`.
#' @param fbl Output from `findFBL()`.
#' @return A data.frame describing pairwise motif relationships.
#' @export
findInterconnectedMotifs <- function(ffl, fbl) {

  ValidateMotifTable <- function(x, Label) {
    if (!is.data.frame(x)) {
      stop(Label, " must be a data.frame returned by a motif detector.",
           call. = FALSE)
    }
    Required <- c("MotifID", "MotifKey", "MotifType", "Nodes", "Edges",
                  "SignPattern", "SignClass")
    Missing <- setdiff(Required, names(x))
    if (length(Missing)) {
      stop(Label, " is missing required columns: ",
           paste(Missing, collapse = ", "), call. = FALSE)
    }
    invisible(TRUE)
  }

  ValidateMotifTable(ffl, "ffl")
  ValidateMotifTable(fbl, "fbl")

  PrepareMotifs <- function(x, Type) {
    if (!nrow(x)) return(NULL)
    data.frame(
      MotifID = paste0(Type, ":", x$MotifID),
      MotifKey = as.character(x$MotifKey),
      MotifType = Type,
      Nodes = as.character(x$Nodes),
      Edges = as.character(x$Edges),
      SignPattern = as.character(x$SignPattern),
      SignClass = as.character(x$SignClass),
      stringsAsFactors = FALSE
    )
  }

  MotifTables <- Filter(Negate(is.null),
                        list(PrepareMotifs(ffl, "FFL"),
                             PrepareMotifs(fbl, "FBL")))
  Empty <- data.frame(
    Motif1 = character(), Motif2 = character(),
    MotifType1 = character(), MotifType2 = character(),
    Relationship = character(), SharedNodes = character(),
    NSharedNodes = integer(), SharedEdges = character(),
    NSharedEdges = integer(), SignRelationship = character(),
    stringsAsFactors = FALSE
  )
  if (!length(MotifTables)) return(Empty)

  AllMotifs <- do.call(rbind, MotifTables)
  if (nrow(AllMotifs) < 2L) return(Empty)

  ParseNodes <- function(x) {
    if (is.na(x) || !nzchar(x)) return(character())
    strsplit(x, " -> ", fixed = TRUE)[[1]]
  }
  ParseEdges <- function(x) {
    if (is.na(x) || !nzchar(x)) return(character())
    trimws(strsplit(x, ";", fixed = TRUE)[[1]])
  }

  NodeList <- lapply(AllMotifs$Nodes, ParseNodes)
  EdgeList <- lapply(AllMotifs$Edges, ParseEdges)

  Results <- list()
  k <- 0L
  for (i in seq_len(nrow(AllMotifs) - 1L)) {
    for (j in seq.int(i + 1L, nrow(AllMotifs))) {
      SharedNodes <- intersect(NodeList[[i]], NodeList[[j]])
      SharedEdges <- intersect(EdgeList[[i]], EdgeList[[j]])
      if (!length(SharedNodes)) next

      Relationship <- if (length(SharedEdges)) {
        "shared_edge"
      } else if (length(SharedNodes) >= 2L) {
        "overlapping_nodes"
      } else {
        "shared_node"
      }

      SignRelationship <- if (!length(SharedEdges)) {
        "not_comparable"
      } else if (identical(AllMotifs$MotifKey[i], AllMotifs$MotifKey[j])) {
        "identical_signed_motif"
      } else if (identical(AllMotifs$SignPattern[i],
                           AllMotifs$SignPattern[j])) {
        "same_sign_pattern"
      } else {
        "different_sign_patterns"
      }

      k <- k + 1L
      Results[[k]] <- data.frame(
        Motif1 = AllMotifs$MotifID[i],
        Motif2 = AllMotifs$MotifID[j],
        MotifType1 = AllMotifs$MotifType[i],
        MotifType2 = AllMotifs$MotifType[j],
        Relationship = Relationship,
        SharedNodes = paste(SharedNodes, collapse = ";"),
        NSharedNodes = length(SharedNodes),
        SharedEdges = paste(SharedEdges, collapse = ";"),
        NSharedEdges = length(SharedEdges),
        SignRelationship = SignRelationship,
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(Results)) return(Empty)
  do.call(rbind, Results)
}


#' Summarize detected FFL and FBL motifs
#'
#' @param ffl Output from `findFFL()`.
#' @param fbl Output from `findFBL()`.
#' @return A list containing overall, FFL-configuration and FBL-length summaries.
#' @export
motifSummary <- function(ffl, fbl) {

  Validate <- function(x, Label) {
    if (!is.data.frame(x)) {
      stop(Label, " must be a data.frame.", call. = FALSE)
    }
    if (nrow(x) && !all(c("MotifType", "SignClass") %in% names(x))) {
      stop(Label, " must contain MotifType and SignClass.", call. = FALSE)
    }
  }
  Validate(ffl, "ffl")
  Validate(fbl, "fbl")

  Bind <- rbind(
    if (nrow(ffl)) data.frame(MotifType = as.character(ffl$MotifType),
                              SignClass = as.character(ffl$SignClass)) else NULL,
    if (nrow(fbl)) data.frame(MotifType = as.character(fbl$MotifType),
                              SignClass = as.character(fbl$SignClass)) else NULL
  )

  if (is.null(Bind) || !nrow(Bind)) {
    return(data.frame(MotifType = character(), SignClass = character(),
                      N = integer()))
  }

  Out <- stats::aggregate(rep(1L, nrow(Bind)), by = Bind, FUN = sum)
  names(Out)[3L] <- "N"
  Out
}


#' Summarize FFL configurations and FBL cycle lengths
#'
#' @param ffl Output from `findFFL()`.
#' @param fbl Output from `findFBL()`.
#' @return A list containing FFL configuration and FBL cycle-length summaries.
#' @export
motifDetailSummary <- function(ffl, fbl) {

  FFLData <- if (nrow(ffl) && "FFLType" %in% names(ffl)) {
    data.frame(FFLType = as.character(ffl$FFLType),
               SignClass = as.character(ffl$SignClass))
  } else data.frame(FFLType = character(), SignClass = character())

  FBLData <- if (nrow(fbl) && "CycleLength" %in% names(fbl)) {
    data.frame(CycleLength = as.integer(fbl$CycleLength),
               SignClass = as.character(fbl$SignClass))
  } else data.frame(CycleLength = integer(), SignClass = character())

  FFLConfigurations <- if (nrow(FFLData)) {
    z <- stats::aggregate(rep(1L, nrow(FFLData)), by = FFLData, FUN = sum)
    names(z)[3L] <- "N"
    z
  } else data.frame(FFLType = character(), SignClass = character(),
                    N = integer())

  FBLLengths <- if (nrow(FBLData)) {
    z <- stats::aggregate(rep(1L, nrow(FBLData)), by = FBLData, FUN = sum)
    names(z)[3L] <- "N"
    z
  } else data.frame(CycleLength = integer(), SignClass = character(),
                    N = integer())

  list(FFLConfigurations = FFLConfigurations,
       FBLLengths = FBLLengths)
}


#' Compare exact regulatory motif identities across conditions
#'
#' @param x A named list of networks, or an edge table containing a condition column.
#' @param condition_col Condition column when `x` is an edge table.
#' @param max_cycle_length Maximum cycle length for feedback detection.
#' @param reference_condition Optional reference condition. Defaults to the first
#'   condition in the input.
#' @return A list containing condition-specific motifs, counts, exact identity
#'   comparisons, pairwise architecture changes and descriptive summaries.
#' @export
compareConditions <- function(x, condition_col = "Condition",
                              max_cycle_length = 4L,
                              reference_condition = NULL) {

  if (length(max_cycle_length) != 1L || is.na(max_cycle_length) ||
      max_cycle_length < 2L) {
    stop("max_cycle_length must be a single integer >= 2.",
         call. = FALSE)
  }

  if (is.data.frame(x) && condition_col %in% names(x)) {
    ConditionValues <- unique(as.character(x[[condition_col]]))
    if (anyNA(ConditionValues) || any(!nzchar(ConditionValues))) {
      stop("Condition values must be non-missing and non-empty.",
           call. = FALSE)
    }
    Groups <- split(x, factor(as.character(x[[condition_col]]),
                              levels = ConditionValues), drop = TRUE)
    Nets <- lapply(Groups, function(d) {
      d[[condition_col]] <- NULL
      readReguNetwork(d)
    })
  } else if (is.list(x) && length(x) && !is.null(names(x)) &&
             all(nzchar(names(x)))) {
    Nets <- lapply(x, function(d) {
      if (inherits(d, "reguloop_network")) d else readReguNetwork(d)
    })
  } else {
    stop("Supply a named list of networks or an edge table with a condition column.",
         call. = FALSE)
  }

  if (is.null(names(Nets)) || anyDuplicated(names(Nets))) {
    stop("Each condition/network must have a unique name.", call. = FALSE)
  }
  if (is.null(reference_condition)) reference_condition <- names(Nets)[1L]
  if (length(reference_condition) != 1L ||
      !reference_condition %in% names(Nets)) {
    stop("reference_condition must match one of the supplied condition names.",
         call. = FALSE)
  }

  Results <- lapply(Nets, function(Net) {
    FFL <- findFFL(Net)
    FBL <- findFBL(Net, max_length = as.integer(max_cycle_length))
    MotifColumns <- union(names(FFL), names(FBL))
    for (Column in setdiff(MotifColumns, names(FFL))) FFL[[Column]] <- NA
    for (Column in setdiff(MotifColumns, names(FBL))) FBL[[Column]] <- NA
    Motifs <- rbind(FFL[MotifColumns], FBL[MotifColumns])
    if (nrow(Motifs)) {
      if (!"MotifKey" %in% names(Motifs)) {
        stop("Motif detector output must contain MotifKey.", call. = FALSE)
      }
      Motifs$MotifType <- as.character(Motifs$MotifType)
    }
    list(FFL = FFL, FBL = FBL, Motifs = Motifs,
         Summary = motifSummary(FFL, FBL),
         DetailSummary = motifDetailSummary(FFL, FBL))
  })

  Counts <- do.call(rbind, lapply(names(Results), function(Condition) {
    S <- Results[[Condition]]$Summary
    if (!nrow(S)) {
      return(data.frame(Condition = character(), MotifType = character(),
                        SignClass = character(), N = integer()))
    }
    data.frame(Condition = Condition, S, stringsAsFactors = FALSE)
  }))
  if (is.null(Counts) || !nrow(Counts)) {
    Counts <- data.frame(Condition = character(), MotifType = character(),
                         SignClass = character(), N = integer())
  }

  # Exact signed motif identity: one row per MotifKey and condition.
  IdentityRows <- lapply(names(Results), function(Condition) {
    M <- Results[[Condition]]$Motifs
    if (!nrow(M)) return(NULL)
    data.frame(Condition = Condition,
               MotifKey = as.character(M$MotifKey),
               MotifID = as.character(M$MotifID),
               MotifType = as.character(M$MotifType),
               SignClass = as.character(M$SignClass),
               stringsAsFactors = FALSE)
  })
  Identity <- if (length(Filter(Negate(is.null), IdentityRows))) {
    do.call(rbind, Filter(Negate(is.null), IdentityRows))
  } else {
    data.frame(Condition = character(), MotifKey = character(),
               MotifID = character(), MotifType = character(),
               SignClass = character())
  }

  AllKeys <- unique(Identity$MotifKey)
  IdentityComparison <- if (length(AllKeys)) {
    do.call(rbind, lapply(AllKeys, function(Key) {
      D <- Identity[Identity$MotifKey == Key, , drop = FALSE]
      Present <- setNames(names(Results) %in% D$Condition, names(Results))
      data.frame(MotifKey = Key,
                 MotifType = D$MotifType[1L],
                 SignClass = D$SignClass[1L],
                 as.list(Present),
                 NConditions = sum(Present),
                 Status = if (all(Present)) "conserved"
                          else if (Present[reference_condition]) "reference_only"
                          else "condition_specific",
                 stringsAsFactors = FALSE,
                 check.names = FALSE)
    }))
  } else data.frame()

  # A sign-independent topology key allows sign rewiring to be distinguished
  # from motif gain/loss. Edges are canonicalized as directed source->target
  # strings; signs are deliberately excluded.
  StructuralKey <- function(M) {
    if (!nrow(M)) return(character())
    vapply(seq_len(nrow(M)), function(i) {
      E <- trimws(strsplit(as.character(M$Edges[i]), ";",
                           fixed = TRUE)[[1]])
      E <- sort(unique(E))
      paste(c(as.character(M$MotifType[i]), E), collapse = "|")
    }, character(1))
  }

  PairwiseChanges <- list()
  PairIndex <- 0L
  Conditions <- names(Results)
  if (length(Conditions) >= 2L) {
    for (i in seq_len(length(Conditions) - 1L)) {
      for (j in seq.int(i + 1L, length(Conditions))) {
        AName <- Conditions[i]
        BName <- Conditions[j]
        A <- Results[[AName]]$Motifs
        B <- Results[[BName]]$Motifs
        if (nrow(A)) A$StructuralKey <- StructuralKey(A)
        if (nrow(B)) B$StructuralKey <- StructuralKey(B)
        AStruct <- if (nrow(A)) unique(A$StructuralKey) else character()
        BStruct <- if (nrow(B)) unique(B$StructuralKey) else character()
        Structs <- union(AStruct, BStruct)

        for (SK in Structs) {
          AM <- if (nrow(A)) A[A$StructuralKey == SK, , drop = FALSE] else A
          BM <- if (nrow(B)) B[B$StructuralKey == SK, , drop = FALSE] else B
          AKeys <- if (nrow(AM)) unique(AM$MotifKey) else character()
          BKeys <- if (nrow(BM)) unique(BM$MotifKey) else character()
          ExactShared <- intersect(AKeys, BKeys)

          Change <- if (!length(AKeys)) "gained"
                    else if (!length(BKeys)) "lost"
                    else if (length(ExactShared)) {
                      if (setequal(AKeys, BKeys)) "conserved"
                      else "partially_rewired"
                    } else "sign_rewired"

          PairIndex <- PairIndex + 1L
          PairwiseChanges[[PairIndex]] <- data.frame(
            Condition1 = AName, Condition2 = BName,
            StructuralKey = SK, Change = Change,
            NMotifs1 = length(AKeys), NMotifs2 = length(BKeys),
            NExactShared = length(ExactShared),
            MotifKeys1 = paste(sort(AKeys), collapse = ";"),
            MotifKeys2 = paste(sort(BKeys), collapse = ";"),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  Pairwise <- if (length(PairwiseChanges)) do.call(rbind, PairwiseChanges) else
    data.frame(Condition1 = character(), Condition2 = character(),
               StructuralKey = character(), Change = character(),
               NMotifs1 = integer(), NMotifs2 = integer(),
               NExactShared = integer(), MotifKeys1 = character(),
               MotifKeys2 = character())

  ReferenceComparison <- Pairwise[Pairwise$Condition1 == reference_condition |
                                    Pairwise$Condition2 == reference_condition,
                                  , drop = FALSE]

  Predominant <- if (nrow(Counts)) {
    do.call(rbind, lapply(names(Results), function(Condition) {
      D <- Counts[Counts$Condition == Condition, , drop = FALSE]
      if (!nrow(D)) {
        return(data.frame(Condition = Condition, MotifType = NA_character_,
                          SignClass = NA_character_, N = 0L))
      }
      D[D$N == max(D$N), , drop = FALSE]
    }))
  } else {
    data.frame(Condition = character(), MotifType = character(),
               SignClass = character(), N = integer())
  }

  list(
    Conditions = Results,
    Counts = Counts,
    Identity = Identity,
    IdentityComparison = IdentityComparison,
    PairwiseChanges = Pairwise,
    ReferenceComparison = ReferenceComparison,
    Predominant = Predominant,
    ReferenceCondition = reference_condition
  )
}

#' Identify higher-order composite regulatory architectures
#'
#' Motifs are represented as vertices in a motif-interaction graph. Two motifs
#' are connected when they share at least one node or at least one directed
#' edge. Connected components containing two or more motifs are returned as
#' composite architectures by default.
#'
#' @param ffl Output from `findFFL()`.
#' @param fbl Output from `findFBL()`.
#' @param include_singletons Logical; include motifs that do not interact with
#'   any other motif as one-motif components.
#' @param relationship Character vector specifying the relationships that
#'   connect motifs. Choices are `"shared_node"` and `"shared_edge"`.
#'   `"shared_edge"` is more restrictive and implies a shared node.
#' @return A list with `Components`, `Membership`, `Relationships`, and
#'   `Motifs`. `Components` contains one row per composite architecture.
#' @export
findCompositeArchitectures <- function(ffl, fbl,
                                       include_singletons = FALSE,
                                       relationship = c("shared_node",
                                                        "shared_edge")) {

  if (!is.logical(include_singletons) || length(include_singletons) != 1L ||
      is.na(include_singletons)) {
    stop("include_singletons must be TRUE or FALSE.", call. = FALSE)
  }

  relationship <- match.arg(relationship, several.ok = TRUE)
  if (!length(relationship)) {
    stop("At least one relationship type must be selected.",
         call. = FALSE)
  }

  ValidateMotifs <- function(x, Label) {
    if (!is.data.frame(x)) {
      stop(Label, " must be a data.frame returned by a motif detector.",
           call. = FALSE)
    }
    Required <- c("MotifID", "MotifKey", "MotifType", "Nodes", "Edges")
    Missing <- setdiff(Required, names(x))
    if (length(Missing)) {
      stop(Label, " is missing required columns: ",
           paste(Missing, collapse = ", "), call. = FALSE)
    }
  }
  ValidateMotifs(ffl, "ffl")
  ValidateMotifs(fbl, "fbl")

  EmptyComponents <- data.frame(
    ArchitectureID = character(),
    ArchitectureClass = character(),
    NMotifs = integer(),
    NFFL = integer(),
    NFBL = integer(),
    NNodes = integer(),
    NEdges = integer(),
    NSharedNodes = integer(),
    NSharedEdges = integer(),
    MotifIDs = character(),
    Nodes = character(),
    Edges = character(),
    stringsAsFactors = FALSE
  )
  EmptyMembership <- data.frame(
    ArchitectureID = character(), MotifID = character(),
    MotifKey = character(), MotifType = character(),
    stringsAsFactors = FALSE
  )
  EmptyRelationships <- data.frame(
    Motif1 = character(), Motif2 = character(),
    MotifType1 = character(), MotifType2 = character(),
    Relationship = character(), SharedNodes = character(),
    NSharedNodes = integer(), SharedEdges = character(),
    NSharedEdges = integer(), stringsAsFactors = FALSE
  )

  Prepare <- function(x, Type) {
    if (!nrow(x)) return(NULL)
    data.frame(
      MotifID = paste0(Type, ":", as.character(x$MotifID)),
      MotifKey = as.character(x$MotifKey),
      MotifType = Type,
      Nodes = as.character(x$Nodes),
      Edges = as.character(x$Edges),
      stringsAsFactors = FALSE
    )
  }

  Tables <- Filter(Negate(is.null),
                  list(Prepare(ffl, "FFL"), Prepare(fbl, "FBL")))
  if (!length(Tables)) {
    return(list(Components = EmptyComponents,
                Membership = EmptyMembership,
                Relationships = EmptyRelationships,
                Motifs = data.frame()))
  }

  Motifs <- do.call(rbind, Tables)
  rownames(Motifs) <- NULL

  ParseNodes <- function(x) {
    if (is.na(x) || !nzchar(x)) return(character())
    unique(trimws(strsplit(x, " -> ", fixed = TRUE)[[1]]))
  }
  ParseEdges <- function(x) {
    if (is.na(x) || !nzchar(x)) return(character())
    unique(trimws(strsplit(x, ";", fixed = TRUE)[[1]]))
  }

  NodeSets <- lapply(Motifs$Nodes, ParseNodes)
  EdgeSets <- lapply(Motifs$Edges, ParseEdges)

  # Pairwise motif-interaction table.
  RelRows <- list()
  r <- 0L
  if (nrow(Motifs) >= 2L) {
    for (i in seq_len(nrow(Motifs) - 1L)) {
      for (j in seq.int(i + 1L, nrow(Motifs))) {
        SharedNodes <- intersect(NodeSets[[i]], NodeSets[[j]])
        SharedEdges <- intersect(EdgeSets[[i]], EdgeSets[[j]])

        HasNode <- length(SharedNodes) > 0L
        HasEdge <- length(SharedEdges) > 0L
        Keep <- ("shared_node" %in% relationship && HasNode) ||
                ("shared_edge" %in% relationship && HasEdge)
        if (!Keep) next

        RelType <- if (HasEdge) "shared_edge" else "shared_node"
        r <- r + 1L
        RelRows[[r]] <- data.frame(
          Motif1 = Motifs$MotifID[i],
          Motif2 = Motifs$MotifID[j],
          MotifType1 = Motifs$MotifType[i],
          MotifType2 = Motifs$MotifType[j],
          Relationship = RelType,
          SharedNodes = paste(SharedNodes, collapse = ";"),
          NSharedNodes = length(SharedNodes),
          SharedEdges = paste(SharedEdges, collapse = ";"),
          NSharedEdges = length(SharedEdges),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  Relationships <- if (length(RelRows)) do.call(rbind, RelRows) else
    EmptyRelationships

  # Find connected components in the motif-interaction graph using base R.
  Adjacency <- vector("list", nrow(Motifs))
  if (nrow(Relationships)) {
    for (i in seq_len(nrow(Relationships))) {
      A <- match(Relationships$Motif1[i], Motifs$MotifID)
      B <- match(Relationships$Motif2[i], Motifs$MotifID)
      Adjacency[[A]] <- unique(c(Adjacency[[A]], B))
      Adjacency[[B]] <- unique(c(Adjacency[[B]], A))
    }
  }

  ComponentIndex <- rep(NA_integer_, nrow(Motifs))
  ComponentCount <- 0L
  for (Start in seq_len(nrow(Motifs))) {
    if (!is.na(ComponentIndex[Start])) next
    ComponentCount <- ComponentCount + 1L
    Queue <- Start
    ComponentIndex[Start] <- ComponentCount

    while (length(Queue)) {
      Current <- Queue[1L]
      Queue <- Queue[-1L]
      Neighbours <- Adjacency[[Current]]
      NewNeighbours <- Neighbours[is.na(ComponentIndex[Neighbours])]
      if (length(NewNeighbours)) {
        ComponentIndex[NewNeighbours] <- ComponentCount
        Queue <- c(Queue, NewNeighbours)
      }
    }
  }

  ComponentMembers <- split(seq_len(nrow(Motifs)), ComponentIndex)
  ComponentMembers <- Filter(function(z) include_singletons || length(z) > 1L,
                             ComponentMembers)

  if (!length(ComponentMembers)) {
    return(list(Components = EmptyComponents,
                Membership = EmptyMembership,
                Relationships = Relationships,
                Motifs = Motifs))
  }

  ComponentRows <- list()
  MembershipRows <- list()

  for (i in seq_along(ComponentMembers)) {
    Idx <- ComponentMembers[[i]]
    M <- Motifs[Idx, , drop = FALSE]
    ArchitectureID <- sprintf("CA%04d", i)

    Types <- sort(unique(M$MotifType))
    ArchitectureClass <- if (length(Types) == 1L) {
      paste0(Types, "_", Types, "_composite")
    } else {
      "mixed_FFL_FBL_composite"
    }

    AllNodes <- unique(unlist(NodeSets[Idx], use.names = FALSE))
    AllEdges <- unique(unlist(EdgeSets[Idx], use.names = FALSE))

    NodeFrequency <- table(unlist(NodeSets[Idx], use.names = FALSE))
    EdgeFrequency <- table(unlist(EdgeSets[Idx], use.names = FALSE))
    SharedNodes <- names(NodeFrequency[NodeFrequency > 1L])
    SharedEdges <- names(EdgeFrequency[EdgeFrequency > 1L])

    ComponentRows[[i]] <- data.frame(
      ArchitectureID = ArchitectureID,
      ArchitectureClass = ArchitectureClass,
      NMotifs = nrow(M),
      NFFL = sum(M$MotifType == "FFL"),
      NFBL = sum(M$MotifType == "FBL"),
      NNodes = length(AllNodes),
      NEdges = length(AllEdges),
      NSharedNodes = length(SharedNodes),
      NSharedEdges = length(SharedEdges),
      MotifIDs = paste(M$MotifID, collapse = ";"),
      Nodes = paste(AllNodes, collapse = ";"),
      Edges = paste(AllEdges, collapse = ";"),
      stringsAsFactors = FALSE
    )

    MembershipRows[[i]] <- data.frame(
      ArchitectureID = ArchitectureID,
      MotifID = M$MotifID,
      MotifKey = M$MotifKey,
      MotifType = M$MotifType,
      stringsAsFactors = FALSE
    )
  }

  Components <- do.call(rbind, ComponentRows)
  Membership <- do.call(rbind, MembershipRows)
  rownames(Components) <- NULL
  rownames(Membership) <- NULL

  list(Components = Components,
       Membership = Membership,
       Relationships = Relationships,
       Motifs = Motifs)
}
