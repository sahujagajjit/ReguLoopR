# =============================================================================
# analyze-architecture-motif-composition.R
#
# Architecture-level characterization of fully embedded regulatory motifs.
#
# Main function:
#   analyzeArchitectureMotifComposition()
#
# Supporting functions:
#   summarizeArchitectureMotifComposition()
#   getArchitectureMotifComposition()
#
# Expected inputs:
#   1. Output from analyzeArchitectureEmbedding()
#   2. One or more outputs from findRegulatoryArchitectures()
#
# The default analysis uses fully_embedded_signed motif-architecture pairs.
# Partial overlaps can be included by supplying additional EmbeddingClass values.
# =============================================================================


# -----------------------------------------------------------------------------
# Internal utilities
# -----------------------------------------------------------------------------

.validate_motif_composition_inputs <- function(embedding, architectures) {

  if (!is.list(embedding) ||
      is.null(embedding$MotifEmbeddings) ||
      !is.data.frame(embedding$MotifEmbeddings)) {
    stop(
      "'embedding' must be the output of analyzeArchitectureEmbedding() ",
      "and contain a data.frame named 'MotifEmbeddings'.",
      call. = FALSE
    )
  }

  RequiredEmbeddingColumns <- c(
    "MotifID",
    "MotifFamily",
    "ArchitectureID",
    "EmbeddingClass"
  )

  MissingEmbeddingColumns <- setdiff(
    RequiredEmbeddingColumns,
    names(embedding$MotifEmbeddings)
  )

  if (length(MissingEmbeddingColumns) > 0) {
    stop(
      "The MotifEmbeddings table is missing required columns: ",
      paste(MissingEmbeddingColumns, collapse = ", "),
      call. = FALSE
    )
  }

  if (is.data.frame(architectures) &&
      all(c("ArchitectureID", "Nodes", "Edges") %in% names(architectures))) {
    architectures <- list(Architectures = architectures)
  }

  if (!is.list(architectures) || length(architectures) == 0) {
    stop(
      "'architectures' must be a regulatory architecture result or a ",
      "non-empty list of regulatory architecture results.",
      call. = FALSE
    )
  }

  ArchitectureNames <- names(architectures)

  if (is.null(ArchitectureNames)) {
    ArchitectureNames <- paste0(
      "ArchitectureSet_",
      seq_along(architectures)
    )
  } else {
    MissingNames <- is.na(ArchitectureNames) | !nzchar(ArchitectureNames)
    ArchitectureNames[MissingNames] <- paste0(
      "ArchitectureSet_",
      which(MissingNames)
    )
  }

  if (anyDuplicated(ArchitectureNames)) {
    ArchitectureNames <- make.unique(ArchitectureNames)
  }

  names(architectures) <- ArchitectureNames

  for (i in seq_along(architectures)) {

    ArchitectureObject <- architectures[[i]]

    if (is.null(ArchitectureObject$Architectures) ||
        !is.data.frame(ArchitectureObject$Architectures)) {
      stop(
        "Architecture set '",
        ArchitectureNames[i],
        "' must contain a data.frame named 'Architectures'.",
        call. = FALSE
      )
    }

    if (!"ArchitectureID" %in%
        names(ArchitectureObject$Architectures)) {
      stop(
        "Architecture set '",
        ArchitectureNames[i],
        "' does not contain an 'ArchitectureID' column.",
        call. = FALSE
      )
    }
  }

  list(
    Embedding = embedding,
    Architectures = architectures
  )
}


.bind_architecture_registry <- function(architectures) {

  RegistryParts <- vector("list", length(architectures))

  for (i in seq_along(architectures)) {

    ArchitectureTable <- architectures[[i]]$Architectures
    ArchitectureSet <- names(architectures)[i]

    if (nrow(ArchitectureTable) == 0) {
      next
    }

    RegistryParts[[i]] <- data.frame(
      ArchitectureID = as.character(
        ArchitectureTable$ArchitectureID
      ),
      ArchitectureSet = ArchitectureSet,
      NRegulators = if ("NRegulators" %in% names(ArchitectureTable)) {
        ArchitectureTable$NRegulators
      } else {
        NA_integer_
      },
      NRegulons = if ("NRegulons" %in% names(ArchitectureTable)) {
        ArchitectureTable$NRegulons
      } else {
        NA_integer_
      },
      NNodes = if ("NNodes" %in% names(ArchitectureTable)) {
        ArchitectureTable$NNodes
      } else {
        NA_integer_
      },
      NEdges = if ("NEdges" %in% names(ArchitectureTable)) {
        ArchitectureTable$NEdges
      } else {
        NA_integer_
      },
      stringsAsFactors = FALSE
    )
  }

  RegistryParts <- Filter(Negate(is.null), RegistryParts)

  if (length(RegistryParts) == 0) {
    return(data.frame(
      ArchitectureID = character(),
      ArchitectureSets = character(),
      NRegulators = integer(),
      NRegulons = integer(),
      NNodes = integer(),
      NEdges = integer(),
      stringsAsFactors = FALSE
    ))
  }

  Registry <- do.call(rbind, RegistryParts)
  Registry$ArchitectureID <- as.character(Registry$ArchitectureID)

  ArchitectureIDs <- unique(Registry$ArchitectureID)

  RegistryUnique <- lapply(ArchitectureIDs, function(ID) {

    Current <- Registry[
      Registry$ArchitectureID == ID,
      ,
      drop = FALSE
    ]

    FirstNonMissing <- function(x) {
      x <- x[!is.na(x)]
      if (length(x) == 0) NA_integer_ else as.integer(x[1])
    }

    data.frame(
      ArchitectureID = ID,
      ArchitectureSets = paste(
        unique(Current$ArchitectureSet),
        collapse = ";"
      ),
      NRegulators = FirstNonMissing(Current$NRegulators),
      NRegulons = FirstNonMissing(Current$NRegulons),
      NNodes = FirstNonMissing(Current$NNodes),
      NEdges = FirstNonMissing(Current$NEdges),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, RegistryUnique)
}


.normalise_composition_pairs <- function(
    MotifEmbeddings,
    embeddingClass
) {

  Embeddings <- MotifEmbeddings

  RequiredCharacterColumns <- c(
    "MotifID",
    "MotifFamily",
    "ArchitectureID",
    "EmbeddingClass"
  )

  for (Column in RequiredCharacterColumns) {
    Embeddings[[Column]] <- as.character(Embeddings[[Column]])
  }

  Embeddings <- Embeddings[
    !is.na(Embeddings$MotifID) &
      !is.na(Embeddings$MotifFamily) &
      !is.na(Embeddings$ArchitectureID) &
      !is.na(Embeddings$EmbeddingClass),
    ,
    drop = FALSE
  ]

  if (is.null(embeddingClass) || identical(embeddingClass, "all")) {
    Selected <- Embeddings
    SelectedClasses <- "all"
  } else {

    if (!is.character(embeddingClass) ||
        length(embeddingClass) == 0 ||
        anyNA(embeddingClass)) {
      stop(
        "'embeddingClass' must be 'all' or a non-empty character vector.",
        call. = FALSE
      )
    }

    Selected <- Embeddings[
      Embeddings$EmbeddingClass %in% embeddingClass,
      ,
      drop = FALSE
    ]

    SelectedClasses <- embeddingClass
  }

  if (nrow(Selected) > 0) {

    PairKey <- paste(
      Selected$MotifID,
      Selected$ArchitectureID,
      sep = "\r"
    )

    DuplicatePairs <- duplicated(PairKey)

    if (any(DuplicatePairs)) {

      DuplicateFamilyCheck <- split(
        Selected$MotifFamily,
        PairKey
      )

      ConflictingFamilies <- vapply(
        DuplicateFamilyCheck,
        function(x) length(unique(x)) > 1,
        logical(1)
      )

      if (any(ConflictingFamilies)) {
        stop(
          "At least one MotifID-ArchitectureID pair has conflicting ",
          "MotifFamily assignments.",
          call. = FALSE
        )
      }

      Selected <- Selected[!DuplicatePairs, , drop = FALSE]
    }
  }

  list(
    AllEmbeddings = Embeddings,
    SelectedEmbeddings = Selected,
    SelectedClasses = SelectedClasses
  )
}


.make_motif_family_columns <- function(families) {

  SafeFamilies <- make.names(families, unique = TRUE)

  data.frame(
    MotifFamily = families,
    ColumnSuffix = SafeFamilies,
    stringsAsFactors = FALSE
  )
}


# -----------------------------------------------------------------------------
# Main analysis
# -----------------------------------------------------------------------------

analyzeArchitectureMotifComposition <- function(
    embedding,
    architectures,
    embeddingClass = "fully_embedded_signed"
) {

  Validated <- .validate_motif_composition_inputs(
    embedding = embedding,
    architectures = architectures
  )

  EmbeddingData <- .normalise_composition_pairs(
    MotifEmbeddings = Validated$Embedding$MotifEmbeddings,
    embeddingClass = embeddingClass
  )

  AllEmbeddings <- EmbeddingData$AllEmbeddings
  SelectedEmbeddings <- EmbeddingData$SelectedEmbeddings

  ArchitectureRegistry <- .bind_architecture_registry(
    Validated$Architectures
  )

  if (nrow(ArchitectureRegistry) == 0) {
    stop(
      "No architecture instances were supplied.",
      call. = FALSE
    )
  }

  UnknownArchitectureIDs <- setdiff(
    unique(c(
      AllEmbeddings$ArchitectureID,
      SelectedEmbeddings$ArchitectureID
    )),
    ArchitectureRegistry$ArchitectureID
  )

  if (length(UnknownArchitectureIDs) > 0) {
    warning(
      length(UnknownArchitectureIDs),
      " architecture ID(s) in the embedding table were not found in ",
      "the supplied architecture objects. They will be excluded.",
      call. = FALSE
    )
  }

  AllEmbeddings <- AllEmbeddings[
    AllEmbeddings$ArchitectureID %in%
      ArchitectureRegistry$ArchitectureID,
    ,
    drop = FALSE
  ]

  SelectedEmbeddings <- SelectedEmbeddings[
    SelectedEmbeddings$ArchitectureID %in%
      ArchitectureRegistry$ArchitectureID,
    ,
    drop = FALSE
  ]

  # ---------------------------------------------------------------------------
  # Define the motif families represented in the selected embedding pairs.
  # ---------------------------------------------------------------------------

  MotifFamilies <- sort(unique(
    SelectedEmbeddings$MotifFamily
  ))

  if (length(MotifFamilies) == 0) {
    MotifFamilies <- sort(unique(AllEmbeddings$MotifFamily))
  }

  FamilyColumns <- .make_motif_family_columns(MotifFamilies)

  # ---------------------------------------------------------------------------
  # Count all overlapping motifs and fully selected motif embeddings.
  # ---------------------------------------------------------------------------

  AllOverlapCounts <- if (nrow(AllEmbeddings) > 0) {
    aggregate(
      MotifID ~ ArchitectureID,
      data = unique(AllEmbeddings[
        ,
        c("ArchitectureID", "MotifID"),
        drop = FALSE
      ]),
      FUN = length
    )
  } else {
    data.frame(
      ArchitectureID = character(),
      MotifID = integer(),
      stringsAsFactors = FALSE
    )
  }

  names(AllOverlapCounts)[2] <- "NMotifsOverlapping"

  SelectedCounts <- if (nrow(SelectedEmbeddings) > 0) {
    aggregate(
      MotifID ~ ArchitectureID,
      data = unique(SelectedEmbeddings[
        ,
        c("ArchitectureID", "MotifID"),
        drop = FALSE
      ]),
      FUN = length
    )
  } else {
    data.frame(
      ArchitectureID = character(),
      MotifID = integer(),
      stringsAsFactors = FALSE
    )
  }

  names(SelectedCounts)[2] <- "NEmbeddedMotifs"

  # ---------------------------------------------------------------------------
  # Count embedded motifs by family for each architecture.
  # ---------------------------------------------------------------------------

  if (nrow(SelectedEmbeddings) > 0) {

    FamilyCounts <- aggregate(
      MotifID ~ ArchitectureID + MotifFamily,
      data = unique(SelectedEmbeddings[
        ,
        c("ArchitectureID", "MotifFamily", "MotifID"),
        drop = FALSE
      ]),
      FUN = length
    )

    names(FamilyCounts)[3] <- "NMotifs"

  } else {

    FamilyCounts <- data.frame(
      ArchitectureID = character(),
      MotifFamily = character(),
      NMotifs = integer(),
      stringsAsFactors = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Build one composition row per unique architecture.
  # ---------------------------------------------------------------------------

  ArchitectureComposition <- ArchitectureRegistry

  ArchitectureComposition$NMotifsOverlapping <- 0L
  ArchitectureComposition$NEmbeddedMotifs <- 0L
  ArchitectureComposition$NMotifFamilies <- 0L
  ArchitectureComposition$MotifFamilyRichness <- 0L
  ArchitectureComposition$DominantMotifFamily <- NA_character_
  ArchitectureComposition$MotifFamilyCombination <- "None"
  ArchitectureComposition$NFullyEmbeddedSigned <- 0L
  ArchitectureComposition$PropSignedConservation <- NA_real_

  if (length(MotifFamilies) > 0) {

    for (Suffix in FamilyColumns$ColumnSuffix) {
      ArchitectureComposition[[paste0("N_", Suffix)]] <- 0L
      ArchitectureComposition[[paste0("Prop_", Suffix)]] <- 0
    }
  }

  OverlapMatch <- match(
    ArchitectureComposition$ArchitectureID,
    AllOverlapCounts$ArchitectureID
  )

  ValidOverlap <- !is.na(OverlapMatch)

  ArchitectureComposition$NMotifsOverlapping[ValidOverlap] <-
    AllOverlapCounts$NMotifsOverlapping[OverlapMatch[ValidOverlap]]

  SelectedMatch <- match(
    ArchitectureComposition$ArchitectureID,
    SelectedCounts$ArchitectureID
  )

  ValidSelected <- !is.na(SelectedMatch)

  ArchitectureComposition$NEmbeddedMotifs[ValidSelected] <-
    SelectedCounts$NEmbeddedMotifs[SelectedMatch[ValidSelected]]

  if (length(MotifFamilies) > 0 && nrow(FamilyCounts) > 0) {

    for (i in seq_len(nrow(FamilyColumns))) {

      Family <- FamilyColumns$MotifFamily[i]
      Suffix <- FamilyColumns$ColumnSuffix[i]

      CurrentFamilyCounts <- FamilyCounts[
        FamilyCounts$MotifFamily == Family,
        ,
        drop = FALSE
      ]

      FamilyMatch <- match(
        ArchitectureComposition$ArchitectureID,
        CurrentFamilyCounts$ArchitectureID
      )

      ValidFamily <- !is.na(FamilyMatch)

      ArchitectureComposition[[paste0("N_", Suffix)]][ValidFamily] <-
        CurrentFamilyCounts$NMotifs[FamilyMatch[ValidFamily]]
    }
  }

  if (length(MotifFamilies) > 0) {

    CountColumns <- paste0(
      "N_",
      FamilyColumns$ColumnSuffix
    )

    CountMatrix <- as.matrix(
      ArchitectureComposition[, CountColumns, drop = FALSE]
    )

    ArchitectureComposition$NMotifFamilies <- rowSums(
      CountMatrix > 0
    )

    ArchitectureComposition$MotifFamilyRichness <-
      ArchitectureComposition$NMotifFamilies

    ArchitectureComposition$DominantMotifFamily <- vapply(
      seq_len(nrow(CountMatrix)),
      function(i) {

        CurrentCounts <- CountMatrix[i, ]

        if (sum(CurrentCounts) == 0) {
          return(NA_character_)
        }

        Dominant <- which(
          CurrentCounts == max(CurrentCounts)
        )

        paste(
          FamilyColumns$MotifFamily[Dominant],
          collapse = ";"
        )
      },
      character(1)
    )

    ArchitectureComposition$MotifFamilyCombination <- vapply(
      seq_len(nrow(CountMatrix)),
      function(i) {

        Present <- which(CountMatrix[i, ] > 0)

        if (length(Present) == 0) {
          return("None")
        }

        paste(
          FamilyColumns$MotifFamily[Present],
          collapse = " + "
        )
      },
      character(1)
    )

    for (i in seq_len(nrow(FamilyColumns))) {

      Suffix <- FamilyColumns$ColumnSuffix
      CurrentColumn <- paste0("N_", Suffix[i])
      ProportionColumn <- paste0("Prop_", Suffix[i])

      ArchitectureComposition[[ProportionColumn]] <- ifelse(
        ArchitectureComposition$NEmbeddedMotifs > 0,
        ArchitectureComposition[[CurrentColumn]] /
          ArchitectureComposition$NEmbeddedMotifs,
        0
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Signed conservation:
  # number of fully_embedded_signed pairs divided by all overlapping motifs.
  # ---------------------------------------------------------------------------

  if (nrow(AllEmbeddings) > 0) {

    SignedPairs <- unique(AllEmbeddings[
      AllEmbeddings$EmbeddingClass == "fully_embedded_signed",
      c("ArchitectureID", "MotifID"),
      drop = FALSE
    ])

    if (nrow(SignedPairs) > 0) {

      SignedCounts <- aggregate(
        MotifID ~ ArchitectureID,
        data = SignedPairs,
        FUN = length
      )

      names(SignedCounts)[2] <- "NFullyEmbeddedSigned"

      SignedMatch <- match(
        ArchitectureComposition$ArchitectureID,
        SignedCounts$ArchitectureID
      )

      ValidSigned <- !is.na(SignedMatch)

      ArchitectureComposition$NFullyEmbeddedSigned[ValidSigned] <-
        SignedCounts$NFullyEmbeddedSigned[SignedMatch[ValidSigned]]
    }
  }

  ArchitectureComposition$PropSignedConservation <- ifelse(
    ArchitectureComposition$NMotifsOverlapping > 0,
    ArchitectureComposition$NFullyEmbeddedSigned /
      ArchitectureComposition$NMotifsOverlapping,
    NA_real_
  )

  # ---------------------------------------------------------------------------
  # Motif combination frequencies.
  # ---------------------------------------------------------------------------

  MotifCombinations <- aggregate(
    ArchitectureID ~ MotifFamilyCombination,
    data = ArchitectureComposition[
      ,
      c("ArchitectureID", "MotifFamilyCombination"),
      drop = FALSE
    ],
    FUN = length
  )

  names(MotifCombinations)[2] <- "NArchitectures"

  MotifCombinations$PropArchitectures <-
    MotifCombinations$NArchitectures /
    nrow(ArchitectureComposition)

  MotifCombinations <- MotifCombinations[
    order(
      -MotifCombinations$NArchitectures,
      MotifCombinations$MotifFamilyCombination
    ),
    ,
    drop = FALSE
  ]

  rownames(MotifCombinations) <- NULL

  # ---------------------------------------------------------------------------
  # Motif-family summary.
  # ---------------------------------------------------------------------------

  if (length(MotifFamilies) > 0) {

    FamilySummary <- do.call(
      rbind,
      lapply(seq_len(nrow(FamilyColumns)), function(i) {

        Family <- FamilyColumns$MotifFamily[i]
        Suffix <- FamilyColumns$ColumnSuffix[i]
        CountColumn <- paste0("N_", Suffix)

        FamilyCountsAcrossArchitectures <-
          ArchitectureComposition[[CountColumn]]

        data.frame(
          MotifFamily = Family,
          NEmbeddedMotifInstances = sum(
            FamilyCountsAcrossArchitectures
          ),
          NArchitecturesWithFamily = sum(
            FamilyCountsAcrossArchitectures > 0
          ),
          PropArchitecturesWithFamily = mean(
            FamilyCountsAcrossArchitectures > 0
          ),
          MeanMotifsPerArchitecture = mean(
            FamilyCountsAcrossArchitectures
          ),
          MedianMotifsPerArchitecture = median(
            FamilyCountsAcrossArchitectures
          ),
          MeanMotifsWhenPresent = if (
            any(FamilyCountsAcrossArchitectures > 0)
          ) {
            mean(
              FamilyCountsAcrossArchitectures[
                FamilyCountsAcrossArchitectures > 0
              ]
            )
          } else {
            NA_real_
          },
          stringsAsFactors = FALSE
        )
      })
    )

    rownames(FamilySummary) <- NULL

    FamilySummary <- FamilySummary[
      order(
        -FamilySummary$NEmbeddedMotifInstances,
        FamilySummary$MotifFamily
      ),
      ,
      drop = FALSE
    ]

  } else {

    FamilySummary <- data.frame(
      MotifFamily = character(),
      NEmbeddedMotifInstances = integer(),
      NArchitecturesWithFamily = integer(),
      PropArchitecturesWithFamily = numeric(),
      MeanMotifsPerArchitecture = numeric(),
      MedianMotifsPerArchitecture = numeric(),
      MeanMotifsWhenPresent = numeric(),
      stringsAsFactors = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Pairwise motif-family co-occurrence.
  # Each architecture contributes at most once to a family pair.
  # ---------------------------------------------------------------------------

  if (length(MotifFamilies) >= 2) {

    FamilyPresence <- do.call(
      cbind,
      lapply(seq_len(nrow(FamilyColumns)), function(i) {

        ArchitectureComposition[[
          paste0("N_", FamilyColumns$ColumnSuffix[i])
        ]] > 0
      })
    )

    colnames(FamilyPresence) <- MotifFamilies

    FamilyPairs <- utils::combn(
      MotifFamilies,
      2,
      simplify = FALSE
    )

    MotifCoOccurrence <- do.call(
      rbind,
      lapply(FamilyPairs, function(Pair) {

        PresentA <- FamilyPresence[, Pair[1]]
        PresentB <- FamilyPresence[, Pair[2]]

        NBoth <- sum(PresentA & PresentB)
        NEither <- sum(PresentA | PresentB)
        NFamilyA <- sum(PresentA)
        NFamilyB <- sum(PresentB)

        data.frame(
          MotifFamily1 = Pair[1],
          MotifFamily2 = Pair[2],
          NArchitecturesWithBoth = NBoth,
          NArchitecturesWithFamily1 = NFamilyA,
          NArchitecturesWithFamily2 = NFamilyB,
          Jaccard = if (NEither > 0) {
            NBoth / NEither
          } else {
            NA_real_
          },
          PFamily2GivenFamily1 = if (NFamilyA > 0) {
            NBoth / NFamilyA
          } else {
            NA_real_
          },
          PFamily1GivenFamily2 = if (NFamilyB > 0) {
            NBoth / NFamilyB
          } else {
            NA_real_
          },
          stringsAsFactors = FALSE
        )
      })
    )

    MotifCoOccurrence <- MotifCoOccurrence[
      order(
        -MotifCoOccurrence$NArchitecturesWithBoth,
        MotifCoOccurrence$MotifFamily1,
        MotifCoOccurrence$MotifFamily2
      ),
      ,
      drop = FALSE
    ]

    rownames(MotifCoOccurrence) <- NULL

  } else {

    MotifCoOccurrence <- data.frame(
      MotifFamily1 = character(),
      MotifFamily2 = character(),
      NArchitecturesWithBoth = integer(),
      NArchitecturesWithFamily1 = integer(),
      NArchitecturesWithFamily2 = integer(),
      Jaccard = numeric(),
      PFamily2GivenFamily1 = numeric(),
      PFamily1GivenFamily2 = numeric(),
      stringsAsFactors = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Architecture-to-motif map.
  # ---------------------------------------------------------------------------

  ArchitectureMotifMap <- if (nrow(SelectedEmbeddings) > 0) {

    Map <- unique(SelectedEmbeddings[
      ,
      c(
        "ArchitectureID",
        "MotifID",
        "MotifFamily",
        "EmbeddingClass"
      ),
      drop = FALSE
    ])

    Map <- Map[
      order(
        Map$ArchitectureID,
        Map$MotifFamily,
        Map$MotifID
      ),
      ,
      drop = FALSE
    ]

    rownames(Map) <- NULL
    Map

  } else {

    data.frame(
      ArchitectureID = character(),
      MotifID = character(),
      MotifFamily = character(),
      EmbeddingClass = character(),
      stringsAsFactors = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Parameters and result.
  # ---------------------------------------------------------------------------

  Parameters <- list(
    EmbeddingClass = EmbeddingData$SelectedClasses,
    NArchitectureSets = length(Validated$Architectures),
    NUniqueArchitectures = nrow(ArchitectureRegistry),
    NMotifFamilies = length(MotifFamilies),
    NSelectedMotifArchitecturePairs = nrow(SelectedEmbeddings),
    NUniqueSelectedMotifs = length(unique(
      SelectedEmbeddings$MotifID
    )),
    NArchitecturesWithSelectedMotifs = sum(
      ArchitectureComposition$NEmbeddedMotifs > 0
    ),
    NArchitecturesWithFullyEmbeddedSignedMotifs = sum(
      ArchitectureComposition$NFullyEmbeddedSigned > 0
    ),
    MotifFamilies = MotifFamilies
  )

  Result <- list(
    ArchitectureComposition = ArchitectureComposition,
    MotifCombinations = MotifCombinations,
    MotifCoOccurrence = MotifCoOccurrence,
    FamilySummary = FamilySummary,
    ArchitectureMotifMap = ArchitectureMotifMap,
    Parameters = Parameters
  )

  class(Result) <- "reguloop_architecture_motif_composition"

  Result
}


# -----------------------------------------------------------------------------
# Summary function
# -----------------------------------------------------------------------------

summarizeArchitectureMotifComposition <- function(
    composition,
    topCombinations = 10
) {

  if (!inherits(
    composition,
    "reguloop_architecture_motif_composition"
  )) {
    stop(
      "'composition' must be generated by ",
      "analyzeArchitectureMotifComposition().",
      call. = FALSE
    )
  }

  if (length(topCombinations) != 1 ||
      is.na(topCombinations) ||
      topCombinations < 1) {
    stop(
      "'topCombinations' must be a positive number.",
      call. = FALSE
    )
  }

  ArchitectureTable <- composition$ArchitectureComposition

  Summary <- list(
    Overview = data.frame(
      Metric = c(
        "Architecture sets",
        "Unique architectures",
        "Architectures with selected motifs",
        "Architectures with fully embedded signed motifs",
        "Selected motif-architecture pairs",
        "Unique embedded motifs",
        "Motif families"
      ),
      Value = c(
        composition$Parameters$NArchitectureSets,
        composition$Parameters$NUniqueArchitectures,
        sum(ArchitectureTable$NEmbeddedMotifs > 0),
        sum(ArchitectureTable$NFullyEmbeddedSigned > 0),
        composition$Parameters$NSelectedMotifArchitecturePairs,
        composition$Parameters$NUniqueSelectedMotifs,
        composition$Parameters$NMotifFamilies
      ),
      stringsAsFactors = FALSE
    ),
    FamilySummary = composition$FamilySummary,
    TopMotifCombinations = utils::head(
      composition$MotifCombinations,
      as.integer(topCombinations)
    ),
    TopCoOccurrence = utils::head(
      composition$MotifCoOccurrence,
      as.integer(topCombinations)
    )
  )

  class(Summary) <- "reguloop_architecture_motif_composition_summary"

  Summary
}


# -----------------------------------------------------------------------------
# Accessor
# -----------------------------------------------------------------------------

getArchitectureMotifComposition <- function(
    composition,
    architectureID = NULL
) {

  if (!inherits(
    composition,
    "reguloop_architecture_motif_composition"
  )) {
    stop(
      "'composition' must be generated by ",
      "analyzeArchitectureMotifComposition().",
      call. = FALSE
    )
  }

  if (is.null(architectureID)) {
    return(composition$ArchitectureComposition)
  }

  MissingIDs <- setdiff(
    architectureID,
    composition$ArchitectureComposition$ArchitectureID
  )

  if (length(MissingIDs) > 0) {
    warning(
      "Architecture ID(s) not found: ",
      paste(MissingIDs, collapse = ", "),
      call. = FALSE
    )
  }

  composition$ArchitectureComposition[
    composition$ArchitectureComposition$ArchitectureID %in%
      architectureID,
    ,
    drop = FALSE
  ]
}


# =============================================================================
# Example
# =============================================================================
#
# ArchitectureList <- list(
#   Arch2x2 = Arch2x2,
#   Arch2x3Connected = Arch2x3Connected,
#   Arch3x2Connected = Arch3x2Connected,
#   Arch3x3Connected = Arch3x3Connected
# )
#
# ArchitectureMotifComposition <- analyzeArchitectureMotifComposition(
#   embedding = ArchitectureEmbedding,
#   architectures = ArchitectureList,
#   embeddingClass = "fully_embedded_signed"
# )
#
# ArchitectureMotifComposition$ArchitectureComposition
# ArchitectureMotifComposition$MotifCombinations
# ArchitectureMotifComposition$MotifCoOccurrence
# ArchitectureMotifComposition$FamilySummary
#
# CompositionSummary <- summarizeArchitectureMotifComposition(
#   ArchitectureMotifComposition,
#   topCombinations = 10
# )
#
# CompositionSummary$Overview
# CompositionSummary$FamilySummary
# CompositionSummary$TopMotifCombinations
# CompositionSummary$TopCoOccurrence
#
# # Retrieve selected architectures:
# getArchitectureMotifComposition(
#   ArchitectureMotifComposition,
#   architectureID = c(
#     "RRA_026ff8d57e1c",
#     "RRA_030ae303f841"
#   )
# )
#
# # Optional secondary analysis including partial overlaps:
# ArchitectureMotifCompositionAll <- analyzeArchitectureMotifComposition(
#   embedding = ArchitectureEmbedding,
#   architectures = ArchitectureList,
#   embeddingClass = c(
#     "fully_embedded_signed",
#     "fully_embedded_directed",
#     "embedded_with_sign_mismatch",
#     "embedded_directed"
#   )
# )
#
# =============================================================================
