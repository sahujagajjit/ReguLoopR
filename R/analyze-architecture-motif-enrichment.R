# =============================================================================
# ReguLoopR
# Statistical enrichment and association analysis of regulatory motif families
#
# Main functions:
#   analyzeArchitectureMotifEnrichment()
#   summarizeArchitectureMotifEnrichment()
#   getArchitectureMotifEnrichment()
#
# Input:
#   Output from analyzeArchitectureMotifComposition()
#
# Statistical unit:
#   One unique regulatory architecture. Motif-architecture pairs are not
#   treated as independent observations.
# =============================================================================


# -----------------------------------------------------------------------------
# Internal validation and utility functions
# -----------------------------------------------------------------------------

.validate_architecture_motif_enrichment <- function(
    composition,
    architectureClass,
    pAdjustMethod,
    confidenceLevel
) {

  if (!is.list(composition) ||
      is.null(composition$ArchitectureComposition) ||
      !is.data.frame(composition$ArchitectureComposition)) {
    stop(
      "'composition' must be the output of ",
      "analyzeArchitectureMotifComposition() and contain ",
      "'ArchitectureComposition'.",
      call. = FALSE
    )
  }

  RequiredColumns <- c(
    "ArchitectureID",
    "ArchitectureSets",
    "MotifFamilyCombination"
  )

  MissingColumns <- setdiff(
    RequiredColumns,
    names(composition$ArchitectureComposition)
  )

  if (length(MissingColumns) > 0) {
    stop(
      "ArchitectureComposition is missing required columns: ",
      paste(MissingColumns, collapse = ", "),
      call. = FALSE
    )
  }

  ArchitectureTable <- composition$ArchitectureComposition

  if (anyNA(ArchitectureTable$ArchitectureID) ||
      any(!nzchar(as.character(ArchitectureTable$ArchitectureID)))) {
    stop(
      "ArchitectureID contains missing or empty values.",
      call. = FALSE
    )
  }

  if (anyDuplicated(as.character(ArchitectureTable$ArchitectureID))) {
    stop(
      "ArchitectureComposition must contain one row per unique ",
      "ArchitectureID.",
      call. = FALSE
    )
  }

  if (!is.character(pAdjustMethod) ||
      length(pAdjustMethod) != 1 ||
      !pAdjustMethod %in% stats::p.adjust.methods) {
    stop(
      "'pAdjustMethod' must be one of: ",
      paste(stats::p.adjust.methods, collapse = ", "),
      call. = FALSE
    )
  }

  if (!is.numeric(confidenceLevel) ||
      length(confidenceLevel) != 1 ||
      is.na(confidenceLevel) ||
      confidenceLevel <= 0 ||
      confidenceLevel >= 1) {
    stop(
      "'confidenceLevel' must be a single number between 0 and 1.",
      call. = FALSE
    )
  }

  FamilyColumns <- grep(
    "^N_",
    names(ArchitectureTable),
    value = TRUE
  )

  if (length(FamilyColumns) == 0) {
    stop(
      "No motif-family count columns (N_*) were found in ",
      "ArchitectureComposition.",
      call. = FALSE
    )
  }

  FamilyNames <- sub("^N_", "", FamilyColumns)

  if (any(!vapply(
    ArchitectureTable[, FamilyColumns, drop = FALSE],
    is.numeric,
    logical(1)
  ))) {
    stop(
      "All motif-family count columns must be numeric.",
      call. = FALSE
    )
  }

  if (any(as.matrix(
    ArchitectureTable[, FamilyColumns, drop = FALSE]
  ) < 0, na.rm = TRUE)) {
    stop(
      "Motif-family counts cannot be negative.",
      call. = FALSE
    )
  }

  ArchitectureSets <- unique(unlist(
    strsplit(
      as.character(ArchitectureTable$ArchitectureSets),
      ";",
      fixed = TRUE
    ),
    use.names = FALSE
  ))

  ArchitectureSets <- ArchitectureSets[
    !is.na(ArchitectureSets) & nzchar(ArchitectureSets)
  ]

  if (is.null(architectureClass)) {

    if (length(ArchitectureSets) < 2) {
      stop(
        "At least two architecture sets are required to derive ",
        "architecture classes. Supply 'architectureClass' explicitly ",
        "if the composition contains only one set.",
        call. = FALSE
      )
    }

    ClassParts <- strsplit(
      as.character(ArchitectureTable$ArchitectureSets),
      ";",
      fixed = TRUE
    )

    NClassesPerArchitecture <- lengths(ClassParts)

    if (any(NClassesPerArchitecture != 1)) {
      ProblemIDs <- ArchitectureTable$ArchitectureID[
        NClassesPerArchitecture != 1
      ]

      stop(
        "Architecture sets are not mutually exclusive: ",
        length(ProblemIDs),
        " architecture(s) occur in more than one set. ",
        "Resolve set membership or supply a single, explicit ",
        "'architectureClass' vector named by ArchitectureID.",
        call. = FALSE
      )
    }

    DerivedClass <- vapply(
      ClassParts,
      function(x) x[1],
      character(1)
    )

    names(DerivedClass) <- as.character(
      ArchitectureTable$ArchitectureID
    )

    architectureClass <- DerivedClass

  } else {

    if (is.data.frame(architectureClass)) {

      if (!all(c("ArchitectureID", "ArchitectureClass") %in%
               names(architectureClass))) {
        stop(
          "A data.frame 'architectureClass' must contain ",
          "'ArchitectureID' and 'ArchitectureClass'.",
          call. = FALSE
        )
      }

      if (anyDuplicated(architectureClass$ArchitectureID)) {
        stop(
          "'architectureClass' contains duplicated ArchitectureID values.",
          call. = FALSE
        )
      }

      ClassVector <- as.character(
        architectureClass$ArchitectureClass
      )
      names(ClassVector) <- as.character(
        architectureClass$ArchitectureID
      )
      architectureClass <- ClassVector
    }

    if (!is.character(architectureClass) ||
        is.null(names(architectureClass))) {
      stop(
        "'architectureClass' must be a named character vector ",
        "or a data.frame with ArchitectureID and ArchitectureClass.",
        call. = FALSE
      )
    }

    if (anyDuplicated(names(architectureClass))) {
      stop(
        "Architecture IDs in 'architectureClass' must be unique.",
        call. = FALSE
      )
    }

    MissingClassIDs <- setdiff(
      as.character(ArchitectureTable$ArchitectureID),
      names(architectureClass)
    )

    if (length(MissingClassIDs) > 0) {
      stop(
        "No architecture class was supplied for ",
        length(MissingClassIDs),
        " architecture(s).",
        call. = FALSE
      )
    }

    architectureClass <- architectureClass[
      as.character(ArchitectureTable$ArchitectureID)
    ]
  }

  if (anyNA(architectureClass) ||
      any(!nzchar(architectureClass))) {
    stop(
      "Architecture classes cannot be missing or empty.",
      call. = FALSE
    )
  }

  if (length(unique(architectureClass)) < 2) {
    stop(
      "At least two architecture classes are required for ",
      "class enrichment analysis.",
      call. = FALSE
    )
  }

  list(
    ArchitectureTable = ArchitectureTable,
    FamilyColumns = FamilyColumns,
    FamilyNames = FamilyNames,
    ArchitectureClass = architectureClass
  )
}


.run_fisher_enrichment <- function(
    A,
    B,
    confidenceLevel = 0.95
) {

  A <- as.logical(A)
  B <- as.logical(B)

  Valid <- !is.na(A) & !is.na(B)
  A <- A[Valid]
  B <- B[Valid]

  # Cell layout:
  #             B present   B absent
  # A present       a           b
  # A absent        c           d
  a <- sum(A & B)
  b <- sum(A & !B)
  c <- sum(!A & B)
  d <- sum(!A & !B)

  Contingency <- matrix(
    c(a, b, c, d),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("FeaturePresent", "FeatureAbsent"),
      c("ComparisonPresent", "ComparisonAbsent")
    )
  )

  Test <- tryCatch(
    stats::fisher.test(
      Contingency,
      alternative = "two.sided",
      conf.int = TRUE,
      conf.level = confidenceLevel
    ),
    error = function(e) NULL
  )

  ExactOR <- if (is.null(Test) || is.null(Test$estimate)) {
    NA_real_
  } else {
    unname(Test$estimate)
  }

  ExactCI <- if (is.null(Test) || is.null(Test$conf.int)) {
    c(NA_real_, NA_real_)
  } else {
    unname(Test$conf.int)
  }

  # Haldane-Anscombe correction: add 0.5 to all four cells when at
  # least one cell is zero. The corrected Wald interval is reported
  # separately from Fisher's exact conditional estimate and interval.
  CorrectionApplied <- any(c(a, b, c, d) == 0)

  CorrectionValue <- if (CorrectionApplied) 0.5 else 0

  AdjustedCells <- c(a, b, c, d) + CorrectionValue

  CorrectedOR <- (
    AdjustedCells[1] * AdjustedCells[4]
  ) / (
    AdjustedCells[2] * AdjustedCells[3]
  )

  LogOR <- log(CorrectedOR)
  SELogOR <- sqrt(sum(1 / AdjustedCells))
  ZValue <- stats::qnorm(1 - (1 - confidenceLevel) / 2)

  CorrectedCI <- exp(
    LogOR + c(-1, 1) * ZValue * SELogOR
  )

  list(
    Contingency = Contingency,
    CellA = a,
    CellB = b,
    CellC = c,
    CellD = d,
    OddsRatio = ExactOR,
    CI_lower = if (length(ExactCI) >= 1) ExactCI[1] else NA_real_,
    CI_upper = if (length(ExactCI) >= 2) ExactCI[2] else NA_real_,
    OddsRatioCorrected = CorrectedOR,
    CI_lowerCorrected = CorrectedCI[1],
    CI_upperCorrected = CorrectedCI[2],
    ContinuityCorrectionApplied = CorrectionApplied,
    PValue = if (is.null(Test)) NA_real_ else Test$p.value
  )
}

# -----------------------------------------------------------------------------
# Main analysis
# -----------------------------------------------------------------------------

analyzeArchitectureMotifEnrichment <- function(
    composition,
    architectureClass = NULL,
    pAdjustMethod = "BH",
    confidenceLevel = 0.95
) {

  Validated <- .validate_architecture_motif_enrichment(
    composition = composition,
    architectureClass = architectureClass,
    pAdjustMethod = pAdjustMethod,
    confidenceLevel = confidenceLevel
  )

  ArchitectureTable <- Validated$ArchitectureTable
  FamilyColumns <- Validated$FamilyColumns
  MotifFamilies <- Validated$FamilyNames
  ArchitectureClass <- Validated$ArchitectureClass

  ArchitectureTable$ArchitectureClass <- unname(
    ArchitectureClass[
      as.character(ArchitectureTable$ArchitectureID)
    ]
  )

  # Binary family-presence matrix: one row per unique architecture.
  FamilyPresence <- as.data.frame(
    lapply(
      ArchitectureTable[, FamilyColumns, drop = FALSE],
      function(x) x > 0
    ),
    check.names = FALSE
  )

  names(FamilyPresence) <- MotifFamilies

  NArchitectures <- nrow(ArchitectureTable)
  ArchitectureClasses <- unique(ArchitectureTable$ArchitectureClass)

  # ---------------------------------------------------------------------------
  # 1. Pairwise motif-family association
  # ---------------------------------------------------------------------------

  FamilyPairs <- if (length(MotifFamilies) >= 2) {
    utils::combn(MotifFamilies, 2, simplify = FALSE)
  } else {
    list()
  }

  PairwiseResults <- lapply(FamilyPairs, function(Pair) {

    Family1 <- Pair[1]
    Family2 <- Pair[2]

    Present1 <- FamilyPresence[[Family1]]
    Present2 <- FamilyPresence[[Family2]]

    Test <- .run_fisher_enrichment(
      Present1,
      Present2,
      confidenceLevel = confidenceLevel
    )

    NBoth <- sum(Present1 & Present2)
    NFamily1 <- sum(Present1)
    NFamily2 <- sum(Present2)
    NUnion <- sum(Present1 | Present2)

    data.frame(
      MotifFamily1 = Family1,
      MotifFamily2 = Family2,
      NArchitectures = NArchitectures,
      NArchitecturesWithBoth = NBoth,
      NArchitecturesWithFamily1 = NFamily1,
      NArchitecturesWithFamily2 = NFamily2,
      NFamily1Only = sum(Present1 & !Present2),
      NFamily2Only = sum(!Present1 & Present2),
      NNeither = sum(!Present1 & !Present2),
      CellA_Both = Test$CellA,
      CellB_Family1Only = Test$CellB,
      CellC_Family2Only = Test$CellC,
      CellD_Neither = Test$CellD,
      Jaccard = if (NUnion > 0) NBoth / NUnion else NA_real_,
      PFamily2GivenFamily1 = if (NFamily1 > 0) {
        NBoth / NFamily1
      } else {
        NA_real_
      },
      PFamily1GivenFamily2 = if (NFamily2 > 0) {
        NBoth / NFamily2
      } else {
        NA_real_
      },
      OddsRatio = Test$OddsRatio,
      CI_lower = Test$CI_lower,
      CI_upper = Test$CI_upper,
      OddsRatioCorrected = Test$OddsRatioCorrected,
      CI_lowerCorrected = Test$CI_lowerCorrected,
      CI_upperCorrected = Test$CI_upperCorrected,
      ContinuityCorrectionApplied = Test$ContinuityCorrectionApplied,
      PValue = Test$PValue,
      stringsAsFactors = FALSE
    )
  })

  if (length(PairwiseResults) > 0) {
    PairwiseEnrichment <- do.call(rbind, PairwiseResults)
    PairwiseEnrichment$PAdjusted <- stats::p.adjust(
      PairwiseEnrichment$PValue,
      method = pAdjustMethod
    )
    PairwiseEnrichment$Association <- ifelse(
      is.na(PairwiseEnrichment$PAdjusted) |
        PairwiseEnrichment$PAdjusted >= 0.05,
      "not_significant",
      ifelse(
        PairwiseEnrichment$OddsRatio > 1,
        "positive_association",
        ifelse(
          PairwiseEnrichment$OddsRatio < 1,
          "negative_association",
          "no_association"
        )
      )
    )
    PairwiseEnrichment <- PairwiseEnrichment[
      order(
        PairwiseEnrichment$PAdjusted,
        PairwiseEnrichment$PValue,
        na.last = TRUE
      ),
      ,
      drop = FALSE
    ]
    rownames(PairwiseEnrichment) <- NULL
  } else {
    PairwiseEnrichment <- data.frame()
  }

  # ---------------------------------------------------------------------------
  # 2. Motif-family enrichment across architecture classes.
  #
  # Each class is compared against all architectures outside that class.
  # The unit remains one unique architecture.
  # ---------------------------------------------------------------------------

  ClassResults <- list()
  ResultIndex <- 0L

  for (Family in MotifFamilies) {

    FamilyPresent <- FamilyPresence[[Family]]

    for (Class in ArchitectureClasses) {

      InClass <- ArchitectureTable$ArchitectureClass == Class

      Test <- .run_fisher_enrichment(
        A = FamilyPresent,
        B = InClass,
        confidenceLevel = confidenceLevel
      )

      NClass <- sum(InClass)
      NOther <- sum(!InClass)
      NPresentClass <- sum(FamilyPresent & InClass)
      NPresentOther <- sum(FamilyPresent & !InClass)

      ResultIndex <- ResultIndex + 1L

      ClassResults[[ResultIndex]] <- data.frame(
        MotifFamily = Family,
        ArchitectureClass = Class,
        NArchitecturesInClass = NClass,
        NArchitecturesOutsideClass = NOther,
        NFamilyInClass = NPresentClass,
        NFamilyOutsideClass = NPresentOther,
        NNoFamilyInClass = NClass - NPresentClass,
        NNoFamilyOutsideClass = NOther - NPresentOther,
        CellA_FamilyPresentInClass = Test$CellA,
        CellB_FamilyPresentOutsideClass = Test$CellB,
        CellC_FamilyAbsentInClass = Test$CellC,
        CellD_FamilyAbsentOutsideClass = Test$CellD,
        PropFamilyInClass = if (NClass > 0) {
          NPresentClass / NClass
        } else {
          NA_real_
        },
        PropFamilyOutsideClass = if (NOther > 0) {
          NPresentOther / NOther
        } else {
          NA_real_
        },
        OddsRatio = Test$OddsRatio,
        CI_lower = Test$CI_lower,
        CI_upper = Test$CI_upper,
        OddsRatioCorrected = Test$OddsRatioCorrected,
        CI_lowerCorrected = Test$CI_lowerCorrected,
        CI_upperCorrected = Test$CI_upperCorrected,
        ContinuityCorrectionApplied = Test$ContinuityCorrectionApplied,
        PValue = Test$PValue,
        stringsAsFactors = FALSE
      )
    }
  }

  ClassEnrichment <- if (length(ClassResults) > 0) {
    do.call(rbind, ClassResults)
  } else {
    data.frame()
  }

  if (nrow(ClassEnrichment) > 0) {

    # Correct across the complete family-by-class test collection.
    ClassEnrichment$PAdjusted <- stats::p.adjust(
      ClassEnrichment$PValue,
      method = pAdjustMethod
    )

    ClassEnrichment$EnrichmentStatus <- ifelse(
      is.na(ClassEnrichment$PAdjusted) |
        ClassEnrichment$PAdjusted >= 0.05,
      "not_significant",
      ifelse(
        ClassEnrichment$OddsRatio > 1,
        "enriched",
        ifelse(
          ClassEnrichment$OddsRatio < 1,
          "depleted",
          "not_differential"
        )
      )
    )

    ClassEnrichment <- ClassEnrichment[
      order(
        ClassEnrichment$PAdjusted,
        ClassEnrichment$PValue,
        ClassEnrichment$MotifFamily,
        ClassEnrichment$ArchitectureClass,
        na.last = TRUE
      ),
      ,
      drop = FALSE
    ]

    rownames(ClassEnrichment) <- NULL
  }

  # ---------------------------------------------------------------------------
  # 3. Architecture-level descriptive frequency table.
  # ---------------------------------------------------------------------------

  FrequencyResults <- list()
  FrequencyIndex <- 0L

  for (Family in MotifFamilies) {

    FamilyPresent <- FamilyPresence[[Family]]

    for (Class in ArchitectureClasses) {

      InClass <- ArchitectureTable$ArchitectureClass == Class
      NClass <- sum(InClass)
      NPresent <- sum(FamilyPresent & InClass)

      FrequencyIndex <- FrequencyIndex + 1L

      FrequencyResults[[FrequencyIndex]] <- data.frame(
        MotifFamily = Family,
        ArchitectureClass = Class,
        NArchitectures = NClass,
        NArchitecturesWithFamily = NPresent,
        NArchitecturesWithoutFamily = NClass - NPresent,
        PropArchitecturesWithFamily = if (NClass > 0) {
          NPresent / NClass
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    }
  }

  FamilyClassSummary <- if (length(FrequencyResults) > 0) {
    do.call(rbind, FrequencyResults)
  } else {
    data.frame()
  }

  # ---------------------------------------------------------------------------
  # 4. Consolidated architecture-class annotation.
  # ---------------------------------------------------------------------------

  ArchitectureAnnotation <- ArchitectureTable[
    ,
    c(
      "ArchitectureID",
      "ArchitectureSets",
      "ArchitectureClass",
      "MotifFamilyCombination",
      FamilyColumns
    ),
    drop = FALSE
  ]

  names(ArchitectureAnnotation)[
    match(FamilyColumns, names(ArchitectureAnnotation))
  ] <- paste0("N_", MotifFamilies)

  # ---------------------------------------------------------------------------
  # 5. Parameters and result object.
  # ---------------------------------------------------------------------------

  Parameters <- list(
    NArchitectures = NArchitectures,
    NMotifFamilies = length(MotifFamilies),
    MotifFamilies = MotifFamilies,
    ArchitectureClasses = ArchitectureClasses,
    PAdjustMethod = pAdjustMethod,
    ConfidenceLevel = confidenceLevel,
    OddsRatioMethod = paste(
      "Fisher exact conditional estimate plus Haldane-Anscombe",
      "corrected estimate when any contingency cell is zero"
    ),
    CorrectedConfidenceInterval = paste(
      "Wald interval on the log odds-ratio scale using",
      "Haldane-Anscombe adjusted cells"
    ),
    StatisticalUnit = "Unique regulatory architecture",
    PairwiseTests = nrow(PairwiseEnrichment),
    FamilyByClassTests = nrow(ClassEnrichment),
    ArchitectureClassSource = if (
      is.null(composition$Parameters$NArchitectureSets)
    ) {
      "Supplied or derived architecture-class vector"
    } else {
      "ArchitectureSets membership in composition registry"
    }
  )

  Result <- list(
    PairwiseEnrichment = PairwiseEnrichment,
    ClassEnrichment = ClassEnrichment,
    FamilyClassSummary = FamilyClassSummary,
    ArchitectureAnnotation = ArchitectureAnnotation,
    Parameters = Parameters
  )

  class(Result) <- c(
    "reguloop_architecture_motif_enrichment",
    "list"
  )

  Result
}


# -----------------------------------------------------------------------------
# Summary function
# -----------------------------------------------------------------------------

summarizeArchitectureMotifEnrichment <- function(
    enrichment,
    topPairs = 10,
    topClassResults = 20,
    significanceThreshold = 0.05
) {

  if (!inherits(
    enrichment,
    "reguloop_architecture_motif_enrichment"
  )) {
    stop(
      "'enrichment' must be the output of ",
      "analyzeArchitectureMotifEnrichment().",
      call. = FALSE
    )
  }

  if (!is.numeric(topPairs) || length(topPairs) != 1 ||
      is.na(topPairs) || topPairs < 1) {
    stop("'topPairs' must be a positive number.", call. = FALSE)
  }

  if (!is.numeric(topClassResults) || length(topClassResults) != 1 ||
      is.na(topClassResults) || topClassResults < 1) {
    stop(
      "'topClassResults' must be a positive number.",
      call. = FALSE
    )
  }

  if (!is.numeric(significanceThreshold) ||
      length(significanceThreshold) != 1 ||
      is.na(significanceThreshold) ||
      significanceThreshold <= 0 ||
      significanceThreshold >= 1) {
    stop(
      "'significanceThreshold' must be between 0 and 1.",
      call. = FALSE
    )
  }

  Pairwise <- enrichment$PairwiseEnrichment
  ClassResults <- enrichment$ClassEnrichment

  SignificantPairs <- if (nrow(Pairwise) > 0) {
    Pairwise[
      !is.na(Pairwise$PAdjusted) &
        Pairwise$PAdjusted < significanceThreshold,
      ,
      drop = FALSE
    ]
  } else {
    Pairwise
  }

  SignificantClassResults <- if (nrow(ClassResults) > 0) {
    ClassResults[
      !is.na(ClassResults$PAdjusted) &
        ClassResults$PAdjusted < significanceThreshold,
      ,
      drop = FALSE
    ]
  } else {
    ClassResults
  }

  list(
    Overview = list(
      NArchitectures = enrichment$Parameters$NArchitectures,
      NMotifFamilies = enrichment$Parameters$NMotifFamilies,
      NArchitectureClasses = length(
        enrichment$Parameters$ArchitectureClasses
      ),
      NPairwiseTests = nrow(Pairwise),
      NSignificantPairwiseAssociations = nrow(SignificantPairs),
      NFamilyByClassTests = nrow(ClassResults),
      NSignificantFamilyByClassResults = nrow(
        SignificantClassResults
      ),
      PAdjustMethod = enrichment$Parameters$PAdjustMethod,
      SignificanceThreshold = significanceThreshold
    ),
    TopPairwiseAssociations = if (nrow(Pairwise) > 0) {
      head(Pairwise, as.integer(topPairs))
    } else {
      Pairwise
    },
    SignificantPairwiseAssociations = SignificantPairs,
    TopClassEnrichment = if (nrow(ClassResults) > 0) {
      head(ClassResults, as.integer(topClassResults))
    } else {
      ClassResults
    },
    SignificantClassEnrichment = SignificantClassResults,
    FamilyClassSummary = enrichment$FamilyClassSummary
  )
}


# -----------------------------------------------------------------------------
# Accessor function
# -----------------------------------------------------------------------------

getArchitectureMotifEnrichment <- function(
    enrichment,
    result = c(
      "pairwise",
      "class",
      "frequency",
      "architectures",
      "parameters"
    )
) {

  if (!inherits(
    enrichment,
    "reguloop_architecture_motif_enrichment"
  )) {
    stop(
      "'enrichment' must be the output of ",
      "analyzeArchitectureMotifEnrichment().",
      call. = FALSE
    )
  }

  result <- match.arg(result)

  switch(
    result,
    pairwise = enrichment$PairwiseEnrichment,
    class = enrichment$ClassEnrichment,
    frequency = enrichment$FamilyClassSummary,
    architectures = enrichment$ArchitectureAnnotation,
    parameters = enrichment$Parameters
  )
}
