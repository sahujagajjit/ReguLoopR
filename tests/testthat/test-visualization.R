testthat::test_that("network edge semantics and annotations are preserved", {
  TestEdges <- data.frame(
    Source = c("TF1", "TF2", "P1", "P2", "GeneA"),
    Target = c("Gene1", "Gene2", "P2", "P3", "GeneB"),
    InteractionType = c("activation", "repression", "PPI",
                        "co-expression", NA),
    Confidence = c(.9, .8, .7, .6, .5),
    Evidence = c("ChIP", "validated", "physical", "correlation",
                 "unspecified"),
    stringsAsFactors = FALSE
  )

  TestNetwork <- readReguNetwork(TestEdges)
  testthat::expect_s3_class(TestNetwork, "reguloop_network")
  testthat::expect_true(all(c(
    "InteractionType", "InteractionTypeRaw", "Evidence"
  ) %in% names(TestNetwork)))

  Prepared <- ReguLoopR:::prepareNetworkVisualization(TestNetwork)
  testthat::expect_identical(
    Prepared$EdgeEndpoint, c("arrow", "bar", "none", "none", "none")
  )
  testthat::expect_identical(
    Prepared$EdgeLineType, c("solid", "solid", "solid", "solid", "dotted")
  )
  testthat::expect_identical(
    Prepared$RegulatoryEffect,
    c("positive", "negative", "not_applicable", "not_applicable", "unknown")
  )
})

testthat::test_that("static network plots accept the current public API", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("ggrepel")
  DemoEdges <- data.frame(
    Source = c("A", "A", "B", "C", "D", "E"),
    Target = c("B", "C", "C", "A", "E", "D"),
    InteractionType = c("activation", "activation", "repression",
                        "activation", "inhibition", "unknown"),
    stringsAsFactors = FALSE
  )
  DemoNetwork <- readReguNetwork(DemoEdges)
  FFL <- findFFL(DemoNetwork)
  FBL <- findFBL(DemoNetwork)

  P1 <- plotReguNetwork(DemoNetwork, ffl = FFL, fbl = FBL)
  P2 <- plotReguNetwork(
    DemoNetwork, ffl = FFL, fbl = FBL,
    motif_selection = "ffl", statistics = FALSE
  )
  P3 <- plotReguNetwork(
    DemoNetwork, ffl = FFL, fbl = FBL,
    motif_selection = "fbl", statistics = FALSE
  )
  testthat::expect_s3_class(P1, "ggplot")
  testthat::expect_s3_class(P2, "ggplot")
  testthat::expect_s3_class(P3, "ggplot")

  Stats <- summarizeReguNetwork(DemoNetwork, FFL, FBL)
  testthat::expect_true(is.list(Stats))
  testthat::expect_true("Statistics" %in% names(Stats))
})

testthat::test_that(
  "static network plotting preserves the user's RNG state",
  {
    testthat::skip_if_not_installed("ggplot2")
    testthat::skip_if_not_installed("ggrepel")
    
    DemoEdges <- data.frame(
      Source = c("A", "A", "B", "C", "D", "E"),
      Target = c("B", "C", "C", "A", "E", "D"),
      InteractionType = c(
        "activation", "activation", "repression",
        "activation", "inhibition", "unknown"
      ),
      stringsAsFactors = FALSE
    )
    
    DemoNetwork <- readReguNetwork(DemoEdges)
    
    set.seed(987)
    SeedBefore <- .Random.seed
    RNGKindBefore <- RNGkind()
    
    invisible(plotReguNetwork(DemoNetwork))
    
    testthat::expect_identical(.Random.seed, SeedBefore)
    testthat::expect_identical(RNGkind(), RNGKindBefore)
  }
)
