testthat::test_that("visual edge aggregation preserves distinct semantics", {
  TestEdges <- data.frame(
    Source = c("A", "A", "A", "B", "A", "A", "C"),
    Target = c("B", "B", "B", "A", "B", "C", "D"),
    InteractionType = c("activation", "positive regulation", "inhibition",
                        "activation", "PPI", NA, "binding"),
    Sign = c("activation", "activation", "repression", "activation",
             "unknown", "unknown", "unknown"),
    Confidence = c(.8, .9, .7, .95, .6, .4, .5),
    Evidence = c("Paper1", "Paper2", "Paper3", "Paper4",
                 "PPIdb", "unknown", "Paper5"),
    stringsAsFactors = FALSE
  )
  TestNodes <- data.frame(
    Node = c("A", "B", "C", "D"),
    NodeWeight = c(2, 5, 3, 1)
  )
  TestNetwork <- readReguNetwork(
    TestEdges, interaction_type = "InteractionType", sign = "Sign",
    confidence = "Confidence", nodes = TestNodes, node_id = "Node"
  )
  Prepared <- ReguLoopR:::prepareNetworkVisualization(TestNetwork)
  Aggregated <- ReguLoopR:::aggregateVisualEdges(
    Prepared, aggregation = "sum"
  )

  AB <- Aggregated[
    Aggregated$Source == "A" & Aggregated$Target == "B", ,
    drop = FALSE
  ]
  testthat::expect_equal(nrow(AB), 3L)
  testthat::expect_true(any(
    AB$RegulatoryEffect == "positive" & AB$EdgeRecordCount == 2L
  ))
  testthat::expect_true(any(AB$RegulatoryEffect == "negative"))
  testthat::expect_true(any(AB$InteractionType == "ppi"))
})

testthat::test_that("raw and semantic static plots retain edge provenance", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("ggrepel")
  TestEdges <- data.frame(
    Source = c("A", "A", "A", "B", "A", "A", "C"),
    Target = c("B", "B", "B", "A", "B", "C", "D"),
    InteractionType = c("activation", "positive regulation", "inhibition",
                        "activation", "PPI", NA, "binding"),
    Sign = c("activation", "activation", "repression", "activation",
             "unknown", "unknown", "unknown"),
    Confidence = c(.8, .9, .7, .95, .6, .4, .5),
    Evidence = c("Paper1", "Paper2", "Paper3", "Paper4",
                 "PPIdb", "unknown", "Paper5"),
    stringsAsFactors = FALSE
  )
  TestNodes <- data.frame(
    Node = c("A", "B", "C", "D"),
    NodeWeight = c(2, 5, 3, 1)
  )
  TestNetwork <- readReguNetwork(
    TestEdges, interaction_type = "InteractionType", sign = "Sign",
    confidence = "Confidence", nodes = TestNodes, node_id = "Node"
  )

  RawPlot <- plotReguNetworkRaw(TestNetwork, edge_geometry = "mixed")
  SemanticPlot <- plotReguNetwork(TestNetwork, motif_selection = "none")
  testthat::expect_s3_class(RawPlot, "ggplot")
  testthat::expect_s3_class(SemanticPlot, "ggplot")

  RawPairs <- unique(data.frame(
    Source = pmin(TestNetwork$Source, TestNetwork$Target),
    Target = pmax(TestNetwork$Source, TestNetwork$Target)
  ))
  testthat::expect_equal(
    nrow(attr(RawPlot, "network_edges")), nrow(RawPairs)
  )
  testthat::expect_equal(
    nrow(attr(RawPlot, "raw_input_edges")), nrow(TestNetwork)
  )
  testthat::expect_equal(
    nrow(attr(SemanticPlot, "network_edges")),
    nrow(ReguLoopR:::aggregateVisualEdges(
      ReguLoopR:::prepareNetworkVisualization(TestNetwork),
      aggregation = "sum"
    ))
  )

  WeightedPlot <- plotReguNetwork(
    TestNetwork, motif_selection = "none",
    edge_weight = "Confidence", node_weight = "NodeWeight"
  )
  testthat::expect_s3_class(WeightedPlot, "ggplot")
})
