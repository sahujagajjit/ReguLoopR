# ReguLoopR static visualization workflow
###############################################################################
# ReguLoopR static network visualization workflow
###############################################################################

library(ReguLoopR)

# Load an example network distributed with ReguLoopR
EdgeFile <- system.file(
  "extdata",
  "MixedRegulatoryEdges.csv",
  package = "ReguLoopR"
)

stopifnot(nzchar(EdgeFile), file.exists(EdgeFile))

EdgeData <- utils::read.csv(
  EdgeFile,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

ReguNet <- readReguNetwork(EdgeData)

# Detect regulatory motifs
FFLs <- findFFL(ReguNet)
FBLs <- findFBL(ReguNet)

# Output directory for the exported network figures.
# The temporary directory avoids modifying the user's working directory.
PlotDir <- file.path(
  tempdir(),
  "ReguLoopR_NetworkFigures"
)

OutputFormat <- "svg"
PlotWidth <- 12
PlotHeight <- 10
PlotDPI <- 300
PlotBackground <- "white"

dir.create(
  PlotDir,
  showWarnings = FALSE,
  recursive = TRUE
)

SaveNetworkPlot <- function(
    Plot, FileName, Width = PlotWidth, Height = PlotHeight,
    Format = OutputFormat, DPI = PlotDPI, Background = PlotBackground
) {
  Format <- tolower(Format)
  ValidFormats <- c("svg", "pdf", "png", "jpg", "tiff")
  if (!Format %in% ValidFormats) stop("Unsupported output format: ", Format)
  if (Format == "svg" && !requireNamespace("svglite", quietly = TRUE)) {
    stop("Please install svglite to export SVG files.")
  }
  OutFile <- file.path(PlotDir, paste0(FileName, ".", Format))
  ggplot2::ggsave(OutFile, plot = Plot, width = Width, height = Height,
                  units = "in", dpi = DPI, bg = Background)
  message("Saved: ", OutFile)
  invisible(OutFile)
}

# A. Raw input representation: no arrows, T-bars, dotted semantics, or motif colours.
RawNetwork <- plotReguNetworkRaw(
  ReguNet, edge_geometry = "straight", title = "Raw Input Network",
  layout = "fr", seed = 123
)
SaveNetworkPlot(RawNetwork, "A_RawNetwork")

# B. Semantically transformed network: arrow, T-bar, plain, dotted.
SemanticNetwork <- plotReguNetwork(
  ReguNet, motif_selection = "none", plot_mode = "semantic",
  edge_geometry = "mixed", title = "Semantically Transformed Network",
  layout = "fr", seed = 123
)
SaveNetworkPlot(SemanticNetwork, "B_SemanticNetwork")

# C. Complete network with all FFLs and FBLs highlighted.
AllMotifNetwork <- plotReguNetworkMotifs(
  ReguNet, ffl = FFLs, fbl = FBLs,
  show_context_edges = TRUE, edge_geometry = "curved",
  title = "Regulatory Network with FFLs and FBLs",
  layout = "fr", seed = 123
)
SaveNetworkPlot(AllMotifNetwork, "C_AllFFLs_FBLs")

# D. FFL-only and FBL-only highlighting; the complete network remains visible.
FFLNetwork <- plotReguNetwork(
  ReguNet, ffl = FFLs, fbl = FBLs, motif_selection = "ffl",
  show_context_edges = TRUE, title = "Network with FFLs",
  layout = "fr", seed = 123
)
SaveNetworkPlot(FFLNetwork, "D_FFLs")

FBLNetwork <- plotReguNetwork(
  ReguNet, ffl = FFLs, fbl = FBLs, motif_selection = "fbl",
  show_context_edges = TRUE, title = "Network with FBLs",
  layout = "fr", seed = 123
)
SaveNetworkPlot(FBLNetwork, "E_FBLs")

# E. Optional weights. Set these to actual columns in your data:
# WeightedNetwork <- plotReguNetwork(
#   ReguNet, motif_selection = "none", edge_weight = "Confidence",
#   node_weight = "Centrality", weight_aggregation = "sum"
# )
# SaveNetworkPlot(WeightedNetwork, "F_WeightedNetwork")

print(RawNetwork)
print(SemanticNetwork)
print(AllMotifNetwork)
