
###############################################################################
# ReguLoopR mixed-node example
# Synthetic teaching data only; not biological evidence.
###############################################################################

# Load the installed ReguLoopR package
library(ReguLoopR)

# Locate example datasets distributed with the package
EdgeFile <- system.file(
  "extdata", "MixedRegulatoryEdges.csv",
  package = "ReguLoopR"
)

NodeFile <- system.file(
  "extdata", "MixedRegulatoryNodes.csv",
  package = "ReguLoopR"
)

# Verify example files are available
stopifnot(
  nzchar(EdgeFile),
  nzchar(NodeFile),
  file.exists(EdgeFile),
  file.exists(NodeFile)
)

# Import example data
EdgeData <- utils::read.csv(
  EdgeFile,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

NodeData <- utils::read.csv(
  NodeFile,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Inspect input data
cat("Edge rows:", nrow(EdgeData), "\n")
cat("Annotated nodes:", nrow(NodeData), "\n")
print(table(NodeData$NodeType))

# Import regulatory network
ReguNet <- readReguNetwork(EdgeData)

# Validate node annotations
EdgeNodes <- unique(c(ReguNet$Source, ReguNet$Target))
stopifnot(all(EdgeNodes %in% NodeData$Node))

# Separate experimental conditions
ControlEdges <- EdgeData[
  EdgeData$Condition == "Control", , drop = FALSE
]

ColdEdges <- EdgeData[
  EdgeData$Condition == "Cold", , drop = FALSE
]

ControlNet <- readReguNetwork(ControlEdges)
ColdNet <- readReguNetwork(ColdEdges)

# Detect regulatory motifs
ControlFFL <- findFFL(ControlNet)
ColdFFL <- findFFL(ColdNet)

ControlFBL <- findFBL(ControlNet)
ColdFBL <- findFBL(ColdNet)

# Summarize detected motifs
cat("Control FFL:", nrow(ControlFFL), "\n")
cat("Cold FFL:", nrow(ColdFFL), "\n")
cat("Control FBL:", nrow(ControlFBL), "\n")
cat("Cold FBL:", nrow(ColdFBL), "\n")

# Interactive visualization: combined network
AllFFL <- rbind(ControlFFL, ColdFFL)
AllFBL <- rbind(ControlFBL, ColdFBL)

MixedInteractive <- plotReguNetworkInteractive(
  network = ReguNet,
  ffl = AllFFL,
  fbl = AllFBL,
  title = "Mixed regulatory network: TF, miRNA, lncRNA and genes",
  highlight_motifs = TRUE,
  physics = TRUE,
  layout = "improved",
  height = "800px"
)

MixedInteractive

# Condition-specific interactive visualizations
ControlInteractive <- plotReguNetworkInteractive(
  network = ControlNet,
  ffl = ControlFFL,
  fbl = ControlFBL,
  title = "Control mixed regulatory network",
  height = "750px"
)

ControlInteractive

ColdInteractive <- plotReguNetworkInteractive(
  network = ColdNet,
  ffl = ColdFFL,
  fbl = ColdFBL,
  title = "Cold-stress mixed regulatory network",
  height = "750px"
)

ColdInteractive

# Note:
# NodeData is currently used for annotation and quality control.
# Node-type-specific visualization is not yet implemented.
