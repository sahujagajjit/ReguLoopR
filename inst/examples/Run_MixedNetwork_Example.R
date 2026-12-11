###############################################################################
# ReguLoopR mixed-node example: TFs, miRNA, lncRNAs and genes
# Synthetic teaching data only; not biological evidence.
###############################################################################

ProjectRoot <- "/home/lab102/extra/mine/Rpkgs/ReguLoopR/ReguLoopR_0.1.0/ReguLoopR/"
allFuncFilesPath <- "/home/lab102/extra/mine/Rpkgs/ReguLoopR/ReguLoopR_0.1.0/ReguLoopR/R"

# List all .R files, excluding the example script
allFuncFiles <- list.files(path = allFuncFilesPath, pattern = "\\.[Rr]$", full.names = TRUE)
allFuncFiles <- allFuncFiles[!grepl("Run_MixedNetwork_Example\\.R$", allFuncFiles)]

# Source the remaining 8 files
invisible(lapply(allFuncFiles, source))



# Source all development scripts. No package installation/loading required.
# RFiles <- list.files("R", pattern = "\\.R$", full.names = TRUE)
# for (File in sort(RFiles)) source(File, local = .GlobalEnv)

# InputDirectory <- "vignettes/extdata/MixedNetwork"
# EdgeData <- read.csv(file.path(InputDirectory, "MixedRegulatoryEdges.csv"),
#                      stringsAsFactors = FALSE, check.names = FALSE)
# NodeData <- read.csv(file.path(InputDirectory, "MixedRegulatoryNodes.csv"),
#                      stringsAsFactors = FALSE, check.names = FALSE)

EdgeFile <- file.path(ProjectRoot, "inst", "extdata", "MixedRegulatoryEdges.csv")
NodeFile <- file.path(ProjectRoot, "inst", "extdata", "MixedRegulatoryNodes.csv")
stopifnot(file.exists(EdgeFile), file.exists(NodeFile))

EdgeData <- utils::read.csv(EdgeFile, stringsAsFactors = FALSE,
                            check.names = FALSE)
NodeData <- utils::read.csv(NodeFile, stringsAsFactors = FALSE,
                            check.names = FALSE)

cat("Edge rows:", nrow(EdgeData), "\n")
cat("Annotated nodes:", nrow(NodeData), "\n")
print(table(NodeData$NodeType))

# Current readReguNetwork() accepts the edge table; it does not yet accept
# nodes=NodeData. NodeData is used here for annotation/QC.
ReguNet <- readReguNetwork(EdgeData)
EdgeNodes <- unique(c(ReguNet$Source, ReguNet$Target))
stopifnot(all(EdgeNodes %in% NodeData$Node))

# Split by condition and detect motifs independently.
ControlEdges <- EdgeData[EdgeData$Condition == "Control", , drop = FALSE]
ColdEdges <- EdgeData[EdgeData$Condition == "Cold", , drop = FALSE]
ControlNet <- readReguNetwork(ControlEdges)
ColdNet <- readReguNetwork(ColdEdges)

ControlFFL <- findFFL(ControlNet)
ColdFFL <- findFFL(ColdNet)
ControlFBL <- findFBL(ControlNet)
ColdFBL <- findFBL(ColdNet)

cat("Control FFL:", nrow(ControlFFL), "\n")
cat("Cold FFL:", nrow(ColdFFL), "\n")
cat("Control FBL:", nrow(ControlFBL), "\n")
cat("Cold FBL:", nrow(ColdFBL), "\n")

# Source the interactive function if it is not already in R/.
if (!exists("plotReguNetworkInteractive", mode = "function")) {
  if (file.exists("R/plotReguNetworkInteractive.R")) {
    source("R/plotReguNetworkInteractive.R")
  } else if (file.exists("plotReguNetworkInteractive.R")) {
    source("plotReguNetworkInteractive.R")
  }
}

# Whole network with both conditions' motif edges highlighted.
AllFFL <- rbind(ControlFFL, ColdFFL)
AllFBL <- rbind(ControlFBL, ColdFBL)
MixedInteractive <- plotReguNetworkInteractive(
  network = ReguNet, ffl = AllFFL, fbl = AllFBL,
  title = "Mixed regulatory network: TF, miRNA, lncRNA and genes",
  highlight_motifs = TRUE, physics = TRUE,
  layout = "improved", height = "800px"
)
MixedInteractive

# Condition-specific interactive networks.
ControlInteractive <- plotReguNetworkInteractive(
  network = ControlNet, ffl = ControlFFL, fbl = ControlFBL,
  title = "Control mixed regulatory network", height = "750px"
)
ControlInteractive

ColdInteractive <- plotReguNetworkInteractive(
  network = ColdNet, ffl = ColdFFL, fbl = ColdFBL,
  title = "Cold-stress mixed regulatory network", height = "750px"
)
ColdInteractive

# Note: current interactive plotting function labels nodes by ID and motif
# participation. It does not yet map NodeType to different node shapes/colours.
# NodeData is retained for the next enhancement to add nodes= and node_id=.

