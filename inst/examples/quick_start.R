
# Load ReguLoopR
library(ReguLoopR)

# Import example network
Edges <- read.csv(
  system.file("extdata", "example_edges.csv", package = "ReguLoopR"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Construct regulatory network
Network <- readReguNetwork(Edges)

# Detect regulatory motifs
FFLs <- findFFL(Network)
FBLs <- findFBL(Network, max_length = 4)

MultiOutput <- findMultiOutputFFL(Network)
Interconnected <- findInterconnectedMotifs(FFLs, FBLs)

# Summarize motifs
Summary <- motifSummary(FFLs, FBLs)

# Compare experimental conditions
ConditionComparison <- compareConditions(
  Edges,
  condition_col = "Condition"
)

# Display results
cat("Feed-forward loops:", nrow(FFLs), "\n")
cat("Feedback loops:", nrow(FBLs), "\n")
cat("Multi-output FFLs:", nrow(MultiOutput), "\n")
cat("Interconnected motifs:", nrow(Interconnected), "\n")

print(Summary)
print(ConditionComparison$Counts)
