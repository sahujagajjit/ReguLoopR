# Validation suite for generalized regulator-regulon architectures --------
# Source 00-utils.R, import.R, detect-architecture.R and
# detect-regulatory-architectures.R before running this script.
# All test networks and candidate node sets are defined below.

# A. Complete 3 x 3 cross-group core with optional internal interactions.
TestRegulators <- c("TF_A", "TF_B", "TF_C")
TestRegulons <- c("Gene_1", "Gene_2", "Gene_3")
CompleteCross <- expand.grid(Source=TestRegulators, Target=TestRegulons,
  stringsAsFactors=FALSE)
CompleteCross$Sign <- rep(c("activation", "repression"),
  length.out=nrow(CompleteCross))
Internal <- data.frame(
  Source=c("TF_A", "TF_B", "Gene_1", "Gene_2", "TF_C"),
  Target=c("TF_A", "TF_A", "Gene_2", "Gene_1", "TF_B"),
  Sign=c("repression", "activation", "activation", "repression",
         "activation"), stringsAsFactors=FALSE
)
CompleteNetwork <- readReguNetwork(rbind(CompleteCross, Internal))

Complete2x2 <- findRegulatoryArchitectures(CompleteNetwork, 2, 2,
  TestRegulators, TestRegulons, architectureMode="complete")
Complete2x3 <- findRegulatoryArchitectures(CompleteNetwork, 2, 3,
  TestRegulators, TestRegulons, architectureMode="complete")
Complete3x2 <- findRegulatoryArchitectures(CompleteNetwork, 3, 2,
  TestRegulators, TestRegulons, architectureMode="complete")
Complete3x3 <- findRegulatoryArchitectures(CompleteNetwork, 3, 3,
  TestRegulators, TestRegulons, architectureMode="complete")
stopifnot(nrow(Complete2x2$Architectures) == 9L)
stopifnot(nrow(Complete2x3$Architectures) == 3L)
stopifnot(nrow(Complete3x2$Architectures) == 3L)
stopifnot(nrow(Complete3x3$Architectures) == 1L)

# B. Connected but incomplete 2 x 2: a four-edge path spanning all nodes.
ConnectedEdges <- data.frame(
  Source=c("TF_A", "TF_B", "TF_B"),
  Target=c("Gene_1", "Gene_1", "Gene_2"),
  Sign=c("activation", "repression", "activation"),
  stringsAsFactors=FALSE
)
ConnectedNetwork <- readReguNetwork(ConnectedEdges)
Connected2x2 <- findRegulatoryArchitectures(
  ConnectedNetwork, 2, 2,
  regulators=c("TF_A", "TF_B"),
  regulons=c("Gene_1", "Gene_2"),
  architectureMode="connected"
)
stopifnot(nrow(Connected2x2$Architectures) == 1L)
stopifnot(isTRUE(Connected2x2$Architectures$IsWeaklyConnected[1L]))
stopifnot(Connected2x2$Architectures$NComponents[1L] == 1L)
stopifnot(Connected2x2$Architectures$CrossEdgeDensity[1L] < 1)

# C. Disconnected 2 x 2: every node participates, but there are two components.
DisconnectedEdges <- data.frame(
  Source=c("TF_A", "TF_B"), Target=c("Gene_1", "Gene_2"),
  Sign=c("activation", "repression"), stringsAsFactors=FALSE
)
DisconnectedNetwork <- readReguNetwork(DisconnectedEdges)
DisconnectedConnected <- findRegulatoryArchitectures(
  DisconnectedNetwork, 2, 2,
  regulators=c("TF_A", "TF_B"),
  regulons=c("Gene_1", "Gene_2"),
  architectureMode="connected"
)
DisconnectedParticipating <- findRegulatoryArchitectures(
  DisconnectedNetwork, 2, 2,
  regulators=c("TF_A", "TF_B"),
  regulons=c("Gene_1", "Gene_2"),
  architectureMode="participating"
)
stopifnot(nrow(DisconnectedConnected$Architectures) == 0L)
stopifnot(nrow(DisconnectedParticipating$Architectures) == 1L)
stopifnot(DisconnectedParticipating$Architectures$NComponents[1L] == 2L)
stopifnot(!DisconnectedParticipating$Architectures$IsWeaklyConnected[1L])

# D. Connectedness can be supplied by an allowed within-group interaction.
BridgeEdges <- rbind(DisconnectedEdges, data.frame(
  Source="TF_A", Target="TF_B", Sign="activation",
  stringsAsFactors=FALSE
))
BridgeNetwork <- readReguNetwork(BridgeEdges)
BridgeConnected <- findRegulatoryArchitectures(
  BridgeNetwork, 2, 2,
  regulators=c("TF_A", "TF_B"),
  regulons=c("Gene_1", "Gene_2"),
  includeRegulatorInteractions=TRUE,
  architectureMode="connected"
)
BridgeExcluded <- findRegulatoryArchitectures(
  BridgeNetwork, 2, 2,
  regulators=c("TF_A", "TF_B"),
  regulons=c("Gene_1", "Gene_2"),
  includeRegulatorInteractions=FALSE,
  architectureMode="connected"
)
stopifnot(nrow(BridgeConnected$Architectures) == 1L)
stopifnot(nrow(BridgeExcluded$Architectures) == 0L)

# E. Relaxed degree thresholds.
PartialEdges <- data.frame(
  Source=c("TF_A", "TF_A", "TF_B", "TF_C"),
  Target=c("Gene_1", "Gene_2", "Gene_2", "Gene_3"),
  Sign=c("activation", "repression", "activation", "repression"),
  stringsAsFactors=FALSE
)
PartialNetwork <- readReguNetwork(PartialEdges)
RelaxedResult <- findRegulatoryArchitectures(
  PartialNetwork, 2, 2,
  regulators=TestRegulators, regulons=TestRegulons,
  minRegulatorDegree=1, minRegulonDegree=1,
  architectureMode="relaxed"
)
stopifnot(nrow(RelaxedResult$Architectures) > 0L)

# F. Verify optional internal edge classes and output metrics.
NoInternal <- findRegulatoryArchitectures(
  CompleteNetwork, 3, 3, TestRegulators, TestRegulons,
  includeAutoregulation=FALSE,
  includeRegulatorInteractions=FALSE,
  includeRegulonInteractions=FALSE,
  architectureMode="complete"
)
stopifnot(nrow(NoInternal$Edges) == 9L)
stopifnot(all(NoInternal$Edges$EdgeClass == "RegulatorToRegulon"))
stopifnot(all(NoInternal$Architectures$NComponents == 1L))
stopifnot(all(NoInternal$Architectures$CrossEdgeDensity == 1))
stopifnot(all(NoInternal$Architectures$ArchitectureDensity == 1))

# G. Report the validation outcomes.
ValidationSummary <- data.frame(
  Test=c("Complete 2x2", "Complete 2x3", "Complete 3x2", "Complete 3x3",
         "Connected incomplete 2x2", "Disconnected rejected by connected",
         "Disconnected retained by participating", "Internal edge bridges components",
         "Internal bridge excluded", "Relaxed mode"),
  NArchitectures=c(
    nrow(Complete2x2$Architectures), nrow(Complete2x3$Architectures),
    nrow(Complete3x2$Architectures), nrow(Complete3x3$Architectures),
    nrow(Connected2x2$Architectures), nrow(DisconnectedConnected$Architectures),
    nrow(DisconnectedParticipating$Architectures),
    nrow(BridgeConnected$Architectures), nrow(BridgeExcluded$Architectures),
    nrow(RelaxedResult$Architectures)
  ), stringsAsFactors=FALSE
)
print(ValidationSummary)
message("All regulatory architecture validation checks passed.")
