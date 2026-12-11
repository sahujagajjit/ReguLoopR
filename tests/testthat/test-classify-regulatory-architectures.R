# Validation suite for classify-regulatory-architectures.R
# Source 00-utils.R, import.R, detect-architecture.R,
# detect-regulatory-architectures.R and classify-regulatory-architectures.R.

# 1. Two structurally equivalent architectures with different node labels.
EdgesA <- data.frame(
  Source=c("TF_A", "TF_A", "TF_B", "TF_B", "TF_A", "Gene_1"),
  Target=c("Gene_1", "Gene_2", "Gene_1", "Gene_2", "TF_B", "Gene_2"),
  Sign=c("activation", "repression", "activation", "repression",
         "activation", "repression"), stringsAsFactors=FALSE)
EdgesA <- rbind(EdgesA, data.frame(Source="TF_A", Target="TF_A",
  Sign="repression", stringsAsFactors=FALSE))
EdgesB <- data.frame(
  Source=c("Reg_X", "Reg_X", "Reg_Y", "Reg_Y", "Reg_X", "Target_1"),
  Target=c("Target_1", "Target_2", "Target_1", "Target_2", "Reg_Y", "Target_2"),
  Sign=c("activation", "repression", "activation", "repression",
         "activation", "repression"), stringsAsFactors=FALSE)
EdgesB <- rbind(EdgesB, data.frame(Source="Reg_X", Target="Reg_X",
  Sign="repression", stringsAsFactors=FALSE))
NetA <- readReguNetwork(EdgesA)
NetB <- readReguNetwork(EdgesB)
ArchA <- findRegulatoryArchitectures(NetA, 2, 2,
  regulators=c("TF_A", "TF_B"), regulons=c("Gene_1", "Gene_2"),
  architectureMode="complete")
ArchB <- findRegulatoryArchitectures(NetB, 2, 2,
  regulators=c("Reg_X", "Reg_Y"), regulons=c("Target_1", "Target_2"),
  architectureMode="complete")
ClassA <- classifyRegulatoryArchitectures(ArchA)
ClassB <- classifyRegulatoryArchitectures(ArchB)
stopifnot(nrow(ClassA$Architectures) == 1L)
stopifnot(nrow(ClassB$Architectures) == 1L)
stopifnot(identical(ClassA$Architectures$TopologyKey,
                    ClassB$Architectures$TopologyKey))

# 2. Sign-sensitive identity: changing one sign changes the key.
EdgesSign <- EdgesB
EdgesSign$Sign[1L] <- "repression"
NetSign <- readReguNetwork(EdgesSign)
ArchSign <- findRegulatoryArchitectures(NetSign, 2, 2,
  regulators=c("Reg_X", "Reg_Y"), regulons=c("Target_1", "Target_2"),
  architectureMode="complete")
ClassSign <- classifyRegulatoryArchitectures(ArchSign)
stopifnot(!identical(ClassA$Architectures$TopologyKey,
                     ClassSign$Architectures$TopologyKey))

# 3. Unsigned identity ignores sign differences but retains direction.
ClassAUnsigned <- classifyRegulatoryArchitectures(ArchA, includeSigns=FALSE)
ClassSignUnsigned <- classifyRegulatoryArchitectures(ArchSign,
  includeSigns=FALSE)
stopifnot(identical(ClassAUnsigned$Architectures$TopologyKey,
                    ClassSignUnsigned$Architectures$TopologyKey))

# 4. Direction-sensitive identity: reverse the regulator-regulator edge.
EdgesDirection <- EdgesB
EdgesDirection$Source[5L] <- "Reg_Y"
EdgesDirection$Target[5L] <- "Reg_X"
NetDirection <- readReguNetwork(EdgesDirection)
ArchDirection <- findRegulatoryArchitectures(NetDirection, 2, 2,
  regulators=c("Reg_X", "Reg_Y"), regulons=c("Target_1", "Target_2"),
  architectureMode="complete")
ClassDirection <- classifyRegulatoryArchitectures(ArchDirection)
stopifnot(nrow(ClassDirection$Architectures) == 1L)
stopifnot(!identical(ClassA$Architectures$TopologyKey,
                     ClassDirection$Architectures$TopologyKey))

# 5. Classification labels and summary functions.
RequiredClasses <- c("CrossGroupPattern", "RegulatorInteractionPattern",
  "RegulonInteractionPattern", "AutoregulationPattern",
  "ConnectivityClass", "DensityClass", "SignConfiguration", "TopologyKey")
stopifnot(all(RequiredClasses %in% names(ClassA$Architectures)))
ClassSummary <- summarizeArchitectureClasses(ClassA)
stopifnot(nrow(ClassSummary) >= 1L)

# 6. Repeated topology detection across differently labelled instances.
Combined <- structure(
  list(
    Architectures=rbind(ArchA$Architectures, ArchB$Architectures),
    Nodes=rbind(ArchA$Nodes, ArchB$Nodes),
    Edges=rbind(ArchA$Edges, ArchB$Edges),
    Parameters=ArchA$Parameters,
    CandidateCount=ArchA$CandidateCount + ArchB$CandidateCount
  ), class="reguloop_regulatory_architectures")
ClassCombined <- classifyRegulatoryArchitectures(Combined)
Repeated <- findRepeatedArchitectureTopologies(ClassCombined)
stopifnot(nrow(Repeated) == 1L)
stopifnot(Repeated$NInstances[1L] == 2L)

# 7. Empty results remain valid.
EmptyNetwork <- readReguNetwork(data.frame(
  Source=c("A", "Z"), Target=c("X", "Y"),
  Sign=c("activation", "activation"), stringsAsFactors=FALSE))
EmptyArch <- findRegulatoryArchitectures(EmptyNetwork, 1, 2,
  regulators="A", regulons=c("X", "Y"),
  architectureMode="complete")
EmptyClass <- classifyRegulatoryArchitectures(EmptyArch)
stopifnot(nrow(EmptyClass$Classification) == 0L)
stopifnot(nrow(summarizeArchitectureClasses(EmptyClass)) == 0L)

message("All regulatory architecture classification checks passed.")
