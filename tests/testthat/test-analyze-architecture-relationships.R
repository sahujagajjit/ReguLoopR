# Synthetic validation for analyze-architecture-relationships.R
# Source 00-utils.R, detect-architecture.R, detect-regulatory-architectures.R,
# then this file.

StopIfNot <- function(...) stopifnot(...)

# Architecture A: a connected 2x2 core with three cross edges.
NetA <- data.frame(
  Source=c("R1", "R1", "R2", "R1", "T1"),
  Target=c("T1", "T2", "T2", "R2", "T2"),
  Sign=c("activation", "activation", "repression", "activation", "activation"),
  stringsAsFactors=FALSE)
A <- findRegulatoryArchitectures(asReguLoopNetwork(NetA),
  nRegulators=2, nRegulons=2,
  regulators=c("R1", "R2"), regulons=c("T1", "T2"),
  architectureMode="connected")

# Architecture B shares a signed directed edge with A and is smaller.
NetB <- data.frame(
  Source=c("R1", "R1"), Target=c("T1", "R2"),
  Sign=c("activation", "activation"), stringsAsFactors=FALSE)
B <- findRegulatoryArchitectures(asReguLoopNetwork(NetB),
  nRegulators=1, nRegulons=1,
  regulators="R1", regulons="T1", architectureMode="connected")

# Architecture C uses the same directed pair as B but opposite sign.
NetC <- data.frame(Source="R1", Target="T1", Sign="repression",
                   stringsAsFactors=FALSE)
C <- findRegulatoryArchitectures(asReguLoopNetwork(NetC),
  nRegulators=1, nRegulons=1,
  regulators="R1", regulons="T1", architectureMode="connected")

# Architecture D is disjoint.
NetD <- data.frame(Source="X", Target="Y", Sign="activation",
                   stringsAsFactors=FALSE)
D <- findRegulatoryArchitectures(asReguLoopNetwork(NetD),
  nRegulators=1, nRegulons=1,
  regulators="X", regulons="Y", architectureMode="connected")

Ann <- data.frame(Node=c("R1", "R2", "T1", "T2", "X", "Y"),
  NodeType=c("TF", "miRNA", "Gene", "Gene", "lncRNA", "Gene"),
  stringsAsFactors=FALSE)

Rel <- analyzeArchitectureRelationships(list(A, B, C, D),
  nodeAnnotations=Ann, includeDisjoint=TRUE)
StopIfNot(inherits(Rel, "reguloop_architecture_relationships"))
StopIfNot(nrow(Rel$Relationships) > 0L)
StopIfNot(all(c("NSharedNodes", "NSharedEdges", "NSharedSignedEdges",
  "RelationshipClass", "IsArchitecture1SubgraphOf2",
  "IsArchitecture2SubgraphOf1") %in% names(Rel$Relationships)))
StopIfNot(nrow(Rel$ArchitectureAnnotations) > 0L)
StopIfNot(any(grepl("TF", Rel$ArchitectureAnnotations$NodeTypeComposition)))

# Sign-sensitive versus sign-insensitive shared-edge accounting.
BC <- analyzeArchitectureRelationships(list(B, C), includeDisjoint=TRUE)
StopIfNot(nrow(BC$Relationships) == 1L)
StopIfNot(BC$Relationships$NSharedEdges[1] == 1L)
StopIfNot(BC$Relationships$NSharedSignedEdges[1] == 0L)

# Nested architecture relation: B's single edge is contained in A.
AB <- analyzeArchitectureRelationships(list(A, B), includeDisjoint=TRUE)
StopIfNot(any(AB$Relationships$IsArchitecture2SubgraphOf1 |
  AB$Relationships$IsArchitecture1SubgraphOf2))

# Disjoint pair retained only when requested.
OnlyDisjoint <- analyzeArchitectureRelationships(list(B, D), includeDisjoint=FALSE)
StopIfNot(nrow(OnlyDisjoint$Relationships) == 0L)
AllPairs <- analyzeArchitectureRelationships(list(B, D), includeDisjoint=TRUE)
StopIfNot(nrow(AllPairs$Relationships) == 1L)
StopIfNot(AllPairs$Relationships$RelationshipClass[1] == "disjoint")


# Mixed schema compatibility: older or extended results may contain additional
# columns. The relationship layer should align columns rather than fail at rbind.
AExtended <- A
AExtended$Architectures$LegacyExtra <- "legacy"
MixedSchema <- analyzeArchitectureRelationships(
  list(AExtended, B, C), includeDisjoint=TRUE)
StopIfNot(inherits(MixedSchema, "reguloop_architecture_relationships"))
StopIfNot("LegacyExtra" %in% names(MixedSchema$Relationships) == FALSE)

Summary <- summarizeArchitectureRelationships(Rel)
StopIfNot(is.data.frame(Summary))
OneID <- A$Architectures$ArchitectureID[1]
StopIfNot(is.data.frame(getArchitectureRelationships(Rel, OneID)))

# Explicit sign-conflict accounting: same directed pair, opposite signs only.
StopIfNot(BC$Relationships$NSharedEdgesWithConflictingSigns[1] == 1L)
StopIfNot(BC$Relationships$RelationshipClass[1] == "shared_edges_different_signs")

# Identical signed subgraph with reversed role assignment is not an exact
# architecture match.
RoleA <- A
RoleB <- A
RoleB$Architectures$ArchitectureID <- paste0(RoleB$Architectures$ArchitectureID, "_role")
RoleB$Nodes$ArchitectureID <- RoleB$Architectures$ArchitectureID[1]
RoleB$Nodes$NodeRole <- ifelse(RoleB$Nodes$NodeRole == "Regulator", "Regulon", "Regulator")
RoleB$Edges$ArchitectureID <- RoleB$Architectures$ArchitectureID[1]
RolePair <- analyzeArchitectureRelationships(list(RoleA, RoleB), includeDisjoint=TRUE)
StopIfNot(nrow(RolePair$Relationships) == 1L)
StopIfNot(RolePair$Relationships$RelationshipClass[1] == "exact_subgraph_different_roles")
StopIfNot(RolePair$Relationships$NRoleMismatchedNodes[1] > 0L)

# A sign-set mismatch is retained even if one sign is shared.
Multi1 <- B
Multi2 <- B
Multi2$Architectures$ArchitectureID <- paste0(Multi2$Architectures$ArchitectureID, "_multi")
Multi2$Nodes$ArchitectureID <- Multi2$Architectures$ArchitectureID[1]
Multi2$Edges$ArchitectureID <- Multi2$Architectures$ArchitectureID[1]
Multi2$Edges <- rbind(Multi2$Edges,
  transform(Multi2$Edges[1, , drop=FALSE], Sign="repression"))
MultiPair <- analyzeArchitectureRelationships(list(Multi1, Multi2), includeDisjoint=TRUE)
StopIfNot(MultiPair$Relationships$NSharedEdges[1] == 1L)
StopIfNot(MultiPair$Relationships$NSharedSignedEdges[1] == 1L)
StopIfNot(MultiPair$Relationships$NSharedEdgesWithSignSetMismatch[1] == 1L)

cat("All architecture relationship validation checks passed.\n")
