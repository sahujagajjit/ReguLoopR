# Synthetic validation for analyze-architecture-embedding.R
# Source 00-utils.R, import.R, motif detector(s), detect-architecture.R,
# detect-regulatory-architectures.R, and analyze-architecture-embedding.R.

StopIfNot <- function(...) stopifnot(...)

# A directed three-node feed-forward structure embedded in a 1 x 2
# regulator-regulon architecture.
Network <- data.frame(
  Source=c("A", "A", "B", "X", "Y"),
  Target=c("B", "C", "C", "Y", "Z"),
  Sign=c("activation", "repression", "activation", "activation", "repression"),
  stringsAsFactors=FALSE
)
NetworkObj <- asReguLoopNetwork(Network)
Arch <- findRegulatoryArchitectures(
  NetworkObj, nRegulators=1, nRegulons=2,
  regulators="A", regulons=c("B", "C"),
  includeRegulatorInteractions=TRUE,
  includeRegulonInteractions=TRUE,
  architectureMode="connected"
)
StopIfNot(nrow(Arch$Architectures) >= 1L)

Motifs <- data.frame(
  MotifID=c("FFL_1", "Partial_1", "SignMismatch_1", "Outside_1"),
  MotifFamily=c("FFL", "Cascade", "Convergent", "Divergent"),
  Nodes=c("A;B;C", "A;B;X", "A;B;C", "X;Y;Z"),
  Edges=c(
    "A->B[+];A->C[-];B->C[+]",
    "A->B[+];B->X[+]",
    "A->B[-];A->C[-];B->C[+]",
    "X->Y[+];Y->Z[-]"
  ),
  NodeRoles=c(
    "Regulator=A;Regulon=B,C",
    "Regulator=A;Regulon=B",
    "Regulator=A;Regulon=B,C",
    "Regulator=X;Regulon=Y,Z"
  ),
  stringsAsFactors=FALSE
)

Embedding <- analyzeArchitectureEmbedding(
  motifs=Motifs,
  architectures=Arch,
  compareSigns=TRUE,
  includePartial=TRUE
)
StopIfNot(inherits(Embedding, "reguloop_architecture_embedding"))
StopIfNot(all(c("MotifEmbeddings", "ArchitectureSummary",
  "ArchitectureMotifMap", "MotifSummary", "Parameters") %in% names(Embedding)))
StopIfNot(nrow(Embedding$MotifEmbeddings) >= 1L)
StopIfNot("FFL_1" %in% Embedding$MotifEmbeddings$MotifID)

FFL <- Embedding$MotifEmbeddings[
  Embedding$MotifEmbeddings$MotifID == "FFL_1", , drop=FALSE]
StopIfNot(nrow(FFL) >= 1L)
StopIfNot(all(FFL$IsEmbedded))
StopIfNot(all(FFL$IsSignedEdgeContained))
StopIfNot(all(FFL$EmbeddingClass == "fully_embedded_signed"))

SignMismatch <- Embedding$MotifEmbeddings[
  Embedding$MotifEmbeddings$MotifID == "SignMismatch_1", , drop=FALSE]
StopIfNot(nrow(SignMismatch) >= 1L)
StopIfNot(any(SignMismatch$IsNodeContained))
StopIfNot(any(SignMismatch$IsDirectedEdgeContained))
StopIfNot(any(!SignMismatch$IsSignedEdgeContained))
StopIfNot(any(SignMismatch$EmbeddingClass == "embedded_with_sign_mismatch"))

# With sign comparison disabled, the same motif is embedded by endpoints.
EmbeddingUnsigned <- analyzeArchitectureEmbedding(
  motifs=Motifs, architectures=Arch,
  compareSigns=FALSE, includePartial=TRUE
)
UnsignedMismatch <- EmbeddingUnsigned$MotifEmbeddings[
  EmbeddingUnsigned$MotifEmbeddings$MotifID == "SignMismatch_1", , drop=FALSE]
StopIfNot(nrow(UnsignedMismatch) >= 1L)
StopIfNot(any(UnsignedMismatch$IsEmbedded))
StopIfNot(any(UnsignedMismatch$EmbeddingClass == "fully_embedded_directed"))

# Partial-only mode retains fully embedded motifs and removes non-embedded pairs.
EmbeddingFullOnly <- analyzeArchitectureEmbedding(
  motifs=Motifs, architectures=Arch,
  compareSigns=TRUE, includePartial=FALSE
)
StopIfNot(all(EmbeddingFullOnly$MotifEmbeddings$IsEmbedded))

# Accessor and summary functions.
Summary <- summarizeArchitectureEmbedding(Embedding)
StopIfNot(is.data.frame(Summary))
ArchID <- Arch$Architectures$ArchitectureID[1]
ArchMotifs <- getArchitectureMotifs(Embedding, ArchID)
StopIfNot(is.data.frame(ArchMotifs))
ArchMotifsFull <- getArchitectureMotifs(Embedding, ArchID, embeddedOnly=TRUE)
StopIfNot(all(ArchMotifsFull$IsEmbedded))

# Multiple architecture result objects can be combined without schema mismatch.
ArchExtended <- Arch
ArchExtended$Architectures$LegacyField <- "legacy"
Combined <- analyzeArchitectureEmbedding(
  motifs=Motifs, architectures=list(ArchExtended, Arch), includePartial=TRUE
)
StopIfNot(inherits(Combined, "reguloop_architecture_embedding"))
StopIfNot(!anyDuplicated(Combined$MotifEmbeddings$ArchitectureID[
  Combined$MotifEmbeddings$MotifID == "FFL_1"]))

# Empty motif input remains a valid, typed result.
EmptyMotifs <- data.frame(MotifID=character(), Nodes=character(),
  Edges=character(), stringsAsFactors=FALSE)
EmptyResult <- analyzeArchitectureEmbedding(EmptyMotifs, Arch)
StopIfNot(nrow(EmptyResult$MotifEmbeddings) == 0L)
StopIfNot(nrow(EmptyResult$ArchitectureSummary) == 0L)

cat("All architecture embedding validation checks passed.\n")
