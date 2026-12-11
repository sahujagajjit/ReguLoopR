# ReguLoopR interactive visualization showcase
# Run after sourcing 00-utils.R, network-edge-semantics.R, import.R,
# detect-ffl.R, detect-fbl.R, network-properties.R and
# plotReguNetworkInteractive.R.

# This is a synthetic visualization fixture, not biological evidence.

NodeData <- data.frame(
  Node = c(
    "TF_A","TF_B","Gene_C","TF_D","TF_E","Gene_F",
    "miRNA_G","lncRNA_H","Gene_I","TF_J","Gene_K",
    "TF_L","miRNA_M","Gene_N","Gene_O",
    "Protein_P","Protein_Q","Gene_R","lncRNA_S","TF_T",
    "Gene_U","Gene_V","Protein_W","Metabolite_X"
  ),
  NodeType = c(
    "TF","TF","Gene","TF","TF","Gene",
    "miRNA","lncRNA","Gene","TF","Gene",
    "TF","miRNA","Gene","Gene",
    "Protein","Protein","Gene","lncRNA","TF",
    "Gene","Gene","Protein","Metabolite"
  ),
  stringsAsFactors = FALSE
)

EdgeData <- data.frame(
  Source = c(
    "TF_A","TF_A","TF_B","TF_A",
    "TF_D","TF_D","TF_E",
    "miRNA_G","lncRNA_H","Gene_I",
    "TF_J","Gene_K",
    "TF_L","TF_L","miRNA_M","miRNA_M","Gene_N",
    "Protein_P","Protein_Q","Gene_R",
    "lncRNA_S",
    "TF_T","Gene_U"
  ),
  Target = c(
    "TF_B","Gene_C","Gene_C","TF_B",
    "TF_E","Gene_F","Gene_F",
    "lncRNA_H","Gene_I","miRNA_G",
    "Gene_K","TF_J",
    "Gene_N","Gene_O","Gene_N","Gene_O","Gene_O",
    "Protein_Q","Gene_R","Protein_W",
    "Gene_U",
    "Gene_V","Gene_U"
  ),
  Sign = c(
    "activation","activation","activation","activation",
    "activation","repression","activation",
    "activation","activation","activation",
    "activation","repression",
    "activation","activation","activation","activation","activation",
    NA,NA,NA,
    NA,
    "repression","activation"
  ),
  InteractionType = c(
    rep("regulatory", 17),
    "PPI","binding","coexpression",
    NA,
    "regulatory","regulatory"
  ),
  Confidence = c(
    0.98,0.95,0.96,0.91,
    0.97,0.94,0.93,
    0.90,0.92,0.91,
    0.95,0.94,
    0.99,0.96,0.98,0.95,0.93,
    0.88,0.86,0.82,
    NA,
    0.89,0.90
  ),
  Condition = c(
    "Control","Control","Control","Cold",
    "Control","Control","Control",
    "Cold","Cold","Cold",
    "Control","Control",
    "Cold","Cold","Cold","Cold","Cold",
    "Control","Control","Cold",
    "Control",
    "Cold","Cold"
  ),
  stringsAsFactors = FALSE
)

ReguNetShowcase <- readReguNetwork(
  EdgeData,
  source = "Source",
  target = "Target",
  sign = "Sign",
  interaction_type = "InteractionType",
  confidence = "Confidence",
  condition = "Condition",
  nodes = NodeData,
  node_id = "Node"
)

# Coherent and incoherent three-node FFL examples.
FFLsShowcase <- data.frame(
  Nodes = c(
    "TF_A -> TF_B -> Gene_C",
    "TF_D -> TF_E -> Gene_F"
  ),
  Edges = c(
    "TF_A->TF_B;TF_A->Gene_C;TF_B->Gene_C",
    "TF_D->TF_E;TF_D->Gene_F;TF_E->Gene_F"
  ),
  SignClass = c("coherent","incoherent"),
  FFLType = c("3-node coherent FFL","3-node incoherent FFL"),
  stringsAsFactors = FALSE
)

# Positive three-node and negative two-node feedback loops.
FBLsShowcase <- data.frame(
  Nodes = c(
    "miRNA_G -> lncRNA_H -> Gene_I",
    "TF_J -> Gene_K"
  ),
  Edges = c(
    "miRNA_G->lncRNA_H;lncRNA_H->Gene_I;Gene_I->miRNA_G",
    "TF_J->Gene_K;Gene_K->TF_J"
  ),
  SignClass = c("positive","negative"),
  CycleLength = c(3L,2L),
  stringsAsFactors = FALSE
)

# Two regulators target both regulon genes, with one target-to-target edge.
CompositeArchitecturesShowcase <- data.frame(
  Nodes = "TF_L -> miRNA_M -> Gene_N -> Gene_O",
  Edges = paste(
    "TF_L->Gene_N;TF_L->Gene_O;",
    "miRNA_M->Gene_N;miRNA_M->Gene_O;Gene_N->Gene_O",
    sep = ""
  ),
  ArchitectureType = "2x2 regulator-regulon composite",
  stringsAsFactors = FALSE
)

# Calculate and inspect the basic network properties independently of plotting.
NetworkPropertiesShowcase <- calculateReguNetworkProperties(
  ReguNetShowcase, weight = "Confidence", missing_weight = "one"
)
cat("\\nNetwork summary:\\n")
print(NetworkPropertiesShowcase$Summary)
cat("\\nPer-node network properties:\\n")
print(NetworkPropertiesShowcase$Nodes)

# Check that all four visual edge cases are present before plotting.
ShowcaseVisualEdges <- prepareNetworkVisualization(ReguNetShowcase)
cat("\nCanonical interaction types:\n")
print(table(ReguNetShowcase$InteractionType, useNA = "ifany"))
cat("\nVisual endpoints:\n")
print(table(ShowcaseVisualEdges$EdgeEndpoint, useNA = "ifany"))
cat("\nVisual line types:\n")
print(table(ShowcaseVisualEdges$EdgeLineType, useNA = "ifany"))

InteractiveShowcase <- plotReguNetworkInteractive(
  network = ReguNetShowcase,
  ffl = FFLsShowcase,
  fbl = FBLsShowcase,
  architectures = CompositeArchitecturesShowcase,
  motif_selection = "all",
  highlight_motifs = TRUE,
  show_controls = TRUE,
  layout = "improved",
  physics = TRUE,
  node_size = 23,
  label_size = 15,
  label_colour = "#263238",
  label_bold = TRUE,
  node_fill = "#FFFFFF",
  motif_node_fill = "#F4D06F",
  node_border_colour = "#46515C",
  motif_node_border_colour = "#705B25",
  node_border_width = 2,
  show_network_stats = TRUE,
  size_by = "Degree",
  ffl_colour = "#0072B2",
  fbl_colour = "#D55E00"
)

InteractiveShowcase
