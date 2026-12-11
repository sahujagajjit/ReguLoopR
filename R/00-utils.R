# CRAN namespace declarations ---------------------------------------------

#' @importFrom stats aggregate ave median setNames
#' @importFrom utils head tail
#' @noRd
NULL

# Register non-standard evaluation variables used in ggplot2 aesthetics.
utils::globalVariables(c(
  "Alpha",
  "ArchitectureClass",
  "AssociationDirection",
  "AssociationLineType",
  "Colour",
  "CombinationGroup",
  "Count",
  "Degree",
  "Edge",
  "EdgeLabel",
  "EdgeWidth",
  "FFLType",
  "LineType",
  "Log2OR",
  "Motif",
  "MotifFamily",
  "MotifFamily1",
  "MotifFamily2",
  "MotifParticipant",
  "MotifType",
  "N",
  "Network",
  "Node",
  "NodeSize",
  "PlotValue",
  "PropFamilyInClass",
  "SignClass",
  "Significance",
  "Type",
  "Value",
  "Width",
  "X",
  "X1",
  "X2",
  "XEnd",
  "Y",
  "Y1",
  "Y2",
  "YEnd"
))

# Internal utilities ------------------------------------------------------

# Normalize common activation/repression labels while preserving unknowns.
.normalise_sign <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep("unknown", length(z))

  out[z %in% c("+", "+1", "1", "activation", "activate", "activating",
                "positive", "up", "stimulation", "activator")] <- "activation"
  out[z %in% c("-", "-1", "repression", "repress", "repressing",
                "negative", "down", "inhibition", "inhibitory",
                "repressor")] <- "repression"
  out[is.na(z) | z == "" | z %in% c("na", "unknown", "unspecified", "0")] <-
    "unknown"

  out
}


.sign_symbol <- function(x) {
  ifelse(x == "activation", "+",
         ifelse(x == "repression", "-", "?"))
}


.sign_value <- function(x) {
  ifelse(x == "activation", 1L,
         ifelse(x == "repression", -1L, NA_integer_))
}


.edge_key <- function(a, b) {
  paste(as.character(a), as.character(b), sep = "\r")
}


# Create a reproducible hash using base/recommended R functionality.
# The serialized input avoids ambiguity caused by separators in node labels.
.stable_hash <- function(x) {
  tmp <- tempfile("reguloop-key-")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(serialize(x, connection = NULL, version = 2), tmp)
  unname(tools::md5sum(tmp))
}


.validate_network <- function(x) {
  if (!inherits(x, "reguloop_network")) {
    stop(
      "Input must be a ReguLoopR network. Use readReguNetwork() or ",
      "asReguLoopNetwork().",
      call. = FALSE
    )
  }

  required <- c("Source", "Target", "Sign")
  if (!all(required %in% names(x))) {
    stop(
      "Malformed reguloop_network object. Required columns: ",
      paste(required, collapse = ", "),
      call. = FALSE
    )
  }

  x
}


# Consistent zero-row result schema used by all motif detectors.
.empty_motifs <- function() {
  data.frame(
    MotifID = character(),
    MotifKey = character(),
    MotifType = character(),
    Nodes = character(),
    Edges = character(),
    SignPattern = character(),
    SignClass = character(),
    NNodes = integer(),
    NEdges = integer(),
    stringsAsFactors = FALSE
  )
}


# Stable identity is based on the directed edge/sign configuration.
# Sorting edge-sign pairs makes the key invariant to cycle rotation and
# enumeration order, while preserving direction and regulatory sign.
.motif_key <- function(edges, signs) {
  edges <- as.character(edges)
  signs <- .normalise_sign(signs)

  if (length(edges) != length(signs)) {
    stop("The number of edges and signs must be identical.", call. = FALSE)
  }

  EdgeSignPairs <- data.frame(
    Edge = edges,
    Sign = signs,
    stringsAsFactors = FALSE
  )
  EdgeSignPairs <- EdgeSignPairs[
    order(EdgeSignPairs$Edge, EdgeSignPairs$Sign),
    ,
    drop = FALSE
  ]

  paste0("M", .stable_hash(EdgeSignPairs))
}


.make_motif_row <- function(id, type, nodes, edges, signs, sign_class) {
  nodes <- as.character(nodes)
  edges <- as.character(edges)
  signs <- .normalise_sign(signs)

  if (length(edges) != length(signs)) {
    stop("Each motif edge must have exactly one corresponding sign.",
         call. = FALSE)
  }

  data.frame(
    MotifID = as.character(id),
    MotifKey = .motif_key(edges, signs),
    MotifType = as.character(type),
    Nodes = paste(nodes, collapse = " -> "),
    Edges = paste(edges, collapse = "; "),
    SignPattern = paste(.sign_symbol(signs), collapse = ""),
    SignClass = as.character(sign_class),
    NNodes = as.integer(length(unique(nodes))),
    NEdges = as.integer(length(edges)),
    stringsAsFactors = FALSE
  )
}


# A directed cycle is invariant to rotation, but not reversal.
.canonical_cycle <- function(nodes) {
  nodes <- as.character(nodes)
  n <- length(nodes)

  if (n <= 1L) return(paste(nodes, collapse = "\r"))

  rotations <- vapply(seq_len(n), function(i) {
    paste(
      c(nodes[i:n], if (i > 1L) nodes[seq_len(i - 1L)] else character()),
      collapse = "\r"
    )
  }, character(1))

  sort(rotations)[1]
}


# Canonical directed edge sequence for a cycle, retaining orientation.
.canonical_cycle_edges <- function(nodes) {
  nodes <- as.character(nodes)
  n <- length(nodes)

  if (!n) return(character())

  vapply(seq_len(n), function(i) {
    j <- if (i == n) 1L else i + 1L
    paste(nodes[i], nodes[j], sep = "->")
  }, character(1))
}


# Extract the node labels retained by readReguNetwork().
.network_node_labels <- function(network) {
  network <- .validate_network(network)
  Labels <- attr(network, "node_labels", exact = TRUE)

  unique(c(
    as.character(network$Source),
    as.character(network$Target),
    as.character(Labels)
  ))
}
