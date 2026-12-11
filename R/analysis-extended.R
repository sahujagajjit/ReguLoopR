# Statistical summaries and node-centric analysis -------------------------

#' Summarize a motif collection
#'
#' @param motifs A motif collection or motif data.frame.
#' @return Counts by family, class and sign class.
#' @export
summarizeMotifs <- function(motifs) {
  if (inherits(motifs, "reguloop_motif_collection")) motifs <- motifs$Motifs
  if (!is.data.frame(motifs)) stop("motifs must be a data.frame or motif collection.")
  if (!nrow(motifs)) return(data.frame(
    MotifType=character(), SignClass=character(), N=integer()))
  Type <- if ("MotifFamily" %in% names(motifs)) motifs$MotifFamily else motifs$MotifType
  Class <- if ("FFLType" %in% names(motifs)) {
    ifelse(is.na(motifs$FFLType), motifs$SignClass, motifs$FFLType)
  } else if ("MotifClass" %in% names(motifs)) motifs$MotifClass else motifs$SignClass
  d <- data.frame(MotifType=as.character(Type), SignClass=as.character(Class))
  z <- stats::aggregate(rep(1L,nrow(d)),by=d,FUN=sum)
  names(z)[3L] <- "N"
  z
}


#' Analyze motif participation around selected nodes
#'
#' @param network A ReguLoopR network.
#' @param nodes Character vector of node identifiers.
#' @param families Motif families passed to discoverMotifs().
#' @param scope "motif" returns motifs containing selected nodes; "neighbourhood"
#'   also returns their one-step incident edges.
#' @param max_cycle_length Maximum FBL cycle length.
#' @return A list of selected motifs, node participation and optional subnetwork.
#' @export
analyzeRegulatoryNodes <- function(
    network, nodes, families = c("FFL","FBL","Cascade","Divergent",
                                 "Convergent","Mutual"),
    scope = c("motif","neighbourhood"), max_cycle_length = 4L
) {
  network <- .validate_network(network)
  scope <- match.arg(scope)
  nodes <- unique(as.character(nodes))
  if (!length(nodes) || anyNA(nodes) || any(!nzchar(nodes)))
    stop("nodes must contain non-empty node identifiers.")
  Known <- .network_node_labels(network)
  Missing <- setdiff(nodes,Known)
  if(length(Missing)) stop("Unknown node(s): ",paste(Missing,collapse=", "))
  Collection <- discoverMotifs(network,families=families,
                               max_cycle_length=max_cycle_length)
  M <- Collection$Motifs
  HasNode <- function(x, selected) {
    if(is.na(x)||!nzchar(x)) return(FALSE)
    any(trimws(strsplit(x," -> ",fixed=TRUE)[[1L]]) %in% selected)
  }
  Selected <- if(nrow(M)) M[vapply(M$Nodes,HasNode,logical(1),selected=nodes),,drop=FALSE] else M
  Participation <- if(nrow(Selected)) do.call(rbind,lapply(nodes,function(Node) {
    D <- Selected[vapply(Selected$Nodes,HasNode,logical(1),selected=Node),,drop=FALSE]
    data.frame(Node=Node,NMotifs=nrow(D),
      MotifFamilies=if(nrow(D)) paste(sort(unique(D$MotifType)),collapse=";") else "",
      MotifIDs=if(nrow(D)) paste(D$MotifID,collapse=";") else "",
      stringsAsFactors=FALSE)
  })) else data.frame(Node=nodes,NMotifs=0L,MotifFamilies="",MotifIDs="")
  Subnetwork <- NULL
  if(scope=="neighbourhood") {
    e <- as.data.frame(network)
    keep <- e$Source %in% nodes | e$Target %in% nodes
    Subnetwork <- e[keep,,drop=FALSE]
    class(Subnetwork) <- c("reguloop_network","data.frame")
    attr(Subnetwork,"node_labels") <- unique(c(nodes,Subnetwork$Source,Subnetwork$Target))
    attr(Subnetwork,"node_data") <- attr(network,"node_data",exact=TRUE)
    attr(Subnetwork,"node_id") <- attr(network,"node_id",exact=TRUE)
  }
  list(Nodes=nodes,Motifs=Selected,Participation=Participation,
       Subnetwork=Subnetwork,Scope=scope)
}


#' Calculate descriptive motif statistics
#'
#' @param motifs A motif collection or motif data.frame.
#' @return A list of overall counts and node participation.
#' @export
analyzeMotifs <- function(motifs) {
  if(inherits(motifs,"reguloop_motif_collection")) motifs <- motifs$Motifs
  if(!is.data.frame(motifs)) stop("motifs must be a data.frame or motif collection.")
  Summary <- summarizeMotifs(motifs)
  NodeSets <- if(nrow(motifs)) lapply(motifs$Nodes,function(x)
    trimws(strsplit(x," -> ",fixed=TRUE)[[1L]])) else list()
  Nodes <- sort(unique(unlist(NodeSets)))
  Participation <- if(length(Nodes)) do.call(rbind,lapply(Nodes,function(Node) {
    idx <- which(vapply(NodeSets,function(z) Node %in% z,logical(1)))
    data.frame(Node=Node,NMotifs=length(idx),
      MotifIDs=paste(motifs$MotifID[idx],collapse=";"),
      stringsAsFactors=FALSE)
  })) else data.frame(Node=character(),NMotifs=integer(),MotifIDs=character())
  list(Summary=Summary,NodeParticipation=Participation,
       TotalMotifs=nrow(motifs),UniqueMotifKeys=if("MotifKey"%in%names(motifs))
         length(unique(motifs$MotifKey)) else NA_integer_)
}
