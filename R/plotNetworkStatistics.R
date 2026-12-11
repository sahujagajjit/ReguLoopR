# ReguLoopR: supplementary network characterization plots

#' Calculate descriptive statistics for a ReguLoopR network
#'
#' @param network A `reguloop_network` object.
#' @param ffl Optional FFL result table.
#' @param fbl Optional FBL result table.
#' @return A named list containing a one-row statistics table and node degrees.
#' @export
summarizeReguNetwork <- function(network, ffl=NULL, fbl=NULL) {
  if (!requireNamespace("igraph", quietly=TRUE))
    stop("Package 'igraph' is required.")
  if (!inherits(network,"reguloop_network"))
    stop("network must be a reguloop_network object.")
  Nodes<-unique(c(network$Source,network$Target,attr(network,"node_labels")))
  Nodes<-Nodes[!is.na(Nodes)&nzchar(Nodes)]
  G<-igraph::graph_from_data_frame(
    as.data.frame(network)[,c("Source","Target"),drop=FALSE],
    directed=TRUE,vertices=data.frame(name=Nodes,stringsAsFactors=FALSE))
  In<-igraph::degree(G,mode="in",loops=TRUE)
  Out<-igraph::degree(G,mode="out",loops=TRUE)
  All<-igraph::degree(G,mode="all",loops=TRUE)
  Stats<-data.frame(
    Nodes=igraph::vcount(G),Edges=igraph::ecount(G),
    AverageDegree=mean(All),MaximumDegree=max(c(0,All)),
    AverageInDegree=mean(In),MaximumInDegree=max(c(0,In)),
    AverageOutDegree=mean(Out),MaximumOutDegree=max(c(0,Out)),
    Density=igraph::edge_density(G,loops=TRUE),
    WeakComponents=igraph::components(G,mode="weak")$no,
    FFLs=if(is.null(ffl))NA_integer_ else nrow(ffl),
    FBLs=if(is.null(fbl))NA_integer_ else nrow(fbl),
    stringsAsFactors=FALSE
  )
  DegreeTable<-data.frame(Node=names(All),Degree=as.numeric(All),
    InDegree=as.numeric(In),OutDegree=as.numeric(Out),stringsAsFactors=FALSE)
  DegreeTable<-DegreeTable[order(-DegreeTable$Degree,DegreeTable$Node),,drop=FALSE]
  list(Statistics=Stats,NodeDegrees=DegreeTable,Graph=G)
}

#' Plot in-degree and out-degree distributions
#'
#' @param network A `reguloop_network` object.
#' @param bins Number of histogram bins.
#' @return A ggplot object.
#' @export
plotNetworkDegreeDistribution <- function(network,bins="auto") {
  if(!requireNamespace("ggplot2",quietly=TRUE))
    stop("Package 'ggplot2' is required.")
  Z<-summarizeReguNetwork(network)
  D<-Z$NodeDegrees
  Long<-rbind(
    data.frame(Node=D$Node,Degree=D$InDegree,Type="In-degree"),
    data.frame(Node=D$Node,Degree=D$OutDegree,Type="Out-degree")
  )
  ggplot2::ggplot(Long,ggplot2::aes(x=Degree,fill=Type))+
    ggplot2::geom_histogram(bins=if(is.numeric(bins))bins else 30,
      position="identity",alpha=.65,colour="white")+
    ggplot2::scale_fill_manual(values=c("In-degree"="#2878B5",
      "Out-degree"="#C43C39"))+
    ggplot2::labs(x="Degree",y="Number of nodes",fill=NULL,
      title="Network degree distribution")+
    ggplot2::theme_classic(base_size=12)+
    ggplot2::theme(plot.title=ggplot2::element_text(face="bold",hjust=.5))
}

#' Plot node-level participation in detected FFLs and FBLs
#'
#' @param ffl Result table from `findFFL()`.
#' @param fbl Result table from `findFBL()`.
#' @param top_n Maximum number of nodes to display.
#' @return A ggplot object.
#' @export
plotMotifParticipation <- function(ffl=NULL,fbl=NULL,top_n=25) {
  if(!requireNamespace("ggplot2",quietly=TRUE))
    stop("Package 'ggplot2' is required.")
  if(is.null(ffl)&&is.null(fbl))
    stop("Supply at least one of ffl or fbl.")
  if(length(top_n)!=1L||is.na(top_n)||top_n<1)
    stop("top_n must be a positive integer.")
  CountNodes<-function(M,Type) {
    if(is.null(M)||!nrow(M))return(data.frame(Node=character(),Motif=character(),Count=integer()))
    if(!is.data.frame(M)||!"Nodes"%in%names(M))
      stop(Type," must be a motif result data.frame containing Nodes.")
    N<-unlist(strsplit(as.character(M$Nodes)," -> ",fixed=TRUE),use.names=FALSE)
    N<-N[nzchar(N)]
    if(!length(N))return(data.frame(Node=character(),Motif=character(),Count=integer()))
    T<-as.data.frame(table(N),stringsAsFactors=FALSE)
    names(T)<-c("Node","Count");T$Motif<-Type
    T$Count<-as.integer(T$Count);T
  }
  D<-rbind(CountNodes(ffl,"FFL"),CountNodes(fbl,"FBL"))
  if(!nrow(D))stop("No motif node-participation records are available.")
  Tot<-aggregate(Count~Node,D,sum);Tot<-Tot[order(-Tot$Count,Tot$Node),]
  Keep<-head(Tot$Node,as.integer(top_n))
  D<-D[D$Node%in%Keep,,drop=FALSE]
  D$Node<-factor(D$Node,levels=rev(Keep))
  ggplot2::ggplot(D,ggplot2::aes(x=Node,y=Count,fill=Motif))+
    ggplot2::geom_col(position="dodge",width=.75)+
    ggplot2::scale_fill_manual(values=c(FFL="#2878B5",FBL="#C43C39"))+
    ggplot2::coord_flip()+
    ggplot2::labs(x=NULL,y="Number of detected motifs",fill=NULL,
      title="Node-level motif participation")+
    ggplot2::theme_classic(base_size=12)+
    ggplot2::theme(plot.title=ggplot2::element_text(face="bold",hjust=.5))
}
