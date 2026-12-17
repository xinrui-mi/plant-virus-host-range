#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(igraph); library(parallel)})
source("PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization/scripts/19_network_helpers.R")
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
NCORES <- as.integer(Sys.getenv("NETWORK_MC_CORES","2")); ITER <- 999L
ew <- fread(file.path(OUT,"tables/02_network_edge_weights.tsv"),sep="\t",showProgress=FALSE)
ed <- ew[,.(from=paste0("V:",virus_node),to=paste0("H:",host_family),weight=as.numeric(weight))]
nodes <- data.table(name=unique(c(ed$from,ed$to))); nodes[,type:=startsWith(name,"H:")]
g <- graph_from_data_frame(ed,FALSE,nodes); E(g)$weight <- ed$weight
pr <- bipartite_projection(g,multiplicity=TRUE)
pg <- if(sum(startsWith(V(pr$proj1)$name,"V:"))>=sum(startsWith(V(pr$proj2)$name,"V:"))) pr$proj1 else pr$proj2
pg <- simplify(as.undirected(pg),remove.multiple=TRUE,remove.loops=TRUE)
metric <- function(x){if(vcount(x)<3||ecount(x)<2) return(c(C=NA,L=NA)); co<-components(x); gc<-induced_subgraph(x,V(x)[co$membership==which.max(co$csize)]); c(C=transitivity(gc,type="global"),L=mean_distance(gc,directed=FALSE,unconnected=FALSE))}
obs <- metric(pg)
cat("05D projection nodes",vcount(pg),"edges",ecount(pg),"rewire_niter",max(100L,10L*ecount(pg)),"cores",NCORES,"\n")
worker <- function(i){set.seed(SEED+700000L+i); gr<-rewire(pg,with=keeping_degseq(niter=max(100L,10L*ecount(pg)))); metric(gr)}
t0 <- Sys.time()
rr <- mclapply(seq_len(ITER),worker,mc.cores=NCORES,mc.preschedule=TRUE,mc.cleanup=TRUE)
if(any(vapply(rr,function(x) inherits(x,"try-error"),logical(1)))) stop("05D worker error")
mat <- do.call(rbind,rr); dt <- data.table(iteration=seq_len(nrow(mat)),random_transitivity=mat[,"C"],random_path_length=mat[,"L"])
fwrite(dt,file.path(OUT,"tables/17_projection_degree_preserving_randomization.tsv"),sep="\t",quote=FALSE,na="")
cr<-mean(dt$random_transitivity,na.rm=TRUE); lr<-mean(dt$random_path_length,na.rm=TRUE)
sigma<-(obs["C"]/cr)/(obs["L"]/lr)
sumr<-data.table(observed_transitivity=obs["C"],random_mean_transitivity=cr,observed_path_length=obs["L"],random_mean_path_length=lr,small_world_sigma=sigma,random_iterations=ITER)
fwrite(sumr,file.path(OUT,"tables/18_projection_small_world_summary.tsv"),sep="\t",quote=FALSE,na="")
el<-as.numeric(difftime(Sys.time(),t0,units="secs"))
fwrite(data.table(metric=c("projection_nodes","projection_edges","rewire_niter","iterations","cores","elapsed_seconds","sigma_is_candidate_criterion"),value=c(vcount(pg),ecount(pg),max(100L,10L*ecount(pg)),ITER,NCORES,el,"NO")),file.path(OUT,"qc/04_05D_resource_QC.tsv"),sep="\t",quote=FALSE,na="")
cat("05D DONE elapsed",el,"seconds\n"); print(sumr)
