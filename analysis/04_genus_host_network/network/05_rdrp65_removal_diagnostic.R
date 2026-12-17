#!/usr/bin/env Rscript
# Lightweight observational diagnostic requested alongside network work:
# keep the fixed formal host set and remove ONLY the largest RdRp65 unit.
# No null randomization, no re-clustering, no model redesign.
suppressPackageStartupMessages({library(data.table); library(Matrix)})
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
D <- file.path(OUT,"rdrp65_null999_check")
for(z in c(D,file.path(D,"tables"),file.path(D,"qc"),file.path(D,"logs"))) dir.create(z,recursive=TRUE,showWarnings=FALSE)
std_text <- function(x){z<-as.character(x); z[is.na(z)]<-""; z<-gsub("\r"," ",z,fixed=TRUE); z<-gsub("\n"," ",z,fixed=TRUE); z<-gsub("\t"," ",z,fixed=TRUE); trimws(gsub("[[:space:]]+"," ",z))}
present <- function(x) std_text(x)!=""
complete_host_taxonomy <- function(dt){req<-c("host_kingdom","host_phylum","host_class","host_order","host_family","host_genus","host_species","host_taxid"); Reduce(`&`,lapply(req,function(z) present(dt[[z]])))}
host_distance_vectors <- function(host,i,j){
  same<-function(col) host[[col]][i]==host[[col]][j]
  d<-rep(NA_integer_,length(i))
  idx<-same("host_kingdom"); d[idx]<-6L
  idx<-idx & same("host_phylum"); d[idx]<-5L
  idx<-idx & same("host_class"); d[idx]<-4L
  idx<-idx & same("host_order"); d[idx]<-3L
  idx<-idx & same("host_family"); d[idx]<-2L
  idx<-idx & same("host_genus"); d[idx]<-1L
  idx<-idx & same("host_species"); d[idx]<-0L
  d
}
fit_binomial_aggregated <- function(summary_dt,label){x<-as.data.frame(summary_dt); x<-x[is.finite(x$taxonomy_distance)&x$total_pairs>0,,drop=FALSE]
  fit<-suppressWarnings(glm(cbind(positive_pairs,total_pairs-positive_pairs)~taxonomy_distance,family=binomial(),data=x))
  cc<-summary(fit)$coefficients; b<-cc["taxonomy_distance","Estimate"]; se<-cc["taxonomy_distance","Std. Error"]
  data.table(analysis=label,beta=b,se=se,beta_ci_low=b-1.96*se,beta_ci_high=b+1.96*se,odds_ratio=exp(b),or_ci_low=exp(b-1.96*se),or_ci_high=exp(b+1.96*se))}
run_dyadic <- function(hi,hj,dv,y,nh){
  X<-cbind("(intercept)"=1,distance=as.numeric(dv)); wm<-character()
  fit<-withCallingHandlers(glm(y~as.numeric(dv),family=binomial()),warning=function(w){wm<<-c(wm,conditionMessage(w));invokeRestart("muffleWarning")})
  cc<-summary(fit)$coefficients; b<-cc["as.numeric(dv)","Estimate"]; se_conv<-cc["as.numeric(dv)","Std. Error"]
  p<-as.numeric(fitted(fit)); w<-p*(1-p); H<-crossprod(X*sqrt(w)); hinv<-solve(H); nd<-length(y)
  A<-sparseMatrix(i=c(hi,hj),j=c(seq_len(nd),seq_len(nd)),x=1,dims=c(nh,nd))
  s<-X*as.numeric(y-p); U<-as.matrix(A%*%s); M<-crossprod(U)-crossprod(s); V<-hinv%*%M%*%hinv
  dy_base<-sqrt(diag(V))[2]; G<-uniqueN(c(hi,hj)); corr<-G/(G-1); se_adj<-sqrt((V*corr)[2,2]); tc<-qt(0.975,G-1L)
  data.table(model="RdRP65_D2_formal",beta=b,odds_ratio=exp(b),conv_se=se_conv,dyadic_se_base=dy_base,dyadic_se_adj=se_adj,
             finite_sample_factor=corr,host_n_real_G=G,df=G-1L,t_crit=tc,beta_ci_low_adj=b-tc*se_adj,beta_ci_high_adj=b+tc*se_adj,
             or_ci_low_adj=exp(b-tc*se_adj),or_ci_high_adj=exp(b+tc*se_adj),glm_warnings=paste(wm,collapse=" | "),n_warnings=length(wm))}
assoc <- fread(file.path(OUT,"input/02_formal_D2_association_reconstructed.tsv"),sep="\t",showProgress=FALSE)
assoc[,complete_host:=complete_host_taxonomy(.SD)]
a_formal <- assoc[complete_host & present(virus_taxid)]
host_cols<-c("host_taxid","host_species","host_genus","host_family","host_order","host_class","host_phylum","host_kingdom")
host<-unique(a_formal[,..host_cols]); host<-host[order(host_taxid)]; host[,host_index:=.I]; hmap<-host[,.(host_taxid,host_index)]
ij<-combn(seq_len(nrow(host)),2L); pi<-ij[1,]; pj<-ij[2,]; dist<-host_distance_vectors(host,pi,pj)
r_all<-assoc[complete_host & rdrp_operational_cluster_id!="",.(sequence_id,host_taxid,rdrp_operational_cluster_id)]
r_excl<-r_all[!(host_taxid%in%hmap$host_taxid)]; r_keep<-r_all[host_taxid%in%hmap$host_taxid]
fwrite(data.table(metric=c("complete_host_assoc_n","complete_host_n","complete_host_unit_n","excluded_assoc_n","excluded_host_n","kept_assoc_n","kept_host_n","kept_unit_n"),
                  value=c(nrow(r_all),uniqueN(r_all$host_taxid),uniqueN(r_all$rdrp_operational_cluster_id),nrow(r_excl),uniqueN(r_excl$host_taxid),nrow(r_keep),uniqueN(r_keep$host_taxid),uniqueN(r_keep$rdrp_operational_cluster_id))),
       file.path(D,"qc/00_host_set_reconstruction.tsv"),sep="\t",quote=FALSE,na="")
analyze <- function(r,label,fixed_hosts=NULL){
  rr<-unique(r[,.(host_taxid,rdrp_operational_cluster_id)]); rr<-merge(rr,hmap,by="host_taxid")
  levels<-sort(unique(rr$rdrp_operational_cluster_id)); rmap<-data.table(rdrp_operational_cluster_id=levels,rdrp_index=seq_along(levels)); rr<-merge(rr,rmap,by="rdrp_operational_cluster_id")
  rhosts<-if(is.null(fixed_hosts)) sort(unique(rr$host_index)) else fixed_hosts
  mask<-pi%in%rhosts & pj%in%rhosts
  RX<-sparseMatrix(i=rr$host_index,j=rr$rdrp_index,x=1,dims=c(nrow(host),length(levels))); RS<-tcrossprod(RX)
  ridx<-cbind(pi[mask],pj[mask]); raw<-as.numeric(RS[ridx]); y<-as.integer(raw>0); dv<-dist[mask]
  sm<-data.table(taxonomy_distance=dv,share=y)[,.(total_pairs=.N,positive_pairs=sum(share),sharing_probability=mean(share)),by=taxonomy_distance][order(taxonomy_distance)]
  obs<-fit_binomial_aggregated(sm,label); dy<-run_dyadic(pi[mask],pj[mask],dv,y,nrow(host))
  list(sharing=sm,obs=obs,dy=dy,units=length(levels),hosts=length(rhosts),pairs=length(y),positive=sum(y),raw_positive_sum=sum(raw),rhosts=rhosts)
}
full<-analyze(r_keep,"RdRP65_observed_formal")
# Largest unit by member sequences in the locked 65% mapping (JQ609095.1), verified below.
max_unit<-"RdRP65_FINAL_00171"  # representative JQ609095.1; 5904 members
stopifnot(max_unit %in% unique(r_keep$rdrp_operational_cluster_id))
rem<-analyze(r_keep[rdrp_operational_cluster_id!=max_unit],"RdRP65_remove_largest_unit_only",fixed_hosts=full$rhosts)
fwrite(full$sharing,file.path(D,"tables/01_observed_sharing_by_distance.tsv"),sep="\t",quote=FALSE,na="")
fwrite(full$obs,file.path(D,"tables/02_observed_global_model.tsv"),sep="\t",quote=FALSE,na="")
fwrite(full$dy,file.path(D,"tables/03_observed_dyadic_model.tsv"),sep="\t",quote=FALSE,na="")
fwrite(rem$sharing,file.path(D,"tables/04_removed_largest_sharing_by_distance.tsv"),sep="\t",quote=FALSE,na="")
fwrite(rem$obs,file.path(D,"tables/05_removed_largest_global_model.tsv"),sep="\t",quote=FALSE,na="")
fwrite(rem$dy,file.path(D,"tables/06_removed_largest_dyadic_model.tsv"),sep="\t",quote=FALSE,na="")
qc<-data.table(metric=c("removed_unit","full_assoc_n","full_host_n","full_unit_n","full_pairs","full_positive_pairs","full_beta","full_dyadic_se_adj",
                        "rem_assoc_n","rem_host_n","rem_unit_n","rem_pairs","rem_positive_pairs","rem_beta","rem_dyadic_se_adj","beta_delta"),
               value=c(max_unit,nrow(r_keep),full$hosts,full$units,full$pairs,full$positive,full$obs$beta,full$dy$dyadic_se_adj,
                       nrow(r_keep[rdrp_operational_cluster_id!=max_unit]),rem$hosts,rem$units,rem$pairs,rem$positive,rem$obs$beta,rem$dy$dyadic_se_adj,rem$obs$beta-full$obs$beta))
fwrite(qc,file.path(D,"qc/01_removal_diagnostic_QC.tsv"),sep="\t",quote=FALSE,na="")
cat("RDRP65 REMOVAL DIAGNOSTIC DONE\n"); print(qc)
