suppressPackageStartupMessages({library(Matrix);library(edgeR);library(jsonlite)})
cfg <- fromJSON(commandArgs(TRUE)[1]); out <- cfg$output
clock <- scan('gene_sets/core_clock.txt',what='',quiet=TRUE)
write <- function(x,p) write.csv(x,p,row.names=FALSE)
for(level in cfg$levels){
 d <- file.path(out,level); m <- read.csv(file.path(d,'samples.csv'),check.names=FALSE); g <- read.csv(file.path(d,'genes.csv')); x <- as.matrix(t(readMM(file.path(d,'counts.mtx')))); stopifnot(nrow(x)==nrow(g),ncol(x)==nrow(m),!anyDuplicated(g$gene)); rownames(x)<-g$gene;colnames(x)<-m$pb_group
 write(data.frame(m,library_size=colSums(x),detected=colSums(x>0)),file.path(d,'library_qc.csv'))
 for(j in seq_along(unique(m[[level]]))){
  ct <- unique(m[[level]])[j]; p <- file.path(d,sprintf('celltype_%03d',j));dir.create(p,showWarnings=FALSE);write(data.frame(celltype=ct),file.path(p,'identity.csv'))
  i <- which(m[[level]]==ct & colSums(x)>0); a <- m[i,,drop=FALSE]; if(length(i)<4) next
  y <- DGEList(x[,i,drop=FALSE]); keep <- filterByExpr(y,group=rep(1,length(i))); if(!any(keep)) next
  y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE]); z <- cpm(y,log=TRUE,prior.count=1); saveRDS(list(dge=y,logCPM=z,metadata=a),file.path(p,'normalized.rds')); write(data.frame(gene=clock,detected=clock %in% rownames(z)),file.path(p,'clock_coverage.csv'))
  k <- intersect(clock,rownames(z)); if(length(k)>1){write.csv(cor(t(z[k,,drop=FALSE]),method='spearman'),file.path(p,'clock_correlations.csv'));pdf(file.path(p,'clock_heatmap.pdf'));heatmap(z[k,,drop=FALSE],scale='row');dev.off()}
  pdf(file.path(p,'PCA.pdf')); plot(prcomp(t(z))$x[,1:2],main=ct,xlab='PC1',ylab='PC2');dev.off()
  write(data.frame(gene=rownames(z),cpm(y),check.names=FALSE),file.path(p,"linear_cpm.csv"));write(a,file.path(p,"rhythm_metadata.csv"))
  a$condition <- factor(a[[cfg$condition]],levels=c(cfg$control,cfg$case)); cov <- cfg$covariates; b <- a[,cov,drop=FALSE]; names(b)<-paste0('cov',seq_along(cov)); b[]<-lapply(b,function(v) if(is.character(v)) factor(v) else v); b$condition<-a$condition
  ok <- complete.cases(b); b<-droplevels(b[ok,,drop=FALSE]); if(length(unique(b$condition))!=2 || min(table(b$condition))<cfg$min_group){writeLines('Insufficient complete case/control donors',file.path(p,'DE_skipped.txt'));next}
  b<-b[,vapply(b,function(v) length(unique(v))>1,logical(1)),drop=FALSE]; design<-model.matrix(~.,b); if(qr(design)$rank<ncol(design)||nrow(design)<=ncol(design)){writeLines('Confounded or saturated design',file.path(p,'DE_skipped.txt'));next}
  yy<-DGEList(x[,i[ok],drop=FALSE]); yy<-yy[filterByExpr(yy,design),,keep.lib.sizes=FALSE]; if(!nrow(yy)) next; yy<-calcNormFactors(yy); yy<-estimateDisp(yy,design); fit<-glmQLFit(yy,design); tt<-topTags(glmQLFTest(fit,coef=grep('^condition',colnames(design))),n=Inf)$table;write(data.frame(gene=rownames(tt),tt),file.path(p,'DE.csv'))
 }
}
