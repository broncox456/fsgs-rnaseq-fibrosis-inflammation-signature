suppressPackageStartupMessages({library(DESeq2);library(limma);library(cluster);library(AnnotationDbi);library(org.Hs.eg.db)})
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=2)stop("Rscript revision/fsgs_models.R counts.csv metadata.csv")
dir.create("results/revision",recursive=TRUE,showWarnings=FALSE)
x<-read.csv(args[1],check.names=FALSE);gene<-as.character(x[[1]]);x<-as.matrix(x[,-1]);rownames(x)<-gene
m<-read.csv(args[2]);stopifnot(!anyDuplicated(gene),!anyDuplicated(m$sample_name),setequal(colnames(x),m$sample_name))
x<-x[,m$sample_name,drop=FALSE];stopifnot(all(is.finite(x)),all(x>=0),all(x==round(x)))
m$group<-factor(m$group,levels=c("Control","FSGS"));stopifnot(all(table(m$group)==c(8,93)),all(m$tissue=="Glomeruli from kidney biopsy"))
rownames(m)<-m$sample_name;dds<-DESeqDataSetFromMatrix(round(x),m,design=~group);dds<-dds[rowSums(counts(dds)>=10)>=8,];dds<-DESeq(dds,quiet=TRUE)
res<-as.data.frame(results(dds,contrast=c("group","FSGS","Control")));res<-res[!is.na(res$padj),];v<-log2(counts(dds,normalized=TRUE)+1)
tab<-data.frame(logFC=res$log2FoldChange,P.Value=res$pvalue,adj.P.Val=res$padj,row.names=rownames(res))
de<-data.frame(ensembl=rownames(tab),tab,row.names=NULL)
ens<-sub("\\.[0-9]+$","",de$ensembl)
mapping<-suppressMessages(AnnotationDbi::select(org.Hs.eg.db,keys=intersect(unique(ens),keys(org.Hs.eg.db,keytype="ENSEMBL")),columns=c("ENTREZID","SYMBOL"),keytype="ENSEMBL"))
mapping<-unique(mapping[!is.na(mapping$ENTREZID),])
mapping<-mapping[!duplicated(mapping$ENSEMBL)&!duplicated(mapping$ENSEMBL,fromLast=TRUE),]
mapping<-mapping[!duplicated(mapping$ENTREZID)&!duplicated(mapping$ENTREZID,fromLast=TRUE),]
de$entrez<-mapping$ENTREZID[match(ens,mapping$ENSEMBL)];de$symbol<-mapping$SYMBOL[match(ens,mapping$ENSEMBL)]
de$significant<-de$adj.P.Val<.05 & abs(de$logFC)>=1
write.table(de,"results/revision/fsgs_control_deseq2.tsv",sep="\t",quote=FALSE,row.names=FALSE)
cat("DE tested",nrow(de),"significant",sum(de$significant),"mapped",sum(!is.na(de$entrez)),"\n")
# CASE-ONLY clustering; clinical phenotype labels are not used for feature selection.
z<-v[,m$group=="FSGS",drop=FALSE]
variances<-apply(z,1,var);ranked<-names(sort(variances,decreasing=TRUE))
ari<-function(a,b){
 t<-table(a,b);ch<-function(x)sum(x*(x-1)/2);n<-sum(t);A<-ch(rowSums(t));B<-ch(colSums(t));expected<-A*B/(n*(n-1)/2);den<-(A+B)/2-expected
 if(den==0)return(ifelse(all(a==b),1,0));(ch(t)-expected)/den
}
pcs<-function(mat,n=500){
 vv<-apply(mat,1,var);ids<-names(sort(vv,decreasing=TRUE))[seq_len(min(n,sum(vv>0)))];p<-prcomp(t(mat[ids,,drop=FALSE]),center=TRUE,scale.=TRUE,rank.=10)
 p$x[,1:10,drop=FALSE]
}
set.seed(20261230);base<-pcs(z,500); km<-kmeans(base,centers=2,nstart=50)
base_labels<-km$cluster
summary<-data.frame(k=2:4,mean_silhouette=NA_real_,cluster_sizes="")
for(i in seq_len(nrow(summary))){k<-summary$k[i];q<-kmeans(base,k,nstart=50);summary$mean_silhouette[i]<-mean(silhouette(q$cluster,dist(base))[,3]);summary$cluster_sizes[i]<-paste(sort(as.integer(table(q$cluster))),collapse="/")}
# Recompute variable-feature selection and PCA in resampled cases.
stab<-numeric(100)
for(i in seq_along(stab)){ix<-sort(sample(ncol(z),floor(.8*ncol(z))));sub<-pcs(z[,ix,drop=FALSE],500);cl<-kmeans(sub,2,nstart=20)$cluster;stab[i]<-ari(base_labels[ix],cl)}
sens<-data.frame(n_features=c(250,500,1000),ARI=NA_real_)
for(i in seq_len(nrow(sens))){sub<-pcs(z,sens$n_features[i]);cl<-kmeans(sub,2,nstart=50)$cluster;sens$ARI[i]<-ari(base_labels,cl)}
write.table(summary,"results/revision/case_only_cluster_quality.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(iteration=seq_along(stab),adjusted_rand=stab),"results/revision/case_only_stability.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(sens,"results/revision/case_only_feature_sensitivity.tsv",sep="\t",quote=FALSE,row.names=FALSE)
out<-data.frame(cases=ncol(z),controls=sum(m$group=="Control"),genes_tested=nrow(de),DEGs=sum(de$significant),mapped_DEGs=sum(de$significant&!is.na(de$entrez)),median_ARI=median(stab),ARI_q05=quantile(stab,.05),ARI_q95=quantile(stab,.95))
write.table(out,"results/revision/summary.tsv",sep="\t",quote=FALSE,row.names=FALSE)
png("results/revision/case_only_pca.png",width=1400,height=850,res=150)
par(mfrow=c(1,2),mar=c(4.5,4.5,4,1));plot(base[,1],base[,2],col=c("#287D8E","#C57742")[base_labels],pch=19,xlab="PC1",ylab="PC2",main="FSGS cases only (n=93)")
legend("topright",legend=paste("Cluster",1:2,"(n=",as.integer(table(base_labels)),")"),col=c("#287D8E","#C57742"),pch=19,bty="n")
hist(stab,breaks=seq(-.1,1.01,by=.05),col="#287D8E",border="white",xlab="Adjusted Rand index",main="100 resampled case analyses");abline(v=median(stab),lwd=2,col="#C57742")
dev.off()
writeLines(capture.output(sessionInfo()),"results/revision/session_info.txt")
print(out);print(summary);print(sens)
