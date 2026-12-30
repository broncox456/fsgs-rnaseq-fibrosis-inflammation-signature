suppressPackageStartupMessages(library(limma))
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=2)stop("Provide GSE104948 GPL22945 and GPL24120 matrices")
parse<-function(path){
 ln<-readLines(gzfile(path));v<-function(line){gsub('^"|"$',"",strsplit(line,"\t",fixed=TRUE)[[1]][-1])}
 t<-v(ln[startsWith(ln,"!Sample_title")]);gsm<-v(ln[startsWith(ln,"!Sample_geo_accession")]);dg<-v(ln[startsWith(ln,"!Sample_characteristics_ch1") & grepl("diagnosis:",ln,fixed=TRUE)])
 stopifnot(length(t)==length(gsm),length(t)==length(dg))
 label<-ifelse(dg=="diagnosis: Focal Segmental Glomerular Sclerosis","FSGS",ifelse(grepl("-LD_?[0-9]+$",t),"Control",NA))
 k<-which(!is.na(label));md<-data.frame(gsm=gsm[k],group=label[k],batch=sub("-.*","",t[k]))
 i<-which(ln=="!series_matrix_table_begin");j<-which(ln=="!series_matrix_table_end")
 d<-read.delim(text=paste(ln[(i+1):(j-1)],collapse="\n"),check.names=FALSE)
 id<-sub("_at$","",d[[1]])
 stopifnot(!anyDuplicated(id),all(gsm[k]%in%colnames(d)))
 x<-as.matrix(d[,gsm[k],drop=FALSE]);rownames(x)<-id
 list(x=x,meta=md)
}
a<-parse(args[1]);b<-parse(args[2]);common<-intersect(rownames(a$x),rownames(b$x))
x<-cbind(a$x[common,,drop=FALSE],b$x[common,,drop=FALSE]);m<-rbind(a$meta,b$meta)
stopifnot(!anyDuplicated(m$gsm),all(colnames(x)==m$gsm),all(grepl("^[0-9]+$",rownames(x))),all(is.finite(x)))
m$group<-factor(m$group,levels=c("Control","FSGS"));m$batch<-factor(m$batch)
print(table(m$batch,m$group));stopifnot(all(table(m$group)==c(21,18)))
design<-model.matrix(~group+batch,m);stopifnot(qr(design)$rank==ncol(design))
fit<-eBayes(lmFit(x,design),trend=TRUE);tab<-topTable(fit,coef="groupFSGS",number=Inf,sort.by="none")
ext<-data.frame(entrez=rownames(tab),tab,row.names=NULL)
write.table(ext,"results/revision/ercb_glomerular_limma.tsv",sep="\t",quote=FALSE,row.names=FALSE)
prim<-read.delim("results/revision/fsgs_control_deseq2.tsv",check.names=FALSE,colClasses=c(entrez="character"));primary<-prim[prim$significant&!is.na(prim$entrez),c("entrez","symbol","logFC","adj.P.Val")]
primary<-primary[!duplicated(primary$entrez)&!duplicated(primary$entrez,fromLast=TRUE),]
colnames(primary)[3:4]<-c("primary_logFC","primary_fdr")
ext$entrez<-as.character(ext$entrez)
val<-merge(primary,ext[,c("entrez","logFC","P.Value","adj.P.Val")],all.x=TRUE,by="entrez")
colnames(val)[5:7]<-c("external_logFC","external_p","external_genome_fdr")
val$targeted_fdr<-p.adjust(ifelse(is.na(val$external_p),1,val$external_p),"BH")
val$direction_agreement<-!is.na(val$external_logFC)&sign(val$primary_logFC)==sign(val$external_logFC)
val$replication<-val$direction_agreement & val$targeted_fdr<=.05
write.table(val,"results/revision/ercb_signature_replication.tsv",sep="\t",quote=FALSE,row.names=FALSE)
summary<-data.frame(FSGS=18,controls=21,primary_mappable=nrow(primary),external_available=sum(!is.na(val$external_logFC)),direction_concordant=sum(val$direction_agreement),targeted_replication=sum(val$replication),rho=cor(val$primary_logFC,val$external_logFC,use="complete.obs",method="spearman"))
write.table(summary,"results/revision/external_summary.tsv",sep="\t",quote=FALSE,row.names=FALSE);print(summary)
