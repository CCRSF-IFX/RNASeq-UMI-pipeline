#!/usr/local/apps/R/gcc_4.9.1/3.2.3/bin/Rscript

library('edgeR')
library('plotly')
library('htmlwidgets')

args <- commandArgs(trailingOnly = TRUE)
DIR <- args[1]
FILES <- args[2]
#MINCOUNT <- args[3]
#MINSAMPLES <- args[4]
#ANNOTATE <- args[5]

setwd(DIR)
myfiles=as.character(unlist(strsplit(FILES, split=" ")))
res=read.delim(myfiles[1],header=T)[,c(1,5)]
colnames(res)[2]=as.character(myfiles[1])

for(i in seq(2, length(myfiles), by = 1))
{{
temp=read.delim(myfiles[i],header=T)[,c(1,5)]
colnames(temp)[2]=as.character(myfiles[i])
res=merge(res,temp)
}}
#gene_name=read.delim(ANNOTATE,header=F,sep=" ")
#res2=merge(gene_name,res,by.x=1,by.y=1)
#res3=cbind(symbol=paste(res2[,1],"|",res2[,3],sep=""),res2[,-c(1,2,3,4,5)])
write.table(as.data.frame(res),file="RawCountFile_rsemgenes.txt",sep="\t",row.names=F)

res2=read.delim(myfiles[1],header=T)[,c(1,7)]
colnames(res2)[2]=as.character(myfiles[1])

for(i in seq(2, length(myfiles), by = 1))
{{
  temp=read.delim(myfiles[i],header=T)[,c(1,7)]
  colnames(temp)[2]=as.character(myfiles[i])
  res2=merge(res2,temp)
}}
#gene_name=read.delim(ANNOTATE,header=F,sep=" ")
#res2=merge(gene_name,res,by.x=1,by.y=1)
#res3=cbind(symbol=paste(res2[,1],"|",res2[,3],sep=""),res2[,-c(1,2,3,4,5)])

val1=2
val2=5

tot=colSums(res2[,-c(1)])
val1=(5/max(tot))*1e6

mydata<-DGEList(counts=res2[,-c(1)], genes = res2[,c("gene_id")])

filter <- apply(cpm(mydata), 1, function(x) length(x[x>val1])>=2)
res3=mydata[filter,,keep.lib.sizes=FALSE]

write.table(data.frame(cbind(res3$genes,res3$counts)),file="RPKMCountFile_genes_filtered.txt",sep="\t", row.names = F)

edf=as.matrix(res3$counts)
tedf= t(edf)
tedf=tedf[,apply(tedf,2,var)!= 0]
pca=prcomp(tedf,scale.=T)
tedf1 = data.frame(tedf)

pc1 = round(pca$sdev[1]^2/sum(pca$sdev^2)*100,2)
pc2 = round(pca$sdev[2]^2/sum(pca$sdev^2)*100,2)
pc3 = round(pca$sdev[3]^2/sum(pca$sdev^2)*100,2)

pcafactor = as.factor(colnames(res3))

library(RColorBrewer)

col <- brewer.pal(nlevels(pcafactor), )

p <- plot_ly(as.data.frame(pca$x[,1:3]), x = ~PC1, y = ~PC2, z = ~PC3, hoverinfo="text", hovertext = ~colnames(res3)) %>%
  add_markers() %>%
  layout(title = "PCA plot",
         scene = list(xaxis = list(title = paste0("PC1 (",pc1,"%)")),
                      yaxis = list(title = paste0("PC2 (",pc2,"%)")),
                      zaxis = list(title = paste0("PC3 (",pc3,"%)"))))

saveWidget(p, "MainPcaPlot.html")