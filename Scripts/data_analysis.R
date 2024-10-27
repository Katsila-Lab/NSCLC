



x=read.table(file = '/home/souzounis/R_workplace/NSCLC/Data/GSE10245.top.table.tsv', sep = '\t', header = TRUE)
filter_x=x[which(x$adj.P.Val<0.05 & abs(x$logFC)>2),]

# get the unique genes
genes=unique(filter_x$Gene.symbol)

dat=read.table('/home/souzounis/R_workplace/PhD_Tasks/Task_01/miRTarBase/miRTarBase_Human_Strong.txt')

# identify the genes in the mirna matrix
idx=c()
for (i in c(1:length(genes))) {
  idx=c(idx,which(dat$Target.Gene==genes[i]))
  
}


# selected miRNA
filter_dat=dat[idx,]
# remove duplicates
filter_dat2=filter_dat[!duplicated(filter_dat$miRNA),]


# get the direction of fold change from the selected genes 
selected_genes=unique(filter_dat2$Target.Gene)

idx2=c()
for (i in c(1:length(selected_genes))) {
  idx2=c(idx2,which(filter_x$Gene.symbol==selected_genes[i]))
}
filter_x2=filter_x[idx2,]
filter_x3=filter_x2[!duplicated(filter_x2$Gene.symbol),]

new_mat=matrix(NA,ncol = 2)
new_mat=as.data.frame(new_mat)
colnames(new_mat)=c('genes','regulation')

for (i in c(1:dim(filter_x3)[1])) {
  if(filter_x3$logFC[i]>0){
    new_mat[i,]=cbind(filter_x3$Gene.symbol[i],'upregulated')
  }else{
    new_mat[i,]=cbind(filter_x3$Gene.symbol[i],'downregulated')
  }
  
}

filter_dat3=filter_dat2
colnames(filter_dat3)[4]='genes'
filter_dat3=merge(filter_dat3,new_mat,by="genes")

# final result table
final_mat=filter_dat3[,c(1:3,7,10)]

#final_mat=read.table('/home/souzounis/R_workplace/NSCLC/Preliminary_miRNA.csv')
#write.table(final_mat,'/home/souzounis/R_workplace/NSCLC/Preliminary_miRNA.csv',row.names = F)
write.csv(final_mat,'/home/souzounis/R_workplace/NSCLC/Data/Preliminary_miRNA.csv',row.names = F)

xlsx::write.xlsx(final_mat, '/home/souzounis/R_workplace/NSCLC/Data/Preliminary_miRNA.xlsx',
                 sheetName = "Sheet1",col.names = TRUE, row.names = F, append = F)


lncRNA_dat=read.delim('/home/souzounis/R_workplace/NSCLC/Data/lnctard2.0.txt')
# filter by disease
filt_dis=lncRNA_dat[which(lncRNA_dat$DiseaseName=='Non-small cell lung cancer'),]
xlsx::write.xlsx(filt_dis, '/home/souzounis/R_workplace/NSCLC/Data/Preliminary_lncRNA.xlsx',
                 sheetName = "Sheet1",col.names = TRUE, row.names = F, append = F)


# gzfile("/home/souzounis/R_workplace/NSCLC/miRPathDB2_hsa_p_values.tar.gz")
# x=untar("/home/souzounis/R_workplace/NSCLC/miRPathDB2_hsa_p_values.tar.gz")


# select only the strong validated databases - miRNA+pathways
wiki=read.csv("/home/souzounis/R_workplace/NSCLC/hsa/WIKIPATHWAYS_validated_miRTarBase_strong.csv")
reactome=read.csv("/home/souzounis/R_workplace/NSCLC/hsa/REACTOME_validated_miRTarBase_strong.csv")
kegg=read.csv("/home/souzounis/R_workplace/NSCLC/hsa/KEGG_validated_miRTarBase_strong.csv")
go_mf=read.csv("/home/souzounis/R_workplace/NSCLC/hsa/GO_MF_validated_miRTarBase_strong.csv")
go_cc=read.csv("/home/souzounis/R_workplace/NSCLC/hsa/GO_CC_validated_miRTarBase_strong.csv")
go_bp=read.csv("/home/souzounis/R_workplace/NSCLC/hsa/GO_BP_validated_miRTarBase_strong.csv")

all_databases=list(wiki,reactome,kegg,go_mf,go_cc,go_bp)
names(all_databases)=c('wiki','reactome','kegg','go_mf','go_cc','go_bp')
library(readxl)
ranked_dat<- read_excel("/home/souzounis/R_workplace/NSCLC/Results/NSCLC_miRNA_Ranking_LncRNA.xlsx")

my_mat=matrix(NA,ncol = 3,nrow = 1)
my_mat=as.data.frame(my_mat)

my_mat2=matrix(NA,ncol = 3,nrow = 1)
my_mat2=as.data.frame(my_mat2)

n=0
# scan each database for match
for (i in c(1:dim(ranked_dat)[1])) {  # our miRNA
  print(paste('miRNA:',i))
  for (i1 in c(1:length(all_databases))) { # database id
    for (i2 in c(1:dim(all_databases[[i1]])[1])) { # index in database
      tmp_idx=which(ranked_dat$miRNA[i]==rownames(all_databases[[i1]]))
      
      if(!rlang::is_empty(tmp_idx)){
        n=n+1
        tmp_mat=matrix(c(i,i2,tmp_idx),byrow = T,nrow = 1,ncol = 3)
        my_mat[n,]=tmp_mat
        tmp_mat2=matrix(c(ranked_dat$miRNA[i],names(all_databases)[i1],tmp_idx),byrow = T,nrow = 1,ncol = 3)
        my_mat2[n,]=tmp_mat2
      }
      
    }
  }
}

my_mat3=my_mat2[!duplicated(my_mat2[c(1:3)]),]
my_mat3$V3=as.numeric(my_mat3$V3)

saveRDS(my_mat2,"/home/souzounis/R_workplace/NSCLC/Results/miRNA_pathways_matches.rds")

# get the matched pathways names and p-values
matched_pathways=matrix(NA,ncol = 4,nrow = 1)
matched_pathways=as.data.frame(matched_pathways)
colnames(matched_pathways)=c('miRNA','Database','Paths','p_adjusted')
for (i1 in c(1:dim(my_mat3)[1])) {
    tmp=all_databases[[my_mat3$V2[i1]]][my_mat3$V3[i1],which(all_databases[[my_mat3$V2[i1]]][my_mat3$V3[i1],]<0.05)]
    get_cols=colnames(all_databases[[my_mat3$V2[i1]]])[which(all_databases[[my_mat3$V2[i1]]][my_mat3$V3[i1],]<0.05)]
    
    if(is.null(dim(tmp)) ){
      names(tmp)=get_cols
      tmp2=t(tmp)
      path_names=colnames(tmp2)
    }else{
      tmp2=t(tmp)
      path_names=rownames(tmp2)
    }

    tmp2=cbind(path_names,tmp2)
    tmp2=as.data.frame(tmp2)
    colnames(tmp2)=c('Paths','p_adjusted')
    my_mir=rep(my_mat3$V1[i1],dim(tmp2)[1])
    my_db=rep(my_mat3$V2[i1],dim(tmp2)[1])
    tmp3=cbind(my_mir,my_db,tmp2)
    colnames(tmp3)=c('miRNA','Database','Paths','p_adjusted')
    matched_pathways=rbind(matched_pathways,tmp3)
    rownames(matched_pathways)=NULL
}

matched_pathways=na.omit(matched_pathways)
matched_pathways2=matched_pathways
matched_pathways2$Paths=sub(".", " ", matched_pathways$Paths)

library("xlsx")
write.xlsx(matched_pathways, file='/home/souzounis/R_workplace/NSCLC/Results/miRNA_Pathways.xlsx', sheetName = "Sheet1", 
           col.names = T, row.names = F, append = FALSE)
# metabolites pathways
library(readr)
metab_histotype <- read_csv("R_workplace/NSCLC/Results/msea_qea_result_histotype.csv")
filter_metab_histotype=metab_histotype[which(metab_histotype$`Raw p`<0.05),]
metab_treatment <- read_csv("R_workplace/NSCLC/Results/msea_qea_result_treatment.csv")
filter_metab_treatment=metab_treatment[which(metab_treatment$`Raw p`<0.05),]
subst
