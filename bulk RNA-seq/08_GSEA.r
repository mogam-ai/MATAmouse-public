


output_dir = './output_file'
input_dir = './input_file'
output_dir2 = './output_file_hb'

library(dplyr)
library(readxl)
library(fgsea)

load(paste0(input_dir,'/gene_info.RData')) #ginfo1
ginfo2 = ginfo1[which(!is.na(ginfo1$Symbol)),]
ginfo2 = ginfo2[which(!is.na(ginfo2$Entrez)),]
# Sel_ens <- ginfo2$Ensembl


#---------------------------------------------------------------------------
######### 1. Save
#---------------------------------------------------------------------------
# Filtered Count data (use==1) 
# - NASA: nasa.countdata.new.3.RData (output_dir)
# - Collect2: Countdata_collect2.Rdata (output_dir2)
# - Collect1: Countdata_collect1.RData (output_dir2)


# Filtered TPM data (use==1) 
# - NASA: nasa.tpmdata.new.3.RData (output_dir)
# - Collect2: TPMdata_collect2.Rdata (output_dir2)
# - Collect1: TPMdata_collect1.RData (output_dir2)


# Filtered DEG data (use==1) 
# - NASA: DEG_results_NASA.RData (output_dir2)
# - Collect2: DEG_results_Collect2.RData (output_dir2)
# - Collect1: DEG_results_Collect1.RData (output_dir2)



#---------------------------------------------------------------------------
######### 2. load meta data
#---------------------------------------------------------------------------

mata_sDIR='./Data_list'
######### 1.2 GSE id cheking
core.meta = read_xlsx(paste0(mata_sDIR,'/2026.2.25_muscle_atrophy_publicdata_list_all.xlsx'))
core.meta = subset(core.meta, Use==1)
core.meta = core.meta[core.meta$'Data type'=='Bulk',] %>% as.data.frame

lf1 = list.files(paste0(output_dir2, '/DEG_1/'))
lf2 = list.files(paste0(output_dir2, '/DEG_2/'))


degl1 = lapply(lf1, function(xx){
    read.csv(paste0(output_dir2,'/DEG_1/',xx),row.names=1)
})
degl2 = lapply(lf2, function(xx){
    read.csv(paste0(output_dir2,'/DEG_2/',xx),row.names=1)
})

names(degl1) = gsub('.csv','',lf1)
names(degl2) = gsub('.csv','',lf2)

all.degl = c(degl1, degl2)
length(all.degl)


#---------------------------------------------------------------------------
######### 2. run (C2)
#---------------------------------------------------------------------------


c2 = read.csv(paste0(mata_sDIR,'/DB/C2_pathway_2026.1.Hs.csv'))
c2l = split(c2$entrez_gene, c2$gs_name)


set.seed(1)
resl=lapply(names(all.degl),function(mn){
	cat(mn,' - ')
	m = all.degl[[mn]]
    m = merge(m, ginfo1[,c('Entrez','Ensembl')])
	rk=m[,colnames(m) == 'stat'] #log2FC stat
	names(rk)=m$Entrez
	rk = rk[!is.na(rk)]
    # rk = rk %>% abs
    cv = split(rk, names(rk)) %>% lengths %>% max
    cat(cv,'\n')
    rk = split(rk, names(rk)) %>% sapply(median)
	# res = fgsea(pathways = c2, stats = rk, minSize=10, maxSize=500)
	res = fgsea(pathways = c2l, stats = rk, minSize=10, maxSize=500, eps = 0)
	res=as.data.frame(res)
	list(nes=res$NES[match(names(c2l),res$pathway)], qv=res$padj[match(names(c2l),res$pathway)])
	
})
nem=do.call("cbind",lapply(resl,function(l) l$nes))
qm=do.call("cbind",lapply(resl,function(l) l$qv))
qm[is.na(qm)]=1
colnames(qm)=colnames(nem)= names(all.degl)
rownames(qm)=rownames(nem)= names(c2l)

write.csv(nem, file=paste0(output_dir2,'/GSEA_C2_NES.csv'))
write.csv(qm, file=paste0(output_dir2,'/GSEA_C2_padj.csv'))


# #---------------------------------------------------------------------------
# ######### 2. run (H)
# #---------------------------------------------------------------------------

hm = read.csv(paste0(mata_sDIR,'/DB/H_pathway_2026.1.Hs.csv'))
hml = split(hm$entrez_gene, hm$gs_name)


set.seed(1)
resl1=lapply(names(all.degl),function(mn){
	cat(mn,' - ')
	m = all.degl[[mn]]
    m = merge(m, ginfo1[,c('Entrez','Ensembl')])
	rk=m[,colnames(m) == 'stat'] #log2FC stat
	names(rk)=m$Entrez
	rk = rk[!is.na(rk)]
    # rk = rk %>% abs
    cv = split(rk, names(rk)) %>% lengths %>% max
    cat(cv,'\n')
    rk = split(rk, names(rk)) %>% sapply(median)
	# res = fgsea(pathways = c2, stats = rk, minSize=10, maxSize=500)
	res = fgsea(pathways = hml, stats = rk, minSize=10, maxSize=500, eps = 0)
	res=as.data.frame(res)
	list(nes=res$NES[match(names(hml),res$pathway)], qv=res$padj[match(names(hml),res$pathway)])
	
})
nem1=do.call("cbind",lapply(resl1,function(l) l$nes))
qm1=do.call("cbind",lapply(resl1,function(l) l$qv))
qm1[is.na(qm1)]=1
colnames(qm1)=colnames(nem1)= names(all.degl)
rownames(qm1)=rownames(nem1)= names(hml)

write.csv(nem1, file=paste0(output_dir2,'/GSEA_HM_NES.csv'))
write.csv(qm1, file=paste0(output_dir2,'/GSEA_HM_padj.csv'))


#---------------------------------------------------------------------------
######### 3. run (C2) --- save all
#---------------------------------------------------------------------------


c2 = read.csv(paste0(mata_sDIR,'/DB/C2_pathway_2026.1.Hs.csv'))
c2l = split(c2$entrez_gene, c2$gs_name)


set.seed(1)
resl=lapply(names(all.degl),function(mn){
	cat(mn,' - ')
	m = all.degl[[mn]]
    m = merge(m, ginfo1[,c('Entrez','Ensembl')])
	rk=m[,colnames(m) == 'stat'] #log2FC stat
	names(rk)=m$Entrez
	rk = rk[!is.na(rk)]
    # rk = rk %>% abs
    cv = split(rk, names(rk)) %>% lengths %>% max
    cat(cv,'\n')
    rk = split(rk, names(rk)) %>% sapply(median)
	# res = fgsea(pathways = c2, stats = rk, minSize=10, maxSize=500)
	res = fgsea(pathways = c2l, stats = rk, minSize=10, maxSize=500, eps = 0)
	res=as.data.frame(res)
})

resl.c2 = resl
names(resl.c2) = names(all.degl)
save(resl.c2, file=paste0(output_dir2,'/GSEA_C2_res.Rdata'))


#---------------------------------------------------------------------------
######### 3. run (H) --- save all
#---------------------------------------------------------------------------

hm = read.csv(paste0(mata_sDIR,'/DB/H_pathway_2026.1.Hs.csv'))
hml = split(hm$entrez_gene, hm$gs_name)


set.seed(1)
resl1=lapply(names(all.degl),function(mn){
	cat(mn,' - ')
	m = all.degl[[mn]]
    m = merge(m, ginfo1[,c('Entrez','Ensembl')])
	rk=m[,colnames(m) == 'stat'] #log2FC stat
	names(rk)=m$Entrez
	rk = rk[!is.na(rk)]
    # rk = rk %>% abs
    cv = split(rk, names(rk)) %>% lengths %>% max
    cat(cv,'\n')
    rk = split(rk, names(rk)) %>% sapply(median)
	# res = fgsea(pathways = c2, stats = rk, minSize=10, maxSize=500)
	res = fgsea(pathways = hml, stats = rk, minSize=10, maxSize=500, eps = 0)
	res=as.data.frame(res)
	
})

resl.hm = resl1
names(resl.hm) = names(all.degl)
save(resl.hm, file=paste0(output_dir2,'/GSEA_HM_res.Rdata'))

