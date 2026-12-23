library(tidyverse)
library(dplyr)
library(readxl)
library(pak)
library(DESeq2)


output_dir = './output_file'
input_dir = './input_file'
output_dir2 = './output_file_v2'


load(paste0(input_dir,'/gene_info.RData')) #ginfo1
ginfo2 = ginfo1[which(!is.na(ginfo1$Symbol)),]
Sel_ens <- ginfo2$Ensembl


# count/tpm data processing
metadata.list.final.all.use = read.csv(paste0(input_dir,'/metadata.list.final.all.use.csv'))
table(metadata.list.final.all.use$Use)
metadata.list.final.all.use = metadata.list.final.all.use[metadata.list.final.all.use$Use==1,]


#---------------------------------------------------------------------------
######### 1. [Collect1] TPM, count data load
#---------------------------------------------------------------------------
load(paste0(input_dir,'/GSE169571_processed.RData')) 
load(paste0(input_dir,'/gse.count.tpm.data.result.2.RData'))

gse.countdata.new.2 %>% sapply(function(xx) duplicated(colnames(xx)) %>% any)
gse.tpmdata.new.2 %>% sapply(function(xx) duplicated(colnames(xx)) %>% any)


gse.countdata = gse.countdata.new.2 %>% lapply(function(xx) xx[,!duplicated(colnames(xx))])
gse.tpmdata = gse.tpmdata.new.2%>% lapply(function(xx) xx[,!duplicated(colnames(xx))])


gsm2srr = unique(metadata.list.final.all.use[,c('SRR_id','GSM_id')])

metadata.list.delete = read.csv(paste0(input_dir, "/metadata.list.delete.1.csv"),row.names=1) 
metadata.list.delete$GSM_id = gsm2srr[match(metadata.list.delete$SRR_id, gsm2srr$SRR_id),'GSM_id']



######### 1.1 SRR ID --> GSM ID
#---- count
gse.countdata.filt = lapply(names(gse.countdata), function(ixix){
    mm = gse.countdata[[ixix]]
    mm = mm[,colnames(mm) %in% gsm2srr$SRR_id]
    ids = gsm2srr[match(colnames(mm), gsm2srr$SRR_id),'GSM_id']
    if(any(is.na(ids))) cat(ixix,'\n')
    colnames(mm) = ids
    return(mm)
})

names(gse.countdata.filt) = names(gse.countdata)

lapply(gse.countdata.filt, head)

#---- tpm
gse.tpmdata.filt = lapply(names(gse.tpmdata), function(ixix){
    mm = gse.tpmdata[[ixix]]
    mm = mm[,colnames(mm) %in% gsm2srr$SRR_id]
    ids = gsm2srr[match(colnames(mm), gsm2srr$SRR_id),'GSM_id']
    if(any(is.na(ids))) cat(ixix,'\n')
    colnames(mm) = ids
    return(mm)
})
names(gse.tpmdata.filt) = names(gse.tpmdata)



######### 1.2 replace with GSE169571 data
gse.countdata.filt$GSE169571_countdata <- GSE169571_mergeddata
gse.tpmdata.filt$GSE169571_tpmdata <- GSE169571_mergedtpm



######### 1.3 Not-used samples are filtered out
# metadata.list.delete
Countdata.collect1 = lapply(gse.countdata.filt, function(xx){
    xx[Sel_ens,!(colnames(xx) %in% metadata.list.delete$GSM_id)]
})

TPMdata.collect1 = lapply(gse.tpmdata.filt, function(xx){
    xx[Sel_ens,!(colnames(xx) %in% metadata.list.delete$GSM_id)]
})

gse.tpmdata.filt %>% sapply(nrow)
gse.countdata.filt %>% sapply(nrow)

Countdata.collect1 %>% sapply(nrow)
TPMdata.collect1 %>% sapply(nrow)


gse.tpmdata.filt %>% sapply(ncol) %>% sum
gse.countdata.filt %>% sapply(ncol) %>% sum

Countdata.collect1 %>% sapply(ncol) %>% sum
TPMdata.collect1 %>% sapply(ncol) %>% sum

nrow(metadata.list.delete) #8


save(TPMdata.collect1, file=paste0(output_dir2,'/TPMdata_collect1.RData'))
save(Countdata.collect1, file=paste0(output_dir2,'/Countdata_collect1.RData'))


#---------------------------------------------------------------------------
######### 2. [Collect1] Load GSM sample data and run differential expression analysis
#---------------------------------------------------------------------------                                          

mv = metadata.list.final.all.use 
colnames(mv)[20] = 'MA_ID'


######### 2.1 Set the model and control group IDs
gse.id = mv %>% pull(GSE_id) %>% unique

uni.meta = unique(mv[,c('GSE_id','GSM_id','Use','treatment')])  %>% filter(Use == 1)
model.meta = subset(mv,Use==1 & treatment==1)[,c('GSE_id','GSM_id','MA_ID')] %>% unique
model.meta$group = model.meta$MA_ID
ctrl.meta = subset(mv,Use==1 & treatment==0)[,c('GSE_id','GSM_id','MA_ID')] %>% unique

ctrl.metal = split(ctrl.meta, ctrl.meta$GSE_id)
ctrl.fix0 = lapply(ctrl.metal, function(imm){
    cat(imm[1,1])
	if(!any(duplicated(imm[,2]))){
        cat(': Type A\n')
		imm1 = imm;
		imm1$group = letters[as.numeric(factor(imm1$MA_ID))]
		return(imm1)
	} else if((any(duplicated(imm[,2]))) & (length(unique(imm$MA_ID))>1)){
        cat(': Type B\n')
		imm_grouped = imm %>%
			group_by(GSM_id) %>%
			summarise(pattern = paste(sort(MA_ID), collapse = "|")) %>%
			mutate(group = factor(pattern) %>% as.numeric() %>% letters[.])
		imm_grouped = imm_grouped[,c(1,3)] %>% as.data.frame
		imm1 = merge(imm, imm_grouped, all.x=T)
		return(imm1)
	} else {
        cat(': ???\n')
		return(NULL)
	}
}) %>% bind_rows %>% as.data.frame


dup.val = split(mv$MA_ID, mv$GSM_id) %>% sapply(unique) %>% lengths
subset(mv, GSM_id %in% names(dup.val[dup.val>1]))$GSE_id %>% unique 

ctrl.fix.unique = unique(ctrl.fix0[,c('GSE_id','GSM_id','group')])
ctrl.fix.unique$MA_ID = NA
setdiff(ctrl.fix.unique$GSM_id, ctrl.meta$GSM_id)



######### 2.2 Combine model and control metadata, exclude unused samples, and run differential expression analysis
meta.fix = rbind(model.meta, ctrl.fix.unique)
rownames(meta.fix) = meta.fix$GSM_id

meta.fix =subset(meta.fix, !GSM_id %in% metadata.list.delete$GSM_id)

# GSE213148 --> control duplicated
subset(meta.fix, GSE_id=='GSE213148')
subset(mv, GSE_id=='GSE213148' & treatment==0)[,c('GSM_id','MA_ID')]



# DEG analysis by the MA id                                                
gse.countdata.deg.res = lapply(gse.id, function(x) {
    cat(x,'\n')

    dfn = paste0(x,'_countdata')
    ctdf = Countdata.collect1[[dfn]]
    ctdf = ctdf[which(rownames(ctdf) %in% Sel_ens), ]
    ctdf = ctdf[!rowSums(ctdf) == 0,]
    ctdf %>% colnames

    # metadf$NewName
    metadf.sub = subset(meta.fix, GSE_id==x)
    ctrl.sub = merge(metadf.sub[which(is.na(metadf.sub$MA_ID)),c('GSE_id','GSM_id','group')],ctrl.meta)
    model.sub = metadf.sub[which(!is.na(metadf.sub$MA_ID)),]
    metadf.sub$group = as.factor(metadf.sub$group)

    if(!setequal(metadf.sub$GSM_id, colnames(ctdf))) stop(paste0('HEY - ',x,'\n'))
    dds <- DESeqDataSetFromMatrix(countData = round(ctdf[,metadf.sub$GSM_id]), 
                    colData = metadf.sub, 
                    design = ~ group)
    
    dds <- DESeq(dds)

    res.gse = lapply(unique(model.sub$MA_ID), function(maids){
        cat(maids,'\n')
        use.ctrl.group = subset(ctrl.sub, MA_ID==maids )$group %>% unique
        if(length(use.ctrl.group) >1 ) stop('Assgined group error')
        res <- results(dds, contrast=c('group',maids,use.ctrl.group))
        res$Symbol = ginfo2[match(rownames(res), ginfo2$Ensembl),'Symbol']
        res$MA_ID = maids
        return(res)
    }) %>% 'names<-'(unique(model.sub$MA_ID))

    return(res.gse)
       
}) %>% 'names<-'(paste0(gse.id, '_DEGs_res'))

deg.res.collect1 <- unlist(gse.countdata.deg.res, recursive = FALSE)

lapply(deg.res.collect1, head)
save(deg.res.collect1, file = paste0(output_dir2, '/DEG_results_Collect1.RData'))




