
library(dplyr)
library(stringr)
library(DESeq2)
library(readxl)
library(tibble)

output_dir = './output_file'
input_dir = './input_file'
output_dir2 = './output_file_v2'

# public gse data processing - tpmdata, countdata
load(paste0(input_dir, '/public.gse.countdata.gsm.2.RData')) 
load(paste0(input_dir, '/public.gse.tpmdata.gsm.2.RData'))

load(paste0(input_dir, '/public.gse.tpmdata.new.4.RData')) 
load(paste0(input_dir, '/public.gse.countdata.new.4.RData')) 

load(paste0(input_dir,'/gene_info.RData')) 
ginfo2 = ginfo1[which(!is.na(ginfo1$Symbol)),]
Sel_ens <- ginfo2$Ensembl


gsm.countdata.new %>% sapply(function(xx) duplicated(colnames(xx)) %>% any)
gsm.tpmdata.new %>% sapply(function(xx) duplicated(colnames(xx)) %>% any)

public.gse.tpmdata.new.4 %>% sapply(function(xx) duplicated(colnames(xx)) %>% any)
public.gse.countdata.new.4 %>% sapply(function(xx) duplicated(colnames(xx)) %>% any)


#---------------------------------------------------------------------------
######### 1. [Collect2] Load GSM sample data and combine multiple SRR runs per GSM ID
# Keep samples with Use == 1 and save their TPM data
#---------------------------------------------------------------------------
load(paste0(output_dir, '/gse.df.gsm.final.RData')) #metatable
gse.id = subset(gse.df.gsm,Use==1) %>% pull(GSE_id) %>% unique

######### 1.1 model, TPM matrix
public.gse.tpmdata.GSMfinal.2 <- lapply(gse.id, function(x) {
	cat(x,'\n')
	xm= paste0(x,'_tpmdata')
	# 1) SRR (unique) matrix
	srr_mat <- public.gse.tpmdata.new.4[[xm]]
	srr_mat <- as.matrix(srr_mat)
	srr_mat %>% head
	
	srr <- colnames(srr_mat)
	gsm <- gse.df.gsm$GSM_id[match(srr, gse.df.gsm$SRR_id)]
	colnames(srr_mat) = gsm

	if (xm %in% names(gsm.tpmdata.new)) {
		gsm_mat <- as.matrix(gsm.tpmdata.new[[xm]])

		common_genes <- intersect(rownames(srr_mat), rownames(gsm_mat))
		srr_mat <- srr_mat[common_genes, , drop = FALSE]
		gsm_mat <- gsm_mat[common_genes, , drop = FALSE]

		gsm.its = intersect(colnames(gsm_mat), colnames(srr_mat))
		gsm.srr = setdiff(colnames(srr_mat), gsm.its) #SRR MATRIX에만 있는 경우
		
		tabv = colnames(srr_mat) %>% table
		dup.gsm = names(tabv[tabv==1])
		if(!setequal(gsm.srr, dup.gsm)) stop("srr_mat에만 존재하는 SRR_id 에러")
		if(!setequal(gsm.its, colnames(gsm_mat))) stop("gsm_mat에만 존재하는 GSM 존재")

		srr_mat_new = srr_mat[,gsm.srr]
		final <- cbind(gsm_mat, srr_mat_new)
		if(any(duplicated(colnames(final)))) stop('ERROR!! - duplicated column names')

		map1 <- gse.df.gsm %>%
			filter(GSE_id == x, Use == 1) %>%
			select(GSM_id) %>% unique

		final <- final[, map1$GSM_id]

	} else {
		map1 <- gse.df.gsm %>%
			filter(GSE_id == x, Use == 1) %>%
			select(SRR_id, GSM_id)
		srr_mat <- srr_mat[, map1$GSM_id]
		# colnames(srr_mat) <- gsm[keep]   
		final <- srr_mat
	}
	if(any(duplicated(colnames(final)))) cat("???") 

	final = final[Sel_ens,]
	# # 6) 정렬
	final <- final[, sort(colnames(final)), drop = FALSE]

	final
})

##
names(public.gse.tpmdata.GSMfinal.2) <- gse.id
lapply(public.gse.tpmdata.GSMfinal.2, head)

# save(public.gse.tpmdata.GSMfinal.2, file = paste0(output_dir, '/public.gse.tpmdata.GSMfinal.2.RData'))

									  
######### 1.2 GSE id cheking
kk = read_xlsx('./Data_list/2026.2.25_muscle_atrophy_publicdata_list_all.xlsx')
vals = subset(kk, Use==1 & Stage>1)[,2] %>% unlist %>% unique

setdiff(vals, names(public.gse.tpmdata.GSMfinal.2)) 

######### 1.3 GSM id cheking
map1 <- gse.df.gsm %>% filter(Use == 1)
use.gsmv = lapply(public.gse.tpmdata.GSMfinal.2, colnames) %>% unlist
setdiff(use.gsmv, map1$GSM_id) 
setdiff(map1$GSM_id, use.gsmv) 

#--- save
TPMdata.collect2 <-public.gse.tpmdata.GSMfinal.2
save(TPMdata.collect2, file = paste0(output_dir2, '/TPMdata_collect2.RData'))

									  
#---------------------------------------------------------------------------
######### 2. [Collect2] Load GSM sample data and combine multiple SRR runs per GSM ID
# Keep samples with Use == 1 and save their count data
#---------------------------------------------------------------------------

######### 2.1 model, TPM matrix
public.gse.countdata.GSMfinal.2 <- lapply(gse.id, function(x) {
	cat(x,'\n')
	xm= paste0(x,'_countdata')
	# 1) SRR (unique) matrix
	srr_mat <- public.gse.countdata.new.4[[xm]]
	srr_mat <- as.matrix(srr_mat)
	srr_mat %>% head
	
	srr <- colnames(srr_mat)
	gsm <- gse.df.gsm$GSM_id[match(srr, gse.df.gsm$SRR_id)]
	colnames(srr_mat) = gsm

	if (xm %in% names(gsm.countdata.new)) {
        cat(xm,'\n')
		gsm_mat <- as.matrix(gsm.countdata.new[[xm]])

		common_genes <- intersect(rownames(srr_mat), rownames(gsm_mat))
		srr_mat <- srr_mat[common_genes, , drop = FALSE]
		gsm_mat <- gsm_mat[common_genes, , drop = FALSE]

		gsm.its = intersect(colnames(gsm_mat), colnames(srr_mat))
		gsm.srr = setdiff(colnames(srr_mat), gsm.its)
		
		tabv = colnames(srr_mat) %>% table
		dup.gsm = names(tabv[tabv==1])
		equlav = length(intersect(gsm.srr, dup.gsm)) == length(dup.gsm)
		if(!setequal(gsm.srr, dup.gsm)) stop("srr_mat에만 존재하는 SRR_id 에러")
		if(!setequal(gsm.its, colnames(gsm_mat))) stop("gsm_mat에만 존재하는 GSM 존재")

		srr_mat_new = srr_mat[,gsm.srr]
		final <- cbind(gsm_mat, srr_mat_new)
		map1 <- gse.df.gsm %>%
			filter(GSE_id == x, Use == 1) %>%
			select(GSM_id) %>% unique
		final <- final[, map1$GSM_id]
		if(any(duplicated(colnames(final)))) stop('ERROR!! - duplicated column names')

		setdiff(map1$GSM_id, colnames(final))

	} else {
		map1 <- gse.df.gsm %>%
			filter(GSE_id == x, Use == 1) %>%
			select(GSM_id) %>% unique
		srr_mat <- srr_mat[, map1$GSM_id]
		final <- srr_mat
	}
	if(any(duplicated(colnames(final)))) cat("???") #---> 없음
	final = final[Sel_ens,]
	final <- final[, sort(colnames(final)), drop = FALSE]

	final
})

# names(public.gse.countdata.GSMfinal.2) <- gse.id
# save(public.gse.countdata.GSMfinal.2, file = paste0(output_dir, '/public.gse.countdata.GSMfinal.2.RData'))


names(public.gse.countdata.GSMfinal.2) <- gse.id
lapply(public.gse.countdata.GSMfinal.2, head)

									  
######### 2.2 GSE id cheking

kk = read_xlsx('./Data_list/2026.2.25_muscle_atrophy_publicdata_list_all.xlsx')
vals = subset(kk, Use==1 & Stage>1)[,2] %>% unlist %>% unique

setdiff(vals, names(public.gse.countdata.GSMfinal.2)) # "GLDS_99"  "GLDS_103" "GLDS_105"

######### 2.3 GSM id cheking
map1 <- gse.df.gsm %>% filter(Use == 1)
use.gsmv = lapply(public.gse.countdata.GSMfinal.2, colnames) %>% unlist
setdiff(use.gsmv, map1$GSM_id) 
setdiff(map1$GSM_id, use.gsmv) 


#--- save
Countdata.collect2 <-public.gse.countdata.GSMfinal.2
save(Countdata.collect2, file = paste0(output_dir2, '/Countdata_collect2.RData'))




#---------------------------------------------------------------------------
######### 3. [Collect2] summary
#---------------------------------------------------------------------------

summary(TPMdata.collect2[[1]][,1:4])
summary(Countdata.collect2[[1]][,1:4])

TPMdata.collect2 %>% sapply(nrow)
Countdata.collect2 %>% sapply(nrow)

#---------------------------------------------------------------------------
######### 4. [NASA] load files (filtering sample marked as Use==1) 
#---------------------------------------------------------------------------
load(paste0(output_dir, '/df.nasa.final.RData')) #df.nasa

load(paste0(input_dir, '/nasa.countdata.new.2.RData'))
load(paste0(input_dir, '/nasa.tpmdata.new.2.RData'))

nasa.id = nasa.countdata.new.2 %>% names

# nasa.countdata.new.3 = lapply(nasa.id, function(x) {
#     meta.nasa = df.nasa %>% filter(ID == x & Use == 1)
#     res = nasa.countdata.new.2[[x]][Sel_ens,meta.nasa$sample_id]
# }) %>% 'names<-'(nasa.id)

# save(nasa.countdata.new.3, file = paste0(output_dir, '/nasa.countdata.new.3.RData'))

# nasa.tpmdata.new.3 = lapply(nasa.id, function(x) {
#     meta.nasa = df.nasa %>% filter(ID == x & Use == 1)
#     res = nasa.tpmdata.new.2[[x]][Sel_ens,meta.nasa$sample_id]
# }) %>% 'names<-'(nasa.id)

# save(nasa.tpmdata.new.3, file = paste0(output_dir, '/nasa.tpmdata.new.3.RData'))

Countdata.collect.NASA = lapply(nasa.id, function(x) {
    meta.nasa = df.nasa %>% filter(ID == x & Use == 1)
    res = nasa.countdata.new.2[[x]][Sel_ens,meta.nasa$sample_id]
}) %>% 'names<-'(nasa.id)

save(Countdata.collect.NASA, file = paste0(output_dir2, '/Countdata_collect_NASA.Rdata'))

TPMdata.collect.NASA = lapply(nasa.id, function(x) {
    meta.nasa = df.nasa %>% filter(ID == x & Use == 1)
    res = nasa.tpmdata.new.2[[x]][Sel_ens,meta.nasa$sample_id]
}) %>% 'names<-'(nasa.id)

save(TPMdata.collect.NASA, file = paste0(output_dir2, '/TPMdata_collect_NASA.RData'))


#---------------------------------------------------------------------------
######### 4. [NASA] DEG analysis
#---------------------------------------------------------------------------

load(paste0(output_dir, '/df.nasa.final.RData')) #df.nasa
load(paste0(output_dir, '/nasa.countdata.new.3.RData')) # nasa.countdata.new.3
load(paste0(output_dir, '/nasa.tpmdata.new.3.RData')) #nasa.tpmdata.new.3 


subset(df.nasa, Use==0) %>% as.data.frame
nasa.tpmdata.new.3[['GLDS_99']] %>% colnames %>% intersect(subset(df.nasa, Use==0)$sample_id)


nasa.id = nasa.countdata.new.3 %>% names

nasa.deg.res.new.2 = lapply(nasa.id, function(x) {
        # x = 'GLDS_99'
        dfn = paste0(x)
        ctdf = nasa.countdata.new.3[[dfn]]
        ctdf = ctdf[which(rownames(ctdf) %in% Sel_ens), ]
        
		ctdf = ctdf[rowSums(ctdf) > 0,]
        # ctdf <- ctdf[apply(ctdf, 1, function(xm) var(xm) > 0.01),] 
        ctdf %>% dim

        # ctdf %>% colnames
        # metadf = df.nasa[df.nasa$ID == gsub('-', '_', x), c('sample_id', 'treatment', 'Sample.Name','Use', 'NewName', 'MA_ID')] %>% filter(Use ==1) %>% as.data.frame
        metadf = df.nasa[which(df.nasa$ID == x), c('sample_id', 'treatment', 'Sample.Name','Use', 'NewName', 'MA_ID')] %>% filter(Use ==1) %>% as.data.frame
        
		metadf$state = ifelse(metadf$treatment == 0 , 'control', 'treatment')
        # metadf = metadf %>% mutate(type = paste0(MA_ID, '_', state))
        metadf = metadf %>% 'rownames<-'(metadf$sample_id)
        # metadf$MA_ID <- as.factor(metadf$MA_ID)
        metadf$state <- as.factor(metadf$state)
        metadf$type <- sub("_\\d+$", "", metadf$NewName) %>% as.factor #as.factor(metadf$type)

        # metadf = metadf[colnames(ctdf),]
        dds <- DESeqDataSetFromMatrix(countData = round(ctdf[,metadf$sample_id]), 
                        colData = metadf, 
                        design = ~ type)

        dds <- DESeq(dds)
        conv = 'ctrl' #paste0(ix1,'_Control')
        dexv = 'treat' #paste0(ix1,'_Treatment')
        
        res <- results(dds, contrast=c('type',dexv,conv))
        # res = res  %>% as.data.frame
        res$Symbol = ginfo2[match(rownames(res), ginfo2$Ensembl),'Symbol']
        res$MA_ID = metadf$MA_ID %>% unique
        # res$celltype = 'Bulk'
        return(res)
}) %>% 'names<-'(nasa.id)   
     
# save(nasa.deg.res.new.2, file= paste0(output_dir, '/nasa.deg.res.new.2.RData'))

deg.res.nasa = nasa.deg.res.new.2
save(deg.res.nasa, file= paste0(output_dir2, '/DEG_results_NASA.RData'))


#---------------------------------------------------------------------------
######### 5. [Collection 2] load files (filtering sample marked as Use==1) & DEG analysis
#---------------------------------------------------------------------------

# DEG analysis - gse data - 기존 input : public.gse.countdata.GSMfinal, 수정되어야할 input : public.gse.countdata.GSMfinal.2
# load(paste0(input_dir, '/public.gse.countdata.GSMfinal.2.RData'))
# load(paste0(input_dir, '/public.gse.countdata.GSMfinal.RData'))

load(paste0(output_dir2, '/Countdata_collect2.RData')) # Countdata.collect2
# load(paste0(input_dir, '/gse.df.gsm.final.RData')) #gse.df.gsm
gse.df.gsm=read.csv(paste0(output_dir, '/metadata.list.final.all.use.gse.2.csv'))

gse.id.deg = gse.df.gsm[gse.df.gsm$Use == 1,'GSE_id'] %>% unique


uni.meta = unique(gse.df.gsm[,c('GSE_id','GSM_id','Use','treatment')])  %>% filter(Use == 1)
model.meta = subset(gse.df.gsm,Use==1 & treatment==1)[,c('GSE_id','GSM_id','MA_ID')] %>% unique
model.meta$group = model.meta$MA_ID
ctrl.meta = subset(gse.df.gsm,Use==1 & treatment==0)[,c('GSE_id','GSM_id','MA_ID')] %>% unique
ctrl.metal = split(ctrl.meta, ctrl.meta$GSE_id)
meta.fix0 = lapply(ctrl.metal, function(imm){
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
		return(NULL)
	}
}) %>% bind_rows %>% as.data.frame

meta.fix.unique = unique(meta.fix0[,c('GSE_id','GSM_id','group')])
meta.fix.unique$MA_ID = NA
setdiff(meta.fix.unique$GSM_id, ctrl.meta$GSM_id)

# checking
ctrl.checking = merge(meta.fix.unique[which(is.na(meta.fix.unique$MA_ID)),c('GSE_id','GSM_id','group')],ctrl.meta)
checking_value = split(ctrl.checking$group, ctrl.checking$MA_ID) %>% sapply(function(xx) lengths(unique(xx))>1) %>% sum
if(checking_value > 0 ) cat('group setting - error')


meta.fix = rbind(model.meta, meta.fix.unique)
rownames(meta.fix) = meta.fix$GSM_id


gse.deg.res.new.maid.2 = lapply(gse.id.deg, function(x) {
		cat(x,'\n')
        dfn = paste0(x)
        ctdf = Countdata.collect2[[dfn]]
        ctdf = ctdf[which(rownames(ctdf) %in% Sel_ens), ]
        ctdf = ctdf[!rowSums(ctdf) == 0,]
        # ctdf <- ctdf[apply(ctdf, 1, function(xm) var(xm) > 0.01),] 
        ctdf %>% dim
        # ctdf %>% colnames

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

	})


# gse.deg.res.new.maid.2 = gse.deg.res.new.maid.2 %>% 'names<-'(paste0(gse.id.deg, '_DEGs_res'))
deg.res.collect2 <- unlist(gse.deg.res.new.maid.2, recursive = FALSE)

lapply(deg.res.collect2, head)
save(deg.res.collect2, file = paste0(output_dir2, '/DEG_results_Collect2.RData'))



