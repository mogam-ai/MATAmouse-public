######################################################
##------------ merging processed data 
######################################################
library(dplyr)
library(stringr)


DIRPATH = './rawdata_RNA'
setwd(DIRPATH)


metadata.list.final.all.use = read.csv(paste0(DIRPATH, "/metadata.list.final.all.use.csv"))   
gse.id = metadata.list.final.all.use$GSE_id %>% unique
 

# srr.id.re.na - SRR_id list for the samples with re-processed data by QC results
srr.id.re.na = c("SRR10233393", "SRR10991593", "SRR10991597", "SRR12562135", "SRR12562158", "SRR12562159", 
"SRR12884484", "SRR12884487", "SRR1804990",  "SRR22273934","SRR22273939", "SRR22273940", "SRR22273941", "SRR6328663","SRR12562164")


gse.countdata.new.2 = lapply(gse.id, function(x) {
    gse.df = metadata.list.final.all.use %>% filter(GSE_id == x)
    srr.id = gse.df$SRR_id
    path.all=c()
    for (i in srr.id) {
        if(i %in% srr.id.re.na) { 
            path = paste0('output_RNA_result/',x,'/Aligned/RSEM/', i, '.genes.results')
            path.all = c(path.all, path)
        } else {
            path = paste0('output_RNA/',x,'/Aligned/RSEM/', i, '.genes.results')
            path.all = c(path.all, path)  
        }
    }    
    files = lapply(path.all, read.delim)
    countdata<- do.call(cbind, lapply(files, function(x) {as.data.frame(x)[,c('expected_count')]}))
    rownames(countdata) <- as.data.frame(files[1])[,'gene_id']
    colnames(countdata) <- gse.df$SRR_id
    return(countdata)
}) %>%'names<-'(paste0(gse.id, '_countdata'))


gse.tpmdata.new.2 = lapply(gse.id, function(x) {
    gse.df = metadata.list.final.all.use %>% filter(GSE_id == x)
    srr.id = gse.df$SRR_id
    path.all=c()
    for (i in srr.id) {
        if(i %in% srr.id.re.na) { 
            path = paste0('output_RNA_result/',x,'/Aligned/RSEM/', i, '.genes.results')
            path.all = c(path.all, path)
        } else {
            path = paste0('output_RNA/',x,'/Aligned/RSEM/', i, '.genes.results')
            path.all = c(path.all, path)  
        }
    }    
    files = lapply(path.all, read.delim)
    countdata<- do.call(cbind, lapply(files, function(x) {as.data.frame(x)[,c('TPM')]}))
    rownames(countdata) <- as.data.frame(files[1])[,'gene_id']
    colnames(countdata) <- gse.df$SRR_id
    return(countdata)
}) %>% 'names<-'(paste0(gse.id, '_tpmdata'))

save(gse.countdata.new.2, gse.tpmdata.new.2, file = paste0(DIRPATH, '/gse.count.tpm.data.result.2.RData')) # GSE169571 data 변경된 data


# GSE169571 data - gsm data processing
temp <- list.files(
  path   = file.path(DIRPATH, "output_RNA/GSE169571/Aligned/RSEM"),
  pattern = "^GSM.*\\.genes\\.results$",
  full.names = TRUE  
)
myfiles = lapply(temp, read.delim)
GSE169571_mergeddata<- do.call(cbind, lapply(myfiles, function(x) {as.data.frame(x)[,c('expected_count')]}))
rownames(GSE169571_mergeddata) <- as.data.frame(myfiles[1])[,'gene_id']
colnames(GSE169571_mergeddata) <- c(unlist(lapply(str_split(temp, '.genes'), function(x) x[1])))

GSE169571_mergedtpm <- do.call(cbind, lapply(myfiles, function(x) {as.data.frame(x)[,c('TPM')]}))
rownames(GSE169571_mergedtpm) <- as.data.frame(myfiles[1])[,'gene_id']
colnames(GSE169571_mergedtpm) <- c(unlist(lapply(str_split(temp, '.genes'), function(x) x[1])))

save(GSE169571_mergeddata, GSE169571_mergedtpm, file= paste0(DIRPATH, '/GSE169571_processed.RData'))

