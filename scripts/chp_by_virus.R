library(Seurat)
library(RColorBrewer)
library(ggplot2)
library(dplyr)
library(tibble)
library(msigdbr)
library(DESeq2)

source('~/Documents/ÖverbyLab//scripts/langatFunctions.R')

#Load data
ParseSeuratObj_int <- LoadSeuratRds("~/Documents/ÖverbyLab/data/FilteredRpcaIntegratedDatNoDoublets.rds") 

#Check data
newCols <-  c(brewer.pal(12, 'Paired'), '#99FFE6', '#CE99FF', '#18662E','#737272',  '#FF8AEF')
newCols[11] =  '#FF8AEF'
DimPlot(ParseSeuratObj_int, label = FALSE, group.by = 'manualAnnotation', reduction = 'umap.integrated',
        cols = newCols)

#Subset to only ChP cells
chp <- subset(ParseSeuratObj_int, manualAnnotation == 'Choroid Plexus')

chp <- prepSeuratObj(chp)
ElbowPlot(chp, ndims = 40)
chp <- prepUmapSeuratObj(chp, nDims = 15, reductionName = 'chp.umap', resolution_value = 0.5)

DimPlot(chp, label = FALSE, reduction = 'chp.umap',
        cols = newCols)

#Add column for future plotting
chp$time_treatment <- ifelse(chp$Treatment == 'PBS', yes = 'PBS', no = chp$Timepoint)
chp$time_treatment <- factor(chp$time_treatment, levels = c('PBS', 'Day 3', 'Day 4', 'Day 5'))

# - - - - - - - - - - 
#### LGTV Analysis ####
# - - - - - - - - - - 

chp_lgtv <- subset(chp, Treatment %in% c('rLGTV', 'PBS'))
pseudo_chp_lgtv <- AggregateExpression(chp_lgtv, assays = "RNA", return.seurat = T, 
                                   group.by = c("Well", "Genotype", "Treatment", 'Timepoint',
                                                'Organ'))

#We want to compare different timepoints within genotypes, so making one
#variable with all that info
pseudo_chp_lgtv$treatment_time <- ifelse(pseudo_chp_lgtv$Treatment == 'PBS',
                                         yes = 'PBS',
                                         no = pseudo_chp_lgtv$Timepoint)

pseudo_chp_lgtv$treatment_time_geno <- paste(pseudo_chp_lgtv$treatment_time, 
                                             pseudo_chp_lgtv$Genotype,
                                             sep = '_')

#Combine PBS cells
pseudo_chp_lgtv$treatment_time_geno <- ifelse(pseudo_chp_lgtv$Treatment == 'PBS',
                                              yes = 'PBS',
                                              no = pseudo_chp_lgtv$treatment_time_geno)


chp_lgtv_dds <- DESeqDataSetFromMatrix(countData = pseudo_chp_lgtv[['RNA']]$counts, 
                       colData = pseudo_chp_lgtv[[]], design = ~treatment_time_geno)
chp_lgtv_dds$treatment_time_geno <- factor(chp_lgtv_dds$treatment_time_geno)

chp_lgtv_dds$treatment_time_geno <- relevel((chp_lgtv_dds$treatment_time_geno), ref = 'PBS')

chp_lgtv_dds <- DESeq(chp_lgtv_dds)
resultsNames(chp_lgtv_dds)

# - - - - - - - - -
##### LGTV WT #####
# - - - - - - - - -

wt_days <- c('Day.3_WT', 'Day.4_WT', 'Day.5_WT')
wt_degs <- lapply(wt_days, FUN = function(x){
  day_wt_degs <- results(chp_lgtv_dds, contrast = c('treatment_time_geno', x, 'PBS'))
})

wt_degs_up_sig <- lapply(wt_degs, FUN = function(x){
  x <- x %>% as.data.frame() %>% 
    dplyr::filter(padj < 0.05 & log2FoldChange > 1) %>% 
    dplyr::arrange(padj)
})

lapply(wt_degs_up_sig, nrow) %>% unlist() %>% 
  as.data.frame() %>% 
  dplyr::rename('count' = '.') %>% 
  dplyr::mutate(day = as.character(3:5)) %>% 
  ggplot(aes(x = day, y = count))+
  geom_col()+
  theme_classic()+
  ggtitle('WT LGTV Upregulated DEG count')
  

#Tight junction proteins
lapply(wt_degs, FUN = function(x){
  x[c('Tjp1', 'Ocln', paste0('Cldn', 1:3), 'Cldn5'),] %>% 
    as.data.frame() %>% 
    dplyr::mutate(sig = ifelse(padj < 0.05, yes = '*', no = ''))
})

#Visualization
chp_lgtv_wt <- subset(chp_lgtv, Genotype == 'WT')
DotPlot(chp_lgtv_wt, features = c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn5', 'Ocln', 'Tjp1'),
        group.by = 'time_treatment', scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21) +
  scale_fill_gradientn(colours = c("#F03C0C","#F57456","#FFB975","white"), 
                       values = c(1.0,0.7,0.4,0)) +
  theme_classic() +
  ggtitle('WT LGTV')

#Adherens junction proteins
lapply(wt_degs, FUN = function(x){
  x[c('Chd1', 'Cdh2', 'Cdh3'),] %>% 
    as.data.frame() %>% 
    dplyr::mutate(sig = ifelse(padj < 0.05, yes = '*', no = ''))
})

DotPlot(chp_lgtv_wt, features = c('Chd1', 'Cdh2', 'Cdh3'),
        group.by = 'time_treatment', scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21) +
  scale_fill_gradientn(colours = c("#F03C0C","#F57456","#FFB975","white"), 
                       values = c(1.0,0.7,0.4,0)) +
  theme_classic() +
  ggtitle('WT LGTV') +
  scale_size(range = c(3, 6), breaks = c(10, 20, 30, 40), limits = c(10, 40))


# - - - - - - - - - -
##### LGTV MAVS #####
# - - - - - - - - - -

mavs_days <- c('Day.3_IPS1', 'Day.4_IPS1')
mavs_degs <- lapply(mavs_days, FUN = function(x){
  day_wt_degs <- results(chp_lgtv_dds, contrast = c('treatment_time_geno', x, 'PBS'))
})

mavs_degs_up_sig <- lapply(mavs_degs, FUN = function(x){
  x <- x %>% as.data.frame() %>% 
    dplyr::filter(padj < 0.05 & log2FoldChange > 1) %>% 
    dplyr::arrange(padj)
})

lapply(mavs_degs_up_sig, nrow) %>% unlist() %>% 
  as.data.frame() %>% 
  dplyr::rename('count' = '.') %>% 
  dplyr::mutate(day = as.character(3:4)) %>% 
  ggplot(aes(x = day, y = count))+
  geom_col()+
  theme_classic()+
  ggtitle('MAVS LGTV Upregulated DEG count')


#Tight junction proteins
lapply(mavs_degs, FUN = function(x){
  x[c('Tjp1', 'Ocln', paste0('Cldn', 1:3), 'Cldn5'),] %>% 
    as.data.frame() %>% 
    dplyr::mutate(sig = ifelse(padj < 0.05, yes = '*', no = ''))
})

#Visualization
chp_lgtv_mavs <- subset(chp_lgtv, Genotype == 'IPS1')
DotPlot(chp_lgtv_mavs, features = c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn5', 'Ocln', 'Tjp1'),
        group.by = 'time_treatment', scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21) +
  scale_fill_gradientn(colours = c("#F03C0C","#F57456","#FFB975","white"), 
                       values = c(1.0,0.7,0.4,0)) +
  theme_classic() +
  ggtitle('Mavs LGTV')

#Adherens junction proteins
lapply(mavs_degs, FUN = function(x){
  x[c('Chd1', 'Cdh2', 'Cdh3'),] %>% 
    as.data.frame() %>% 
    dplyr::mutate(sig = ifelse(padj < 0.05, yes = '*', no = ''))
})

# - - - - - - - - - - - -
#### ChLGTV Analysis ####
# - - - - - - - - - - - -

chp_chlgtv <- subset(chp, Treatment %in% c('rChLGTV', 'PBS'))
pseudo_chp_chlgtv <- AggregateExpression(chp_chlgtv, assays = "RNA", return.seurat = T, 
                                       group.by = c("Well", "Genotype", "Treatment", 'Timepoint',
                                                    'Organ'))

#We want to compare different timepoints within genotypes, so making one
#variable with all that info
pseudo_chp_chlgtv$treatment_time <- ifelse(pseudo_chp_chlgtv$Treatment == 'PBS',
                                         yes = 'PBS',
                                         no = pseudo_chp_chlgtv$Timepoint)

pseudo_chp_chlgtv$treatment_time_geno <- paste(pseudo_chp_chlgtv$treatment_time, 
                                               pseudo_chp_chlgtv$Genotype,
                                             sep = '_')

#Combine PBS cells
pseudo_chp_chlgtv$treatment_time_geno <- ifelse(pseudo_chp_chlgtv$Treatment == 'PBS',
                                              yes = 'PBS',
                                              no = pseudo_chp_chlgtv$treatment_time_geno)


chp_chlgtv_dds <- DESeqDataSetFromMatrix(countData = pseudo_chp_chlgtv[['RNA']]$counts, 
                                       colData = pseudo_chp_chlgtv[[]], design = ~treatment_time_geno)
chp_chlgtv_dds$treatment_time_geno <- factor(chp_chlgtv_dds$treatment_time_geno)

chp_chlgtv_dds$treatment_time_geno <- relevel((chp_chlgtv_dds$treatment_time_geno), ref = 'PBS')

chp_chlgtv_dds <- DESeq(chp_chlgtv_dds)
resultsNames(chp_chlgtv_dds)

# - - - - - - - - -
##### ChLGTV WT #####
# - - - - - - - - -

wt_days <- c('Day.3_WT', 'Day.4_WT', 'Day.5_WT')
wt_degs_chlgtv <- lapply(wt_days, FUN = function(x){
  day_wt_degs <- results(chp_chlgtv_dds, contrast = c('treatment_time_geno', x, 'PBS'))
})

wt_degs_chlgtv_up_sig <- lapply(wt_degs_chlgtv, FUN = function(x){
  x <- x %>% as.data.frame() %>% 
    dplyr::filter(padj < 0.05 & log2FoldChange > 1) %>% 
    dplyr::arrange(padj)
})

lapply(wt_degs_chlgtv_up_sig, nrow) %>% unlist() %>% 
  as.data.frame() %>% 
  dplyr::rename('count' = '.') %>% 
  dplyr::mutate(day = as.character(3:5)) %>% 
  ggplot(aes(x = day, y = count))+
  geom_col()+
  theme_classic()+
  ggtitle('WT ChLGTV Upregulated DEG count')

#Tight junction proteins
lapply(wt_degs_chlgtv, FUN = function(x){
  x[c('Tjp1', 'Ocln', paste0('Cldn', 1:3), 'Cldn5'),] %>% 
    as.data.frame() %>% 
    dplyr::mutate(sig = ifelse(padj < 0.05, yes = '*', no = ''))
})

#Visualization
chp_chlgtv_wt <- subset(chp_chlgtv, Genotype == 'WT')
DotPlot(chp_chlgtv_wt, features = c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn5', 'Ocln', 'Tjp1'),
        group.by = 'time_treatment', scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21) +
  scale_fill_gradientn(colours = c("#F03C0C","#F57456","#FFB975","white"), 
                       values = c(1.0,0.7,0.4,0)) +
  theme_classic() +
  ggtitle('WT ChLGTV')


# - - - - - - - - - - - - - - - - - - - - - - -
#### Checking pseudobulk vs sc deg methods ####
# - - - - - - - - - - - - - - - - - - - - - - -

wt_lgtv_day3_markers <- FindMarkers(chp_lgtv_wt, group.by = 'time_treatment', 
                                    ident.1 = 'Day 3', ident.2 = 'PBS', test.use = 'MAST')

wt_lgtv_day4_markers <- FindMarkers(chp_lgtv_wt, group.by = 'time_treatment', 
                                    ident.1 = 'Day 4', ident.2 = 'PBS', test.use = 'MAST')

wt_lgtv_day5_markers <- FindMarkers(chp_lgtv_wt, group.by = 'time_treatment', 
                                    ident.1 = 'Day 5', ident.2 = 'PBS', test.use = 'MAST')

wt_lgtv_day3_markers[c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn5', 'Ocln', 'Tjp1'),]
wt_lgtv_day4_markers[c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn5', 'Ocln', 'Tjp1'),]



