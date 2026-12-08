library(Seurat)
library(RColorBrewer)
library(ggplot2)
library(dplyr)
library(tibble)
library(msigdbr)
library(DESeq2)
library(gprofiler2)

source('~/Documents/ÖverbyLab//scripts/langatFunctions.R')

#Load data
ParseSeuratObj_int <- LoadSeuratRds("~/Documents/ÖverbyLab/data/FilteredRpcaIntegratedDatNoDoublets.rds") 

#Check data
newCols <-  c(brewer.pal(12, 'Paired'), '#99FFE6', '#CE99FF', '#18662E','#737272',  '#FF8AEF')
newCols[11] =  '#FF8AEF'
DimPlot(ParseSeuratObj_int, label = FALSE, group.by = 'manualAnnotation', reduction = 'umap.integrated',
        cols = newCols)

#Subset to only ChP cells
chp_lgtv_mavs <- subset(ParseSeuratObj_int, manualAnnotation == 'Choroid Plexus' &
                          Genotype == 'IPS1' & Treatment %in% c('PBS', 'rLGTV'))

chp_lgtv_mavs <- prepSeuratObj(chp_lgtv_mavs)
ElbowPlot(chp_lgtv_mavs, ndims = 40)
chp_lgtv_mavs <- prepUmapSeuratObj(chp_lgtv_mavs, nDims = 10, reductionName = 'chp.umap', resolution_value = 0.5)

DimPlot(chp_lgtv_mavs, label = FALSE, reduction = 'chp.umap',
        cols = newCols)
DimPlot(chp_lgtv_mavs, label = FALSE, reduction = 'chp.umap', group.by = 'Treatment',
        cols = newCols)

#Add column for future plotting
chp_lgtv_mavs$time_treatment <- ifelse(chp_lgtv_mavs$Treatment == 'PBS', yes = 'PBS', no = chp_lgtv_mavs$Timepoint)
chp_lgtv_mavs$time_treatment <- factor(chp_lgtv_mavs$time_treatment, levels = c('PBS', 'Day 3', 'Day 4', 'Day 5'))

# - - - - - - - - - - 
#### DEG Analysis ####
# - - - - - - - - - - 

#Pseudobulk object
pseudo_chp_lgtv <- AggregateExpression(chp_lgtv_mavs, assays = "RNA", return.seurat = T, 
                                   group.by = c("Well", 'time_treatment',
                                                'Organ'))


#Deseq object
pseudo_chp_lgtv$time_treatment <- factor(pseudo_chp_lgtv$time_treatment, levels = c('PBS', 'Day 3', 'Day 4'))
chp_dds <- DESeqDataSetFromMatrix(countData = pseudo_chp_lgtv[['RNA']]$counts, colData = pseudo_chp_lgtv[[]], 
                                  design = ~ time_treatment)

chp_dds <- DESeq(chp_dds)
resultsNames(chp_dds)

day3_degs <- results(chp_dds, name = 'time_treatment_Day.3_vs_PBS')
day4_degs <- results(chp_dds, name = 'time_treatment_Day.4_vs_PBS')

day_up_sig <- lapply(list(day3_degs, day4_degs), FUN = function(x){
  x %>% as.data.frame() %>% 
    dplyr::filter(log2FoldChange > 1 & padj < 0.05)
})

lapply(day_up_sig, nrow) %>% unlist() %>% 
  as.data.frame() %>% 
  rename('.' = 'count') %>% 
  dplyr::mutate(day = c('Day 3', 'Day 4')) %>% 
  ggplot(aes(x = day, y = count)) +
  geom_col()+
  theme_classic()+
  ggtitle('Num upregulated genes Mavs LGTV')

# - - - - - - - - - - - - - - 
#### Pathway enrichment ####
# - - - - - - - - - - - - - - 

#immune response
day3_sig <- rownames(day_up_sig[[1]])
day3_paths <- gprofiler2::gost(query = day3_sig, organism = 'mmusculus', 
                                          evcodes = TRUE, sources = c('GO:BP', 'KEGG'))
day3_paths$result

day4_sig <- rownames(day_up_sig[[2]])
day4_paths <- gprofiler2::gost(query = day4_sig, organism = 'mmusculus', 
                               evcodes = TRUE, sources = c('GO:BP', 'KEGG'))
day4_paths$result

day_up_sig[[2]]
# - - - - - - - - - - - - - - 
#### Specific gene lists ####
# - - - - - - - - - - - - - - 

#Tight junction genes

day_up <- list(day3_degs, day4_degs)
lapply(day_up, FUN = function(x){
  x[c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn11', 'Tjp1', 'Ocln'),]
})

DotPlot(chp_lgtv_mavs, features = c('Cldn1', 'Cldn2', 'Cldn3', 'Cldn11', 'Tjp1', 'Ocln'), group.by = 'time_treatment',
        scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))

#Adherens junctions
lapply(day_up, FUN = function(x){
  x[c('Cdh1', 'Cdh2', 'Cdh3'),]
})


DotPlot(chp_lgtv_mavs, features =c('Cdh1', 'Cdh2', 'Cdh3'), group.by = 'time_treatment',
        scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))

DotPlot(chp_lgtv_mavs, features =c('Slc7a7'), group.by = 'time_treatment',
        scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  scale_size(breaks = c(0, 2, 4, 6, 8, 10, 12, 14), range = c(2, 6)) +
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))

