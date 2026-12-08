library(Seurat)
library(ggplot2)
library(dplyr)
library(networkD3)
library(ggpubr)
library(stringr)
library(readr)

#Load data
ParseSeuratObj_int <- LoadSeuratRds("~/Documents/ÖverbyLab/data/FilteredRpcaIntegratedDatNoDoublets.rds") 

#Check data
umap_color_list <- c( "#7047A1", "#B370AE","#292270",  "#166DF0","#6D92F8",  "#6DC3F8", "#8a0000","#F76363", "#FF96A2", "#D6644B", 
                      "#F08C3A", "#fdc087","#074F00", "#208d1f","#7bcd79", 
                      "#D3DEA2", "gray")

DimPlot(ParseSeuratObj_int, label = FALSE, group.by = 'manualAnnotation', reduction = 'umap.integrated',
        cols = umap_color_list)+
  theme(axis.ticks = element_blank(),
        axis.text=element_blank(),
        legend.text=element_text(size=17))+
  xlab('Umap1')+
  ylab('Umap2')+
  guides(color=guide_legend(override.aes=list(size=8)))+
  ggtitle('')


#Remove chimeric virus
lgtv_mock <- subset(ParseSeuratObj_int, Treatment != 'rChLGTV' & manualAnnotation != 'unknown')


lgtv_mock$manualAnnotation <- factor(lgtv_mock$manualAnnotation, 
                                         levels = rev(c( 'unknown',  'T cells',   'Nk cells', 'Macrophage/Monocytes', 
                                                         'Granulocytes', 'DC', 'B Cells',  'Pericytes', 'Oligodendrocytes','Neurons',
                                                         'Muscle cells', 'Microglia', 'Immature Neurons', 'Ependymal','Endothelial', 
                                                         'Choroid Plexus', 'Astrocytes')))

#Cells proportions by time
lgtv_ips <- subset(ParseSeuratObj_int, Treatment == 'rLGTV' & Genotype == 'IPS1' & manualAnnotation != 'unknown' )
lgtv_wt <- subset(ParseSeuratObj_int, Treatment == 'rLGTV' & Genotype == 'WT' & manualAnnotation != 'unknown')


table(lgtv_ips$Timepoint, lgtv_ips$manualAnnotation) %>% 
  as.data.frame() %>% dplyr::group_by(Var1) %>% dplyr::mutate(freq_props = Freq/sum(Freq))%>% 
  ggplot(aes(x = Var1, y = freq_props, fill = Var2))+
  geom_bar(stat = 'identity', position = 'stack', width = 0.6)+
  scale_fill_manual(values = umap_color_list)+
  theme_classic()+
  theme(
        axis.text.x = element_text(size = 22),
        axis.text.y = element_text(size = 22),
        axis.title=element_text(size=22),
        plot.title = element_text(size = 22))+
  xlab('')+
  ggtitle('LGTV IPS1')+
  ylab('Proportion of cells')

table(lgtv_wt$Timepoint, lgtv_wt$manualAnnotation) %>% 
  as.data.frame() %>% dplyr::group_by(Var1) %>% dplyr::mutate(freq_props = Freq/sum(Freq))%>% 
  ggplot(aes(x = Var1, y = freq_props, fill = Var2))+
  geom_bar(stat = 'identity', position = 'stack', width = 0.6)+
  scale_fill_manual(values = umap_color_list)+
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    axis.title=element_text(size=22),
    plot.title = element_text(size = 22))+
  xlab('')+
  ggtitle('LGTV IPS1')+
  ylab('Proportion of cells')


# - - - - - - - - - - - - - - - - - - - 
#### Number of DEGs overall by time ####
# - - - - - - - - - - - - - - - - - - - 

#Subset data by genotype
lgtv_mock_wt <- subset(lgtv_mock, Genotype == 'WT' | Treatment == 'PBS')
lgtv_mock_ips <- subset(lgtv_mock, Genotype == 'IPS1' | Treatment == 'PBS')

times_with_both_treatments = c('Day 3', 'Day 4')

#Empty list to fill with degs
deg_counts_by_time_m_vs_i <- list()

#Loop through to generate degs
for(i in 1:length(times_with_both_treatments)){
  cur_timepoint_wt <- subset(lgtv_mock_wt, Timepoint == times_with_both_treatments[[i]] | Treatment == 'PBS')
  cur_timepoint_ips <- subset(lgtv_mock_ips, Timepoint == times_with_both_treatments[[i]]| Treatment == 'PBS')
  
  wt_markers <- FindMarkers(cur_timepoint_wt, test.use = 'MAST', group.by = 'Treatment', ident.1 = 'rLGTV')
  wt_markers_up_sig <- wt_markers[wt_markers$p_val_adj < 0.01 & (wt_markers$avg_log2FC) > 1,]
  wt_markers_down_sig <- wt_markers[wt_markers$p_val_adj < 0.01 & (wt_markers$avg_log2FC) < -1,]
  
  ips_markers <- FindMarkers(cur_timepoint_ips, test.use = 'MAST', group.by = 'Treatment', ident.1 = 'rLGTV')
  ips_markers_up_sig <- ips_markers[ips_markers$p_val_adj < 0.01 & (ips_markers$avg_log2FC) > 1,]
  ips_markers_down_sig <- ips_markers[ips_markers$p_val_adj < 0.01 & (ips_markers$avg_log2FC) < -1,]
  
  deg_counts_by_time_m_vs_i[[length(deg_counts_by_time_m_vs_i) + 1]] <- wt_markers_up_sig
  deg_counts_by_time_m_vs_i[[length(deg_counts_by_time_m_vs_i) + 1]] <- wt_markers_down_sig
  deg_counts_by_time_m_vs_i[[length(deg_counts_by_time_m_vs_i) + 1]] <- ips_markers_up_sig
  deg_counts_by_time_m_vs_i[[length(deg_counts_by_time_m_vs_i) + 1]] <- ips_markers_down_sig
}


names(deg_counts_by_time_m_vs_i) = c('WT_up_3', 'WT_down_3', 'IPS_up_3', 'IPS_down_3',
                                     'WT_up_4', 'WT_down_4', 'IPS_up_4', 'IPS_down_4')

