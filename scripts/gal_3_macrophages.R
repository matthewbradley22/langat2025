#Packages and functions
library(gridExtra)
library(ggpubr)
library(Seurat)
library(gprofiler2)
library(UCell)
library(RColorBrewer)
library(rstatix)
library(irGSEA)
library(dplyr)
library(decoupleR)
library(msigdbr)
library(tidyr)
library(ggrepel)
library(monocle3)
library(SeuratWrappers)
library(SingleR)
library(celldex)
source('~/Documents/ÖverbyLab//scripts/langatFunctions.R')

#Load data
ParseSeuratObj_int <- LoadSeuratRds("~/Documents/ÖverbyLab/data/FilteredRpcaIntegratedDatNoDoublets.rds") 
ParseSeuratObj_int$hasVirus = ifelse(ParseSeuratObj_int$virusCountPAdj >= 10, 1, 0)
ParseSeuratObj_int$manualAnnotation = ifelse(ParseSeuratObj_int$manualAnnotation == 'DC', yes = 'Macrophage/Monocytes',
                                             no = ParseSeuratObj_int$manualAnnotation)

#Check data
newCols <-  c(brewer.pal(12, 'Paired'), '#99FFE6', '#CE99FF', '#18662E','#737272',  '#FF8AEF')
newCols[11] =  '#FF8AEF'
DimPlot(ParseSeuratObj_int, label = FALSE, group.by = 'manualAnnotation', reduction = 'umap.integrated',
        cols = newCols)

#Can run this to remove odd macrophage group, but need to create immune_wt_infected below first
#false_macrophages_toremove <- colnames(subset(immune_wt_infected, seurat_clusters == 11))
#or load in from csv
false_macs_to_remove <- read.csv("~/Documents/ÖverbyLab/false_macs_to_remove.csv")[[2]]
#should be 409 cells
length(false_macs_to_remove)

ParseSeuratObj_int <- subset(ParseSeuratObj_int, cells = false_macs_to_remove, invert = TRUE)

#Wt cerebrum celltypes across times
wt_cerebrum <-  subset(ParseSeuratObj_int, Treatment %in% c('PBS', 'rLGTV') & Organ == 'Cerebrum' & Genotype == 'WT')
cell_props_to_plot <- table(wt_cerebrum$Timepoint, wt_cerebrum$manualAnnotation, wt_cerebrum$Treatment) %>% 
  as.data.frame() %>% 
  dplyr::group_by(Var1, Var3) %>% 
  dplyr::mutate(prop = Freq/sum(Freq))
cell_props_to_plot <- cell_props_to_plot[cell_props_to_plot$Freq != 0,]
cell_props_to_plot$Var2 <- factor(cell_props_to_plot$Var2, levels = c('Astrocytes', 'Choroid Plexus', 'Endothelial',
                                                                      'Ependymal', 'Immature Neurons', 'Microglia', 'Muscle cells',
                                                                      'Neurons', 'Oligodendrocytes', 'Pericytes', 'B Cells', 'DC',
                                                                      'Granulocytes', 'Macrophage/Monocytes', 'Nk cells', 
                                                                      'T cells', 'unknown'))

#Define new colors for umap and bars
umap_color_list <- c( "#7047A1", "#6D92F8", "#FF96A2","#F76363", "#D6644B",
                        "#8a0000", "#074F00", "#208d1f","#7bcd79", "#fdc087","#F08C3A", '#F06E3A', "#B370AE","#6DC3F8", "#166DF0", "#292270",
                        "gray")

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/cell_proportions_by_time.pdf", width = 8, height = 6)
ggplot(cell_props_to_plot, aes(x = Var1, y = prop))+
  geom_bar(aes(fill = Var2), stat = 'identity')+
  facet_grid(~Var3, scales = "free")+
  scale_fill_manual(values=umap_color_list)+
  #theme(legend.position = 'none')+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"),
        axis.text = element_text(size = 16))+
  xlab('')+
  ylab('')
dev.off()

#Count of cells per day, split by treatment - get numbers too can be on graph
cell_counts_to_plot <- table(wt_cerebrum$Timepoint, wt_cerebrum$Treatment) %>% 
  as.data.frame() 
cell_counts_to_plot <- cell_counts_to_plot[cell_counts_to_plot$Freq != 0,]

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/total_counts_by_time.pdf", width = 6, height = 6)
ggplot(cell_counts_to_plot, aes(x = Var1, y = Freq))+
  geom_bar(stat = 'identity')+
  facet_grid(~Var2, scales = 'free')+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"),
        axis.text = element_text(size = 16))+
  ylab('')+
  xlab('')
dev.off()

#Create all subsets that will be used
#Subset to same cells as in gal3 project
wt_cerebrum <- subset(ParseSeuratObj_int, Treatment %in% c('PBS', 'rLGTV') & Organ == 'Cerebrum' & 
                              Genotype == 'WT')
wt_cerebrum <- prepSeuratObj(wt_cerebrum)
ElbowPlot(wt_cerebrum, ndims = 40)
wt_cerebrum <- prepUmapSeuratObj(wt_cerebrum, nDims = 20, reductionName = 'wt.infected.mac.umap',
                                             resolution_value = 0.8)
wt_cerebrum$manualAnnotation <- factor(wt_cerebrum$manualAnnotation, levels = c('Astrocytes', 'Choroid Plexus', 'Endothelial',
                                                                                'Ependymal', 'Immature Neurons', 'Microglia', 'Muscle cells',
                                                                                'Neurons', 'Oligodendrocytes', 'Pericytes', 'B Cells',
                                                                                'Granulocytes', 'Macrophage/Monocytes', 'Nk cells', 'T cells',
                                                                                'unknown'))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/umap_new_colors.pdf", width = 8, height = 6)
DimPlot(wt_cerebrum, reduction = 'wt.infected.mac.umap', label = FALSE, group.by = 'manualAnnotation',
        label.size = 6, cols = umap_color_list)+
  ggtitle('')+
  xlab('')+
  ylab('')
dev.off()

wt_cerebrum_day5 <-  subset(ParseSeuratObj_int, Treatment %in% c('PBS', 'rLGTV') & Organ == 'Cerebrum' & 
                              Genotype == 'WT' & (Timepoint == 'Day 5' | Treatment == 'PBS'))

#Upregulated in macrophages vs other cells
mac_markers <- FindMarkers(wt_cerebrum, group.by = 'manualAnnotation', ident.1 = 'Macrophage/Monocytes', 
                           test.use = 'MAST')
mac_markers_up_sig <- dplyr::filter(mac_markers, p_val_adj < 0.01 & avg_log2FC > 1)

FeaturePlot(wt_cerebrum, features = rownames(mac_markers)[3], reduction = 'wt.infected.mac.umap')
mac_pathways <- gprofiler2::gost(query = rownames(mac_markers_up_sig)[1:100], organism = 'mmusculus', evcodes = TRUE)

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/all_macrophages_markers.pdf", width = 13, height = 8)
ggplot(head(mac_pathways$result, n = 10), aes(x = -log10(p_value), y = reorder(term_name, p_value)))+
  geom_bar(stat = 'identity')+
  ylab('')+
  xlab('')+
  theme(axis.text = element_text(size = 20))
dev.off()

#For figure after imaging figures - going to see what separates day 5 from day 3 and 4 macs 
#Earlier figures only focus on day 5 LGTV
wt_cerebrum_macrophages <-  subset(ParseSeuratObj_int, Treatment %in% c('PBS', 'rLGTV') & Organ == 'Cerebrum' & 
                                     Genotype == 'WT' & manualAnnotation == 'Macrophage/Monocytes')


#Prepare umap for infected samples
macrophages_wt_infected <- subset(wt_cerebrum_macrophages, Treatment == 'rLGTV')  
macrophages_wt_infected <- prepSeuratObj(macrophages_wt_infected)
ElbowPlot(macrophages_wt_infected, ndims = 40)
macrophages_wt_infected <- prepUmapSeuratObj(macrophages_wt_infected, nDims = 20, reductionName = 'wt.infected.mac.umap',
                                             resolution_value = 0.8)

#Prepare UMAP for macrophages
#Switch to macrophages_wt_infected to get plot in previous powerpoints/meetings
wt_cerebrum_macrophages <- prepSeuratObj(wt_cerebrum_macrophages)
ElbowPlot(wt_cerebrum_macrophages, ndims = 40)

#Higher num neighbors for fewer clusters
wt_cerebrum_macrophages <- prepUmapSeuratObj(wt_cerebrum_macrophages, nDims = 20, reductionName = 'wt.cerebrum.mac.umap',
                                             resolution_value = 0.8)

DimPlot(wt_cerebrum_macrophages, reduction = 'wt.cerebrum.mac.umap', label = TRUE, group.by = 'seurat_clusters',
        label.size = 6)+
  ggtitle('WT  Macrophages')

DimPlot(wt_cerebrum_macrophages, reduction = 'wt.cerebrum.mac.umap', label = FALSE, group.by = 'Timepoint',
        label.size = 6)+
  ggtitle('WT  Macrophages')

DimPlot(wt_cerebrum_macrophages, reduction = 'wt.cerebrum.mac.umap', label = FALSE, group.by = 'Treatment',
        label.size = 6)+
  ggtitle('WT Macrophages')

#Infected vs uninfected markers, though there's barely any uninfected
treatment_mac_markers <- FindAllMarkers(wt_cerebrum_macrophages, group.by = 'Treatment', test.use = 'MAST', 
                                     only.pos = TRUE) 

sig_treatment_markers <- dplyr::filter(treatment_mac_markers, p_val_adj < 0.01 & avg_log2FC > 1)

write.csv(x = sig_treatment_markers, file = '~/Documents/ÖverbyLab/data/gal3/deg_lists/macrophage_lgtv_markers.csv',
            quote = FALSE)

#Only infected macs
color_schemes <- list(c("#292270","#166DF0", "#6DC3F8"), c("#292270","#B370AE" ,"#6DC3F8"), c("#8a0000","#D6644B","#6DC3F8"),
                      c( "#292270","#6DC3F8", "#B370AE"))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_umap_blue.pdf", width = 6, height = 6)
p1 <- DimPlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', label = FALSE, group.by = 'Timepoint',
        label.size = 8)+
  ggtitle('WT Cerebrum Macrophages')+
  xlab('UMAP 1')+
  ylab('UMAP 2')+
  theme(legend.text=element_text(size=16),
        plot.title = element_text(size = 22))+
  guides(colour = guide_legend(override.aes = list(size=8)))+
  #scale_colour_manual(values = c("lightcyan", "cyan3", "darkcyan"))
  scale_colour_manual(values = color_schemes[[1]])
p1
dev.off()

#Reran above code several times w different color schemes to create grid
pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_umap_options.pdf", width = 10, height = 9)
ggpubr::ggarrange(p1, p2, p3, p4, nrow = 2, ncol = 2)
dev.off()

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_time_props.pdf", width = 2, height = 6)
table(macrophages_wt_infected$Timepoint) %>% as.data.frame() %>% 
  dplyr::mutate(cell_prop = (Freq/sum(Freq))*100) %>% 
  ggplot(aes(x = 1, y = cell_prop, fill = Var1))+
  geom_bar(position = 'stack', stat = 'identity')+
  xlab('')+
  ylab("Proportion of cells (%)")+
  theme(axis.line = element_line(colour = "white"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 16)) +
  guides(fill="none")
dev.off()

#Write out data for supp paper data
table(macrophages_wt_infected$Timepoint) %>% as.data.frame() %>% 
  dplyr::mutate(cell_prop = (Freq/sum(Freq))*100)  %>% 
  write.csv('~/Documents/ÖverbyLab/data/gal3/gal3_source_data_csvs/fig7b_dat.csv')
  
#Examine what separates day 5 from other timepoints
macrophages_wt_infected$time_collapsed <- ifelse(macrophages_wt_infected$Timepoint == 'Day 5', yes = 'Day 5',no = 'Day 3/4')

day5_macro_markers <- FindMarkers(macrophages_wt_infected, group.by = 'time_collapsed', test.use = 'MAST',
                                  ident.1 = 'Day 5')

#Save timepoint markers to csv
macro_timepoint_markers <- dplyr::filter(day5_macro_markers, abs(avg_log2FC) > 1 & p_val_adj < 0.01)
macro_timepoint_markers <- macro_timepoint_markers %>% dplyr::mutate(cluster = ifelse(avg_log2FC > 1, 'day 5 up', 'day 5 down'))
macro_timepoint_markers <- macro_timepoint_markers %>% dplyr::arrange(cluster, p_val_adj)
write.csv(x = macro_timepoint_markers,
          file ='~/Documents/ÖverbyLab/data/gal3/deg_lists/infected_macro_timepoint_markers.csv', quote = FALSE)

macro_timepoint_markers$gene = rownames(macro_timepoint_markers)
write.csv(x = macro_timepoint_markers,
          file ='~/Documents/ÖverbyLab/data/gal3/gal3_source_data_csvs/fig7c_dat.csv', quote = FALSE, row.names = FALSE)

#Genes upregulated at day 5
day5_up_markers <- dplyr::filter(day5_macro_markers, (avg_log2FC) > 1 & p_val_adj < 0.01)

#Look at genes downregulated at day 5
day5_down_markers <- dplyr::filter(day5_macro_markers, (avg_log2FC) < -1 & p_val_adj < 0.01)

#Plot number of markers
deg_counts <- data.frame(direction = c('upregulated', 'downregulated'), num_genes = c(nrow(day5_up_markers), nrow(day5_down_markers)))
deg_counts$direction = factor(deg_counts$direction, levels = c('downregulated', 'upregulated'))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_day_deg_count.pdf", width = 4, height = 5)
ggplot(deg_counts, aes(x = direction, y = num_genes, fill = direction))+
         geom_bar(stat = 'identity', width = 0.3, color = 'black')+
  theme(legend.position = 'none',
        axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 0, vjust = 0.5),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank())+
  scale_fill_manual(values = c('blue', 'orange'))+
  ylab('')+
  xlab('')+
  ggtitle('DEG Count')+
  scale_x_discrete(labels= c('Day 3/4 up', 'Day 5 up'))
dev.off()

#Feature plots of differentially regulated genes
macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, features = list(rownames(day5_up_markers)), name = 'day_5_up')
macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, features = list(rownames(day5_down_markers)), name = 'day_5_down')

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macro_day_5_up_featureplot.pdf", width = 5, height = 6)
FeaturePlot(macrophages_wt_infected, features = 'signature_1day_5_up', reduction = 'wt.infected.mac.umap') + ggtitle('Day 5 Upregulated')
dev.off()

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macro_day_5_down_featureplot.pdf", width = 5, height = 6)
FeaturePlot(macrophages_wt_infected, features = 'signature_1day_5_down', reduction = 'wt.infected.mac.umap')+ ggtitle('Day 5 Downregulated')
dev.off()

avg_marker_exp <- as.data.frame(AverageExpression(object = macrophages_wt_infected, 
                                                  group.by = c('Timepoint'))$RNA[c(rownames(day5_up_markers), rownames(day5_down_markers)),])
avg_marker_exp$direction = c(rep('up', nrow(day5_up_markers)), rep('down', nrow(day5_down_markers)))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/deg_over_time_lineplot.pdf", width = 5, height = 6)
avg_marker_exp %>% rownames_to_column(var = 'gene') %>% 
  pivot_longer(cols = starts_with('Day'), names_to = 'timepoint') %>% 
  ggplot(aes(x = timepoint, y = value, color = direction))+
  geom_line(aes(group = gene))+
  facet_wrap(~direction)+
  scale_color_manual(values = c('blue', 'lightblue'))+
  theme_classic()+
  theme(legend.position = 'none',
        text = element_text(size = 14))
dev.off()

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/deg_grouped_over_time_lineplot.pdf", width = 5, height = 6)
avg_marker_exp %>% rownames_to_column(var = 'gene') %>% 
  pivot_longer(cols = starts_with('Day'), names_to = 'timepoint') %>% 
  dplyr::group_by(direction, timepoint) %>% 
  dplyr::summarise(mean_exp = mean(value))%>% 
  ggplot(aes(x = timepoint, y = mean_exp, color = direction, group = direction))+
  geom_smooth(SE = FALSE)+
  scale_color_manual(values = c('blue', 'lightblue'))+
  theme_classic()+
  theme(text = element_text(size = 14))+
  ylab('Mean Expression All DEGS')
dev.off()

#Volcano plot
pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/deg_volcano_plot.pdf", width = 5, height = 6)
day5_macro_markers %>% dplyr::mutate(direction = case_when(p_val_adj < 0.01 & (avg_log2FC) > 1 ~ 'Day 5',
                                                       p_val_adj < 0.01 & (avg_log2FC) < -1 ~ 'Day 3/4',
                                                       .default = 'not_sig')) %>%
ggplot(aes(x = avg_log2FC, y = -log10(p_val_adj), color = direction))+
  geom_point(alpha = 1)+
  scale_color_manual(values = c("#166DF0", "#6DC3F8", 'lightgrey'))+
  theme_classic()+
  geom_hline(yintercept = -log10(0.01))+
  geom_vline(xintercept = -1)+
  geom_vline(xintercept = 1)
dev.off()

#Try alluvial/sankey plot
alluv_dat <- data.frame(genes = c(rownames(day5_up_markers), rownames(day5_down_markers)),
                        direction = c(rep('up', nrow(day5_up_markers)), rep('down', nrow(day5_down_markers))))

#Gene ontology 
gprofiler2::set_base_url('https://biit.cs.ut.ee/gprofiler_archive3/e113_eg59_p19/')

day5_paths <- gprofiler2::gost(query = rownames(day5_up_markers), organism = 'mmusculus', evcodes = TRUE, 
                               sources = c('GO:BP', 'GO:CC', 'GO:MF', 'KEGG'))
day5_up_paths <- day5_paths$result[c('p_value', 'term_size', 'intersection_size', 'source', 'term_name')]
day5_up_paths$cluster = 'Day 5'

day_5_down_paths <- gprofiler2::gost(query = rownames(day5_down_markers), organism = 'mmusculus', 
                                     evcodes = TRUE, sources = c('GO:BP', 'GO:CC', 'GO:MF', 'KEGG'))
day_5_down_paths <- day_5_down_paths$result[c('p_value', 'term_size', 'intersection_size', 'source', 'term_name')]
day_5_down_paths$cluster = 'Day 3/4'

day_paths_all <- rbind(day_5_down_paths, day5_up_paths)
day_paths_all %>% write.csv2(file ='~/Documents/ÖverbyLab/data/gal3/deg_lists/macro_timepoint_pathways.csv', 
                            quote = FALSE)

#Pathway barplots
day_5_down_paths_head <- day_5_down_paths %>% 
  dplyr::arrange(p_value) %>% dplyr::filter(source %in% c('GO:BP')) %>% head(n = 10)
day_5_down_paths_head$term_name = factor(day_5_down_paths_head$term_name, levels = rev(day_5_down_paths_head$term_name))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/day5_downregulated_paths.pdf", width = 6, height = 4)
ggplot(day_5_down_paths_head, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 0, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed', linewidth = 1.1)+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 3/4 paths')
dev.off()

#Same plot but with kegg annotations instead
day_5_down_paths_head_kegg <- day_5_down_paths$result %>% dplyr::arrange(p_value) %>% dplyr::filter(source == 'KEGG') %>% head(n = 10)
day_5_down_paths_head_kegg$term_name = factor(day_5_down_paths_head_kegg$term_name, levels = rev(day_5_down_paths_head_kegg$term_name))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/day5_downregulated_paths_kegg.pdf", width = 6, height = 4)
ggplot(day_5_down_paths_head_kegg, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 1, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed', linewidth = 1.1)+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 3/4 KEGG paths')
dev.off()

day_5_up_paths_gobp_head <- day5_paths$result %>% dplyr::arrange(p_value) %>% dplyr::filter(source == 'GO:BP') %>%  head(n = 10)
day_5_up_paths_gobp_head$term_name = factor(day_5_up_paths_gobp_head$term_name, levels = rev(day_5_up_paths_gobp_head$term_name))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/day5_upregulated_paths.pdf", width = 6, height = 4)
ggplot(day_5_up_paths_gobp_head, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 0, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed')+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 5 paths')
dev.off()

#Same plot but with kegg annotations instead
day_5_up_paths_head_kegg <- day5_paths$result %>% dplyr::arrange(p_value) %>% dplyr::filter(source == 'KEGG') %>%  head(n = 10)
day_5_up_paths_head_kegg$term_name = factor(day_5_up_paths_head_kegg$term_name, levels = rev(day_5_up_paths_head_kegg$term_name))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/day5_upregulated_paths_kegg.pdf", width = 6, height = 4)
ggplot(day_5_up_paths_head_kegg, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 1, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed', linewidth = 1.1)+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 5 paths')
dev.off()

#Combine day 5 up and down to create one plot w both
day_5_down_paths_head_kegg_select <- day_5_down_paths_head_kegg[c('p_value', 'term_name')] %>% dplyr::mutate(dir = 'early')
day_5_up_paths_head_kegg_select <- day_5_up_paths_head_kegg[c('p_value', 'term_name')]%>% dplyr::mutate(dir = 'late')

paths_to_plot <- rbind(day_5_down_paths_head_kegg_select, day_5_up_paths_head_kegg_select)
paths_to_plot <- paths_to_plot %>% dplyr::mutate(log_p_val = ifelse(dir == 'late', -log10(p_value), log10(p_value))) %>% 
  dplyr::group_by(dir) %>% 
  dplyr::slice_head(n = 10) %>% 
  dplyr::mutate(term_name = as.character(term_name))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_go_pathways.pdf", width = 7, height = 5)
ggplot(paths_to_plot, aes(x = log_p_val, y = reorder(term_name, -log_p_val), fill = dir))+
  geom_bar(stat = 'identity')+
  theme_classic()+
  geom_vline(xintercept = 0, linetype="dotted")
dev.off()

#Do same thing but with kegg paths
#Combine day 5 up and down to create one plot w both
day_5_down_paths_kegg_head_select <- day_5_down_paths_head[c('p_value', 'term_name')] %>% dplyr::mutate(dir = 'early')
day_5_up_paths_kegg_head_select <- day_5_up_paths_gobp_head[c('p_value', 'term_name')]%>% dplyr::mutate(dir = 'late')

paths_to_plot <- rbind(day_5_down_paths_head_select, day_5_up_paths_gobp_head_select)
paths_to_plot <- paths_to_plot %>% dplyr::mutate(log_p_val = ifelse(dir == 'late', -log10(p_value), log10(p_value))) %>% 
  dplyr::group_by(dir) %>% 
  dplyr::slice_head(n = 10) %>% 
  dplyr::mutate(term_name = as.character(term_name))
#There is one shared pathway between the two groups, try to make them 
#plot separately just by adding a space
paths_to_plot[paths_to_plot$term_name == 'Efferocytosis' & paths_to_plot$dir == 'late',]$term_name = ' Efferocytosis'

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_kegg_pathways.pdf", width = 7, height = 5)
ggplot(paths_to_plot, aes(x = log_p_val, y = reorder(term_name, -log_p_val), fill = dir))+
  geom_bar(stat = 'identity')+
  theme_classic()+
  geom_vline(xintercept = 0, linetype="dotted")
dev.off()


FeaturePlot(macrophages_wt_infected, features = 'Cd83', reduction = 'wt.infected.mac.umap')

#Dotplot of timepoint markers
deg_dotplot_dat <- DotPlot(macrophages_wt_infected, features = c(head(rownames(day5_up_markers), n = 10), head(rownames(day5_down_markers), n = 10)), 
                           group.by = 'Timepoint', scale = FALSE)$data

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/macrophage_markers_dot.pdf", width = 10, height = 6)
#Just realized that if scale = FALSE, still plots log valeus (the avg.exp.scaled is now just a log(value + 1) scaled column)
#I'll stick with this for now given it seems to be standard
ggplot(deg_dotplot_dat, aes(x = features.plot, y = id))+
  geom_point(aes(fill = avg.exp.scaled, size = pct.exp), pch=21)+
  theme(axis.text.x = element_text(angle = 90, size = 16),
        axis.text.y = element_text(size = 16),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"))+
  scale_size(range = c(0.01, 12), name = 'Percent expressed') +
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                         values = c(0, 0.3, 0.6, 1),
                       name = 'Average Expression')+
  ylab('')+
  xlab('')
dev.off()

deg_dotplot_dat%>% dplyr::arrange(features.plot, id) %>% 
  write.csv(file ='~/Documents/ÖverbyLab/data/gal3/gal3_source_data_csvs/fig7d_dat.csv', 
                              quote = FALSE, row.names = FALSE)

#GSEA attempt
#Takes a couple minutes to run
macrophages_wt_infected <- irGSEA.score(object = macrophages_wt_infected, assay = "RNA", 
                             slot = "data", seeds = 123, ncores = 1,
                             min.cells = 3, min.feature = 0,
                             custom = F, geneset = NULL, msigdb = T, 
                             species = "Mus musculus", category = "H",  
                             subcategory = NULL, geneid = "symbol",
                             method = c("AUCell", "UCell", "singscore", 
                                        "ssgsea", "JASMINE", "viper"),
                             aucell.MaxRank = NULL, ucell.MaxRank = NULL, 
                             kcdf = 'Gaussian')

macrophages_wt_infected$timepoint_simplified <- ifelse(macrophages_wt_infected$Timepoint == 'Day 5', 'Day 5', 'Day 3/4')
result.gsea <- irGSEA.integrate(object = macrophages_wt_infected, 
                               group.by = "timepoint_simplified",
                               metadata = NULL, col.name = NULL,
                               method = c("AUCell","UCell","singscore",
                                          "ssgsea", "JASMINE", "viper"))
#Plot gsea results
pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/rra_gsea.pdf', height = 7, width = 8)
irGSEA.heatmap(object = result.gsea,
               method = "RRA",
               top = 50, 
               show.geneset = NULL)
dev.off()

irGSEA.bubble(object = result.gsea, 
              method = "RRA", 
              top = 50)

irGSEA.density.scatterplot(object = result.gsea,
                           method = "UCell",
                           show.geneset = "HALLMARK-INFLAMMATORY-RESPONSE",
                           reduction = "umap")


#Function for nicer featureplots
featurePlotLight <- function(gene, data, reduction_choice, scale = FALSE, minLim = 0, maxLim = 5){
  dat = FeaturePlot(data, gene, reduction = reduction_choice)$data
  colnames(dat) = c('umap1', 'umap2', 'ident', 'expression')
  ggplot(dat, aes(x = umap1, y = umap2, color = expression))+
    geom_point(size = 0.1)+  
    theme(line = element_blank(),
          axis.title.x=element_blank(),
          axis.title.y=element_blank(),
          axis.text.x=element_blank(),
          axis.text.y=element_blank(),
          axis.ticks.x=element_blank(),
          axis.ticks.y=element_blank(),
          panel.background = element_rect(fill = '#F2F2F2', color = '#F2F2F2'))+
    scale_color_gradient(low = 'lightgrey', high = 'blue', limits = c(minLim,maxLim))+
    ggtitle(gene)
}

#Monocyte/macrophage markers from nat com paper https://www.nature.com/articles/s41467-023-37698-0#MOESM5
FeaturePlot(wt_cerebrum_macrophages, features = c('Slfn4', 'Ms4a8a', 'Clec4e', 'Itga4'), reduction = 'wt.cerebrum.mac.umap')#Macrophage marker
FeaturePlot(wt_cerebrum_macrophages, features = c('Ccl3', 'Ccl4', 'Il12b', 'Tnf'), reduction = 'wt.cerebrum.mac.umap')

plotList <- lapply(c('Slfn4', 'Ms4a8a', 'Clec4e', 'Itga4'), featurePlotLight, data = wt_cerebrum_macrophages, 
                   reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList, common.legend = TRUE, legend = 'right'))

plotList <- list(featurePlotLight('Ccl3', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6),
                 featurePlotLight('Ccl4', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6),
                 featurePlotLight('Il12b', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6),
                 featurePlotLight('Tnf', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6))

do.call(ggarrange, c(plotList, common.legend = TRUE, legend = 'right'))

#Marker paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC12362712/
#Gene lists from supplementary table 1: Gene set scores
FeaturePlot(wt_cerebrum_macrophages, features = 'Nos2', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'Apoe', reduction = 'wt.cerebrum.mac.umap') #Phagocytosis
FeaturePlot(wt_cerebrum_macrophages, features = 'Mrc1', reduction = 'wt.cerebrum.mac.umap') #bam marker/alternate activation

FeaturePlot(wt_cerebrum_macrophages, features = 'Cxcl2', reduction = 'wt.cerebrum.mac.umap') #Oxidative stress
FeaturePlot(wt_cerebrum_macrophages, features = 'Prdx5', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'Txn1', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'Gsr', reduction = 'wt.cerebrum.mac.umap')

FeaturePlot(wt_cerebrum_macrophages, features = 'H2-Aa', reduction = 'wt.cerebrum.mac.umap') #Antigen presentation
FeaturePlot(wt_cerebrum_macrophages, features = 'H2-Eb1', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'H2-Ab1', reduction = 'wt.cerebrum.mac.umap')

#Complement cascade
FeaturePlot(wt_cerebrum_macrophages, features = 'C1qc', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'C1qb', reduction = 'wt.cerebrum.mac.umap')

#Other interesting genes
FeaturePlot(wt_cerebrum_macrophages, features = 'F10', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'Cd38', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'Ccr1', reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = 'Socs3', reduction = 'wt.cerebrum.mac.umap')

#Monocyte score
monocyte_score_genes <- c('S100a4', 'Itgb7', 'Napsa', 'Cd300lg', 'Adora2b', 'Emb', 'Ly6c2', 'Ms4a4c', 'Fn1', 'Sell', 'Padi2', 'Lilra6', 
                          'Ccnb2', 'Galnt9', 'Upb1', 'Lmo1', 'F13a1', 'Ccr2', 'Gm15987', 'AI839979')
select_monocyte_genes <- c('S100a4', 'Itgb7', 'Ly6c2', 'Sell', 'Ccr2')
macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, 
                                                features = list(monocyte_score_genes), 
                                                name = 'monocyte_score')

#Plot smoothed score
macrophages_wt_infected <- SmoothKNN(macrophages_wt_infected,
                           signature.names = 'signature_1monocyte_score',
                           reduction="wt.infected.mac.umap")

FeaturePlot(macrophages_wt_infected, features = 'signature_1monocyte_score', reduction = 'wt.infected.mac.umap')

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/knn_monocyte_score.pdf', width = 6, height = 6)
FeaturePlot(macrophages_wt_infected, features = 'signature_1monocyte_score_kNN', reduction = 'wt.infected.mac.umap')+
  ggtitle('Knn smoothed monocyte score') +
  ylab('')+
  xlab('')
dev.off()

FeaturePlot(wt_cerebrum_macrophages, features = select_monocyte_genes, reduction = 'wt.infected.mac.umap')

plotList <- list(featurePlotLight('S100a4', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Itgb7', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Ly6c2', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Sell', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Ccr2', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5))

do.call(ggarrange, c(plotList, common.legend = TRUE, legend = 'right'))

DotPlot(macrophages_wt_infected, features = 'signature_1monocyte_score', scale = FALSE)+
  coord_flip()+
  xlab('')+
  ylab('Cluster')+
  scale_color_gradientn(colours = c('#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0,  0.6, 1))+
  scale_x_discrete(labels = NULL, breaks = NULL)+
  ggtitle('Monocyte score')+
  scale_size(range = c(2, 6))

#Macrophage score
macrophage_score_genes <- c('Adgre1', 'Csf1r', 'H2-Ab1', 'Cd68', 'Lyz2', 'Itgam', 'Mertk')
macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, 
                                                features = list(macrophage_score_genes), 
                                                name = 'macrophage_score')

#Plot smoothed score
macrophages_wt_infected <- SmoothKNN(macrophages_wt_infected,
                                     signature.names = 'signature_1macrophage_score',
                                     reduction="wt.infected.mac.umap")

FeaturePlot(macrophages_wt_infected, features = 'signature_1macrophage_score', reduction = 'wt.infected.mac.umap')

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/knn_macrophage_score.pdf', width = 6, height = 6)
FeaturePlot(macrophages_wt_infected, features = 'signature_1macrophage_score_kNN', reduction = 'wt.infected.mac.umap')+
  ggtitle('Knn smoothed macrophage score')
dev.off()

FeaturePlot(wt_cerebrum_macrophages, features = macrophage_score_genes, reduction = 'wt.cerebrum.mac.umap')

plotList <- list(featurePlotLight('Adgre1', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Csf1r', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('H2-Ab1', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Cd68', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Lyz2', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Itgam', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5),
                 featurePlotLight('Mertk', data = wt_cerebrum_macrophages, reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 5.5))
do.call(ggarrange, c(plotList, common.legend = TRUE, legend = 'right'))


DotPlot(macrophages_wt_infected, features = 'signature_1macrophage_score', scale = FALSE)+
  coord_flip()+
  xlab('')+
  ylab('Cluster')+
  scale_color_gradientn(colours = c( '#FFD991', '#FF7530', '#FF4024'), 
                        values = c(0, 0.6, 1))+
  scale_x_discrete(labels = NULL, breaks = NULL)+
  ggtitle('Macrophage score')+
  scale_size(range = c(2, 6))
#Other macrophage scores
#Phagocytosis
phagocytosis_score <- c('Aif1', 'Cd36', 'Coro1a', 'Ccr2', 'Cnn2', 'Cyba', 'Fcer1g', 'Fcgr1', 'Fcgr3', 'Gas6', 'Irf8', 'Il2rg', 'Itgb1', 
                        'Itgb2', 'Lrp1', 'Ncf4', 'Slc11a1', 'Pros1', 'Msr1', 'Thbs1', 'Tyrobp', 'Pycard', 'Cd209b', 'Trem2', 'Gsn', 'P2ry6', 'Myo1g')
macrophages_wt_infected <- AddModuleScore(macrophages_wt_infected, features = list(phagocytosis_score), name = 'phagocytosis_score')
FeaturePlot(macrophages_wt_infected, features = 'phagocytosis_score1', reduction = 'wt.cerebrum.mac.umap')

#Inflammatory response
inflammatory_score <- c('Adam8', 'Aif1', 'Alox5', 'Alox5ap', 'Fabp4', 'Apoe', 'App', 'C1qa', 'Ciita', 'C3ar1', 'C5ar1', 'Cd14', 'Cd44', 'Cd68', 'Ccr2', 
'Csf1r', 'Ctsc', 'Cyba', 'Cybb', 'Ednrb', 'Fcer1g', 'Fcgr1', 'Fcgr3', 'Fn1', 'B4galt1', 'Grn', 'Cxcl1', 'Hp', 'Igf1', 'Il6', 'Itgam', 'Itgb2', 'Jun', 'Lpl',
'Lrp1', 'Mif', 'Nfkb1', 'Slc11a1', 'Ptger4', 'Rel', 'Ccl6', 'Cxcl2', 'Thbs1', 'Tnfrsf1b', 'Tyrobp', 
'Pik3cg', 'Cxcl13', 'Ccl24', 'Pf4', 'Pycard', 'Trem2', 'Cd163', 'Gpsm3', 'Tlr7', 'Stab1')
macrophages_wt_infected <- AddModuleScore(macrophages_wt_infected, features = list(inflammatory_score), name = 'inflammatory_score')
FeaturePlot(macrophages_wt_infected, features = 'inflammatory_score1', reduction = 'wt.cerebrum.mac.umap')

#Oxidative stress
oxidative_stress_score <- c('Prdx5', 'Txn1', 'Gsr', 'Ptgs2', 'Ccs', 'Prdx6', 'Gpx4', 'Sesn1', 'Sod3', 'Ltc4s')
macrophages_wt_infected <- AddModuleScore(macrophages_wt_infected, features = list(oxidative_stress_score), name = 'oxidative_stress_score')
FeaturePlot(macrophages_wt_infected, features = 'oxidative_stress_score1', reduction = 'wt.cerebrum.mac.umap')

#ECM Organization
ecm_score <- c('Col1a1', 'Nid1', 'Dpt', 'B4galt1', 'Lum', 'Col3a1', 'Ccdc80', 'Ramp2', 'Serpinh1', 'Ddr2')
macrophages_wt_infected <- AddModuleScore(macrophages_wt_infected, features = list(ecm_score), name = 'ecm_score')
FeaturePlot(macrophages_wt_infected, features = 'ecm_score1', reduction = 'wt.cerebrum.mac.umap') +
  ggtitle('ECM Organization score')

#Cytokine cytokine receptor interacitons
cytokine_score <- c('Ccl6', 'Ccl24', 'Cxcl1', 'Cxcl2', 'Pf4', 'Cxcl13', 'Cxcl12', 'Cxcl16', 'Il6', 'Ccr2', 'Il2rg', 'Csf1r', 'Tnfrsf1b')
macrophages_wt_infected <- AddModuleScore(macrophages_wt_infected, features = list(cytokine_score), name = 'cytokine_score')
FeaturePlot(macrophages_wt_infected, features = 'cytokine_score1', reduction = 'wt.cerebrum.mac.umap') 

#Migratory markers
ccl_chemokines <- rownames(wt_cerebrum_macrophages[['RNA']]$data)[grepl('Ccl', rownames(wt_cerebrum_macrophages[['RNA']]$data))]
DotPlot(wt_cerebrum_macrophages, features = ccl_chemokines, group.by = 'Timepoint', scale = FALSE)+
  theme(axis.text.x = element_text(angle = 90))

DotPlot(wt_cerebrum_macrophages, features = c('Sell', 'Itgam', 'Tnf', 'Ccr1', 'Ccr2', 'Ccr9', 'Cx3cr1', 'Il10', 'Il18'), 
        group.by = 'Timepoint', scale = FALSE)+
  theme(axis.text.x = element_text(angle = 90))

#Markers from https://www.mdpi.com/1422-0067/25/22/12078#The_Characteristics_of_M%CF%86s
#Only look at day 5
wt_cerebrum_macrophages_day5 <-  subset(wt_cerebrum_macrophages, Timepoint == 'Day 5')
wt_cerebrum_macrophages_day4 <-  subset(wt_cerebrum_macrophages, Timepoint == 'Day 4')
wt_cerebrum_macrophages_day3 <-  subset(wt_cerebrum_macrophages, Timepoint == 'Day 3')

#Prepare UMAP for macrophages at all time points
wt_cerebrum_macrophages_day5 <- prepSeuratObj(wt_cerebrum_macrophages_day5)
ElbowPlot(wt_cerebrum_macrophages_day5, ndims = 40)
wt_cerebrum_macrophages_day5 <- prepUmapSeuratObj(wt_cerebrum_macrophages_day5, nDims = 20, reductionName = 'day5_macs_wt',
                                             resolution_value = 0.8)

wt_cerebrum_macrophages_day4 <- prepSeuratObj(wt_cerebrum_macrophages_day4)
ElbowPlot(wt_cerebrum_macrophages_day4, ndims = 40)
wt_cerebrum_macrophages_day4 <- prepUmapSeuratObj(wt_cerebrum_macrophages_day4, nDims = 20, reductionName = 'day4_macs_wt',
                                                  resolution_value = 0.8)

wt_cerebrum_macrophages_day3 <- prepSeuratObj(wt_cerebrum_macrophages_day3)
ElbowPlot(wt_cerebrum_macrophages_day3, ndims = 40)
wt_cerebrum_macrophages_day3 <- prepUmapSeuratObj(wt_cerebrum_macrophages_day3, nDims = 15, reductionName = 'day3_macs_wt',
                                                  resolution_value = 0.8)

DimPlot(wt_cerebrum_macrophages_day5, reduction = 'day5_macs_wt')
DimPlot(wt_cerebrum_macrophages_day5, reduction = 'day5_macs_wt', group.by = 'Treatment')

DimPlot(wt_cerebrum_macrophages_day4, reduction = 'day4_macs_wt', group.by = 'Treatment' )
DimPlot(wt_cerebrum_macrophages_day3, reduction = 'day3_macs_wt', group.by = 'Treatment')


#Classical monocytes
DotPlot(macrophages_wt_infected, features = c('Ccr2', 'Ly6c2', 'S100a8', 'S100a9'), group.by = 'Timepoint',
        scale = FALSE) +
  scale_color_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1),
                       name = 'Average Expression')+
  ggtitle('Classical monocyte markers')+
  coord_flip()

DotPlot(macrophages_wt_infected, features = c( 'Adgre1', 'Cd68', 'Mertk'), group.by = 'Timepoint',
        scale = FALSE) +
  scale_color_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                        values = c(0, 0.3, 0.6, 1),
                        name = 'Average Expression')+
  ggtitle('Macrophage markers')+
  coord_flip()

FeaturePlot(macrophages_wt_infected, features = c( 'Adgre1'), reduction = 'wt.infected.mac.umap')

# - - - - - - - - - - - - - - - - 
#### Macrophage marker plots ####
# - - - - - - - - - - - - - - - - 

#M1
m1_genes = c('Tnf', 'Il1b', 'Il12a', 'Il23a', 'Nos2', 'Cd68', 'Cd80','Cd86', 'Fcgr1', 'Fcgr2b', 'Fcgr3')

#M1 day 5
plotList_m1_day5 <- lapply(m1_genes, featurePlotLight, data = wt_cerebrum_macrophages_day5, 
                   reduction_choice = 'day5_macs_wt', maxLim = 6)
do.call(ggarrange, c(plotList_m1_day5, common.legend = TRUE, legend = 'right'))

#M1 day 4
plotList_m1_day4 <- lapply(m1_genes, featurePlotLight, data = wt_cerebrum_macrophages_day4, 
                           reduction_choice = 'day4_macs_wt', maxLim = 6)
do.call(ggarrange, c(plotList_m1_day4, common.legend = TRUE, legend = 'right'))

#Could subset to infected cells too for these
DotPlot(wt_cerebrum_macrophages, features = c('Tnf', 'Il1b', 'Il12a', 'Il23a', 'Nos2', 'Cd68', 'Cd80',
                                              'Cd86', 'Fcgr1', 'Fcgr2b', 'Fcgr3'), group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))

#Mature macrophage signature per https://www.cell.com/article/S1074-7613(14)00235-0/fulltext . Maybe
#transcripts expressed day 3 indicate divergence into macrophages leading to expression of genes like Nos2 above
#Got to read this too https://www.nature.com/articles/ni.2419
DotPlot(wt_cerebrum_macrophages, features = c('Mertk'), group.by = 'Timepoint', scale = FALSE) +
       theme(axis.text.x = element_text(angle = 90))

#M2a
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Mrc1', 'Cd68', 'Cd163', 'Arg1', 'Il10', 'Tgfb1', 'Il1b') , reduction = 'day5_macs_wt')

DotPlot(wt_cerebrum_macrophages, features = c('Mrc1', 'Cd68', 'Cd163', 'Arg1', 'Il10', 'Tgfb1', 'Il1b'), group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))


#M2b
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Cd86', 'Cd68', 'Mrc1', 'Il10',
                                                       'Il1b', 'Il6', 'Tnf') , reduction = 'day5_macs_wt')

DotPlot(wt_cerebrum_macrophages, features = c('Cd86', 'Cd68', 'Mrc1', 'Il10',
                                              'Il1b', 'Il6', 'Tnf'), group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))

#M2c
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Cd163', 'Cd68', 'Mrc1', 'Arg1',
                                                       'Il10', 'Tgfb1') , reduction = 'day5_macs_wt')

DotPlot(wt_cerebrum_macrophages, features = c('Cd163', 'Cd68', 'Mrc1', 'Arg1',
                                              'Il10', 'Tgfb1'), group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))

#M2d
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Cd68', 'Mrc1', 'Il10') , reduction = 'day5_macs_wt')

DotPlot(wt_cerebrum_macrophages, features = c('Cd68', 'Mrc1', 'Il10'), group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))

#Try dotplot with all above markers

all_markers_sorted <- c('Il12a', 'Il23a', 'Nos2', 'Cd80', 'Fcgr1', 'Fcgr2b', 'Tnf', 'Il1b', 'Cd86',
                        'Cd68', 'Il6', 'Mrc1', 'Cd163', 'Arg1', 'Il10', 'Tgfb1')

#Match markers with which mac type they identify
mac_sorted_type <- c('M1', 'M1', 'M1', 'M1', 'M1', 'M1', 'M1/M2', 'M1/M2', 'M1/M2', 'M1/M2', 'M1/M2', 'M2 - multiple', 'M2 - multiple',
                     'M2 - multiple', 'M2 - multiple', 'M2 - multiple')

all_surface_markers_sorted <-  c('Cd80', 'Fcgr2b', 'Fcgr1', 'Nos2', 'Il1r1', 'Tlr2', 'Tlr4', 'Cd86',
                                 'Cd68', 'Mrc1', 'Cd163', 'Arg1', 'Cd81','Siglec1', 'Itgam', 'Vcam1',
                                 'H2-Ab1', 'H2-Aa', 'H2-Eb1')

all_cytokines_sorted <- c('Il12a', 'Il18', 'Il23a', 'Il1a', 'Nos2', 'Arg1', 'Tgfb1', 'Il1b', 'Tnf', 'Il6',
                          'Il10', 'Ccl2', 'Ccl5', 'Ccl22', 'Vegfa')


mac_identifier_type_colors <- case_when(mac_sorted_type == 'M1'~ 'orange',
                                        mac_sorted_type == 'M1/M2'~ 'green',
                                        mac_sorted_type == 'M2 - multiple'~ 'darkred')

DotPlot(wt_cerebrum_macrophages, features = all_markers_sorted, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))+
  geom_point(aes(size = pct.exp), color = rep(mac_identifier_type_colors, 3),  pch = 21) #pch > 20 lets you outline points

DotPlot(wt_cerebrum_macrophages, features = all_surface_markers_sorted, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('Surface markers')+
  coord_flip()

DotPlot(wt_cerebrum_macrophages, features = all_cytokines_sorted, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('Cytokines')+
  coord_flip()

#Markers from feb 4 meeting w anna
monocyte_markers_feb4 <- c('Lyz2', 'Ctss', 'Fcgr1', 'Lgals3', 'Tyrobp', 'Aif1',
                           'Ly6c2', 'Ccr2', 'S100a8', 'S100a9', 'Plac8')
nonclassic_monocyte_markers_feb4 <- c('Cx3cr1', 'Nr4a1', 'Ifitm3', 'Ltb')

DotPlot(wt_cerebrum_macrophages, features = monocyte_markers_feb4, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))+
  ggtitle('Monocyte markers')+
  coord_flip()

#Plot gal3 only
pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_over_time.pdf", width = 7, height = 6)
DotPlot(wt_cerebrum_macrophages, features = 'Lgals3', group.by = 'time_treatment', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 0))+
  ggtitle('Gal3 over time')+
  scale_color_gradientn(colours = c("#F03C0C","#F57456","#FFB975","white"), 
                        values = c(1.0,0.7,0.4,0))+
  ylab('')+
  xlab('')
dev.off()

DotPlot(wt_cerebrum_macrophages, features = 'Adgre1', group.by = 'time_treatment', scale = FALSE)$data


  theme(axis.text.x = element_text(angle = 0))+
  ggtitle('F4/80 over time')+
  scale_color_gradientn(colours = c("#F03C0C","#F57456","#FFB975","white"), 
                        values = c(1.0,0.7,0.4,0))+
  ylab('')+
  xlab('')


plotList_classic_mono <- lapply(monocyte_markers_feb4, featurePlotLight, data = wt_cerebrum_macrophages, 
                       reduction_choice = 'wt.infected.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_classic_mono, common.legend = TRUE, legend = 'right'))


DotPlot(wt_cerebrum_macrophages, features = nonclassic_monocyte_markers_feb4, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90))+
  ggtitle('Nonclassical monocyte markers')+
  coord_flip()

plotList_nonclassic_mono <- lapply(nonclassic_monocyte_markers_feb4, featurePlotLight, data = wt_cerebrum_macrophages, 
                                reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_nonclassic_mono, common.legend = TRUE, legend = 'right'))


#From Li et al Fig 1 https://pmc.ncbi.nlm.nih.gov/articles/PMC6542613/
#M1 markers
li_type1_markers <- lapply(c('Nos2', 'Cd86', 'Tnf'), featurePlotLight, data = wt_cerebrum_macrophages, 
                       reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(li_type1_markers, common.legend = TRUE, legend = 'right'))
#M2 markers
li_type2_markers <- lapply(c('Chil3', 'Arg1', 'Mgl2', 'Retnla'), featurePlotLight, data = wt_cerebrum_macrophages, 
                           reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(li_type2_markers, common.legend = TRUE, legend = 'right'))


#macropahge linaege markers
FeaturePlot(wt_cerebrum_macrophages, features = c('Ptprc') , reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = c('Lyz2') , reduction = 'wt.cerebrum.mac.umap')
FeaturePlot(wt_cerebrum_macrophages, features = c('Adgre1') , reduction = 'wt.cerebrum.mac.umap')

#Other markers from paper
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Siglec1') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('H2-Ab1', 'H2-Aa', 'H2-Eb1') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Vegfa') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Jak2') , reduction = 'day5_macs_wt')

#Markers from https://pmc.ncbi.nlm.nih.gov/articles/PMC3666862/ (which looked at monocytes vs macrophages in humans)
#Mac markers
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Selenop') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('C1qc') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Apoe') , reduction = 'day5_macs_wt')

#Monocyte markers
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Dnm2') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Ccr2') , reduction = 'day5_macs_wt')
FeaturePlot(wt_cerebrum_macrophages_day5, features = c('Itgb2') , reduction = 'day5_macs_wt')

#More markers... From https://link.springer.com/article/10.1186/s12974-016-0581-z
M_il4_macs <- c('Arg1', 'Mrc1', 'Chil3', 'Tgm2', 'Il1rn', 'Msr1', 'Pdcd1lg2', 'Cd209a', 'Clec10a', 'Retnla', 'Alox15',
                'Socs2', 'Irf4', 'Ppard', 'Pparg', 'Ccl17', 'Ccl24')
mhc_2_macs <- c('H2-Aa', 'H2-Ab1', 'H2-DMa', 'H2-DMb1', 'H2-DMb2', 'H2-Eb1')
M_lps_ifng_macs <- c('Tnf', 'Il1b', 'Il6', 'Il12a', 'Il23a', 'Il27', 'Nos2', 'Ido1', 'Irf5', 'Nfkblz',
                     'Socs1', 'Marco', 'Cd80', 'Cd86', 'Cd274', 'C1d', 'C1qa', 'C1qb', 'C1qbp', 'C1qc',
                     'C1qtnf1', 'C3', 'C3ar1', 'C5ar1', 'Itgb2', 'Ccl2', 'Ccl3', 'Ccl4', 'Ccl5', 'Cxcl9',
                     'Cxcl10', 'Cxcl11', 'Cxcl16', 'Ccr7')
M_il10_macs <- c('Il10', 'Il4ra', 'Tgfb1', 'Nfil3', 'Sbno2', 'Socs3', 'Fcgr1', 'Fcgr2b', 'Fcgr3', 'Marco',
                 'Cxcl13')
M_ic_macs <- c('Il10', 'Il6', 'Nos2', 'Ccl1', 'Ccl20', 'Cxcl3', 'Cxcl13')

#Plotting infected only
DotPlot(macrophages_wt_infected, features = M_il4_macs, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('M IL4 (alternative activation) mac markers')+
  coord_flip()

DotPlot(macrophages_wt_infected, features = mhc_2_macs, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('MHC-2 mac markers')+
  coord_flip()

DotPlot(macrophages_wt_infected, features = M_lps_ifng_macs, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('LPS Ifng (classical activation) mac markers')+
  coord_flip()

DotPlot(macrophages_wt_infected, features = M_il10_macs, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('Il10 (M2c, tissue remodeling) mac markers')+
  coord_flip()

DotPlot(macrophages_wt_infected, features = M_ic_macs, group.by = 'Timepoint', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5))+
  ggtitle('Ic mac markers')+
  coord_flip()

wt_cerebrum_macrophages$time_treatment <- factor(ifelse(wt_cerebrum_macrophages$Treatment == 'PBS', 'PBS', 
                                                 paste(wt_cerebrum_macrophages$Timepoint, wt_cerebrum_macrophages$Treatment, sep = '_')),
                                                 levels = c('PBS', 'Day 3_rLGTV', 'Day 4_rLGTV', 'Day 5_rLGTV'))

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/mac_mhc2_dotplot.pdf", width = 7, height = 6)
DotPlot(wt_cerebrum_macrophages, features = mhc_2_macs, group.by = 'time_treatment', scale = FALSE) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))+
  ggtitle('mhc-2 mac markers')+
  coord_flip()+
  xlab('')+
  ylab('')+
  scale_color_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1),
                       name = 'Average Expression')
dev.off()
#Feature plot genes
#Removing genes with no expression
plotList_il4 <- lapply(M_il4_macs[!M_il4_macs %in% c('Retnla', 'Alox15', 'Ccl17')], featurePlotLight, data = wt_cerebrum_macrophages, 
                   reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_il4, common.legend = TRUE, legend = 'right'))

plotList_lps <- lapply(M_lps_ifng_macs[!M_lps_ifng_macs %in% c('Nfkblz', 'Marco', 'Cxcl11')], featurePlotLight, data = wt_cerebrum_macrophages, 
                       reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_lps, common.legend = TRUE, legend = 'right'))

plotList_mhc <- lapply(mhc_2_macs, featurePlotLight, data = macrophages_wt_infected, 
                       reduction_choice = 'wt.infected.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_mhc, common.legend = TRUE, legend = 'right'))

plotList_il10 <- lapply(M_il10_macs[!M_il10_macs %in% c('Marco')], featurePlotLight, data = wt_cerebrum_macrophages, 
                       reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_il10, common.legend = TRUE, legend = 'right'))


plotList_ic <- lapply(M_ic_macs, featurePlotLight, data = wt_cerebrum_macrophages, 
                        reduction_choice = 'wt.cerebrum.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_ic, common.legend = TRUE, legend = 'right'))

#Look at functional differences between seurat clusters
#Examine what separates day 5 from other timepoints
macro_markers <- FindAllMarkers(macrophages_wt_infected, group.by = 'seurat_clusters', only.pos = TRUE)
macro_markers_up <- dplyr::filter(macro_markers, avg_log2FC > 1 & p_val_adj < 0.01)

macro_markers_up %>% write.csv(file ='~/Documents/ÖverbyLab/data/gal3/deg_lists/macro_subcluster_markers.csv', 
                               quote = FALSE)

cluster0_paths <- gprofiler2::gost(query = macro_markers_up[macro_markers_up$cluster == 3,]$gene, organism = 'mmusculus', evcodes = TRUE)
cluster0_paths$result[1,]

FeaturePlot(wt_cerebrum_macrophages, features = c('Lyz2') , reduction = 'wt.cerebrum.mac.umap')

#Macrophage scores from https://link.springer.com/article/10.1186/s12974-016-0581-z
macrophage_subset_markers <- list(M1_signature = c('Tnf', 'Il1b', 'Il6', 'Il12a', 'Il23a', 'Il27', 'Nos2', 'Ido1', 'Irf5', 'Nfkblz',
                                                   'Socs1', 'Marco', 'Cd80', 'Cd86', 'Cd274', 'C1d', 'C1qa', 'C1qb', 'C1qbp', 'C1qc',
                                                   'C1qtnf1', 'C3', 'C3ar1', 'C5ar1', 'Itgb2', 'Ccl2', 'Ccl3', 'Ccl4', 'Ccl5', 'Cxcl9',
                                                   'Cxcl10', 'Cxcl11', 'Cxcl16', 'Ccr7'),
                                  Il4_alt_signature = c('Arg1', 'Mrc1', 'Chil3', 'Tgm2', 'Il1rn', 'Msr1', 'Pdcd1lg2', 'Cd209a', 'Clec10a', 'Retnla', 'Alox15',
                                                                     'Socs2', 'Irf4', 'Ppard', 'Pparg', 'Ccl17', 'Ccl24'),
                                  Il10_M2c_signature = c('Il10', 'Il4ra', 'Tgfb1', 'Nfil3', 'Sbno2', 'Socs3', 'Fcgr1', 'Fcgr2b', 'Fcgr3', 'Marco',
                                                         'Cxcl13'),
                                  mhc2_sig = c('H2-Aa', 'H2-Ab1', 'H2-DMa', 'H2-DMb1', 'H2-DMb2', 'H2-Eb1'))

#Set maxrank to median number of genes per their docs
median_genes <- round(median(macrophages_wt_infected$nFeature_RNA))
macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, features = macrophage_subset_markers, maxRank=median_genes)
macrophages_wt_infected <- AddModuleScore(macrophages_wt_infected, features = list(macrophage_subset_markers$M1_signature), name = 'm1_seurat_test')

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/M1_mac_score.pdf", width = 7, height = 6)
VlnPlot(macrophages_wt_infected, features = 'M1_signature_UCell', group.by = 'Timepoint', pt.size = 0, cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  ggtitle('Classical Activation Score')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.4))+
  xlab('')
dev.off()

#Statistically compare
kruskal.test(M1_signature_UCell ~ Timepoint, data = macrophages_wt_infected[[]])
dunn_test(macrophages_wt_infected[[]], M1_signature_UCell ~ Timepoint, p.adjust.method = "holm", detailed = TRUE)

FeaturePlot(macrophages_wt_infected, features = 'M1_signature_UCell', reduction = 'wt.infected.mac.umap')
FeaturePlot(macrophages_wt_infected, features = 'Il4_alt_signature_UCell', reduction = 'wt.infected.mac.umap')

#Dotplot for classical activation
#Get gene order
gene_order_plot <- DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$M1_signature, group.by = 'Timepoint', scale = FALSE)$data %>% 
  dplyr::filter(id != 'Day 4') %>% 
  mutate(time_change = avg.exp.scaled - avg.exp.scaled[id == 'Day 3']) %>% 
  dplyr::arrange(desc(time_change)) %>% 
  dplyr::filter(id == 'Day 5') %>% 
  dplyr::pull(features.plot)

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/M1_mac_dotplot.pdf", width = 6, height = 7)
DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$M1_signature, group.by = 'Timepoint', scale = FALSE)$data %>% 
  dplyr::mutate(features.plot = factor(features.plot, levels = rev(gene_order_plot))) %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  ggtitle('Pro-inflammatory')+
  ylab('')+
  xlab('')
dev.off()

#M2 score
pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/M2_mac_score.pdf", width = 7, height = 6)
VlnPlot(macrophages_wt_infected, features = 'Il4_alt_signature_UCell', group.by = 'Timepoint', pt.size = 0, cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.4))+
  ggtitle('Alternate Activation Score')
dev.off()

#Statistically compare
kruskal.test(Il4_alt_signature_UCell ~ Timepoint, data = macrophages_wt_infected[[]])
dunn_test(macrophages_wt_infected[[]], Il4_alt_signature_UCell ~ Timepoint, p.adjust.method = "holm", detailed = FALSE)

#Dotplot for anti inflammatory genes
#Get gene order
gene_order_plot_anti <- DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$Il4_alt_signature, group.by = 'Timepoint', scale = FALSE)$data %>% 
  dplyr::filter(id != 'Day 4') %>% 
  mutate(time_change = avg.exp.scaled - avg.exp.scaled[id == 'Day 3']) %>% 
  dplyr::arrange(desc(time_change)) %>% 
  dplyr::filter(id == 'Day 5') %>% 
  dplyr::pull(features.plot)

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/Anti_inflammatory_mac_dotplot.pdf", width = 6, height = 6)
DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$Il4_alt_signature, group.by = 'Timepoint', scale = FALSE)$data %>% 
  dplyr::mutate(features.plot = factor(features.plot, levels = rev(gene_order_plot_anti))) %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  ggtitle('Anti-inflammatory')+
  ylab('')+
  xlab('')
dev.off()


pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/M2C_mac_score.pdf", width = 7, height = 6)
VlnPlot(macrophages_wt_infected, features = 'Il10_M2c_signature_UCell', group.by = 'Timepoint', pt.size = 0,  cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.4))+
  ggtitle('M2c Score')
dev.off()

#Statistically compare
kruskal.test(Il10_M2c_signature_UCell ~ Timepoint, data = macrophages_wt_infected[[]])
dunn_test(macrophages_wt_infected[[]], Il10_M2c_signature_UCell ~ Timepoint, p.adjust.method = "holm", detailed = FALSE)

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/Mhc2_mac_score.pdf", width = 7, height = 6)
VlnPlot(macrophages_wt_infected, features = 'mhc2_sig_UCell', group.by = 'Timepoint', pt.size = 0,  cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.8))+
  ggtitle('Mh2c Score')

#Dotplot for m2c genes
#Get gene order
gene_order_plot_m2c <- DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$Il10_M2c_signature, group.by = 'Timepoint', scale = FALSE)$data %>% 
  dplyr::filter(id != 'Day 4') %>% 
  mutate(time_change = avg.exp.scaled - avg.exp.scaled[id == 'Day 3']) %>% 
  dplyr::arrange(desc(time_change)) %>% 
  dplyr::filter(id == 'Day 5') %>% 
  dplyr::pull(features.plot)

pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/m2c_mac_dotplot.pdf", width = 6, height = 6)
DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$Il10_M2c_signature, group.by = 'Timepoint', scale = FALSE)$data %>% 
  dplyr::mutate(features.plot = factor(features.plot, levels = rev(gene_order_plot_m2c))) %>% 
  ggplot(aes(x = id, y = features.plot, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  ggtitle('M2c tissue repair')+
  ylab('')+
  xlab('')
dev.off()

#check m(ic) sig from paper
DotPlot(macrophages_wt_infected, features = c('Il10', 'Il6', 'Nos2', 'Ccl1', 'Ccl20', 'Cxcl3', 'Cxcl13'), group.by = 'Timepoint')

#How are classic and alternative activation related
pdf("~/Documents/ÖverbyLab/scPlots/galectin3_proj/M1_vs_M2_scores.pdf", width = 7, height = 6)
ggplot(macrophages_wt_infected[[]], aes (x = M1_signature_UCell, y = Il4_alt_signature_UCell))+
  geom_point(alpha = 0.8, aes(color = Timepoint))+
  geom_smooth(method = 'lm', se = FALSE, color = 'black')+
  xlab('M1 Signature')+
  ylab('M2 Signature')+
  xlim(c(0,0.38))+
  ylim(c(0,0.38))+
  scale_colour_manual(values =c("#292270","#166DF0", "#6DC3F8"))
dev.off()

#Which genes are exprssed from each group
DotPlot(macrophages_wt_infected, features = macrophage_subset_markers$M1_signature, group.by = 'Timepoint', scale = FALSE)+
  coord_flip()

#Smoothed featureplot
mac_m1_knn <- SmoothKNN(macrophages_wt_infected, signature.names = 'M1_signature_UCell', reduction = "pca")
FeaturePlot(mac_m1_knn, features = 'M1_signature_UCell_kNN', reduction = 'wt.infected.mac.umap')




# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#### Try to distinguish macrophage origin based on https://www.nature.com/articles/s41590-026-02457-y#Sec7 ####
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#Genes upregulated in sdcam2 / suspected to come from infiltrating cells
plotList_mhc <- lapply(c(mhc_2_macs, 'H2-D1','Cd74', 'Fxyd5', 'Lgals3', 'Ccr2'), featurePlotLight, data = macrophages_wt_infected, 
                       reduction_choice = 'wt.infected.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_mhc, common.legend = TRUE, legend = 'right'))

DotPlot(macrophages_wt_infected, features = c(mhc_2_macs, 'Cd74', 'Fxyd5', 'Lgals3', 'Ccr2'), group.by = 'Timepoint', scale = FALSE)+
  coord_flip()

#Genes upregulated in other sdcam groups, indicative of CAMs
plotList_sdcam1 <- lapply(c('Mrc1', 'Pf4', 'Lyve1', 'Folr2', 'Cd163',
                            'Stab1', 'P2rx7', 'Pf4', 'C4b', 'Colec12'), featurePlotLight, data = macrophages_wt_infected, 
                       reduction_choice = 'wt.infected.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_sdcam1, common.legend = TRUE, legend = 'right'))

#repopulating had high tnf and chemokines
plotList_repop <- lapply(c('Tnf' , 'Ccl3', 'Ccl4', 'Ccl6', 'Ccl7',
                            'Ccl9'), featurePlotLight, data = macrophages_wt_infected, 
                          reduction_choice = 'wt.infected.mac.umap', maxLim = 6)
do.call(ggarrange, c(plotList_repop, common.legend = TRUE, legend = 'right'))

#Genes showed to be up after depletion in fig 5
deplet_up <- lapply(c('Il2rg' , 'Ccr5', 'Batf3', 'Il1b', 'Cxcl14',
                           'Slc15a3'), featurePlotLight, data = macrophages_wt_infected, 
                         reduction_choice = 'wt.infected.mac.umap', maxLim = 4)
do.call(ggarrange, c(deplet_up, common.legend = TRUE, legend = 'right'))

#Genes showed to be down after depletion in fig 5
deplet_down <- lapply(c('Spats2l' , 'Slc7a15', 'Ptprk',  'Il12rb2', 'Frs3'), featurePlotLight, data = macrophages_wt_infected, 
                    reduction_choice = 'wt.infected.mac.umap', maxLim = 6)
do.call(ggarrange, c(deplet_down, common.legend = TRUE, legend = 'right'))

#Typical sdCAM markers. C4b mapping where mrc1 maps as well
sdcam_markers <- lapply(c('Cd163' , 'Lyve1', 'C4b'), featurePlotLight, data = macrophages_wt_infected, 
                      reduction_choice = 'wt.infected.mac.umap', maxLim = 3)
do.call(ggarrange, c(sdcam_markers, common.legend = TRUE, legend = 'right'))

#HSV gene list
hsv_gene_list <- read_csv("~/Documents/ÖverbyLab/for_anna_plots/hsv_gene_list.csv")


#Lgals3 and f480
wt_cerebrum_macrophages$Lgals3 = FetchData(wt_cerebrum_macrophages, vars = 'rna_Lgals3', layer = 'counts')
wt_cerebrum_macrophages$Adgre1 = FetchData(wt_cerebrum_macrophages, vars = 'rna_Adgre1', layer = 'counts')
wt_cerebrum_macrophages$cd45 = FetchData(wt_cerebrum_macrophages, vars = 'rna_Ptprc', layer = 'counts')
table(wt_cerebrum_macrophages$Lgals3>0, wt_cerebrum_macrophages$Adgre1>0 )
wt_cerebrum_macrophages[[]] <- wt_cerebrum_macrophages[[]] %>% mutate(Lgals_Adgre_both = 
                                                                        case_when(Lgals3 > 0 & Adgre1> 0 ~ 'Both',
                                                                                  Lgals3 > 0 & Adgre1 == 0 ~ 'Lgals3',
                                                                                  Lgals3 == 0 & Adgre1 > 0 ~ 'Adgre1',
                                                                                  Lgals3 == 0 & Adgre1 == 0 ~ 'Neither'))


wt_cerebrum_macrophages[[]] <- wt_cerebrum_macrophages[[]] %>% mutate(Lgals_cd45_both = 
                                                                        case_when(Lgals3 > 0 & cd45> 0 ~ 'Both',
                                                                                  Lgals3 > 0 & cd45 == 0 ~ 'Lgals3',
                                                                                  Lgals3 == 0 & cd45 > 0 ~ 'Cd45',
                                                                                  Lgals3 == 0 & cd45 == 0 ~ 'Neither'))

table(wt_cerebrum_macrophages$Lgals_Adgre_both, wt_cerebrum_macrophages$time_treatment) %>% 
  as.data.frame() %>% 
  dplyr::group_by(Var2) %>% 
  dplyr::mutate(percent = Freq / sum(Freq)) 

table(wt_cerebrum_macrophages$Lgals_cd45_both, wt_cerebrum_macrophages$time_treatment) %>% 
  as.data.frame() %>% 
  dplyr::group_by(Var2) %>% 
  dplyr::mutate(percent = Freq / sum(Freq)) 

#Now just infected macrophages
macrophages_wt_infected$Lgals3 = FetchData(macrophages_wt_infected, vars = 'rna_Lgals3', layer = 'counts')
macrophages_wt_infected$Adgre1 = FetchData(macrophages_wt_infected, vars = 'rna_Adgre1', layer = 'counts')
macrophages_wt_infected$cd45 = FetchData(macrophages_wt_infected, vars = 'rna_Ptprc', layer = 'counts')
table(macrophages_wt_infected$Lgals3>0, macrophages_wt_infected$Adgre1>0 )
macrophages_wt_infected[[]] <- macrophages_wt_infected[[]] %>% mutate(Lgals_Adgre_both = 
                                                                        case_when(Lgals3 > 0 & Adgre1> 0 ~ 'Both',
                                                                                  Lgals3 > 0 & Adgre1 == 0 ~ 'Lgals3',
                                                                                  Lgals3 == 0 & Adgre1 > 0 ~ 'Adgre1',
                                                                                  Lgals3 == 0 & Adgre1 == 0 ~ 'Neither'))

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/lgals_f480_umap.pdf', width = 5, height = 5)
DimPlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', label = FALSE, group.by = 'Lgals_Adgre_both',
        label.size = 6, cols = c('#1CA9FB', '#FC5C5C', '#65BD40', '#BEBEBE'))+
  ggtitle('WT infected Macrophages')+
  xlab('')+
  ylab('')
dev.off()

macrophages_wt_infected[[]] <- macrophages_wt_infected[[]] %>% mutate(Lgals_cd45_both = 
                                                                        case_when(Lgals3 > 0 & cd45 > 0 ~ 'Both',
                                                                                  Lgals3 > 0 & cd45 == 0 ~ 'Lgals3',
                                                                                  Lgals3 == 0 & cd45 > 0 ~ 'cd45',
                                                                                  Lgals3 == 0 & cd45 == 0 ~ 'Neither'))

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/lgals_cd45_umap.pdf', width = 5, height = 5)
DimPlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', label = FALSE, group.by = 'Lgals_cd45_both',
        label.size = 6, cols = c('#1CA9FB', '#FC5C5C', '#65BD40', '#BEBEBE'))+
  ggtitle('WT infected Macrophages')+
  xlab('')+
  ylab('')
dev.off()

#Percent of day 5 infiltrating cells that are macrophages
wt_cerebrum_day5_inf = subset(wt_cerebrum_day5, Treatment == 'rLGTV' & manualAnnotation %in% 
                                c('B Cells', 'Granulocytes', 'Macrophage/Monocytes', 
                                  'Nk cells', 'T cells'))

table(wt_cerebrum_day5_inf$manualAnnotation) / sum(table(wt_cerebrum_day5_inf$manualAnnotation))


# - - - - - - - - - - - - 
#### Hypoxia scores ####
# - - - - - - - - - - - - 


#We assume almost all macrophages are gal3, even if not detected in single-cell
#Compare macropahges to all other celltypes

#Get hypoxia gene lists
all_gene_sets <- msigdbr(species = "Mus musculus", db_species = "MM")

mouse_gene_sets <- all_gene_sets %>%
  split(x = .$gene_symbol, f = .$gs_name)

hypoxia_markers <- mouse_gene_sets$HALLMARK_HYPOXIA
type1_int <- mouse_gene_sets$HALLMARK_INTERFERON_ALPHA_RESPONSE
type2_int <- mouse_gene_sets$HALLMARK_INTERFERON_GAMMA_RESPONSE

#Buffa genes from https://pmc.ncbi.nlm.nih.gov/articles/PMC2816644/#sec12
#Common genes from https://www.cell.com/cell-genomics/fulltext/S2666-979X(25)00020-5
sigs <- list(hallmark = hypoxia_markers,
             buffa = c("Vegfa","Slc2a1","Pgam1","Eno1","Ldha","Tpi1","P4ha1","Mrps17",
                       "Cdkn3","Adm","Ndrg1","Tubb6","Aldoa","Mif","Acot7"),
             common = c('Ndrg1', 'Vegfa', 'Pgk1', 'P4ha1', 'Bnip3l', 'Ddit4', 
                        'Adm', 'Slc2a1', 'Pdk1', 'Bnip3', 'Aldoc'),
             type1_ifn = type1_int,
             type2_ifn = type2_int)

#Will just look at macro/micro cells from infected samples for now
wt_cerebrum_infected_mm = subset(wt_cerebrum, Treatment == 'rLGTV' &
                                   manualAnnotation %in% c('Macrophage/Monocytes', 'Microglia'))

#Find appropriate max rank for ucell
VlnPlot(wt_cerebrum_infected_mm, features="nFeature_RNA", group.by = 'manualAnnotation', pt.size = 0, log = TRUE)

wt_cerebrum_infected_mm <- AddModuleScore_UCell(wt_cerebrum_infected_mm, features = sigs, assay = "RNA", 
                                                maxRank = 1000, ncores = 4)

vp1_wt <- VlnPlot(wt_cerebrum_infected_mm, features = c("hallmark_UCell"),
               group.by = "manualAnnotation", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  ggtitle('Hallmark hypoxia score')

vp2_wt <- VlnPlot(wt_cerebrum_infected_mm, features = c("buffa_UCell"),
               group.by = "manualAnnotation", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  ggtitle('Buffa hypoxia score')

vp3_wt <- VlnPlot(wt_cerebrum_infected_mm, features = c("common_UCell"),
               group.by = "manualAnnotation", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  ggtitle('Harris common hypoxia score')


pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/macro_hypoxia/infected_hypoxia_score_violins_mac_mic.pdf', height = 7, width = 10)
grid.arrange(vp1_wt, vp2_wt, vp3_wt,  ncol=2)
dev.off()

#CHeck ifn related markers too
VlnPlot(wt_cerebrum_infected_mm, features = c("type1_ifn_UCell"),
        group.by = "manualAnnotation", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  ggtitle('type 1 ifn isgs')

VlnPlot(wt_cerebrum_infected_mm, features = c("type2_ifn_UCell"),
        group.by = "manualAnnotation", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  ggtitle('type 2 ifn isgs')

#Markers between micro and macro
mm_markers <- FindMarkers(wt_cerebrum_infected_mm, group.by = 'manualAnnotation', ident.1 = 'Macrophage/Monocytes', test.use = 'MAST')

mm_no_na <- mm_markers[hypoxia_markers,] %>% 
  dplyr::filter(!is.na(pct.1)) %>% 
  dplyr::arrange(p_val_adj) %>% 
  dplyr::mutate(color = ifelse(p_val_adj < 0.05 & abs(avg_log2FC) > 1, yes = 'red', no = 'black')) %>% 
  dplyr::mutate(p_val_adj = ifelse(p_val_adj == 0, yes = 1e-323, no = p_val_adj)) %>% #Replace 0 with smallest value it will allow
  rownames_to_column(var = 'gene')

ggplot(mm_no_na, aes(x = avg_log2FC, y = -log10(p_val_adj), color = color))+
  geom_point()+
  geom_vline(xintercept = -1, linetype = 'dotted')+
  geom_vline(xintercept = 1, linetype = 'dotted')+
  geom_hline(yintercept = -log10(0.05), linetype = 'dotted')+
  scale_color_manual(values = c('black', 'red'))+
  theme_classic()+
  theme(legend.position = 'none')+
  ggtitle('')+
  geom_text_repel(aes(label=ifelse(color == 'red', yes = gene, no = '')), max.overlaps = 20)

#Will do sae analysis with infected macrophages, since they are most macs anyways and will make things more comprable
macrophages_wt_infected$gal3_exp <- macrophages_wt_infected[['RNA']]$data['Lgals3',] > 0


macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, features = sigs, assay = "RNA", 
                            maxRank = 1000, ncores = 4)

vp1 <- VlnPlot(macrophages_wt_infected, features = c("hallmark_UCell"),
        group.by = "gal3_exp", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  ggtitle('Infected macrophage hypoxia by gal3')+
  scale_x_discrete(labels = c('Gal3-', 'Gal3+'))+
  ggtitle('Hallmark hypoxia score')

vp2 <- VlnPlot(macrophages_wt_infected, features = c("buffa_UCell"),
        group.by = "gal3_exp", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  scale_x_discrete(labels = c('Gal3-', 'Gal3+'))+
  ggtitle('Buffa hypoxia score')

vp3 <- VlnPlot(macrophages_wt_infected, features = c("common_UCell"),
               group.by = "gal3_exp", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)+
  scale_x_discrete(labels = c('Gal3-', 'Gal3+'))+
  ggtitle('Harris common hypoxia score')


pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/macro_hypoxia/infected_hypoxia_score_violins.pdf', height = 7, width = 10)
grid.arrange(vp1, vp2, vp3,  ncol=2)
dev.off()

VlnPlot(macrophages_wt_infected, features = c("type1_ifn_UCell"),
        group.by = "gal3_exp", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)

VlnPlot(macrophages_wt_infected, features = c("type2_ifn_UCell"),
        group.by = "gal3_exp", pt.size = 0)+
  geom_boxplot(fill = 'white', width = 0.3)

summary(lm(hallmark_UCell ~ gal3_exp + type1_ifn_UCell + type2_ifn_UCell +
             Timepoint, data = macrophages_wt_infected[[]]))

#Check hypoxia results using gsea run earlier in script
result.gsea.gal3 <- irGSEA.integrate(object = macrophages_wt_infected, 
                                group.by = "gal3_exp", 
                                metadata = NULL, col.name = NULL,
                                method = c("AUCell","UCell","singscore",
                                           "ssgsea", "JASMINE", "viper"))

result.gsea.gal3$RRA %>% dplyr::arrange(pvalue)

result.gsea.gal3$RRA[grep('hypoxia', result.gsea.gal3$RRA$Name, ignore.case = TRUE),]

#Which genes are driving hypoxia signal
hypoxia_markers
gal3_markers <- FindMarkers(macrophages_wt_infected, group.by = 'gal3_exp', ident.1 = 'TRUE', test.use = 'MAST')
gal3_no_na <- gal3_markers[hypoxia_markers,] %>% 
  dplyr::filter(!is.na(pct.1)) %>% 
  dplyr::arrange(p_val_adj) %>% 
  dplyr::mutate(color = ifelse(p_val_adj < 0.05 & abs(avg_log2FC) > 1, yes = 'red', no = 'black')) %>% 
  rownames_to_column(var = 'gene')

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/macro_hypoxia/infected_hallmark_hypoxia_genes.pdf', height = 6, width = 8)
ggplot(gal3_no_na, aes(x = avg_log2FC, y = -log10(p_val_adj), color = color))+
  geom_point()+
  geom_vline(xintercept = -1, linetype = 'dotted')+
  geom_vline(xintercept = 1, linetype = 'dotted')+
  geom_hline(yintercept = -log10(0.05), linetype = 'dotted')+
  scale_color_manual(values = c('black', 'red'))+
  theme_classic()+
  theme(legend.position = 'none')+
  ggtitle('Hallmark hypoxia genes. Gal3+ vs Gal3- inefcted Macs')+
  geom_text(aes(label=ifelse(color == 'red', yes = gene, no = '')),hjust=0,vjust=0)
dev.off()

gal3_markers[hypoxia_markers,] %>% 
  dplyr::filter(abs(avg_log2FC) > 1 & p_val_adj < 0.01) %>% 
  dplyr::arrange(p_val_adj)

#Dotplot of gal3 edxpression level vs hallmark hypoxia score
gal3_levels <-  macrophages_wt_infected[['RNA']]$data['Lgals3',]
hallmark_hypoxia <- macrophages_wt_infected$hallmark_UCell

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/macro_hypoxia/gal3_vs_hypoxia_dot.pdf', height = 6, width = 8)
data.frame(gal3 = gal3_levels, hypoxia = hallmark_hypoxia) %>% 
  ggplot(aes(x = gal3, y = hypoxia))+
  geom_point()+
  geom_smooth(method = 'lm', se = FALSE, color = '#D14545')+
  ylab('Hallmark hypoxia score')+
  theme_classic()
dev.off()


# - - - - - - - - - - - - - - - - -
#### Final supplementary plots ####
# - - - - - - - - - - - - - - - - -


#Gal3 and monocyte identity plots
DotPlot(macrophages_wt_infected, features = c('Lgals3', 'Ptprc', 'Lyz2', 'S100a8', 'Sell', 'Adgre1'), scale = FALSE)+
  scale_color_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.2, 0.5, 1))+
  coord_flip()

DotPlot(macrophages_wt_infected, features = c('Lgals3', 'Ptprc', 'Lyz2', 'S100a8', 'Sell', 'Adgre1'), scale = FALSE,
        group.by = 'Timepoint')+
  scale_color_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                        values = c(0, 0.2, 0.5, 1))+
  coord_flip()

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/cluster_time_props.pdf', width = 7, height = 6)
macrophages_wt_infected[[]] %>% dplyr::group_by(Timepoint, seurat_clusters) %>% 
  dplyr::summarise(total_cells = n()) %>%
  dplyr::group_by(seurat_clusters) %>% 
  mutate(prop = total_cells/sum(total_cells)) %>% 
  ggplot(aes(x = seurat_clusters, y = prop, fill = Timepoint))+
  geom_bar(stat = 'identity', position = 'stack')+
  theme_classic()+
  scale_fill_manual(values = c("#292270","#166DF0", "#6DC3F8"))+
  ylab('Proportion')+
  xlab('')+
  theme(text = element_text(size = 18))
dev.off()

macrophages_wt_infected[[]] %>% dplyr::group_by(Timepoint, seurat_clusters) %>% 
  dplyr::summarise(total_cells = n()) %>%
  dplyr::group_by(seurat_clusters) %>% 
  mutate(prop = total_cells/sum(total_cells)) %>% 
  dplyr::arrange(seurat_clusters) %>% 
  write.csv('~/Documents/ÖverbyLab/data/gal3/gal3_source_data_csvs/fig8F_dat.csv', quote = FALSE, row.names = FALSE)

#plot clusters for reference
pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/macro_umap_clusters.pdf', width = 6, height = 6)
DimPlot(macrophages_wt_infected, cols = newCols, reduction = 'wt.infected.mac.umap', label.size = 8)+
  ggtitle('WT Cerebrum Macrophages')+
  xlab('UMAP 1')+
  ylab('UMAP 2')+
  theme(legend.text=element_text(size=16),
        plot.title = element_text(size = 22))
dev.off()

macrophages_wt_infected[[]] %>% dplyr::group_by(Timepoint, seurat_clusters) %>% 
  dplyr::summarise(total = n()) 

top_macro_markers <- macro_markers %>% as.data.frame() %>% dplyr::filter(avg_log2FC > 1 & p_val_adj < 0.01) %>% 
  dplyr::group_by(cluster) %>% dplyr::slice_head(n = 3) 

top_marker_exp <- DotPlot(macrophages_wt_infected, top_macro_markers$gene, scale = FALSE)$data 
top_marker_exp$id <- factor(top_marker_exp$id, levels = seq(10, 0))

top_marker_exp %>% ggplot(aes(x = features.plot, y = id, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 75, hjust = 1))+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))

FeaturePlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', features = 'Arhgap24')

#Plot custom gene list to show macrophage activation
macro_gene_list <- c('Nos2', 'Arhgap24', 'Fbxl5',  'H2-Ab1', 'H2-Eb1', 'Vcan', 'Lyz2', 'Flt3', 'Cacnb3',
                    'Adgre4', 'Sall1', 'Mrc1', 'C1qa', 'Lgals3', 'Adgre1')

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/cluster_markers.pdf', width = 8, height = 5)
DotPlot(macrophages_wt_infected, macro_gene_list, scale = FALSE)$data  %>% 
  dplyr::mutate(cluster = factor(id, levels = seq(10,0))) %>% 
  ggplot(aes(x = features.plot, y = cluster, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 18))+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  scale_size(range = c(0, 7))+
  ylab('Cluster')+
  xlab('')
dev.off()

DotPlot(macrophages_wt_infected, macro_gene_list, scale = FALSE)$data %>% 
  dplyr::arrange(features.plot) %>% 
  write.csv('~/Documents/ÖverbyLab/data/gal3/gal3_source_data_csvs/fig8g_dat.csv', row.names = FALSE, quote = FALSE)

#Plot custom gene list for perivascular macrophages
#pf4 marker https://www.jci.org/articles/view/180904
#markers https://www.nature.com/articles/s41467-022-35166-9
#markers https://www.nature.com/articles/s41419-025-07592-2
#Table 1 here has good list for markers https://academic.oup.com/brain/article/147/1/39/7267457

perivascular_gene_list <- c('Lyve1', 'Mrc1', 'Pf4', 'Cd163')

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/perivascular_markers.pdf', width = 5, height = 5)
DotPlot(macrophages_wt_infected, perivascular_gene_list, scale = FALSE)$data  %>% 
  dplyr::mutate(cluster = factor(id, levels = seq(10,0))) %>% 
  ggplot(aes(x = features.plot, y = cluster, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 18))+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  scale_size(range = c(0, 7))+
  ylab('Cluster')+
  xlab('')
dev.off()

custom_clusters_inf <- macrophages_wt_infected[[]][c('seurat_clusters')] %>% rownames_to_column(var = 'cell_label')
colnames(custom_clusters_inf)[[2]] = 'custom_clusters'

wt_cerebrum_macrophages_meta <- wt_cerebrum_macrophages[[]] %>% rownames_to_column(var = 'cell_label') %>% 
  dplyr::left_join(custom_clusters_inf, by = 'cell_label') %>% 
  dplyr::mutate(custom_clusters = as.character(custom_clusters)) %>% 
  dplyr::mutate(custom_clusters = ifelse(Treatment == 'PBS', yes = 'mock', no = custom_clusters)) %>% 
  dplyr::mutate(custom_clusters = factor(custom_clusters, levels = c('0', '1', '2', '3', '4', '5', '6', '7', '8',
                                                                     '9', '10', 'mock')))
wt_cerebrum_macrophages[[]] <- wt_cerebrum_macrophages_meta

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/perivascular_markers_with_mock.pdf', height = 6, width = 5)
DotPlot(wt_cerebrum_macrophages, c(perivascular_gene_list, 'Adgre1', 'Lgals3'), scale = FALSE, group.by = 'custom_clusters')$data  %>% 
  dplyr::mutate(cluster = c(factor(id, levels = rev(c('0', '1', '2', '3', '4', '5', '6', '7', '8',
                                                  '9', '10', 'mock'))))) %>% 
  ggplot(aes(x = features.plot, y = cluster, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 18))+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  scale_size(range = c(0, 7))+
  ylab('Cluster')+
  xlab('')
dev.off()

DotPlot(wt_cerebrum_macrophages, c(perivascular_gene_list, 'Adgre1', 'Lgals3'), scale = FALSE, group.by = 'custom_clusters')$data  %>% 
  dplyr::mutate(cluster = c(factor(id, levels = rev(c('0', '1', '2', '3', '4', '5', '6', '7', '8',
                                                      '9', '10', 'mock'))))) %>% 
  dplyr::arrange(features.plot, id) %>% 
  write.csv('~/Documents/ÖverbyLab/data/gal3/gal3_source_data_csvs/fig8h_dat.csv', row.names = FALSE, quote = FALSE)

wt_cerebrum_macrophages[[]] <- wt_cerebrum_macrophages[[]] %>% 
  dplyr::mutate(custom_clusters_collapsed = case_when(custom_clusters %in% c('0', '1', '2', '3',
                                                                             '4', '5', '6', '7', 
                                                                             '8', '9')~ 'non_pvm',
                                                      custom_clusters == '10' ~ 'PVM',
                                                      custom_clusters == 'mock' ~ 'mock'))

mock_pvm_markers <- FindMarkers(wt_cerebrum_macrophages, group.by = 'custom_clusters_collapsed', ident.1 = 'mock',
                                   ident.2 = 'non_pvm',
                                   test.use = 'MAST')

pvm_markers <- FindMarkers(wt_cerebrum_macrophages, group.by = 'custom_clusters_collapsed', ident.1 = 'PVM',
                                ident.2 = 'non_pvm',
                                test.use = 'MAST')

pvm_vs_mock_markers <- FindMarkers(wt_cerebrum_macrophages, group.by = 'custom_clusters_collapsed', ident.1 = 'PVM',
                           ident.2 = 'mock',
                           test.use = 'MAST')


mock_pvm_markers[perivascular_gene_list,]
pvm_markers[perivascular_gene_list,]
pvm_vs_mock_markers

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/pvm_infected_markers.pdf', width = 7, height = 6)
DotPlot(wt_cerebrum_macrophages, features = c('Ifit2', 'Iigp1', 'Pde7b', 'Ddx60', 'Ifit3', 'Rsad2'), 
        group.by = 'custom_clusters_collapsed', scale = FALSE)$data %>% 
  ggplot(aes(x = id, y = features.plot, fill = avg.exp.scaled, size = pct.exp))+
  geom_point(pch = 21)+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  theme_classic()+
  ylab('')+
  xlab('')+ 
  scale_x_discrete(labels= c('Mock', 'Non-PVM infected', 'PVM infected'))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 20))
dev.off()

#Check pseudobulk
pseudo_macro <- AggregateExpression(wt_cerebrum_macrophages, assays = "RNA", return.seurat = T, 
                                   group.by = c("custom_clusters_collapsed", "orig.ident"))

pseudo_macro$custom_clusters_collapsed <- factor(pseudo_macro$custom_clusters_collapsed, levels = c('non-pvm', 'mock', 'PVM'))

dds <- DESeqDataSetFromMatrix(countData = pseudo_macro[['RNA']]$counts,
                              colData = pseudo_macro[[]],
                              design = ~ custom_clusters_collapsed)
dds <- DESeq(dds)
resultsNames(dds)
results(dds, name = 'custom_clusters_collapsed_mock_vs_non.pvm')[perivascular_gene_list,]
results(dds, name = 'custom_clusters_collapsed_PVM_vs_non.pvm')[perivascular_gene_list,]

# - - - - - - - - - - - - - - 
#### Trajectory analysis ####
# - - - - - - - - - - - - - - 

macrophages_wt_infected_m <- as.cell_data_set(macrophages_wt_infected)
macrophages_wt_infected_m <- reduce_dimension(macrophages_wt_infected_m)
macrophages_wt_infected_m <- cluster_cells(macrophages_wt_infected_m)
macrophages_wt_infected_m <- learn_graph(macrophages_wt_infected_m, 
                                         learn_graph_control = list(minimal_branch_len=5))

plot_cells(macrophages_wt_infected_m, label_cell_groups = FALSE,  
           color_cells_by = "Timepoint")

#Plot pseudotime

# a helper function to identify the root principal points:
get_earliest_principal_node <- function(cds, seurat_clusters = 2){
  cell_ids <- which(colData(cds)[, "seurat_clusters"] == seurat_clusters)
  
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                              (which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}

macrophages_wt_infected_m <- order_cells(macrophages_wt_infected_m, 
                                         root_pr_nodes=get_earliest_principal_node(macrophages_wt_infected_m))

plot_cells(macrophages_wt_infected_m,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=TRUE,
           label_branch_points=FALSE,
           graph_label_size=3)

macrophages_wt_infected_m@int_colData@listData$reducedDims$UMAP <- macrophages_wt_infected@reductions$wt.infected.mac.umap@cell.embeddings

trajectory_plot <- plot_cells(macrophages_wt_infected_m,
           color_cells_by = "seurat_clusters",
           label_cell_groups=FALSE,
           label_leaves=TRUE,
           label_branch_points=FALSE,
           graph_label_size=5,
           cell_size = 0.6)+
  scale_color_manual(values = newCols)+
  theme(axis.ticks = element_blank(),
        axis.text = element_blank())+
  guides(color=guide_legend(override.aes=list(size=8)))

trajectory_plot$layers[[1]]$aes_params$colour <- 'transparent'

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/trajectory_clusters.pdf', height = 5, width = 6)
trajectory_plot
dev.off()

#Plot genes on same umap
rowData(macrophages_wt_infected_m)$gene_short_name <- rownames(macrophages_wt_infected_m)
plot_cells(macrophages_wt_infected_m,
           genes='Mrc1',
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

plot_cells(macrophages_wt_infected_m,
           genes='Cd74',
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

#DEGs that vary with pseudotime
pr_graph_test_res <- graph_test(macrophages_wt_infected_m, neighbor_graph="knn", cores=8)
pr_graph_test_res_sorted <- pr_graph_test_res  %>% dplyr::arrange(q_value, desc(morans_test_statistic))

pr_graph_test_res[macrophage_score_genes,]
pr_graph_test_res[select_monocyte_genes,]

lapply(head(pr_graph_test_res_sorted, n = 10)$gene_short_name, FUN = function(x){
  print(plot_cells(macrophages_wt_infected_m,
             genes=x,
             label_cell_groups=FALSE,
             show_trajectory_graph=FALSE))
})


# - - - - - - - - - - - - - - - - - - -
#### Infected macrophage singleR ####
# - - - - - - - - - - - - - - - - - - -

mouse_immune_celldex <- fetchReference("immgen", "2024-02-26")

macrophages_wt_infected_sce <- as.SingleCellExperiment(macrophages_wt_infected)

pred.macro <- SingleR(test = macrophages_wt_infected_sce, ref = mouse_immune_celldex,
                     labels = mouse_immune_celldex$label.main)

table(pred.macro$pruned.labels)

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/cell_label_confidence.pdf', height = 4, width = 5)
plotScoreHeatmap(pred.macro, 
                 clusters = macrophages_wt_infected$seurat_clusters,
                 order.by = 'clusters',
                 show.labels = FALSE,
                 cluster_rows = FALSE,
                 annotation_col = data.frame(Clusters = macrophages_wt_infected$seurat_clusters),
                 annotation_colors = list(Clusters = c('0' = newCols[[1]], '1' = newCols[[2]], '2' = newCols[[3]], 
                                                       '3' = newCols[[4]], '4' = newCols[[5]], '5' = newCols[[6]],
                                                       '6' = newCols[[7]], '7' = newCols[[8]], '8' = newCols[[9]],
                                                       '9' = newCols[[10]], '10' = newCols[[11]])))
dev.off()

macrophages_wt_infected$singleR_labels = pred.macro$pruned.labels

pdf('~/Documents/ÖverbyLab/scPlots/galectin3_proj/gal3_vs_f480_supp/ML_label_UMAP.pdf', width = 7, height = 6)
DimPlot(macrophages_wt_infected, cols = newCols,reduction = 'wt.infected.mac.umap', label.size = 8, group.by = 'singleR_labels')+
  ggtitle('')+
  xlab('UMAP 1')+
  ylab('UMAP 2')+
  theme(legend.text=element_text(size=16),
        plot.title = element_text(size = 22))
dev.off()

#Relabel cluster 7 macs as dendritic cells
dc_cells <- subset(macrophages_wt_infected, seurat_clusters == 7)


sum(macrophages_wt_infected[['RNA']]$data['Cacnb3',] > 0 | 
      macrophages_wt_infected[['RNA']]$data['Flt3',] > 0)

