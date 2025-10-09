
# ATRA responsive

#### set up, library, load data ####
DATA_FOLDER <- "/.../APL_histone_epigenetic/data/"

FIG_DIR <- "/.../APL_histone_epigenetic/figures/"

PRJ_PATH <- "/.../APL_histone_epigenetic/"

FUNCTION_PATH <- "FUNCTIONS_APL_PROJECT.R"

source(FUNCTION_PATH )
 
library(tidyverse)
library(GenomicRanges)
# library(ComplexHeatmap)
# library(circlize)

load(paste0(DATA_FOLDER, "description_15_chromStat.Rdata"))
load(paste0(DATA_FOLDER, "mergingDiffBindRes_APL_AML_NBM.RData"))
load(paste0(DATA_FOLDER, "ATRA_responsive_GSE131325.RData"))
load(paste0(DATA_FOLDER, "geneID_hg19_coordinates.RData"))
load(paste0(DATA_FOLDER, "gencode.v39lift37.RData"))

load(paste0(DATA_FOLDER, "NB4_RNAseq_BEA24P001_AL/KI_NB4_sig.lfc.ATRA_symbol.RData"))
load(paste0(DATA_FOLDER, "NB4_RNAseq_BEA24P001_AL/NB4_RNAseq.RData"))


#### TSS zone (500bp from TSS) of ATRA responsive gene for our own NB4 ATRA RNAseq #### 
KI_NB4_sig.lfc.ATRA_symbol %>% merge(geneID_hg19_coordinates[,c("Geneid", "Chr", "Start", "Strand")], by="Geneid")  %>% dplyr::mutate(zonestart=.$Start -500) %>% dplyr::mutate(zoneend=.$Start +500) %>% dplyr::select(Chr, zonestart, zoneend, Strand) #%>% write.table( file= paste0(DATA_FOLDER, "KI_NB4_OverlapEnrichment_TSSzone_ATRA/TSSzone_NB4_ATRA_DE" ), quote = FALSE, row.names = FALSE, col.names = FALSE, sep="\t")

KI_NB4_sig.lfc.ATRA_symbol %>% dplyr::filter(log2FoldChange > 0) %>% merge(geneID_hg19_coordinates[,c("Geneid", "Chr", "Start", "Strand")], by="Geneid")  %>% dplyr::mutate(zonestart=.$Start -500) %>% dplyr::mutate(zoneend=.$Start +500) %>% dplyr::select(Chr, zonestart, zoneend, Strand) #%>% write.table( file= paste0(DATA_FOLDER, "KI_NB4_OverlapEnrichment_TSSzone_ATRA/TSSzone_NB4_ATRA_UP" ), quote = FALSE, row.names = FALSE, col.names = FALSE, sep="\t")

KI_NB4_sig.lfc.ATRA_symbol %>% dplyr::filter(log2FoldChange < 0)  %>% merge(geneID_hg19_coordinates[,c("Geneid", "Chr", "Start", "Strand")], by="Geneid")  %>% dplyr::mutate(zonestart=.$Start -500) %>% dplyr::mutate(zoneend=.$Start +500) %>% dplyr::select(Chr, zonestart, zoneend, Strand) #%>% write.table( file= paste0(DATA_FOLDER, "KI_NB4_OverlapEnrichment_TSSzone_ATRA/TSSzone_NB4_ATRA_DOWN" ), quote = FALSE, row.names = FALSE, col.names = FALSE, sep="\t")

## run the `OverlapEnrichment` of ChromHMM, find the TSS enrichment, 

# for i in  TSSzone_NB4_ATRA_DE  TSSzone_NB4_ATRA_DOWN  TSSzone_NB4_ATRA_UP; do java -jar APL_epigenetic/ChromHMM/ChromHMM.jar  OverlapEnrichment APL_epigenetic/chromatinState/bSam_learned_model_s15/APL_15_segments.bed  APL_epigenetic/manuscripts/codeBook/data/KI_NB4_OverlapEnrichment_TSSzone_ATRA/${i}  APL_epigenetic/manuscripts/codeBook/data/KI_NB4_OverlapEnrichment_TSSzone_ATRA/${i}_OE_in_APL_chromatin_states; done 

queryFiles <- list.files(path=paste0(DATA_FOLDER, "KI_NB4_OverlapEnrichment_TSSzone_ATRA/"), pattern = "chromatin_states.txt$")

OverlapEnrichment_TSSzone_ATRA <- data.frame()

for(ifile in queryFiles){
  labelTag <- gsub("_OE_in_APL_chromatin_states.txt$", "", ifile)
  labelTag <- gsub("^TSSzone_", "", labelTag)
  
  i_matrix <-  read.table(paste0(paste0(DATA_FOLDER, "KI_NB4_OverlapEnrichment_TSSzone_ATRA/"), ifile), dec="," , sep="\t", header = TRUE)
  colnames(i_matrix) <- c("states", "Genome", labelTag)
  if(ncol(OverlapEnrichment_TSSzone_ATRA)>0){
    OverlapEnrichment_TSSzone_ATRA <- cbind(i_matrix[, c("states", labelTag)], OverlapEnrichment_TSSzone_ATRA)
  }else(
    OverlapEnrichment_TSSzone_ATRA <- i_matrix[, c("states", labelTag)]
  )
}

OverlapEnrichment_TSSzone_ATRA.matrix <- OverlapEnrichment_TSSzone_ATRA %>% dplyr::select(c("NB4_ATRA_UP", "NB4_ATRA_DOWN")) %>% dplyr::mutate(states=seq(1,16)) %>% merge(description_15_chromStat[, c("states", "stateDesc") ], by="states")  %>% dplyr::select(-states) %>% tibble::column_to_rownames(var="stateDesc") %>% dplyr::rename(UP=NB4_ATRA_UP, DOWN=NB4_ATRA_DOWN)

png(filename = paste0(FIG_DIR, "NB4_ATRA_responsive_TSSzone_overlap_enrichment_APL.png"), width = 10, height = 12, units = "cm", res = 300)
ComplexHeatmap::Heatmap(scale(OverlapEnrichment_TSSzone_ATRA.matrix, center = FALSE), name = "Enrichment", col=circlize::colorRamp2(c(0,  3), c("white", "black")), heatmap_legend_param = list(title = "Enrichment z-score", title_position = "leftcenter-rot"), cluster_rows = FALSE, show_column_dend = FALSE, cluster_columns = FALSE, show_column_names = TRUE,  show_row_names = TRUE, show_heatmap_legend = TRUE, row_title = "APL chromatin state model", column_title ="TSS zone (TSS ±500bp) of\nATRA responsive genes", column_names_rot=35, column_names_gp = gpar(fontsize = 10, fontface = "bold", just = "center"), column_title_side = "bottom") 
dev.off()  



#### function query_in_GSE131325 ####
query_in_GSE131325 <- function(TARGETING_GENE_entrez, TARGETING_GENE_symbol){
  GSE131325_runTable <- readr::read_csv(paste0(DATA_FOLDER, "GSE131325_SraRunTable.txt"))
  GSE131325_TPMcount <- readr::read_tsv(paste0(DATA_FOLDER, "GSE131325_norm_counts_TPM_GRCh38.p13_NCBI.tsv"))
  
  GSE131325_runTable <- GSE131325_runTable  %>%  dplyr::rename(SampleName="Sample Name") %>% dplyr::mutate(samples=paste(treatment, time, sep="_"))  %>%  dplyr::select(samples, SampleName, treatment) 
  
  
  query_plot <- GSE131325_TPMcount %>% dplyr::filter(GeneID == TARGETING_GENE_entrez) %>% dplyr::select(-GeneID) %>% tidyr::pivot_longer(dplyr::everything() , names_to = "SampleName", values_to = "TPM") %>% merge(GSE131325_runTable, by="SampleName") %>% ggplot(aes(x= factor(samples, level = c("No Treatment_0h", "DMSO_4h", "DMSO_12h", "DMSO_24h", "DMSO_72h", "DMSO_120h", "ATRA_4h", "ATRA_12h", "ATRA_24h", "ATRA_72h", "ATRA_120h")), y=TPM, color=treatment)) +geom_point(size=2) +xlab("") +stat_summary(fun = mean,  fun.min = function(x) mean(x) - sd(x)/sqrt(length(x)), fun.max = function(x) mean(x) + sd(x)/sqrt(length(x)),  geom = 'errorbar',  width = 0.25)  +theme(axis.text.x = element_text(size=14, angle = 335, hjust=0)) +ggtitle(paste(c(TARGETING_GENE_symbol, "in GSE131325"), collapse = " "))
  
  return(query_plot)
}


#### function query expression in NB4 RNAseq in this study ####
query_in_inHouse_NB4RNAseq <- function( TARGETING_GENE_ensembl, TARGETING_GENE_symbol){
  query_plot <- NB4_vsd_untrt_base[TARGETING_GENE_ensembl,] %>% as.data.frame() %>% dplyr::rename(expression=".")  %>%  tibble::rownames_to_column(var="samples") %>% dplyr::filter(grepl("ATRA|UN", samples)) %>% dplyr::mutate(group = as.vector(unlist(lapply(samples, function(x) stringr::str_split(x, "_")[[1]][2])))) %>% ggplot(aes(x=group, y=expression)) +geom_point() +stat_summary(fun = mean,  fun.min = function(x) mean(x) - sd(x)/sqrt(length(x)), fun.max = function(x) mean(x) + sd(x)/sqrt(length(x)),  geom = 'errorbar',  width = 0.25) +ggtitle(paste(c(TARGETING_GENE_symbol, "in this study"), collapse = " ")) +xlab("") +ylab("relative expression") +scale_x_discrete(limits=c("UN","ATRA"))
  return(query_plot)
}


#### query expression for some candidate genes ####

png(filename = paste0(FIG_DIR, "INSR_expression_in_GSE131325.png"), width = 16, height = 12, units = "cm", res = 300)
query_in_GSE131325(3643, "INSR")
dev.off()

png(filename = paste0(FIG_DIR, "INSR_expression_in_NB4_RNAseq_this_study.png"), width = 8, height = 6, units = "cm", res = 300)
query_in_inHouse_NB4RNAseq("ENSG00000171105", "INSR")
dev.off()


geneID_hg19_coordinates %>% dplyr::filter(SYMBOL == "RAB27A")
query_in_GSE142198(5873, "RAB27A")
query_in_GSE131325(5873, "RAB27A")
query_in_inHouse_NB4RNAseq("ENSG00000069974", "RAB27A")
lfc.ATRA_vs_untrt %>% as.data.frame() %>% dplyr::filter(padj < 0.05 ) %>% dplyr::filter(abs(log2FoldChange) >= 1 ) %>%  tibble::rownames_to_column(var = "geneid") %>% dplyr::filter(geneid == "ENSG00000069974") 

geneID_hg19_coordinates %>% dplyr::filter(SYMBOL == "ZNF385C")
query_in_GSE142198(201181, "ZNF385C")
query_in_GSE131325(201181, "ZNF385C")
query_in_inHouse_NB4RNAseq("ENSG00000187595", "ZNF385C")
lfc.ATRA_vs_untrt %>% as.data.frame() %>% dplyr::filter(padj < 0.05 ) %>% dplyr::filter(abs(log2FoldChange) >= 1 ) %>%  tibble::rownames_to_column(var = "geneid") %>% dplyr::filter(geneid == "ENSG00000187595") 
