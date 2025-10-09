
DATA_FOLDER <- "/.../APL_histone_epigenetic/data/"

FIG_DIR <- "/.../APL_histone_epigenetic/figures/"

PRJ_PATH <- "/.../APL_histone_epigenetic/"

FUNCTION_PATH <- "FUNCTIONS_APL_PROJECT.R"

source(FUNCTION_PATH )

library(tidyverse)
library(ComplexHeatmap)
library(circlize)

load(paste0(DATA_FOLDER, "data/description_15_chromStat.Rdata"))
load(paste0(DATA_FOLDER, "data/PML_RARA_TS_Blood2021_Gr.RData"))


#### PML-RARA in cistrome ####
PMLRARA_in_cistrome <- readr::read_csv("data/PML_RARA_TS_Blood2021.bed_result.csv") ## data retrieved as hg38, aslo input bed data is based on hg38

PMLRARA_in_cistrome %>% dplyr::mutate(cellline= as.vector(unlist(lapply(.$Biosource, function(x) stringr::str_split(x, ";")[[1]][1]))))  

PMLRARA_in_cistrome$Promyelocytic <- ifelse(grepl("Promyelocytic cell" , PMLRARA_in_cistrome$Biosource), "Promyelocytic", "other")

PMLRARA_in_cistrome %>% dplyr::filter(GIGGLE_score >= 70 ) %>% ggplot(aes(y=reorder(Factor, GIGGLE_score), x=GIGGLE_score, color=Biosource, shape=Promyelocytic)) +geom_point(size=4) +xlab("GIGGLE score (similarity)") +ylab("the most similar factors of PML-RARA binding sites") 


# PML-RARA target sites are mostly enriched in `E6_TssA` and `E2_EnhA`
#### PML-RARA in APL chromatin states ####

APL_15state_enrich_PML_RARA <- read.table( paste0(PRJ_PATH, "data/APL_15state_segments_enrichment_PML_RARA.txt"), sep="\t", header = TRUE)
colnames(APL_15state_enrich_PML_RARA) <- c("states", "Genome_APL", "APL")

state_enrich_PMLRARA <- APL_15state_enrich_PML_RARA
state_enrich_PMLRARA <- merge(state_enrich_PMLRARA, description_15_chromStat[, c("states", "stateDesc")], by="states")
rownames(state_enrich_PMLRARA) <- state_enrich_PMLRARA$stateDesc
state_enrich_PMLRARA <- state_enrich_PMLRARA[order(as.numeric(state_enrich_PMLRARA$states)),]



state_enrich_PMLRARA.apl <- as.data.frame(state_enrich_PMLRARA[,c("APL" )])
rownames(state_enrich_PMLRARA.apl) <- rownames(state_enrich_PMLRARA)
colnames(state_enrich_PMLRARA.apl) <- "PML-RARA"

png(filename = paste0(FIG_DIR, "PMLRARA_enrichment_in_15states_APL.png"), width = 7, height = 8, units = "cm", res = 300)
ComplexHeatmap::Heatmap(scale(state_enrich_PMLRARA.apl, center = FALSE), heatmap_legend_param = list(title = "Enrichment z-score", title_position = "leftcenter-rot"), rect_gp = gpar(col = "white", lwd = 1), cluster_rows = FALSE,  col=circlize::colorRamp2(c(0,  3), c("white", "#154360")), show_column_dend = FALSE, show_row_names = TRUE, row_names_side = "right", row_title = "APL chromatin state model", column_names_rot=35, column_names_gp = gpar(fontsize = 10, fontface = "bold", just = "center")) 
dev.off()

#### annotate the PML-RARA target sites ####
## plot the annotation
load(paste0(DATA_FOLDER,"PML_RARA_TS_Blood2021_Annon.RData"))
PML_RARA_TS_Blood2021_Annon_summary  <- as.data.frame(table(PML_RARA_TS_Blood2021_Annon$annotation))
PML_RARA_TS_Blood2021_Annon_summary$type <- "PML-RARA"

png(filename = paste0(FIG_DIR, "PMLRARA_annotation.png"), width = 11, height = 12, units = "cm", res = 300)
ggplot(PML_RARA_TS_Blood2021_Annon_summary, aes(x=type, y=Freq, fill=Var1)) +geom_bar(stat="identity", width = 0.1) +xlab("")  +theme(legend.position = "none")  +ggrepel::geom_text_repel( aes(color = Var1, label = Var1 ), position = position_stack(vjust = 0.5), size=6.5,  fontface = "bold", direction = "y", hjust = 1, xlim = c(1.15, 3), segment.size = .7, segment.alpha = .5, segment.linetype = "dotted", box.padding = .4, segment.curvature = -0.1, segment.ncp = 3, segment.angle = 20)  + coord_cartesian( clip = "off", ylim = c(0,6700) , xlim = c(1.15, 2)) +scale_x_discrete(expand = expansion(add = .3) )  #+scale_y_continuous( expand = c(0, 1))   
dev.off()

