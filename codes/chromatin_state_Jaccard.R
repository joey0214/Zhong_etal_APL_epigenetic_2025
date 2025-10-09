
## Jaccard coefficient, comparing APL with AML across all 15 states

library(tidyverse)
library(ggsignif)
library(ComplexHeatmap)
library(rtracklayer)

DATA_FOLDER <- "/.../APL_histone_epigenetic/data/"

FIG_DIR <- "/.../APL_histone_epigenetic/figures/"

PRJ_PATH <- "/.../APL_histone_epigenetic/"

#### read in segmentation ####
chromStat_15_AML_segments <- rtracklayer::import(paste0(PRJ_PATH, "chromatinState/bSam_learned_model_s15/AML_15_segments.bed"))
chromStat_15_APL_segments <- rtracklayer::import(paste0(PRJ_PATH, "chromatinState/bSam_learned_model_s15/APL_15_segments.bed"))

#### segmentation matrix  ####
segmentation_matrix <- matrix(nrow=15, ncol=15)
for(i in seq(1:15)){
  queryAPL <- chromStat_15_AML_segments[which(chromStat_15_AML_segments$name == paste0("E", i)),]
  for(j in seq(1:15)){
    queryAML <- chromStat_15_APL_segments[which(chromStat_15_APL_segments$name == paste0("E", j)),]
    segmentation_matrix[i,j] <- genomicCorr.jaccard(queryAPL, queryAML)
  }
}


png(filename = paste0(FIG_DIR, "APL_AML_segmentation_jaccard_matrix.png"), width = 14, height = 8, units = "cm", res = 300)

Heatmap((segmentation_matrix), heatmap_legend_param = list(title = "Jaccard coefficient", title_position = "leftcenter-rot"), cluster_rows = FALSE, cluster_columns = FALSE,  col=colorRamp2(c(0,  1), c("lightskyblue", "red")), show_column_dend = FALSE, show_row_names = TRUE, row_names_side = "left", row_title = "APL chromatin state model", column_title = "AML chromatin state model") + rowAnnotation(state = anno_text(description_15_chromStat$stateDesc, just = "left"), annotation_name_rot = 0) 

dev.off()
