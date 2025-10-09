
## mutation heatmap 

## The heatmap of mutation and clinical profile of APL and nkAML patients.  IDH2, FLT3 and NPM1 are the most frequent mutations within AML patients. 

library(tidyverse)
library(ComplexHeatmap)
library(grid)
library(circlize)

DATA_FOLDER <- "/.../APL_histone_epigenetic/data/"

FIG_DIR <- "/.../APL_histone_epigenetic/figures/"

PRJ_PATH <- "/.../APL_histone_epigenetic/"

load(paste0(DATA_FOLDER, "INCLUDED_PATIENT_info.Rdata"))
load(paste0(DATA_FOLDER, "QUERY_PATIENT_CLINICAL.Rdata"))

pathogenicMutation <- readxl::read_excel( "/../APL_histone_epigenetic/tables/Supplementary.Table_1_epigenetic_APL_mutation.xlsx", sheet = "Mutation")

pathogenicMutation.mat <- as.data.frame(pathogenicMutation[-1,-1])
rownames(pathogenicMutation.mat) <- as.vector(unlist(pathogenicMutation[,1]))[2:nrow(pathogenicMutation)]
colnames(pathogenicMutation.mat) <- as.vector(unlist(pathogenicMutation[1,]))[2:ncol(pathogenicMutation)]

colnames(pathogenicMutation.mat) <- gsub("_", "", colnames(pathogenicMutation.mat))
colnames(pathogenicMutation.mat) <- gsub("[A,D]$", "", colnames(pathogenicMutation.mat))

colnames(pathogenicMutation.mat) <- gsub("ALG1533", "ALG201533", colnames(pathogenicMutation.mat))


pathogenicMutation.mat <- rbind(pathogenicMutation.mat[, INCLUDED_PATIENT_info$ID], INCLUDED_PATIENT_info %>% dplyr::mutate("PML-RARA"=ifelse(type2 == "APL", 1, 0)) %>% dplyr::select(ID, "PML-RARA") %>% tibble::column_to_rownames(var="ID") %>% t())


png(filename = paste0(FIG_DIR, "mutation_heatmap.png"), width = 12, height = 12, units = "cm", res = 300)
ComplexHeatmap::Heatmap(pathogenicMutation.mat[,as.vector(INCLUDED_PATIENT_info$ID)], cluster_columns  = FALSE,  show_column_names = FALSE, show_row_names = TRUE, name="mutation", rect_gp = grid::gpar(col = "white", lwd = 2), show_row_dend = FALSE, show_heatmap_legend = FALSE,  col=list("1" = "black", "0" = "white"), column_split=INCLUDED_PATIENT_info$type2, top_annotation = ComplexHeatmap::HeatmapAnnotation(Type = INCLUDED_PATIENT_info$type2, Gender=QUERY_PATIENT_CLINICAL$GENDER, Age=QUERY_PATIENT_CLINICAL$AGE, Blast=QUERY_PATIENT_CLINICAL$blastPer, WhiteBlood=QUERY_PATIENT_CLINICAL$lpk, Hemoglobin=QUERY_PATIENT_CLINICAL$hb, Platelet=QUERY_PATIENT_CLINICAL$tpk, col= list(Type = c( "APL" = "#F44336", "AML" = "#FF8F00"), Gender=c("M" = "#CCFF33", "F" = "#FF00cc"), Age=colorRamp2(c(20,  90), c("gray",  "red")), Blast=colorRamp2(c(0,  100), c("gray",  "darkorchid")),  WhiteBlood=colorRamp2(c(0,  270), c("gray",  "blue3")), Hemoglobin= colorRamp2(c(70,  140), c("gray",  "chartreuse4")), Platelet=colorRamp2(c(10,  150), c("gray",  "darkorange3")))))
dev.off()
