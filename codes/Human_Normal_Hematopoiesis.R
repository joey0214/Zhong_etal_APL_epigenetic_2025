#Human Normal Hematopoiesis  GSE42519

library(tidyverse)
library(GEOquery)
library(limma)
library(umap)

DATA_FOLDER <- "/.../APL_histone_epigenetic/data/"

FIG_DIR <- "/.../APL_histone_epigenetic/figures/"

PRJ_PATH <- "/.../APL_histone_epigenetic/"

FUNCTION_PATH <- "FUNCTIONS_APL_PROJECT.R"


## load series and platform data from GEO

# GSE42519_gset <- GEOquery::getGEO("GSE42519", GSEMatrix =TRUE, getGPL=TRUE) # Annotation: GPL570
# save(GSE42519_gset, file = paste0(DATA_FOLDER, "GSE42519_gset.RData"))

load(paste0(DATA_FOLDER, "GSE42519_gset.RData"))

GSE42519_gset <- GSE42519_gset[[1]]

GSE42519_ex <- exprs(GSE42519_gset)

rownames(GSE42519_ex) <- fData(GSE42519_gset)[,'Gene Symbol']

plot_symbol_in_GSE42519 <- function(QUERY_GENE){
  if(QUERY_GENE %in% rownames(GSE42519_ex)){
    symbol_plot <- GSE42519_ex[QUERY_GENE,] %>% as.data.frame() %>% tibble::rownames_to_column(var="geo_accession") %>% dplyr::rename("expression"=".") %>% merge(pData(GSE42519_gset)[c("geo_accession", "cell type:ch1")], by="geo_accession") %>% dplyr::rename("cellType"="cell type:ch1") %>% ggplot(aes(y=factor(cellType, level=c("Hematopoietic Stem Cells", "Multipotent Progenitors", "Common myeloid progenitors", "Granulocyte Macrophage Progenitors", "Megakaryocyte-Erythroid Progenitors", "Early Promyelocytes", "Late Promyelocytes","Myelocytes", "Metamyelocytes", "Band cells", "Polymorphonuclear cells"  )), x=expression))  +geom_point(size=2) +theme(axis.text.y = element_text( size=10, vjust=0, hjust=1), axis.text.x = element_text(size=10), axis.title.x = element_text(size=12, face = "bold")) +stat_summary(fun = mean,  fun.min = function(x) mean(x) - sd(x)/sqrt(length(x)), fun.max = function(x) mean(x) + sd(x)/sqrt(length(x)),  geom = 'errorbar', color="blue", width = 0.25) + stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = 'errorbar', color="blue", width = 0.5)  +ylab("") +xlab(paste0("Relative expression: ", paste0(QUERY_GENE, " in GSE42519"))) +ggsignif::geom_signif(comparisons = list(c("Hematopoietic Stem Cells", "Early Promyelocytes"), c("Hematopoietic Stem Cells", "Late Promyelocytes"),c("Common myeloid progenitors", "Early Promyelocytes"), c("Common myeloid progenitors", "Late Promyelocytes")), map_signif_level = TRUE, test = "t.test", y_position = c( max(GSE42519_ex[QUERY_GENE,])+0.5, max(GSE42519_ex[QUERY_GENE,])+1,max(GSE42519_ex[QUERY_GENE,])+1.5, max(GSE42519_ex[QUERY_GENE,])+2))
  }else{
    symbol_plot <- GSE42519_ex[rownames(GSE42519_ex)[grepl(QUERY_GENE,rownames(GSE42519_ex) )],] %>% as.data.frame() %>% tibble::rownames_to_column(var="geo_accession") %>% dplyr::rename("expression"=".") %>% merge(pData(GSE42519_gset)[c("geo_accession", "cell type:ch1")], by="geo_accession") %>% dplyr::rename("cellType"="cell type:ch1") %>% ggplot(aes(y=factor(cellType, level=c("Hematopoietic Stem Cells", "Multipotent Progenitors", "Common myeloid progenitors", "Granulocyte Macrophage Progenitors", "Megakaryocyte-Erythroid Progenitors", "Early Promyelocytes", "Late Promyelocytes","Myelocytes", "Metamyelocytes", "Band cells", "Polymorphonuclear cells"  )), x=expression))  +geom_point(size=2) +theme(axis.text.y = element_text( size=10, vjust=0, hjust=1), axis.text.x = element_text(size=10), axis.title.x = element_text(size=12, face = "bold")) +stat_summary(fun = mean,  fun.min = function(x) mean(x) - sd(x)/sqrt(length(x)), fun.max = function(x) mean(x) + sd(x)/sqrt(length(x)),  geom = 'errorbar', color="blue", width = 0.25) + stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = 'errorbar', color="blue", width = 0.5)  +ylab("") +xlab(paste0("Relative expression: ", paste0(QUERY_GENE, " in GSE42519"))) +ggsignif::geom_signif(comparisons = list(c("Hematopoietic Stem Cells", "Early Promyelocytes"), c("Hematopoietic Stem Cells", "Late Promyelocytes"),c("Common myeloid progenitors", "Early Promyelocytes"), c("Common myeloid progenitors", "Late Promyelocytes")), map_signif_level = TRUE, test = "t.test", y_position = c( max(GSE42519_ex[rownames(GSE42519_ex)[grepl(QUERY_GENE,rownames(GSE42519_ex) )],])+0.5, max(GSE42519_ex[rownames(GSE42519_ex)[grepl(QUERY_GENE,rownames(GSE42519_ex) )],])+1, max(GSE42519_ex[QUERY_GENE,])+1.5, max(GSE42519_ex[QUERY_GENE,])+2))
  }
  return(symbol_plot )
}


png(filename = paste0(FIG_DIR, "INSR_in_GSE42519.png"), width = 16, height = 8, units = "cm", res = 300)
plot_symbol_in_GSE42519("INSR")
dev.off()

png(filename = paste0(FIG_DIR, "S100P_in_GSE42519.png"), width = 16, height = 8, units = "cm", res = 300)
plot_symbol_in_GSE42519("S100P")
dev.off()

png(filename = paste0(FIG_DIR, "RAB27A_in_GSE42519.png"), width = 16, height = 8, units = "cm", res = 300)
plot_symbol_in_GSE42519("RAB27A")
dev.off()

png(filename = paste0(FIG_DIR, "ZNF385C_in_GSE42519.png"), width = 16, height = 8, units = "cm", res = 300)
plot_symbol_in_GSE42519("ZNF385C")
dev.off()

