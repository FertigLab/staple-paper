library(Seurat)
library(MuDataSeurat)

dir.create("staple", showWarnings = FALSE)

message("Reading the Seurat object..")
sr <- readRDS("ucsf/misc_seurat_loupe_objects/src044_for_pfo/072925_IPISRC044_T1_T2_T3_sobj_merged_processed_tcr_bcr_mutMap_tcMap_annot_final.rds")

message("Keeping only the RNA assay and setting data to raw counts..")
DefaultAssay(sr) <- "RNA"
for (assay_name in names(sr@assays)) {
  if (assay_name != "RNA") {
    sr[[assay_name]] <- NULL
  } else {
    #set data to contain raw counts
    sr@assays$RNA@data <- sr@assays$RNA@counts
  }
}

message("Saving to H5AD..")
MuDataSeurat::WriteH5AD(sr,
                        'staple/072925_IPISRC044_T1_T2_T3_sobj_merged_processed_tcr_bcr_mutMap_tcMap_annot_final.h5ad',
                        assay = "RNA",
                        overwrite = TRUE)

message("Done.")
