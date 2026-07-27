# Download Xenium data
curl -s https://b2.osteosarc.com/manifest.txt | grep 'https://b2.osteosarc.com/xenium' > xenium.txt
wget -x -nH -nc -i xenium.txt
rm xenium.txt

# download merged Seurat object to use as atlas for cell type annotation
wget -x -nH -nc -i  https://b2.osteosarc.com/ucsf/misc_seurat_loupe_objects/src044_for_pfo/072925_IPISRC044_T1_T2_T3_sobj_merged_processed_tcr_bcr_mutMap_tcMap_annot_final.rds
