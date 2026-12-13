#!/bin/bash
#SBATCH --job-name=staple    # Job name
#SBATCH --output=staple.out  # Standard output file
#SBATCH --error=staple.err   # Standard error file
#SBATCH --time=12:00:00      # Time limit (hh:mm:ss)
#SBATCH --mem=8G             # Memory required
#SBATCH --cpus-per-task=1    # Number of CPUs

# run this is if having lfs errors GIT_LFS_SKIP_SMUDGE=1 nextflow pull break-through-cancer/staple

module load apptainer
module load nextflow

nextflow run break-through-cancer/staple -r v2.6.4 \
   -profile igs \
   --input samplesheetv2.csv \
   --outdir outs-subclass-v2.6.4-nosex-nomito \
   --ref_scrna_type_col Subclass \
   --deconvolve.n_top_genes 99999 \
   --analyze.xsample \
   -w /usr/local/scratch/${USER}/work \
   --ref_scrna /local/projects-t3/fertig_staple/staple-paper/NAC/data/Human_HMBA_basalganglia_AIT_pre-print_NAC.h5ad \
   --drop_genes_prefix MT- \
   --slurm_account ejfertig-lab
