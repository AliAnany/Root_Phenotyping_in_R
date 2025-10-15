# data_download.R
# Spatial transcriptomics example downloader.
outdir <- "data"
dir.create(outdir, showWarnings = FALSE)

cat("Please download a 10x Visium sample or Stereo-seq sample and place it under data/ in 10x 'filtered_feature_bc_matrix' structure.\n")
cat("Example 10x demo datasets: https://www.10xgenomics.com/resources/datasets (download manually).\n")
