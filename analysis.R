# ===============================================================
# 🌱 Spatial Transcriptomics Pipeline for Root Tissues (Seurat)
# Author: Ali H. Anany
# Institution: IPK Gatersleben
# ===============================================================

# ------------------------------
# 1️⃣ Load & Install Packages
# ------------------------------
safe_load <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      message(sprintf("Installing missing package: %s", p))
      install.packages(p, repos = "https://cloud.r-project.org")
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}
safe_load(c("Seurat", "sctransform", "ggplot2", "dplyr", "Matrix"))

# ------------------------------
# 2️⃣ Prepare Folders
# ------------------------------
if (!dir.exists("data")) dir.create("data")
if (!dir.exists("output")) dir.create("output")

cat("=================================================================\n")
cat("Spatial Transcriptomics pipeline (Seurat-based)\n")
cat("Place your 10x Visium data under 'data/<sample_name>/'\n")
cat("Expected: data/<sample>/spatial/ and data/<sample>/filtered_feature_bc_matrix/\n")
cat("If missing, a small demo dataset will be generated.\n")
cat("=================================================================\n\n")

# ------------------------------
# 3️⃣ Detect Data
# ------------------------------
data_dir <- "data"
visium_matches <- list.files(data_dir,
                             pattern = "spatial|filtered_feature_bc_matrix",
                             recursive = TRUE, full.names = TRUE
)
sample_dir <- ifelse(length(visium_matches) > 0, dirname(visium_matches[1]), NA)

# ------------------------------
# 4️⃣ Create Demo Dataset (if needed)
# ------------------------------
create_demo_spatial <- function(n_spots = 100, n_genes = 200) {
  library(Seurat)
  set.seed(123)
  counts <- matrix(rpois(n_spots * n_genes, lambda = 5),
                   nrow = n_genes, ncol = n_spots)
  rownames(counts) <- paste0("Gene", seq_len(n_genes))
  colnames(counts) <- paste0("Spot", seq_len(n_spots))
  
  coords <- expand.grid(
    x = seq_len(ceiling(sqrt(n_spots))),
    y = seq_len(ceiling(sqrt(n_spots)))
  )[1:n_spots, ]
  rownames(coords) <- colnames(counts)
  
  sp <- CreateSeuratObject(counts = counts, project = "DemoSpatial")
  sp@meta.data$coords_x <- coords$x
  sp@meta.data$coords_y <- coords$y
  attr(sp, "demo_mode") <- TRUE
  return(sp)
}

# ------------------------------
# 5️⃣ Load Data
# ------------------------------
demo_mode <- FALSE
sp <- NULL

if (!is.na(sample_dir) && file.exists(sample_dir)) {
  cat("Attempting to load 10x Visium sample...\n")
  tryCatch({
    sp <- Seurat::Load10X_Spatial(data.dir = sample_dir)
    cat("✅ Loaded Visium sample successfully!\n")
  }, error = function(e) {
    warning("❌ Load10X_Spatial failed: ", e$message)
    demo_mode <<- TRUE
  })
} else {
  demo_mode <- TRUE
}

if (is.null(sp) && demo_mode) {
  cat("🔧 Creating demo spatial dataset...\n")
  sp <- create_demo_spatial()
}

# ------------------------------
# 6️⃣ Preprocessing
# ------------------------------
cat("⚙️ Normalizing data...\n")
if ("SCTransform" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
  sp <- tryCatch({
    SCTransform(sp, verbose = FALSE)
  }, error = function(e) {
    NormalizeData(sp)
  })
} else {
  sp <- NormalizeData(sp)
}

sp <- FindVariableFeatures(sp, nfeatures = 2000)
sp <- ScaleData(sp)

# ------------------------------
# 7️⃣ Dimensionality Reduction
# ------------------------------
cat("🔍 Running PCA and UMAP...\n")
sp <- RunPCA(sp, verbose = FALSE)
sp <- RunUMAP(sp, dims = 1:20)
sp <- FindNeighbors(sp, dims = 1:20)
sp <- FindClusters(sp, resolution = 0.4)

# ------------------------------
# 8️⃣ Plotting
# ------------------------------
cat("🖼️ Generating plots...\n")

pdf("output/spatial_dimplots.pdf", width = 10, height = 6)
if (!is.null(attr(sp, "demo_mode"))) {
  df <- sp@meta.data
  plot(df$coords_x, df$coords_y, col = as.numeric(sp$seurat_clusters),
       pch = 16, xlab = "x", ylab = "y", main = "Demo Spatial Clusters")
} else {
  SpatialDimPlot(sp, label = TRUE)
}
dev.off()

pdf("output/spatial_featureplot.pdf", width = 8, height = 6)
feature <- head(VariableFeatures(sp), 1)
if (!is.null(attr(sp, "demo_mode"))) {
  expr <- as.numeric(GetAssayData(sp, slot = "data")[feature, ])
  df <- sp@meta.data
  cols <- colorRampPalette(c("lightgrey", "blue"))(100)
  plot(df$coords_x, df$coords_y,
       col = cols[cut(expr, 100)], pch = 16,
       main = paste("Feature:", feature))
} else {
  SpatialFeaturePlot(sp, features = feature)
}
dev.off()

# ------------------------------
# 9️⃣ Save Outputs
# ------------------------------
saveRDS(sp, file = "output/spatial_root.rds")
write.csv(sp@meta.data, "output/spatial_spot_metadata.csv")
write.csv(data.frame(top_variable_genes = VariableFeatures(sp)),
          "output/top_variable_genes.csv", row.names = FALSE)

cat("\n✅ All done! Check the 'output/' folder for results.\n")
cat("If demo data was used, replace with a real 10x Visium sample and re-run.\n")










































# =====================================================================
# Spatial transcriptomics pipeline (fixed + robust)
# File: spatial_root_pipeline_fixed.R
# Author: Ali H. Anany (adapted)
# Purpose: Load 10x Visium or run a small demo; normalize, reduce, cluster,
#          and save spatial plots and outputs.
# =====================================================================

# ------------------------------
# 0. Utility: safe package installer / loader
# ------------------------------
safe_load <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      message(sprintf("Package '%s' not found. Installing...", p))
      install.packages(p, repos = "https://cloud.r-project.org")
    }
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}

# Required CRAN/Bioconductor packages list
cran_pkgs <- c("ggplot2", "dplyr")
# Seurat (CRAN) and sctransform dependency (CRAN or Bioconductor)
# We attempt to install Seurat from CRAN; if not available, user should install manually.
if (!requireNamespace("Seurat", quietly = TRUE)) {
  message("Installing 'Seurat' from CRAN (if available). If this fails, please install Seurat v4 manually:")
  install.packages("Seurat", repos = "https://cloud.r-project.org")
}
# sctransform should be available for SCTransform
if (!requireNamespace("sctransform", quietly = TRUE)) {
  install.packages("sctransform", repos = "https://cloud.r-project.org")
}
# load essentials
safe_load(c(cran_pkgs, "Seurat", "sctransform"))

# ------------------------------
# 1. Setup folders + messages
# ------------------------------
if (!dir.exists("data")) dir.create("data")
if (!dir.exists("output")) dir.create("output")

cat("=================================================================\n")
cat("Spatial Transcriptomics pipeline (robust). Output -> output/\n")
cat("Place a 10x Visium sample folder under 'data/<sample_name>/'\n")
cat("Expected structure: data/<sample>/spatial/  and  data/<sample>/filtered_feature_bc_matrix/\n")
cat("If no real data found, a small synthetic demo will be created.\n")
cat("=================================================================\n\n")

# ------------------------------
# 2. Detect Visium-style folders under data/
# ------------------------------
data_dir <- "data"
visium_matches <- list.files(data_dir, pattern = "spatial|filtered_feature_bc_matrix",
                             recursive = TRUE, full.names = TRUE)

sample_dir <- NA
if (length(visium_matches) > 0) {
  # choose the first match and go up to sample root
  sample_dir <- dirname(visium_matches[1])
  cat("Detected candidate spatial sample (using):", sample_dir, "\n")
} else {
  cat("No Visium/spatial folders detected in 'data/'. Will create a small synthetic demo dataset.\n")
}

# ------------------------------
# 3. Helper: build small synthetic Spatial Seurat object for demo
# ------------------------------
create_demo_spatial <- function(n_spots = 100, n_genes = 200) {
  # Creates a small Seurat object with Spatial assay-like coordinates
  library(Seurat)
  set.seed(123)
  counts <- matrix(rpois(n_spots * n_genes, lambda = 5), nrow = n_genes,
                   ncol = n_spots)
  rownames(counts) <- paste0("Gene", sprintf("%03d", seq_len(n_genes)))
  colnames(counts) <- paste0("Spot", sprintf("%03d", seq_len(n_spots)))
  # simulate spatial coordinates roughly in a grid
  coords <- expand.grid(x = seq_len(ceiling(sqrt(n_spots))),
                        y = seq_len(ceiling(sqrt(n_spots))))
  coords <- coords[1:n_spots, , drop = FALSE]
  rownames(coords) <- colnames(counts)
  seurat_obj <- CreateSeuratObject(counts = counts, project = "DemoSpatial")
  # create a fake 'Spatial' assay and add coordinates in meta.data
  seurat_obj@meta.data$in_tissue <- sample(c(TRUE, FALSE), n_spots, replace = TRUE, prob = c(0.9, 0.1))
  seurat_obj@images[["slice1"]] <- new(Class = "SlideSeq", image = matrix(1, nrow = 10, ncol = 10)) # placeholder
  # attach coordinates as metadata columns used by some spatial plotting functions
  seurat_obj@meta.data$coords_x <- coords$x
  seurat_obj@meta.data$coords_y <- coords$y
  return(seurat_obj)
}

# ------------------------------
# 4. Load data (Visium via Seurat::Load10X_Spatial) OR demo
# ------------------------------
demo_mode <- FALSE
sp <- NULL

if (!is.na(sample_dir) && file.exists(sample_dir)) {
  # Attempt to call Load10X_Spatial; ensure function exists
  if (!"Load10X_Spatial" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
    # try to re-load Seurat (sometimes after install the namespace isn't fully attached)
    suppressPackageStartupMessages(library(Seurat))
  }
  if ("Load10X_Spatial" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
    cat("Attempting to load sample with Seurat::Load10X_Spatial()...\n")
    tryCatch({
      sp <- Seurat::Load10X_Spatial(data.dir = sample_dir)
      cat("Successfully loaded Visium sample. Spots:", ncol(sp), "Genes:", nrow(sp), "\n")
    }, error = function(e) {
      warning("Seurat::Load10X_Spatial() failed: ", e$message, "\nFalling back to demo dataset.")
      sp <<- NULL
      demo_mode <<- TRUE
    })
  } else {
    warning("Seurat::Load10X_Spatial() not found in this Seurat installation. Falling back to demo dataset.")
    demo_mode <- TRUE
  }
} else {
  demo_mode <- TRUE
}

if (is.null(sp) && demo_mode) {
  cat("Creating a small synthetic demo spatial Seurat object (so you can test the pipeline)...\n")
  sp <- create_demo_spatial(n_spots = 100, n_genes = 500)
  # Mark we are in demo mode so we will use non-spatial plotting fallback
  attr(sp, "demo_mode") <- TRUE
}

# ------------------------------
# 5. Preprocessing (SCTransform) with fallbacks
# ------------------------------
cat("Running normalization and preprocessing...\n")
# SCTransform is in Seurat (requires sctransform). Check availability.
if ("SCTransform" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
  tryCatch({
    sp <- SCTransform(sp, assay = "Spatial", verbose = FALSE)
  }, error = function(e) {
    warning("SCTransform failed: ", e$message, "\nFalling back to NormalizeData + FindVariableFeatures + ScaleData.")
    try({
      sp <- NormalizeData(sp)
      sp <- FindVariableFeatures(sp, selection.method = "vst", nfeatures = 2000)
      sp <- ScaleData(sp, features = rownames(sp))
    }, silent = TRUE)
  })
} else {
  # fallback normalization
  sp <- NormalizeData(sp)
  sp <- FindVariableFeatures(sp, selection.method = "vst", nfeatures = 2000)
  sp <- ScaleData(sp, features = rownames(sp))
}

# ------------------------------
# 6. Dimensionality reduction & clustering
# ------------------------------
cat("Running PCA, UMAP, and clustering (if functions available)...\n")
# Run PCA if available
if ("RunPCA" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
  tryCatch({ sp <- RunPCA(sp, verbose = FALSE) }, error = function(e) { warning("RunPCA failed: ", e$message) })
}
# UMAP (if available)
if ("RunUMAP" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
  tryCatch({ sp <- RunUMAP(sp, dims = 1:20, verbose = FALSE) }, error = function(e) { warning("RunUMAP failed: ", e$message) })
}
# neighbors + clusters
if ("FindNeighbors" %in% ls(getNamespace("Seurat"), all.names = TRUE) &&
    "FindClusters" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
  tryCatch({
    sp <- FindNeighbors(sp, dims = 1:20, verbose = FALSE)
    sp <- FindClusters(sp, resolution = 0.4, verbose = FALSE)
  }, error = function(e) { warning("Clustering failed: ", e$message) })
}

# ------------------------------
# 7. Plotting: SpatialDimPlot / SpatialFeaturePlot with safe fallbacks
# ------------------------------
cat("Plotting and saving outputs to 'output/'...\n")

# 7a. SpatialDimPlot (or UMAP DimPlot fallback)
out_pdf1 <- file.path("output", "spatial_dimplots.pdf")
pdf(out_pdf1, width = 10, height = 6)
try({
  if (!is.null(attr(sp, "demo_mode")) && attr(sp, "demo_mode") == TRUE) {
    # demo: no true Spatial plotting. Use DimPlot on 'leiden' or generate UMAP first
    if ("umap" %in% names(sp@reductions)) {
      print(DimPlot(sp, reduction = "umap", label = TRUE) + ggtitle("Demo UMAP clusters"))
    } else {
      # fallback: basic featureless plot of coords if present
      if (all(c("coords_x", "coords_y") %in% colnames(sp@meta.data))) {
        df_coords <- sp@meta.data
        plot(df_coords$coords_x, df_coords$coords_y, col = ifelse(is.null(df_coords$seurat_clusters), "grey", df_coords$seurat_clusters),
             pch = 16, xlab = "x", ylab = "y", main = "Demo spot coordinates")
      } else {
        plot.new(); text(0.5, 0.5, "Demo object — no spatial coordinates for SpatialDimPlot")
      }
    }
  } else if ("SpatialDimPlot" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
    print(SpatialDimPlot(sp, label = TRUE) + ggtitle("Spatial clusters"))
  } else if ("umap" %in% names(sp@reductions)) {
    print(DimPlot(sp, reduction = "umap", label = TRUE) + ggtitle("UMAP clusters (fallback)"))
  } else {
    plot.new(); text(0.5, 0.5, "No SpatialDimPlot/UMAP available.")
  }
}, silent = FALSE)
dev.off()

# 7b. SpatialFeaturePlot (or FeaturePlot fallback)
out_pdf2 <- file.path("output", "spatial_featureplot.pdf")
pdf(out_pdf2, width = 8, height = 6)
try({
  # choose feature: top variable or first gene
  top_features <- tryCatch(VariableFeatures(sp), error = function(e) NULL)
  feature_to_plot <- if (!is.null(top_features) && length(top_features) > 0) top_features[1] else rownames(sp)[1]
  if (!is.null(attr(sp, "demo_mode")) && attr(sp, "demo_mode") == TRUE) {
    # demo: show expression of the chosen feature as color on coords
    if (feature_to_plot %in% rownames(sp)) {
      expr_vals <- as.numeric(GetAssayData(sp, slot = "data")[feature_to_plot, ])
      if (all(c("coords_x", "coords_y") %in% colnames(sp@meta.data))) {
        df_coords <- sp@meta.data
        cols <- colorRampPalette(c("lightgrey", "blue"))(100)
        cols_idx <- as.integer(cut(expr_vals, breaks = 100))
        plot(df_coords$coords_x, df_coords$coords_y, col = cols[cols_idx], pch = 16,
             xlab = "x", ylab = "y", main = paste("Demo feature:", feature_to_plot))
      } else {
        FeaturePlot(sp, features = feature_to_plot)
      }
    } else {
      plot.new(); text(0.5, 0.5, paste("Feature not found:", feature_to_plot))
    }
  } else if ("SpatialFeaturePlot" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
    print(SpatialFeaturePlot(sp, features = feature_to_plot) + ggtitle(paste("Spatial Feature:", feature_to_plot)))
  } else {
    # fallback to FeaturePlot if SpatialFeaturePlot missing
    if ("FeaturePlot" %in% ls(getNamespace("Seurat"), all.names = TRUE)) {
      print(FeaturePlot(sp, features = feature_to_plot) + ggtitle(paste("Feature (fallback):", feature_to_plot)))
    } else {
      plot.new(); text(0.5, 0.5, "No SpatialFeaturePlot / FeaturePlot available.")
    }
  }
}, silent = FALSE)
dev.off()

# ------------------------------
# 8. Save outputs: RDS, metadata, top variable genes
# ------------------------------
# save Seurat object
try({
  saveRDS(sp, file = file.path("output", "spatial_root.rds"))
  cat("Saved Seurat object to output/spatial_root.rds\n")
}, silent = TRUE)

# metadata
try({
  meta <- sp@meta.data
  write.csv(meta, file = file.path("output", "spatial_spot_metadata.csv"), row.names = TRUE)
  cat("Saved spot metadata to output/spatial_spot_metadata.csv\n")
}, silent = TRUE)

# top variable genes
try({
  tg <- tryCatch(VariableFeatures(sp), error = function(e) NULL)
  if (!is.null(tg) && length(tg) > 0) {
    write.csv(data.frame(top_variable_genes = tg), file = file.path("output", "top_variable_genes.csv"), row.names = FALSE)
    cat("Saved top variable genes to output/top_variable_genes.csv\n")
  }
}, silent = TRUE)

# 9. Done
cat("\nAll finished. Check the 'output/' directory for results.\n")
cat("If you used a demo object, replace with a real Visium sample in 'data/' and re-run.\n")

