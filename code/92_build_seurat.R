# Step 92 - Build the Seurat object the original authors' script expects, from the exported counts.
# Usage: Rscript 92_build_seurat.R <input_dir> <out.rds>
# Normalisation = Seurat NormalizeData defaults (LogNormalize, scale 10,000), as in the authors' step 01.
suppressPackageStartupMessages({library(Matrix); library(Seurat)})
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]
dims <- as.numeric(readLines(file.path(d, "dims.txt")))
genes <- readLines(file.path(d, "genes.txt"))
cells <- readLines(file.path(d, "barcodes.txt"))
stopifnot(length(genes) == dims[1], length(cells) == dims[2])
i <- readBin(file.path(d, "counts.i.bin"), "integer", n = dims[3], size = 4, endian = "little")
p <- readBin(file.path(d, "counts.p.bin"), "integer", n = dims[2] + 1, size = 4, endian = "little")
x <- readBin(file.path(d, "counts.x.bin"), "numeric", n = dims[3], size = 8, endian = "little")
m <- new("dgCMatrix", i = i, p = p, x = x, Dim = as.integer(c(dims[1], dims[2])), Dimnames = list(genes, cells))
rm(i, p, x)
meta <- read.csv(file.path(d, "meta.csv"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
# total_counts was recorded at QC, before genes detected in < 10 nuclei were dropped, so the matrix totals are
# slightly smaller; the R workflow uses the matrix totals (nCount_RNA) as depth.
cs <- Matrix::colSums(m)
cat("matrix totals vs QC total_counts: all <=", all(cs <= meta$total_counts), "| median ratio", median(cs / meta$total_counts),
    "| min ratio", min(cs / meta$total_counts), "| Pearson r", cor(cs, meta$total_counts), "\n")
stopifnot(identical(rownames(meta), cells), all(cs <= meta$total_counts), cor(cs, meta$total_counts) > 0.999)
obj <- CreateSeuratObject(counts = m, meta.data = meta, min.cells = 0, min.features = 0)
stopifnot(identical(rownames(obj), genes))             # no gene symbol was altered by Seurat
obj$orig.ident <- factor(meta$sample)
days <- sort(unique(as.integer(sub("^Day_", "", meta$condition))))   # lung D0-D6, kidney D0-D12
obj$condition <- factor(meta$condition, levels = paste0("Day_", days))
stopifnot(!anyNA(obj$condition))
obj$seurat_clusters <- factor(meta$cell_type)           # the 'clusters' of the authors' workflow = annotated cell types
obj <- NormalizeData(obj, verbose = FALSE)
print(obj)
print(table(obj$orig.ident, obj$condition))
saveRDS(obj, args[2], compress = FALSE)
cat("SEURAT_DONE\n")
