library(magrittr)
library(ggplot2)

library(ggtree)

library(ape)

source("paths.sh")

devtools::load_all(SCLANTERN_R_PATH)

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/tracerseq")
dir.create(plot_dir, recursive=TRUE)

imputed_dir <- file.path(RESULTS_OUTPUT_PATH, "imputed/tracerseq")
dir.create(imputed_dir, recursive=TRUE)

# number of loci to plot in heatmaps

heatmap_n_loci <- 20

# read the imputed frequencies

imputed_trgt <- readRDS(
    file.path(imputed_dir, "trgt_nloc1000_ntopic5.Rds")
)

imputed_deepv <- readRDS(
    file.path(imputed_dir, "deepv_nloc1000_ntopic5.Rds")
)

# make metadata table.
# tracerseq cell names are prefixed with the sample name from the
# nextflow sample sheet (e.g. "baseline_<barcode>", "p14_<barcode>").

cell_names <- colnames(imputed_trgt[[1]])
stopifnot(sapply(imputed_trgt, function(x) colnames(x) == cell_names))
stopifnot(sapply(imputed_deepv, function(x) colnames(x) == cell_names))

cell_meta <- stringr::str_match(
    cell_names,
    "(.*)_(.*)"
)

colnames(cell_meta) <- c("cell_id", "sample", "cell_barcode")
cell_meta %<>% as.data.frame()
rownames(cell_meta) <- cell_meta$cell_id

sample_colors <- pals::brewer.paired(4)[c(2, 4)]
names(sample_colors) <- sort(unique(cell_meta$sample))

# plot heatmap of top loci

png(file.path(plot_dir, "heatmap_trgt_top_freqs.png"), width=1200, height=600)
plotAlleleFreqHeatmap(
    imputed_trgt[1:heatmap_n_loci],
    cell_meta[,c('sample'),drop=F],
    cell_meta_colors=list(
        sample=sample_colors
    )
)
dev.off()

png(file.path(plot_dir, "heatmap_deepv_top_freqs.png"), width=1200, height=600)
plotAlleleFreqHeatmap(
    imputed_deepv[1:heatmap_n_loci],
    cell_meta[,c('sample'),drop=F],
    cell_meta_colors=list(
        sample=sample_colors
    )
)
dev.off()

# compute pairwise-distances

deepv_dist <- computeF2dist(imputed_deepv)
trgt_dist <- computeF2dist(imputed_trgt)

avg_dist <- (deepv_dist + trgt_dist)/2

# compute neighbor-joining trees

nj_deepv <- ape::nj(deepv_dist)
nj_trgt <- ape::nj(trgt_dist)
nj_avg <- ape::nj(avg_dist)

png(file.path(plot_dir, "nj_deepv.png"), width=700, height=700)
ggtree(nj_deepv, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta, "cell_name") +
    geom_tippoint(aes(colour=sample)) +
    scale_color_manual(values=sample_colors) +
    theme(legend.position='bottom')
dev.off()

png(file.path(plot_dir, "nj_trgt.png"), width=700, height=700)
ggtree(nj_trgt, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta, "cell_name") +
    geom_tippoint(aes(colour=sample)) +
    scale_color_manual(values=sample_colors) +
    theme(legend.position='bottom')
dev.off()

png(file.path(plot_dir, "nj_avg.png"), width=700, height=700)
ggtree(nj_avg, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta, "cell_name") +
    geom_tippoint(aes(colour=sample)) +
    scale_color_manual(values=sample_colors) +
    theme(legend.position='bottom')
dev.off()
