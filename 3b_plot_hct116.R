library(magrittr)
library(ggplot2)

library(ggtree)

library(ape)

source("paths.sh")

devtools::load_all(SCLANTERN_R_PATH)

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/hct116")
dir.create(plot_dir, recursive=TRUE)

imputed_dir <- file.path(RESULTS_OUTPUT_PATH, "imputed/hct116")
dir.create(imputed_dir, recursive=TRUE)

# number of loci to plot in heatmaps

heatmap_n_loci <- 20

# read the imputed frequencies

imputed_trgt <- readRDS(
    file.path(imputed_dir, "trgt_nloc1000_ntopic6.Rds")
)

imputed_deepv <- readRDS(
    file.path(imputed_dir, "deepv_nloc1000_ntopic6.Rds")
)

# make metadata table

# TODO: Add script that generated the hashing assignments to this
# repo, instead of directly using the assignments from a separate
# analysis.

df_singlet <- rbind(
    read.csv("data/hct116.cell.hashgroup_singlet.csv") %>%
        mutate(cell_id=paste0("cells_", cellbarcode)),
    read.csv("data/hct116.nuclei.hashgroup_singlet.csv") %>%
        mutate(cell_id=paste0("nuclei_", cellbarcode))
)

df_hashgroup2clone <- read.csv('data/hct116.hashgroup2clone.csv')

cell_meta <- dplyr::inner_join(
    df_singlet, df_hashgroup2clone
)
rownames(cell_meta) <- cell_meta$cell_id

cell_meta$cellnuc <- dplyr::if_else(
    startsWith(cell_meta$cell_id, "cells"),
    "cell", "nuc"
)

clone_colors <- pals::brewer.paired(10)[c(10,2:6)]
names(clone_colors) <- c("B", "B1E3B6", "B1D4B2", "B1D4G2", "F1B9C2", "F1E10C6")

# plot heatmap of top loci

png(file.path(plot_dir, "heatmap_trgt_top_freqs.png"), width=1200, height=600)
plotAlleleFreqHeatmap(
    imputed_trgt[1:heatmap_n_loci],
    cell_meta[,c('clone'),drop=F],
    cell_meta_colors=list(
        clone=clone_colors
    )
)
dev.off()

png(file.path(plot_dir, "heatmap_deepv_top_freqs.png"), width=1200, height=600)
plotAlleleFreqHeatmap(
    imputed_deepv[1:heatmap_n_loci],
    cell_meta[,c('clone'),drop=F],
    cell_meta_colors=list(
        clone=clone_colors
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
    geom_tippoint(aes(colour=clone)) +
    scale_color_manual(values=clone_colors) +
    theme(legend.position='bottom')
dev.off()

png(file.path(plot_dir, "nj_trgt.png"), width=700, height=700)
ggtree(nj_trgt, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta, "cell_name") +
    geom_tippoint(aes(colour=clone)) +
    scale_color_manual(values=clone_colors) +
    theme(legend.position='bottom')
dev.off()

png(file.path(plot_dir, "nj_avg.png"), width=700, height=700)
ggtree(nj_avg, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta, "cell_name") +
    geom_tippoint(aes(colour=clone)) +
    scale_color_manual(values=clone_colors) +
    theme(legend.position='bottom')
dev.off()
