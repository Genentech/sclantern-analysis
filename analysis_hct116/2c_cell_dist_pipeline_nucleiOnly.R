library(magrittr)
library(ggplot2)

library(Matrix)

library(data.table)
library(dplyr)
library(dtplyr)

library(ggtree)

#devtools::document('~/devel/sclanternR')
#devtools::load_all('~/devel/sclanternR')

#devtools::install('~/devel/sclanternR')
library(sclanternR)

source("bin/paths.sh")
source("bin/plotting_utils.R")

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/hct116_celldistpipeline_nucleiOnly")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

deepv_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "hct116/deepv.combined_allele_read_count.tsv.gz"
    )
)

trgt_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "hct116/trgt.combined_allele_read_count.tsv.gz"
    )
)

dup_loci <- intersect(unique(deepv_counts_long$locus), unique(trgt_counts_long$locus))

deepv_counts_long %<>%
    lazy_dt() %>%
    filter(!(locus %in% dup_loci)) %>%
    as.data.table()

dt_counts_long <- rbind(deepv_counts_long, trgt_counts_long)

dt_counts_long %<>%
    lazy_dt() %>%
    filter(startsWith(cell, "nuclei_")) %>%
    as.data.table()

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)
stopifnot(rowSums(as(cac, 'CsparseMatrix') > 0) >= 2)

# make metadata table

df_singlet <- rbind(
    read.csv("data/hct116.nuclei.hashgroup_singlet.csv") %>%
        dplyr::mutate(cell_id=paste0("nuclei_", cellbarcode))
)

df_hashgroup2clone <- read.csv('data/hct116.hashgroup2clone.csv')

cell_meta <- dplyr::inner_join(
    df_singlet, df_hashgroup2clone
)
rownames(cell_meta) <- cell_meta$cell_id

clone_colors <- pals::brewer.paired(10)[c(10,2:6)]
names(clone_colors) <- c("B", "B1E3B6", "B1D4B2", "B1D4G2", "F1B9C2", "F1E10C6")


# initialize with global model

fit_fmm_global <- fitFiniteMixtureModel(
    cac,
    n_clusters = 20,
    init = "hclust",
    combined_multinomial = TRUE,
    n_init_cells = NULL,
    tol=1e-12,
    verbose=2
)

# fit per-locus model

fit_fmm <- fitFiniteMixtureModel(
    cac,
    init = fit_fmm_global,
    tol=1e-12,
    verbose=2
)

# filter cells
# TODO: Additional QC filters?

keep_cells <- intersect(colnames(cac), rownames(cell_meta))

cac_filt <- cac[, keep_cells]
fit_fmm_filt <- fit_fmm[,keep_cells]
cell_meta_filt <- cell_meta[keep_cells, ]

# estimate dimensionality

est_fmm_dim <- estimateFmmDimensionality(fit_fmm_filt, method="gavish_donoho")
est_fmm_dim

#manual_dim_cutoff <- est_fmm_dim$cutoff_index
manual_dim_cutoff <- 6

data.frame(
    eigenvalues = est_fmm_dim$eigenvalues
) %>%
    dplyr::mutate(rank = seq_len(dplyr::n())) %>%
    ggplot(aes(x = rank, y = eigenvalues)) +
    geom_line() +
    geom_point() +
    geom_vline(aes(xintercept=cutoff+.5, color=cutoff_method),
               lty='dashed',
               data=data.frame(
                   cutoff=c(est_fmm_dim$cutoff_index, manual_dim_cutoff),
                   cutoff_method = c(est_fmm_dim$method, "manual")
               )) +
    theme_bw(base_size=16) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, 'est_fmm_dim'))

# estimate number of loci

est_mi_cutoff <- estimateMiCutoff(fit_fmm_filt, cac_filt, alpha=.05)
est_mi_cutoff

mutinfo_sorted <- sort(est_mi_cutoff$mutualinfo, decreasing = TRUE)

nloc_cutoff_fdr <- sum(est_mi_cutoff$mutualinfo >= est_mi_cutoff$cutoff)
#nloc_cutoff_manual <- nloc_cutoff_fdr
nloc_cutoff_manual <- 30

keep_loc <- names(mutinfo_sorted)[1:nloc_cutoff_manual]

data.frame(
    mutualinfo=est_mi_cutoff$mutualinfo,
    p=est_mi_cutoff$pvalues
) %>%
    dplyr::mutate(fdr=p.adjust(p, method='BH'),
                  rank=rank(-mutualinfo)) %>%
    ggplot(aes(x=rank, y=mutualinfo)) +
    geom_vline(aes(xintercept=cutoff+.5, color=cutoff_method),
               lty='dashed',
               data=data.frame(
                   cutoff=c(nloc_cutoff_fdr, nloc_cutoff_manual),
                   cutoff_method = c("fdr", "manual")
               )) +
    ggrastr::rasterize(geom_point(shape=1), dpi=300) +
    scale_y_continuous(trans="log1p", breaks=c(0,10^(0:6))) +
    scale_x_log10() +
    theme_bw(base_size=16) +
    theme(legend.position='bottom') ->
    p
p <- ggExtra::ggMarginal(p)
p

save_plot(p, file.path(plot_dir, "est_mi"))

system.time(
    pipeline <- fitCellDistancePipeline(
        cac_filt,
        init=fit_fmm_filt,
        pseudocount = 1,
        n_pcs = manual_dim_cutoff,
        keep_loci = keep_loc,
        verbose = 2
    )
)

# Plot PCA

stopifnot(rownames(cell_meta_filt) == rownames(pipeline$cell_pca))

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values=clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca"))

# Plot UMAP

set.seed(202607080852 %% (2^31-1))

fit_umap <- uwot::umap(pipeline$cell_pca)
colnames(fit_umap) <- sprintf("UMAP%d", 1:2)

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values=clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap"))

# neighbor joining tree

system.time(
    tr <- ape::nj(pipeline$dist)
)

ggtree(tr, layout='ape') %<+%
    dplyr::relocate(cell_meta, cell_id) +
    ggrastr::rasterise(geom_point(
        data = function(d) {
            d %>% dplyr::filter(isTip) %>% dplyr::slice_sample(prop = 1)
        },
        #shape=1,
        aes(color = clone)
    ), dpi=300) +
    scale_color_manual(values=clone_colors) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj"), w=6, h=5)

# Heatmaps

library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

loc2gene <- get_gene_names(names(pipeline$final_fmm), ensembl)

n_plt_loc <- length(pipeline$freq_list)
plt_loc <- names(mutinfo_sorted)[1:n_plt_loc]

cnt_list_plt <- lapply(cac_filt[plt_loc], as.matrix)

emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))

d <- hclust(dist(t(do.call(rbind, pipeline$freq_list))), method='ward.D2')

p <- heatmapLocusMatrixList(
    pipeline$freq_list[plt_loc],
    cell_meta_filt[,c('clone'),drop=F],
    #cell_meta_filt[,c('clone'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_top_freqs"), w=18, h=9)

p <- heatmapLocusMatrixList(
    emp_freq_plt,
    cell_meta_filt[,c('clone'),drop=F],
    #cell_meta_filt[,c('clone'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    #cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_emp_freqs"), w=18, h=9)

log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

p <- heatmapLocusMatrixList(
    log10p_cnt_list,
    cell_meta_filt[,c('clone'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors
    ),
    colors = rev(pals::cubehelix(10))
)
p

save_plot(p, file.path(plot_dir, "heatmap_log10cnt"), w=18, h=9)

#saveRDS(pipeline, file.path(plot_dir, "pipeline.Rds"))

### compute ARI of ground truth with Ward clusters

d <- as.dist(sqrt(pipeline$dist))
d <- hclust(d, method='ward.D2')
cl <- cutree(d, 6)
ari <- mclust::adjustedRandIndex(cell_meta_filt$clone, cl)

writeLines(as.character(ari), file.path(plot_dir, "ward_ari.txt"))

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    dplyr::mutate(cluster=as.factor(cl)) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=cluster)) +
    geom_point(shape=1) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap_wardClust"))
