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

plot_dir <- file.path(RESULTS_OUTPUT_PATH, "plots/tracerseq_celldistpipeline")
dir.create(plot_dir, recursive=TRUE)

# long datatable of counts

deepv_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "tracerseq/deepv.combined_allele_read_count.tsv.gz"
    )
)

trgt_counts_long <- fread(
    file.path(
        RESULTS_OUTPUT_PATH,
        "nextflow_out",
        "tracerseq/trgt.combined_allele_read_count.tsv.gz"
    )
)

dup_loci <- intersect(unique(deepv_counts_long$locus), unique(trgt_counts_long$locus))

deepv_counts_long %<>%
    lazy_dt() %>%
    filter(!(locus %in% dup_loci)) %>%
    as.data.table()

dt_counts_long <- rbind(deepv_counts_long, trgt_counts_long)

# FIXME: Use GRanges to find and filter out additional overlapping loci

cac <- CellAlleleCounts_from_dataframe(dt_counts_long)
stopifnot(rowSums(as(cac, 'CsparseMatrix') > 0) >= 2)

# read metadata

d14_clones <- read.csv(
    "data/top15clones_ls180_p_day14_rev.csv",
    stringsAsFactors = FALSE
)
# columns: hashgroup, cellbarcode
# barcodes already match the nextflow/imputed orientation (verified empirically)
colnames(d14_clones) <- c("clone", "barcode")
d14_clones$cell_id <- paste0("p14_", d14_clones$barcode)
d14_clones$treatment <- "p14"

baseline_clones <- read.csv(
    "data/top30clones_baseline_day0_imputed_orient.csv",
    stringsAsFactors = FALSE
)
# columns: gfp_bc, cell_bc
# barcodes have been reverse-complemented to match the nextflow/imputed
# orientation (see top30clones_baseline_day0.csv for the original)
colnames(baseline_clones) <- c("clone", "barcode")
baseline_clones$cell_id <- paste0("baseline_", baseline_clones$barcode)
baseline_clones$treatment <- "baseline"

cell_meta <- rbind(d14_clones, baseline_clones)
rownames(cell_meta) <- cell_meta$cell_id

cell_meta$clone_num <- as.integer(stringr::str_match(cell_meta$clone, "GFPBC_libC_(\\d+)")[,2])
cell_meta$clone_treat <- paste0(cell_meta$clone_num, "_", cell_meta$treatment)


summary(colnames(cac) %in% rownames(cell_meta))
summary(rownames(cell_meta) %in% colnames(cac))

# select largeset clones for plotting purposes

select_plt_clones <- function(n_keep_clone) {
    cell_meta %>%
        #dplyr::mutate(cell_sum=colSums(cac_filt)) %>%
        #dplyr::filter(cell_sum >= 1000) %>%
        dplyr::group_by(clone, treatment) %>%
        dplyr::summarize(n=dplyr::n(), .groups='drop') %>%
        tidyr::pivot_wider(names_from="treatment", values_from="n",
                           values_fill=0) %>%
        #dplyr::arrange(desc(pmin(baseline, p14))) %>%
        dplyr::filter(p14 > 0, baseline > 0) %>%
        dplyr::arrange(desc(baseline + p14)) ->
        df_n_per_clone

    df_n_per_clone$clone %>%
        head(n=n_keep_clone)
}

plt_clone <- sort(select_plt_clones(8))

clone_colors <- palette()[1:length(plt_clone)]
names(clone_colors) <- plt_clone

clone_colors2 <- clone_colors
names(clone_colors2) <- stringr::str_match(plt_clone, "GFPBC_libC_(\\d+)")[,2]

treatment_colors <- pals::okabe(2)
names(treatment_colors) <- c('baseline', 'p14')

# plot abundances at the 2 timepoints

cell_meta %>%
    dplyr::mutate(clone_num=stringr::str_match(clone, "GFPBC_libC_(\\d+)")[,2]) %>%
    dplyr::group_by(treatment, clone_num) %>%
    dplyr::summarize(n=dplyr::n(), .groups='drop') %>%
    tidyr::pivot_wider(names_from=treatment, values_from=n, values_fill=0) %>%
    dplyr::mutate(clone_num=as.character(clone_num)) %>%
    ggplot(aes(x=baseline, y=p14)) +
    geom_point(aes(color=clone_num)) +
    ggrepel::geom_text_repel(aes(label=clone_num)) +
    scale_color_manual(values=clone_colors2) +
    theme_bw(base_size=16) +
    theme(legend.position='none') ->
    p
p

save_plot(p, file.path(plot_dir, "xy_abunds"))

# initialize with global model

fit_fmm_global <- fitFiniteMixtureModel(
    cac,
    n_clusters = 50,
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

# filter cells with missing clone label
keep_cells <- intersect(colnames(cac), rownames(cell_meta))

# TODO: Additional QC filters here?

cac_filt <- cac[, keep_cells]
fit_fmm_filt <- fit_fmm[,keep_cells]
cell_meta_filt <- cell_meta[keep_cells, ]

# estimate dimensionality

est_fmm_dim <- estimateFmmDimensionality(fit_fmm_filt, method="gavish_donoho")
est_fmm_dim

manual_dim_cutoff <- 7
#manual_dim_cutoff <- est_fmm_dim$cutoff_index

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

stopifnot(rownames(cell_meta_filt) == colnames(cac_filt))

is_p14 <- cell_meta_filt$treatment == 'p14'
cutoff_method <- "fdr"
cutoff_alpha <- .05

mi_cutoff_p14 <- estimateMiCutoff(fit_fmm_filt[,is_p14], cac_filt[,is_p14],
                                  method=cutoff_method,
                                  alpha = cutoff_alpha)

mi_cutoff_baseline <- estimateMiCutoff(fit_fmm_filt[,!is_p14], cac_filt[,!is_p14],
                                       method=cutoff_method,
                                       alpha = cutoff_alpha)

keep_loci <- union(mi_cutoff_p14$loci, mi_cutoff_baseline$loci)
length(keep_loci)

data.frame(
    p14=mi_cutoff_p14$mutualinfo,
    baseline=mi_cutoff_baseline$mutualinfo
) %>%
    tibble::rownames_to_column('locus') %>%
    ggplot(aes(x=baseline, y=p14, color=locus %in% keep_loci)) +
    ggrastr::rasterize(geom_point(shape=1), dpi=300) +
    scale_x_continuous(trans='log1p', breaks=c(0, 10^(0:3))) +
    scale_y_continuous(trans='log1p', breaks=c(0, 10^(0:3))) +
    theme_bw(base_size=16) +
    scale_color_manual(values=palette()) +
    theme(legend.position='bottom')->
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
        keep_loci = keep_loci,
        batch = cell_meta_filt[,'treatment'],
        verbose = 2
    )
)

# Plot PCA

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    dplyr::filter(clone %in% plt_clone) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=clone)) +
    geom_point(shape=1) +
    scale_color_manual(values = clone_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca"), w=7, h=5)

cbind(
    cell_meta_filt,
    `colnames<-`(pipeline$cell_pca, sprintf("PC%d", 1:ncol(pipeline$cell_pca)))
) %>%
    dplyr::filter(clone %in% plt_clone) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=PC1, y=PC2, color=treatment)) +
    geom_point(shape=1) +
    scale_color_manual(values = treatment_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "pca_treatment"), w=6, h=5)

# Plot UMAP

set.seed(202607100704 %% (2^31-1))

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

save_plot(p, file.path(plot_dir, "umap"), w=7, h=5)

cbind(
    cell_meta_filt,
    fit_umap
) %>%
    .[sample(1:nrow(.)),] %>%
    ggplot(aes(x=UMAP1, y=UMAP2, color=treatment)) +
    geom_point(shape=1) +
    scale_color_manual(values=treatment_colors) +
    theme_bw(base_size=16) ->
    p
p

save_plot(p, file.path(plot_dir, "umap_treatment"), w=6, h=5)

# Function to subset cells to the main clones, and optionally
# subsample the number of cells per clone+treatment
subset_cells <- function(keep_clone, cells_per_group=NULL) {
    if (is.integer(keep_clone) || is.numeric(keep_clone)) {
        keep_clone <- select_plt_clones(keep_clone)
    }

    if (is.null(cells_per_group)) {
        cells_per_group <- Inf
    }
    
    cell_meta_filt %>%
        dplyr::filter(clone %in% keep_clone) %>%
        dplyr::group_by(clone, treatment) %>%
        dplyr::reframe(cell_id=sample(cell_id, min(cells_per_group, dplyr::n())), .groups='drop') %>%
        .$cell_id
}

top8clone_cells <- subset_cells(plt_clone)

d <- pipeline$dist

# NOTE: Use this patched/forked version of phylobuild:
# https://github.com/slowkow/phylobuild/pull/1
system.time(
    #tr <- ape::nj(d)
    tr <- phylobuild::fast_nj(d, method='nj')
)

tr <- ape::keep.tip(tr, top8clone_cells)

ggtree(tr, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta_filt, "cell_name") +
    geom_point(
        data = function(d) d %>% dplyr::filter(isTip) %>% dplyr::slice_sample(prop = 1),
        #shape=1,
        aes(color = clone)
    ) +
    scale_color_manual(values=palette()) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_clone"), w=8, h=8)

ggtree(tr, layout='ape') %<+%
    tibble::rownames_to_column(cell_meta_filt, "cell_name") +
    geom_tippoint(aes(colour=treatment)) +
    theme(legend.position='bottom') ->
    p
p

save_plot(p, file.path(plot_dir, "nj_treatment"), w=8, h=8)

# Heatmaps

# subset to 100 cells per group

set.seed(12345)
plt_cells <- subset_cells(plt_clone, 100)

mutinfo_srt_p14 <- names(sort(mi_cutoff_p14$mutualinfo, decreasing = TRUE))
mutinfo_srt_baseline <- names(sort(mi_cutoff_baseline$mutualinfo, decreasing = TRUE))

n_plt_loc <- 25

plt_loc <- union(mutinfo_srt_p14[1:n_plt_loc], mutinfo_srt_baseline[1:n_plt_loc])
plt_loc <- intersect(plt_loc, names(pipeline$freq_list))

library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

loc2gene <- get_gene_names(plt_loc, ensembl)

#d <- tr
#d <- phytools::midpoint.root(d)
#d <- phylogram::as.dendrogram.phylo(d)

d <- hclust(dist(t(do.call(rbind, pipeline$freq_list))[plt_cells,]), method='ward.D2')

p <- heatmapLocusMatrixList(
    lapply(pipeline$freq_list[plt_loc], function(x) x[,plt_cells]),
    cell_meta_filt[,c('clone', 'treatment'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_top_freqs"), w=18, h=9)

cnt_list_plt <- lapply(cac[plt_loc], as.matrix)
emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))

p <- heatmapLocusMatrixList(
    lapply(emp_freq_plt, function(x) x[,plt_cells]),
    cell_meta_filt[,c('clone', 'treatment'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    )
)
p

save_plot(p, file.path(plot_dir, "heatmap_emp_freqs"), w=18, h=9)

log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

p <- heatmapLocusMatrixList(
    lapply(log10p_cnt_list, function(x) x[,plt_cells]),
    cell_meta_filt[,c('clone', 'treatment'),drop=F],
    gene_names = loc2gene[plt_loc],
    cluster_rows = d,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    ),
    colors = rev(pals::cubehelix(10))
)
p

save_plot(p, file.path(plot_dir, "heatmap_log10cnt"), w=18, h=9)

## Fst analysis to identify loci different between 2 main clones

# get clonal ground truth pseudobulks

pseudobulk_modmat <- fac2sparse(cell_meta_filt$clone_treat)

cell_meta_filt %>%
    dplyr::select(clone, clone_num, treatment, clone_treat) %>%
    dplyr::distinct() ->
    pseudobulk_meta
rownames(pseudobulk_meta) <- pseudobulk_meta$clone_treat

keep <- pseudobulk_meta$clone %in% plt_clone
keep <- sort(rownames(pseudobulk_meta)[keep])

pseudobulk_meta <- pseudobulk_meta[keep,]
pseudobulk_modmat <- pseudobulk_modmat[keep,]

pseudobulk_cnt <- cac_filt@counts %*% t(pseudobulk_modmat)

cac_pseudobulk <- CellAlleleCounts(pseudobulk_cnt, locus_map=cac_filt@locus_map)

# get gene names

loc <- names(cac_pseudobulk)

matched <- stringr::str_match(loc, "chr(.*)_(.*)")
colnames(matched) <- c('locus', 'chrom', 'pos')
matched %<>% as.data.frame()
matched$pos <- as.integer(matched$pos)

query_gr <- GRanges(
    seqnames = matched$chrom,
    ranges = IRanges(start = matched$pos, end = matched$pos),
    id = matched$locus
)

all_genes <- getBM(
    attributes = c('chromosome_name', 'start_position', 'end_position', 'hgnc_symbol', 'ensembl_gene_id', 'gene_biotype'),
    mart = ensembl
)

# Convert the biomaRt output to a GRanges object
genes_gr <- GRanges(
    seqnames = all_genes$chromosome_name,
    ranges = IRanges(start = all_genes$start_position, end = all_genes$end_position),
    hgnc_symbol = all_genes$hgnc_symbol
)

overlaps <- findOverlaps(query_gr, genes_gr)

df_gene_names <- cbind(
    matched[queryHits(overlaps),],
    all_genes[subjectHits(overlaps),]
)

# sort the biotypes by their abundances
biotype_lvls <- names(sort(table(df_gene_names$gene_biotype), decreasing=TRUE))

df_gene_names$gene_biotype %<>% factor(levels=biotype_lvls)

df_gene_names %<>%
    dplyr::group_by(locus) %>%
    dplyr::arrange(desc(hgnc_symbol), gene_biotype) %>%
    dplyr::slice_head(n=1) %>%
    as.data.frame()

df_gene_names %<>%
    dplyr::mutate(gene_name=dplyr::if_else(
        hgnc_symbol != "",
        hgnc_symbol,
        ensembl_gene_id
    ))

# subset to loci with gene labels
rownames(df_gene_names) <- df_gene_names$locus

summary(names(cac_pseudobulk) %in% rownames(df_gene_names))

cac_pseudobulk %<>% .[names(.) %in% rownames(df_gene_names)]

df_gene_names %<>% .[names(cac_pseudobulk),]

stopifnot(rownames(df_gene_names) == names(cac_pseudobulk))

# Compute clonal prior and posterior freqs

clone_L <- pseudobulk_modmat %*% pipeline$projected_fmm@L

ncells_per_pseudobulk <- rowSums(pseudobulk_modmat)
stopifnot(rowSums(clone_L) == ncells_per_pseudobulk)

clone_L %<>% sweep(1, ncells_per_pseudobulk, '/')

clone_prior_freqs <- pipeline$projected_fmm@Fmat %*% t(clone_L)

stopifnot(rownames(cac_pseudobulk@counts) %in% rownames(clone_prior_freqs))

clone_prior_freqs <- clone_prior_freqs[rownames(cac_pseudobulk@counts),]

stopifnot(colnames(clone_prior_freqs) == colnames(cac_pseudobulk))

clone_freq_pseudocount <- 5

clone_post_freqs <- sweep(
    clone_prior_freqs, 1,
    clone_freq_pseudocount, '*'
) + cac_pseudobulk@counts

clone_post_freqs %<>% as.matrix()

denom <- (
    t(cac_pseudobulk@locus_1hot) %*%
        cac_pseudobulk@locus_1hot %*%
        clone_post_freqs
)
clone_post_freqs <- clone_post_freqs / denom
clone_post_freqs %<>% as.matrix()

clone_post_freqs_sub <- clone_post_freqs[, c('95187_baseline', '95187_p14',
                                             '90794_baseline', '90794_p14')]

# split the posterior freqs by locus, so they can be passed to
# bplapply without triggering OOM

gene2locus <- split(df_gene_names$locus, df_gene_names$gene_name)

stopifnot(do.call(c, gene2locus) %in% names(cac_pseudobulk@locus_index))

# To avoid OOM, first split the frequencies, before passing them to
# bplapply

system.time(
    split_post_freqs <- lapply(
        gene2locus,
        function(l) {
            i <- do.call(c, cac_pseudobulk@locus_index[l])
            clone_post_freqs[i,]
        }
    )
)

library(BiocParallel)

system.time(
    pseudobulk_gene_numpostdiff <- bplapply(
        split_post_freqs,
        function(x) {
            ret <- einsum::einsum('ij,ik->jk', x, x)
            colnames(ret) <- rownames(ret) <- colnames(x)
            -ret
        },
        BPPARAM=MulticoreParam(workers=4)
    )
)

pseudobulk_gene_numpostdiff <- simplify2array(pseudobulk_gene_numpostdiff)

pseudobulk_gene_numpostdiff %<>% sweep(
    3, sapply(gene2locus, length), '+'
)

genewise_postdiff_fst <- pseudobulk_gene_numpostdiff

d <- apply(genewise_postdiff_fst, 3, diag)

genewise_postdiff_fst %<>%
    sweep(c(1,3), d/2, '-') %>%
    sweep(c(2,3), d/2, '-') %>%
    {. / pseudobulk_gene_numpostdiff}

df_top2_fst <- data.frame(
    baseline_fst = genewise_postdiff_fst['95187_baseline', '90794_baseline',],
    p14_fst = genewise_postdiff_fst['95187_p14', '90794_p14',]
)
df_top2_fst$gene <- rownames(df_top2_fst)

df_top2_fst %<>%
    dplyr::mutate(pmin_fst=pmin(baseline_fst, p14_fst)) %>%
    dplyr::arrange(desc(pmin_fst))

# plot xy of locus Fsts

df_top2_fst %>%
    dplyr::mutate(avg = (baseline_fst + p14_fst)/2) %>%
    dplyr::mutate(lab = dplyr::if_else(
        #avg >= .25 | pmin(baseline_fst, p14_fst) >= .2,
        avg >= .2,
        gene, NA_character_
    )) %>%
    ggplot(aes(x=baseline_fst, y=p14_fst)) +
    ggrastr::rasterize(geom_point(shape=1), dpi=300) +
    ggrepel::geom_text_repel(aes(label=lab)) +
    ggtitle("Fst between 95187, 90794") +
    theme_bw(base_size=16) ->
    p
#p <- ggExtra::ggMarginal(p, type = 'hist')
p

save_plot(p, file.path(plot_dir, "fst_top2clone_baseline_p14"), w=8, h=8)

## Heatmap of top 15 genes

n_plt_genes <- 15

df_top2_fst %>%
    dplyr::arrange(desc(pmin_fst)) %>%
    head(n=n_plt_genes) %>%
    .$gene ->
    plt_genes

df_gene_names %>%
    dplyr::filter(gene_name %in% plt_genes) %>%
    .$locus ->
    plt_loc

# get pseudobulk counts and freqs

cnt_list_plt <- lapply(cac_pseudobulk[plt_loc], as.matrix)
emp_freq_plt <- lapply(cnt_list_plt, function(x) sweep(x, 2, colSums(x), '/'))
log10p_cnt_list <- lapply(cnt_list_plt, function(x) log10(x+1))

pseudobulk_L <- pseudobulk_modmat %*% pipeline$projected_fmm@L
pseudobulk_L %<>% sweep(1, rowSums(.), '/')

plt_freqs <- predict(
    pipeline$projected_fmm[plt_loc],
    newx = cac_pseudobulk[plt_loc],
    loadings = pseudobulk_L,
    pseudocount = clone_freq_pseudocount
)

# imputed

p <- heatmapLocusMatrixList(
    plt_freqs,
    pseudobulk_meta[,c('clone','treatment')],
    gene_names = df_gene_names[plt_loc, 'gene_name'],
    cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    ),
    #column_names_max_cm = 5
    max_allele_length = 20
)
p

save_plot(p, file.path(plot_dir, "pseudobulk_heatmap"), w=12, h=9)

p <- heatmapLocusMatrixList(
    emp_freq_plt,
    pseudobulk_meta[,c('clone','treatment')],
    gene_names = df_gene_names[plt_loc, 'gene_name'],
    cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    ),
    max_allele_length = 20
)
p

save_plot(p, file.path(plot_dir, "pseudobulk_heatmap_empfreq"), w=12, h=9)

p <- heatmapLocusMatrixList(
    log10p_cnt_list,
    pseudobulk_meta[,c('clone','treatment')],
    gene_names = df_gene_names[plt_loc, 'gene_name'],
    cluster_rows = FALSE,
    cell_meta_colors=list(
        clone=clone_colors,
        treatment = treatment_colors
    ),
    colors=pals::coolwarm(100),
    max_allele_length = 20
)
p

save_plot(p, file.path(plot_dir, "pseudobulk_heatmap_log10cnt"), w=12, h=9)
