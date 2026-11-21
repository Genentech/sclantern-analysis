source("tracerseq_analysis_setup.R")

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
