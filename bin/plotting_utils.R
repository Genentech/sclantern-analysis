library(GenomicRanges)
library(biomaRt)

save_plot <- function(p, prefix, w=6, h=6) {
    png(sprintf("%s.png", prefix), width=w*75, height=h*75)
    plot(p)
    dev.off()

    pdf(sprintf("%s.pdf", prefix), width=w, height=h)
    plot(p)
    dev.off()
}

get_gene_names <- function(locus_names) {
    matched <- stringr::str_match(locus_names, "chr(.*)_(.*)")
    colnames(matched) <- c('locus', 'chrom', 'pos')
    matched %<>% as.data.frame()
    matched$pos <- as.integer(matched$pos)

    query_gr <- GRanges(
        seqnames = matched$chrom,
        ranges = IRanges(start = matched$pos, end = matched$pos),
        id = matched$locus
    )

    ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

    all_genes <- getBM(
        attributes = c('chromosome_name', 'start_position', 'end_position', 'hgnc_symbol', 'ensembl_gene_id'),
        mart = ensembl
    )

    # Clean up empty gene symbols
    all_genes <- all_genes[all_genes$hgnc_symbol != "", ]

    # Convert the biomaRt output to a GRanges object
    genes_gr <- GRanges(
        seqnames = all_genes$chromosome_name,
        ranges = IRanges(start = all_genes$start_position, end = all_genes$end_position),
        hgnc_symbol = all_genes$hgnc_symbol
    )

    overlaps <- findOverlaps(query_gr, genes_gr)

    df_gene_names <- data.frame(
        chrom = seqnames(query_gr)[queryHits(overlaps)],
        pos   = start(query_gr)[queryHits(overlaps)],
        locus    = query_gr$id[queryHits(overlaps)],
        symbol = genes_gr$hgnc_symbol[subjectHits(overlaps)]
    )

    df_gene_names %<>% dplyr::arrange(locus, symbol) %>% dplyr::filter(!duplicated(locus))

    loc2gene <- df_gene_names$symbol
    names(loc2gene) <- df_gene_names$locus

    loc2gene <- loc2gene[locus_names]

    names(loc2gene) <- locus_names
    loc2gene[is.na(loc2gene)] <- ""

    loc2gene
}
