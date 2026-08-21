# =============================================================================
# Cell-type-specific enrichment of CHD gene sets in the developing human heart
# =============================================================================

# --- Input data --------------------------------------------------------------
# gene_rank: gene x cell matrix, the within-cell percentile (0 to 100) of each
#            gene among the genes expressed in that cell, 0 = not detected
# cell_meta: data frame with one row per cell, Cell_type and Dev_stage columns,
#            rownames are the cell IDs in the same order as gene_rank columns
# gene_sets: named list of gene vectors, one per CHD subtype or clinical
#            category (broad-spectrum genes and shared genes already removed)
# bg_genes:  all CHD genes, excluded from the background pool

n_bin         <- 20;    # Number of detection-rate bins used for matching
bg_per_gene   <- 50;    # Matched background genes sampled per set gene
top_n         <- 500;   # Most expressed genes per cell defining the top group
min_cell_expr <- 500;   # Minimum number of expressed genes per cell
min_set_expr  <- 3;     # Minimum number of detected set genes per cell

# --- Detection-rate matched background ---------------------------------------
# Lowly expressed genes drop out more often in shallow cells, which inflates
# the odds ratio of a gene set relative to an unmatched genome-wide background.
# Matching the background to the same detection rate makes dropout act on both
# sides of the ratio, so the inflation cancels.
all_genes <- rownames(gene_rank);
bg_pool   <- setdiff(all_genes, bg_genes);
det_rate  <- rowSums(gene_rank > 0) / ncol(gene_rank);

breaks    <- unique(quantile(det_rate[bg_pool], probs = seq(0, 1, length.out = n_bin + 1)));
breaks[1] <- -Inf;
breaks[length(breaks)] <- Inf;
bin_pool  <- split(bg_pool, cut(det_rate[bg_pool], breaks = breaks, labels = FALSE));

# Each bin is sampled once, taking bg_per_gene genes per set gene assigned to
# that bin, capped by the number of genes available in the bin. Bins are
# disjoint, so the sampled genes are unique by construction.
bg_sets <- list();
for (set_name in names(gene_sets)) {
    set_gene <- intersect(gene_sets[[set_name]], all_genes);
    set_bin  <- cut(det_rate[set_gene], breaks = breaks, labels = FALSE);
    set.seed(123 + match(set_name, names(gene_sets)));
    matched_gene <- c();
    for (bin in names(table(set_bin))) {
        n_take <- min(bg_per_gene * as.integer(table(set_bin)[bin]), length(bin_pool[[bin]]));
        matched_gene <- c(matched_gene, sample(bin_pool[[bin]], n_take));
    }
    gene_sets[[set_name]] <- set_gene;
    bg_sets[[set_name]]   <- matched_gene;
    message(sprintf("%s: %d genes, %d matched background genes.",
                    set_name, length(set_gene), length(matched_gene)));
}

# --- Top group of each cell --------------------------------------------------
# For a cell expressing E genes, the top_n most expressed ones have a
# percentile of at least (E - top_n + 1) / E * 100. Cells expressing fewer
# than top_n genes keep all their expressed genes as the top group.
is_expressed <- gene_rank > 0;
n_expressed  <- colSums(is_expressed);
threshold    <- (n_expressed - top_n + 1) / n_expressed * 100;
threshold[n_expressed <= top_n] <- 0;
is_top <- sweep(gene_rank, 2, threshold, ">=") & is_expressed;

# --- Cell-level odds ratio ---------------------------------------------------
# Odds of being in the top group, set genes versus their matched background,
# with a Haldane correction of 0.5 added to each count
odds_ratio <- matrix(NA, nrow = ncol(gene_rank), ncol = length(gene_sets),
                     dimnames = list(colnames(gene_rank), names(gene_sets)));
for (set_name in names(gene_sets)) {
    set_gene <- gene_sets[[set_name]];
    bg_gene  <- bg_sets[[set_name]];
    set_top  <- colSums(is_top[set_gene, ]);
    set_bot  <- length(set_gene) - set_top;
    bg_top   <- colSums(is_top[bg_gene, ]);
    bg_bot   <- length(bg_gene) - bg_top;
    # Cells with too few expressed genes, or too few detected set genes, are
    # excluded because the odds ratio is unstable when the counts are small
    is_valid <- n_expressed >= min_cell_expr & colSums(is_expressed[set_gene, ]) >= min_set_expr;
    odds_ratio[is_valid, set_name] <- ((set_top[is_valid] + 0.5) * (bg_bot[is_valid] + 0.5)) /
                                      ((set_bot[is_valid] + 0.5) * (bg_top[is_valid] + 0.5));
    message(sprintf("%s: %d of %d cells are valid.", set_name, sum(is_valid), ncol(gene_rank)));
}

# --- Aggregate by cell type and by developmental stage -----------------------
# Cell-level values are log2 transformed before averaging, then z-score
# normalized within each gene set so that gene sets become comparable
log_OR <- log2(odds_ratio);
log_OR[!is.finite(log_OR)] <- NA;

enrichment.cell_type <- apply(log_OR, 2, function(x) {
    tapply(x, cell_meta$Cell_type, mean, na.rm = TRUE);
});
enrichment.cell_type <- scale(enrichment.cell_type);

enrichment.dev_stage <- apply(log_OR, 2, function(x) {
    tapply(x, list(paste(cell_meta$Cell_type, cell_meta$Dev_stage, sep = "|")), mean, na.rm = TRUE);
});
enrichment.dev_stage <- scale(enrichment.dev_stage);

# --- Output ------------------------------------------------------------------
# odds_ratio:           cell x gene set matrix of the raw odds ratio, NA for
#                       cells that failed the quality filters
# enrichment.cell_type: cell type x gene set matrix of the z-score normalized
#                       mean log2 odds ratio, plotted in Fig. 7b
# enrichment.dev_stage: same, split by cell type and developmental stage,
#                       plotted in Fig. 7c and Fig. 7d
