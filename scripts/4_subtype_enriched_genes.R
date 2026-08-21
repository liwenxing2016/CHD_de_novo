# =============================================================================
# Broad-spectrum and subtype-enriched CHD genes
# =============================================================================

# --- Input data --------------------------------------------------------------
# gene_dn:       matrix of damaging DNV counts (HC LoF and D-mis), rows are the
#                candidate CHD risk genes, columns are the nine CHD subtypes
#                (ASD, AVC, CTD, D-TGA, TOF, LVO, HLHS, HTX, Other)
# subtype_count: number of probands in each subtype, in the same column order

subtype_list <- colnames(gene_dn);
other_list   <- setdiff(subtype_list, "Other");

# --- Enrichment ratio of each gene in each subtype ---------------------------
# Step 1. e[i] = (dn[i] / dn_typed) / (N[i] / N_typed), the fraction of DNVs in
# a subtype divided by the fraction of probands in that subtype, which corrects
# for the unequal subtype sample sizes
dn_ratio     <- gene_dn / rowSums(gene_dn);
sample_ratio <- subtype_count / sum(subtype_count);
enrich_ratio <- sweep(dn_ratio, 2, sample_ratio, "/");

# Step 2. r[i] = e[i] / sum(e[i]), normalized across subtypes so that the
# ratios of each gene sum to one and are comparable between genes
norm_ratio <- enrich_ratio / rowSums(enrich_ratio);

# Step 3. r'[i] = r[i] * (1 - r[Other]), which penalizes genes whose DNVs are
# concentrated in the heterogeneous Other subtype
adj_ratio <- sweep(norm_ratio[, other_list], 1, 1 - norm_ratio[, "Other"], "*");

# --- Primary subtype of each gene --------------------------------------------
primary_subtype <- other_list[apply(adj_ratio, 1, which.max)];
primary_ratio   <- apply(adj_ratio, 1, max);
primary_dn      <- gene_dn[cbind(rownames(gene_dn), primary_subtype)];

# --- Broad-spectrum and subtype-enriched CHD genes ---------------------------
# Broad-spectrum: at least 10 damaging DNVs in total and DNVs in five or more
# non-Other subtypes. Subtype-enriched: among the remaining genes, an adjusted
# enrichment ratio of at least 0.6 and at least two DNVs in the primary subtype
affected_count <- rowSums(gene_dn[, other_list] > 0);

is_broad    <- rowSums(gene_dn) >= 10 & affected_count >= 5;
is_enriched <- !is_broad & primary_ratio >= 0.6 & primary_dn >= 2;

# --- Significance of the subtype enrichment ----------------------------------
# One-sided Fisher's exact test contrasting the DNVs and the probands of the
# subtype against all other subtypes; genes without a DNV in the subtype are
# not tested and stay out of the correction
fisher_p <- matrix(NA, nrow = nrow(gene_dn), ncol = length(subtype_list),
                   dimnames = list(rownames(gene_dn), subtype_list));
for (subtype in subtype_list) {
    for (gene in rownames(gene_dn)) {
        dn_count <- gene_dn[gene, subtype];
        if (dn_count == 0) {
            next;
        }
        count_table <- matrix(c(dn_count, sum(gene_dn[gene, ]) - dn_count,
                                subtype_count[subtype], sum(subtype_count) - subtype_count[subtype]),
                              nrow = 2, byrow = TRUE);
        fisher_p[gene, subtype] <- fisher.test(count_table, alternative = "greater")$p.value;
    }
}
fisher_FDR <- apply(fisher_p, 2, p.adjust, method = "BH");

# --- Output ------------------------------------------------------------------
# adj_ratio:       adjusted enrichment ratio of each gene in each non-Other
#                  subtype, the value shown as the dot size in Fig. 4d
# primary_subtype: non-Other subtype with the highest adjusted enrichment ratio
# is_broad:        TRUE for the 16 broad-spectrum CHD genes
# is_enriched:     TRUE for the 12 subtype-enriched CHD genes
# fisher_p,
# fisher_FDR:      one-sided Fisher P value and the BH corrected value within
#                  each subtype, NA for genes without a DNV in that subtype
