# =============================================================================
# HPO phenotype similarity among carriers of variants in the same gene
# =============================================================================

# --- Input data --------------------------------------------------------------
# HPO_matrix: binary matrix, rows are individuals of the combined cohort,
#             columns are HPO terms, 1 = the term is present, 0 = absent
# HPO_freq:   data frame with HPO_ID and Freq, the frequency of each HPO term
#             in the combined cohort, terms with Freq = 0 or 1 are removed
# carrier:    vector of Sample_IDs carrying a DNV in the gene being tested

HPO_ID <- intersect(HPO_freq$HPO_ID[HPO_freq$Freq > 0 & HPO_freq$Freq < 1], colnames(HPO_matrix));
HPO_matrix <- as.matrix(HPO_matrix[, HPO_ID]);
freq <- HPO_freq[HPO_ID, "Freq"];

# --- Weighted Jaccard similarity ---------------------------------------------
# Each HPO term is weighted by its binary entropy, so that terms shared by
# almost all or almost no individuals contribute little to the similarity
weight <- -freq * log2(freq) - (1 - freq) * log2(1 - freq);
HPO_matrix.weighted <- sweep(HPO_matrix, 2, weight, "*");

# Weighted intersection and union of every pair of individuals
intersection_matrix <- HPO_matrix.weighted %*% t(HPO_matrix);
total_weight <- as.numeric(HPO_matrix.weighted %*% rep(1, ncol(HPO_matrix)));
union_matrix <- outer(total_weight, total_weight, "+") - intersection_matrix;

similarity_matrix <- intersection_matrix / union_matrix;
rownames(similarity_matrix) <- rownames(HPO_matrix);
colnames(similarity_matrix) <- rownames(HPO_matrix);

# --- Mean pairwise similarity among carriers ---------------------------------
carrier_matrix <- similarity_matrix[carrier, carrier];
mean_similarity <- mean(carrier_matrix[upper.tri(carrier_matrix)]);

# --- Null distribution -------------------------------------------------------
# Random groups of the same size are drawn from the combined cohort, which
# accounts for the dependence of the mean similarity on the group size
random_n <- 1e6;
random_similarity <- rep(0, random_n);
set.seed(123);
for (i in c(1:random_n)) {
    random_sample <- sample(rownames(similarity_matrix), length(carrier));
    temp_matrix <- similarity_matrix[random_sample, random_sample];
    random_similarity[i] <- mean(temp_matrix[upper.tri(temp_matrix)]);
}

p_value <- sum(random_similarity >= mean_similarity) / random_n;

# --- Output ------------------------------------------------------------------
# similarity_matrix: pairwise weighted Jaccard similarity of all individuals
# mean_similarity:   observed mean pairwise similarity among the carriers (S)
# random_similarity: mean similarity of one million random groups of the same
#                    size, used as the null distribution
# p_value:           proportion of random groups with a similarity equal to or
#                    above the observed value; reported as < 1.0e-06 when none
