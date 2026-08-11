dir.create("figures", showWarnings = FALSE);

library(ComplexHeatmap);

CHD_genes <- read.table("data/CHD_genes.txt", header = TRUE, stringsAsFactors = FALSE, 
                         quote = "", comment.char = "", check.names = FALSE, sep = "\t");

expr_mean <- read.table("data/snRNA_expr_mean.txt", header = TRUE, stringsAsFactors = FALSE, 
                        quote = "", comment.char = "", check.names = FALSE, sep = "\t");

enrichment <- readRDS("data/snRNA_enrichment.rds");

GOBP_isolated <- read.table("data/GOBP_isolated.txt", header = TRUE, stringsAsFactors = FALSE, 
                            quote = "", comment.char = "", check.names = FALSE, sep = "\t");

GOBP_syndromic <- read.table("data/GOBP_syndromic.txt", header = TRUE, stringsAsFactors = FALSE, 
                             quote = "", comment.char = "", check.names = FALSE, sep = "\t");

# Cell types and colors
cell_type_abbr <- c(
    "Atrial cardiomyocytes"         = "ACM",
    "Ventricular cardiomyocytes"    = "VCM",
    "Conduction cells"              = "CC",
    "Transitional conduction cells" = "TCC",
    "Endocardial cells"             = "EnCa",
    "Endothelial cells"             = "EnTh",
    "Epicardial cells"              = "EpiC",
    "Fibroblasts"                   = "FB",
    "Mural cells"                   = "MC",
    "Neural crest cells"            = "NCC"
);
cell_type_group <- c(rep("Cardiomyocytes", 4), rep("Endothelial/Endocardial", 2), rep("Epicardial-derived", 3), "Neural crest-derived");
cell_type_color <- list("Cell type" = c(
    "Cardiomyocytes"          = "#D62728",
    "Endothelial/Endocardial" = "#1F77B4",
    "Epicardial-derived"      = "#2CA02C",
    "Neural crest-derived"    = "#9467BD"
));

# === Fig. 7a ===

# Gene annotation
gene_anno <- CHD_genes[, c("Known_CHD", "Known_NDD")];
rownames(gene_anno) <- CHD_genes$Gene_name;
gene_anno[gene_anno$Known_CHD == "", "Known_CHD"] <- "No";
gene_anno[gene_anno$Known_NDD == "", "Known_NDD"] <- "No";
colnames(gene_anno) <- c("Known CHD", "Known NDD");
gene_anno_color <- list(
    "Known CHD" = c("Yes" = "#C0504D", "No" = "#4F81BD"),
    "Known NDD" = c("Yes" = "#F79646", "No" = "#4BACC6")
);

dendrogram <- readRDS("data/snRNA_heatmap_dendrogram.rds");

pdf("figures/Fig_7a.pdf", height = 4.2, width = 12);

# Z-score matrix
gene_list <- intersect(rownames(gene_anno), rownames(expr_mean));
mat <- t(expr_mean[gene_list, names(cell_type_abbr)]);
rownames(mat) <- cell_type_abbr;
mat <- mat[, apply(mat, 2, var) > 0 & !is.na(apply(mat, 2, var))];
zscore_matrix <- pmax(pmin(base::scale(mat, center = TRUE, scale = TRUE), 2), -2);

# Curated dendrograms (clustering is not reproducible across platforms)
hclust_rows <- dendrogram$rows;
hclust_cols <- dendrogram$cols;
stopifnot(setequal(rownames(zscore_matrix), hclust_rows$labels), setequal(colnames(zscore_matrix), hclust_cols$labels));
zscore_matrix <- zscore_matrix[hclust_rows$labels, hclust_cols$labels];

# Row and column annotations
row_anno <- ComplexHeatmap::rowAnnotation(
    "Cell type" = setNames(cell_type_group, cell_type_abbr)[rownames(zscore_matrix)],
    col = cell_type_color, show_legend = FALSE,
    annotation_name_gp = grid::gpar(fontsize = 10, fontface = "bold"));
col_anno <- ComplexHeatmap::HeatmapAnnotation(
    "Known CHD" = as.character(gene_anno[colnames(zscore_matrix), "Known CHD"]),
    "Known NDD" = as.character(gene_anno[colnames(zscore_matrix), "Known NDD"]),
    col = gene_anno_color, show_legend = FALSE, annotation_name_side = "right",
    annotation_name_gp = grid::gpar(fontsize = 10, fontface = "bold"));

# Gene labels colored by Known NDD
gene_label <- intersect(CHD_genes[CHD_genes$Known_CHD == "", ]$Gene_name, colnames(zscore_matrix));
label_at <- which(colnames(zscore_matrix) %in% gene_label);
label_gene <- colnames(zscore_matrix)[label_at];
label_col <- unname(gene_anno_color[["Known NDD"]][as.character(gene_anno[label_gene, "Known NDD"])]);

# Compensate the anno_mark column reversal bug (ComplexHeatmap issue #1222)
disp_gene <- intersect(colnames(zscore_matrix)[hclust_cols$order], label_gene);
s <- match(disp_gene, label_gene);
label_col[s] <- label_col[rev(s)];
bottom_anno <- ComplexHeatmap::columnAnnotation(
    gene_name = ComplexHeatmap::anno_mark(
        at = label_at, labels = label_gene, side = "bottom",
        labels_gp = grid::gpar(fontsize = 9, fontface = "italic", col = label_col),
        link_gp = grid::gpar(lwd = 0.8, col = "black"), padding = grid::unit(1, "mm")),
    annotation_name_gp = grid::gpar(fontsize = 0));

# Heatmap
col_fun <- circlize::colorRamp2(c(-2, -1, 0, 1, 2), c("#2B83BA", "#ABDDA4", "#FFFFBF", "#FDAE61", "#D7191C"));
ht <- ComplexHeatmap::Heatmap(zscore_matrix, name = "Z-score", col = col_fun,
    cluster_rows = hclust_rows, cluster_columns = hclust_cols,
    row_names_side = "right", row_names_gp = grid::gpar(fontsize = 10),
    show_column_names = FALSE, border = FALSE, rect_gp = grid::gpar(col = NA),
    show_heatmap_legend = FALSE, use_raster = FALSE,
    left_annotation = row_anno, top_annotation = col_anno, bottom_annotation = bottom_anno);

# Legends
lgd_list <- lapply(c("Cell type", "Known CHD", "Known NDD"), function(cn) {
    colors <- c(cell_type_color, gene_anno_color)[[cn]];
    ComplexHeatmap::Legend(labels = names(colors), legend_gp = grid::gpar(fill = colors), title = cn,
        title_gp = grid::gpar(fontsize = 10, fontface = "bold"), labels_gp = grid::gpar(fontsize = 9));
});
lgd_zscore <- ComplexHeatmap::Legend(col_fun = col_fun, title = "Z-score", at = c(-2:2), labels = as.character(-2:2),
    title_gp = grid::gpar(fontsize = 10, fontface = "bold"), labels_gp = grid::gpar(fontsize = 9));
combined_legend <- ComplexHeatmap::packLegend(lgd_list[[1]],
    ComplexHeatmap::packLegend(
        ComplexHeatmap::packLegend(lgd_list[[2]], lgd_list[[3]], direction = "vertical", gap = grid::unit(4, "mm")),
        lgd_zscore, direction = "horizontal", gap = grid::unit(6, "mm")),
    direction = "vertical", gap = grid::unit(6, "mm"));

# Draw
ComplexHeatmap::draw(ht, annotation_legend_list = list(combined_legend),
    heatmap_legend_side = "right", annotation_legend_side = "right", merge_legends = FALSE);

dev.off();

# === Fig. 7b ===

pdf("figures/Fig_7b.pdf", height = 3.2, width = 5);

# Z-score across cell types within each gene set, then subset to the 10 cardiac cell types
mat <- base::scale(as.matrix(enrichment[["All"]]), center = TRUE, scale = TRUE);
mat <- mat[names(cell_type_abbr), ];
rownames(mat) <- cell_type_abbr;

# Split subtype columns from category columns
col_split <- factor(rep(c("Subtype", "Category"), c(9, ncol(mat) - 9)), levels = c("Subtype", "Category"));

# Color mapping
col_fun <- circlize::colorRamp2(seq(-2, 2, length.out = 100),
    colorRampPalette(c("#FFFFFF", "#F7F7F7", "#fee5d9", "#de2d26", "#a50f15"))(100));

# Heatmap
ht <- ComplexHeatmap::Heatmap(mat, name = "Enrichment\n(Z-score)", col = col_fun,
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_split = col_split, column_gap = grid::unit(3, "mm"),
    column_title_gp = grid::gpar(fontsize = 10),
    row_names_side = "right", row_names_gp = grid::gpar(fontsize = 10),
    column_names_gp = grid::gpar(fontsize = 10, fontface = "italic"), column_names_rot = 60,
    rect_gp = grid::gpar(col = "white", lwd = 0.5),
    left_annotation = ComplexHeatmap::rowAnnotation(
        Celltype = cell_type_group, col = list(Celltype = cell_type_color[["Cell type"]]),
        show_legend = FALSE, annotation_name_rot = 90,
        annotation_name_gp = grid::gpar(fontsize = 10, fontface = "bold")),
    top_annotation = ComplexHeatmap::HeatmapAnnotation(
        block = ComplexHeatmap::anno_block(gp = grid::gpar(fill = "black", col = NA), height = grid::unit(1, "mm")),
        show_annotation_name = FALSE),
    heatmap_legend_param = list(at = -2:2, labels = sprintf("%.2f", -2:2),
        legend_height = grid::unit(4, "cm"), title_gp = grid::gpar(fontsize = 10, fontface = "bold")));
ComplexHeatmap::draw(ht);

dev.off();

# === Fig. 7c ===

pdf("figures/Fig_7c.pdf", height = 3.3, width = 7.5);

dev_time_list  <- c("PCW 6-7", "PCW 8-9", "PCW 10-12", "PCW 13-22");
dev_time_label <- c("6-7", "8-9", "10-12", "13-22");
subtype_list   <- c("ASD", "AVC", "CTD", "D-TGA", "TOF", "LVO", "HLHS", "HTX", "Other");
subtype_color  <- c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B", "#E377C2", "#17BECF", "#7F7F7F");
cell_type_use  <- names(cell_type_abbr)[1:10];

# Global Z-score across all cell types and time points, per subtype
global_mat <- do.call(rbind, lapply(dev_time_list, function(dt) as.matrix(enrichment[[dt]][cell_type_use, subtype_list])));
global_mat <- base::scale(global_mat, center = TRUE, scale = TRUE);
rownames(global_mat) <- paste(rep(cell_type_use, times = length(dev_time_list)), rep(dev_time_label, each = length(cell_type_use)), sep = "::");

cell_type_plot <- c("Atrial cardiomyocytes", "Epicardial cells");
graphics::layout(matrix(1:3, nrow = 1), widths = c(1, 1, 0.40));
for (i in 1:2) {
    cell_type <- cell_type_plot[i];
    plot_mat <- sapply(dev_time_label, function(dt) global_mat[paste(cell_type, dt, sep = "::"), ]);
    y_range <- range(plot_mat);
    y_lim <- c(y_range[1] - diff(y_range) * 0.1, y_range[2] + diff(y_range) * 0.1);
    # cex = 1 overrides the 0.66 that layout sets when there are more than 2 columns
    par(mar = c(3.5, 3.5, 2, 0.5), mgp = c(2.0, 0.8, 0), cex = 1, cex.axis = 1, cex.lab = 1, cex.main = 1.2, xpd = FALSE);
    plot(NULL, xlim = c(0.5, 4.5), ylim = y_lim, xaxt = "n", xlab = "Developmental week", 
         ylab = "Enrichment (Z-score)", main = cell_type, bty = "l", las = 1);
    abline(v = 1:4, lty = 2, col = "#C5C5C5", lwd = 0.8);
    abline(h = 0, lty = 2, col = "black", lwd = 0.8);
    # axis() silently drops labels that do not fit and ignores xpd, so draw them with mtext
    axis(1, at = 1:4, labels = FALSE);
    mtext(dev_time_label, side = 1, at = 1:4, line = 0.6, cex = 1, xpd = NA);
    for (j in 1:length(subtype_list)) {
        lines(1:4, plot_mat[subtype_list[j], ], col = subtype_color[j], lwd = 2);
        points(1:4, plot_mat[subtype_list[j], ], col = subtype_color[j], pch = 16, cex = 1.2);
    }
}

# Legend
par(mar = c(3.5, 0, 2, 0), cex = 1);
plot(NULL, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "");
legend("topleft", legend = subtype_list, col = subtype_color, lwd = 2, pch = 16, pt.cex = 1.2, bty = "n", cex = 1, title = "Subtype", title.adj = 0, title.font = 2);

dev.off();

# === Fig. 7d ===

pdf("figures/Fig_7d.pdf", height = 3.3, width = 7.5);

dev_time_list  <- c("PCW 6-7", "PCW 8-9", "PCW 10-12", "PCW 13-22");
dev_time_label <- c("6-7", "8-9", "10-12", "13-22");
category_list  <- c("Isolated", "Syndromic");
category_color <- c("#17BECF", "#FF7F0E");
cell_type_use  <- names(cell_type_abbr)[1:10];

# Global Z-score across all cell types and time points, per gene set
global_mat <- do.call(rbind, lapply(dev_time_list, function(dt) as.matrix(enrichment[[dt]][cell_type_use, category_list])));
global_mat <- base::scale(global_mat, center = TRUE, scale = TRUE);
rownames(global_mat) <- paste(rep(cell_type_use, times = length(dev_time_list)), rep(dev_time_label, each = length(cell_type_use)), sep = "::");

cell_type_plot <- c("Endocardial cells", "Neural crest cells");
graphics::layout(matrix(1:3, nrow = 1), widths = c(1, 1, 0.40));
for (i in 1:2) {
    cell_type <- cell_type_plot[i];
    plot_mat <- sapply(dev_time_label, function(dt) global_mat[paste(cell_type, dt, sep = "::"), ]);
    y_range <- range(plot_mat);
    y_lim <- c(y_range[1] - diff(y_range) * 0.1, y_range[2] + diff(y_range) * 0.1);
    # cex = 1 overrides the 0.66 that layout sets when there are more than 2 columns
    par(mar = c(3.5, 3.5, 2, 0.5), mgp = c(2.0, 0.8, 0), cex = 1, cex.axis = 1, cex.lab = 1, cex.main = 1.2, xpd = FALSE);
    plot(NULL, xlim = c(0.5, 4.5), ylim = y_lim, xaxt = "n", xlab = "Developmental week", 
         ylab = "Enrichment (Z-score)", main = cell_type, bty = "l", las = 1);
    abline(v = 1:4, lty = 2, col = "#C5C5C5", lwd = 0.8);
    abline(h = 0, lty = 2, col = "black", lwd = 0.8);
    # axis() silently drops labels that do not fit and ignores xpd, so draw them with mtext
    axis(1, at = 1:4, labels = FALSE);
    mtext(dev_time_label, side = 1, at = 1:4, line = 0.6, cex = 1, xpd = NA);
    for (j in 1:length(category_list)) {
        lines(1:4, plot_mat[category_list[j], ], col = category_color[j], lwd = 2);
        points(1:4, plot_mat[category_list[j], ], col = category_color[j], pch = 16, cex = 1.2);
    }
}

# Legend
par(mar = c(3.5, 0, 2, 0), cex = 1);
plot(NULL, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "");
legend("topleft", legend = category_list, col = category_color, lwd = 2, pch = 16, pt.cex = 1.2, bty = "n", cex = 1, title = "Category", title.adj = 0, title.font = 2);

dev.off();

# === Fig. 7e ===

pdf("figures/Fig_7e.pdf", height = 3.5, width = 6.2);

term_list <- c("Heart Development (GO:0007507)", "Cardiac Conduction System Development (GO:0003161)", 
    "Atrial Septum Development (GO:0003283)", "Atrioventricular Node Development (GO:0003162)", 
    "Cardiac Muscle Tissue Development (GO:0048738)", "Regulation of Cell Population Proliferation (GO:0042127)", 
    "Regulation of Cell Differentiation (GO:0045595)", "Regulation of Neuroblast Proliferation (GO:1902692)", 
    "Positive Regulation of Neural Precursor Cell Proliferation (GO:2000179)", 
    "Positive Regulation of Gene Expression, Epigenetic (GO:0141137)");
term_label <- c("Heart development", "Cardiac conduction system development", "Atrial septum development", 
    "Atrioventricular node development", "Cardiac muscle tissue development", "Regulation of cell population proliferation", 
    "Regulation of cell differentiation", "Regulation of neuroblast proliferation", 
    "Positive regulation of neural precursor cell proliferation", "Positive regulation of gene expression, epigenetic");
n_term <- length(term_list);
x_len  <- 6;

# -log10(FDR); terms with no overlapping gene are set to 0 and values are capped at x_len
iso <- -log10(GOBP_isolated$Adjusted.P.value[match(term_list, GOBP_isolated$Term)]);
syn <- -log10(GOBP_syndromic$Adjusted.P.value[match(term_list, GOBP_syndromic$Term)]);
iso[is.na(iso)] <- 0;
syn[is.na(syn)] <- 0;
iso <- pmin(iso, x_len);
syn <- pmin(syn, x_len);

par(mar = c(3.5, 22, 2.5, 0.5), mgp = c(2.0, 0.6, 0), cex = 1, cex.axis = 1, cex.lab = 1);
plot(NULL, xlim = c(-x_len, x_len), ylim = c(0, n_term), xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i", bty = "n", xlab = "", ylab = "");

# Grid lines between terms
for (i in 1:(n_term - 1)) {
    lines(c(-x_len, x_len), c(i, i), col = "#A0A0A0", lty = 2);
}

# Back-to-back bars: Isolated to the left, Syndromic to the right
for (i in 1:n_term) {
    y_pos <- n_term - i + 0.5;
    if (iso[i] > 0) rect(-iso[i], y_pos - 0.35, 0, y_pos + 0.35, col = "#9EDAE5", border = "#17BECF");
    if (syn[i] > 0) rect(0, y_pos - 0.35, syn[i], y_pos + 0.35, col = "#FFBB78", border = "#FF7F0E");
}

# Significance threshold and centre divider
abline(v = c(log10(0.05), -log10(0.05)), col = "#FF0000", lty = 2);
lines(c(0, 0), c(0, n_term));

# Axes and titles
axis(2, at = n_term:1 - 0.5, labels = term_label, las = 1, tick = FALSE, lwd = 0);
axis(2, at = 0:n_term, labels = FALSE);
axis(1, at = seq(-x_len, x_len, by = 2), labels = abs(seq(-x_len, x_len, by = 2)));
mtext("-log10(FDR)", side = 1, line = 2.0);
mtext(c("Isolated", "Syndromic"), side = 3, at = c(-x_len / 2, x_len / 2), line = 0.3, font = 2);
box();

dev.off();