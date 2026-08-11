dir.create("figures", showWarnings = FALSE);

library(pheatmap);

# === Fig. 3a ===

relative_risk <- read.table("data/relative_risk_shared_known_genes.txt", header = TRUE, sep = "\t", quote = "", check.names = FALSE);
relative_risk$x <- log10(relative_risk$RR_clinical);
relative_risk$y <- log10(relative_risk$RR_research);

x_lim <- range(c(relative_risk$x, relative_risk$y));
y_lim <- x_lim;

filename <- "figures/Fig_3a.pdf";
pdf(file = filename, height = 7.2, width = 7.2);
par(mar = c(3.5, 3.5, 1, 1), mgp = c(2.0, 0.6, 0));
plot(NULL, NULL, xlab = "Relative risk in clinical cohort", ylab = "Relative risk in research cohort", 
     xlim = x_lim, ylim = y_lim, xaxt = "n", yaxt = "n");

x_val <- c(x_lim[1] - (x_lim[2] - x_lim[1]) * 0.04, x_lim[2] + (x_lim[2] - x_lim[1]) * 0.04);
polygon(
    c(x_val[1], x_val[1], log10(10 ^ x_val[1] * 2), x_val[2], x_val[2], log10(10 ^ x_val[2] / 2)), 
    c(log10(10 ^ x_val[1] * 2), x_val[1], x_val[1], log10(10 ^ x_val[2] / 2), x_val[2], x_val[2]), 
    col = "#DBE5F1", border = NA
);

abline(a = 0, b = 1, lty = 2);
# Major ticks
tick_value <- c(1, 5, 10, 50, 100);
abline(h = log10(tick_value), v = log10(tick_value), lty = 2, col = "#C5C5C5");
axis(1, at = log10(tick_value), labels = tick_value, las = 1);
axis(2, at = log10(tick_value), labels = tick_value, las = 1);
# Minor ticks
tick_value <- c(2, 3, 4, 6, 7, 8, 9, 20, 30, 40, 60, 70, 80, 90);
axis(1, at = log10(tick_value), labels = FALSE, tcl = -0.3);
axis(2, at = log10(tick_value), labels = FALSE, tcl = -0.3);
# Draw gene relative risk and gene name
points(relative_risk$x, relative_risk$y, pch = 19, col = "#C0504D");
text(relative_risk$x, relative_risk$y, relative_risk$Gene_name, cex = 0.8, font = 3, pos = 1);
dev.off();

# === Fig. 3b ===

HPO_freq_1 <- read.table("data/HPO_freq_clinical.txt", header = TRUE, sep = "\t", quote = "", check.names = FALSE);
HPO_freq_2 <- read.table("data/HPO_freq_research.txt", header = TRUE, sep = "\t", quote = "", check.names = FALSE);

rownames(HPO_freq_1) <- HPO_freq_1$HPO_ID;
rownames(HPO_freq_2) <- HPO_freq_2$HPO_ID;

HPO_freq <- data.frame(
    HPO_ID = union(HPO_freq_1$HPO_ID, HPO_freq_2$HPO_ID), 
    HPO_term = "", 
    Freq_x = 0, 
    Freq_y = 0, 
    Color = "#4F81BD", 
    stringsAsFactors = FALSE
);
rownames(HPO_freq) <- HPO_freq$HPO_ID;

HPO_freq[rownames(HPO_freq_1), ]$HPO_term <- HPO_freq_1$HPO_term;
HPO_freq[rownames(HPO_freq_2), ]$HPO_term <- HPO_freq_2$HPO_term;
HPO_freq[rownames(HPO_freq_1), ]$Freq_x <- HPO_freq_1$Freq;
HPO_freq[rownames(HPO_freq_2), ]$Freq_y <- HPO_freq_2$Freq;
HPO_freq[HPO_freq$Freq_x == 0 | HPO_freq$Freq_y == 0, ]$Color <- "#7F7F7F";

label_list <- c(
    "Abnormality of the cardiovascular system", "Abnormal morphology of the great vessels", "Abnormal aortic morphology", 
    "Abnormal ventriculoarterial connection", "Conotruncal defect", "Hypoplastic heart", "Tetralogy of Fallot", 
    "Transposition of the great arteries", "Congenital malformation of the great arteries", "Atrial septal defect", 
    "Ventricular septal defect", "Abnormal cardiovascular system physiology", "Patent foramen ovale", 
    "Patent ductus arteriosus");
HPO_freq[HPO_freq$HPO_term %in% label_list, ]$Label <- HPO_freq[HPO_freq$HPO_term %in% label_list, ]$HPO_term;

filename <- "figures/Fig_3b.pdf";
pdf(file = filename, height = 7.2, width = 7.2);
par(mar = c(3.5, 3.5, 1, 1), mgp = c(2.0, 0.6, 0));
x_label <- "HPO frequency in clinical cohort";
y_label <- "HPO frequency in research cohort";
plot(NULL, NULL, xlab = x_label, ylab = y_label, xlim = c(0, 1), ylim = c(0, 1), 
     xaxt = "n", yaxt = "n", bty = "l");
# Major ticks
tick_value <- c(0, 0.01, 0.1, 0.5, 1);
abline(h = sqrt(tick_value), v = sqrt(tick_value), lty = 2, col = "#C5C5C5");
axis(1, at = sqrt(tick_value), labels = tick_value, las = 1);
axis(2, at = sqrt(tick_value), labels = tick_value, las = 1);
# Minor ticks
tick_value <- c(0.05, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9);
axis(1, at = sqrt(tick_value), labels = FALSE, tcl = -0.3);
axis(2, at = sqrt(tick_value), labels = FALSE, tcl = -0.3);
abline(a = 0, b = 1, lty = 2);
lines(c(0, 1), c(0, sqrt(0.5)), lty = 2, col = "#A0A0A0");
lines(c(0, sqrt(0.5)), c(0, 1), lty = 2, col = "#A0A0A0");
points(sqrt(HPO_freq$Freq_x), sqrt(HPO_freq$Freq_y), pch = 19, col = HPO_freq$Color);
# Label the HPO terms
label_list <- c(
    "Abnormality of the cardiovascular system", "Abnormal morphology of the great vessels", "Abnormal aortic morphology", 
    "Abnormal ventriculoarterial connection", "Conotruncal defect", "Hypoplastic heart", "Tetralogy of Fallot", 
    "Transposition of the great arteries", "Congenital malformation of the great arteries", "Atrial septal defect", 
    "Ventricular septal defect", "Abnormal cardiovascular system physiology", "Patent foramen ovale", 
    "Patent ductus arteriosus");
temp_data <- HPO_freq[HPO_freq$HPO_term %in% label_list, ];
text(sqrt(temp_data$Freq_x), sqrt(temp_data$Freq_y), labels = temp_data$HPO_term, cex = 0.8, xpd = TRUE);
temp <- dev.off();

# === Fig. 3c ===

HPO_matrix <- readRDS("data/HPO_matrix_combined.rds");
sample_subtype <- readRDS("data/sample_subtype.rds");

subtype_list <- c("ASD", "AVC", "CTD", "D-TGA", "TOF", "LVO", "HLHS", "HTX", "Other");

subtype_color <- c(
    "ASD"   = "#1F77B4", 
    "AVC"   = "#FF7F0E", 
    "CTD"   = "#2CA02C", 
    "D-TGA" = "#D62728", 
    "TOF"   = "#9467BD", 
    "LVO"   = "#8C564B", 
    "HLHS"  = "#E377C2", 
    "HTX"   = "#17BECF", 
    "Other" = "#7F7F7F"
);

HPO_term_list <- c(
    "Tetralogy of Fallot", "Hypoplastic heart", "Transposition of the great arteries", "Atrioventricular canal defect", 
    "Abnormal aortic valve cusp morphology", "Secundum atrial septal defect", "Abnormal anatomic location of the heart",
    "Coarctation of aorta", "Conotruncal defect", "Abnormal spatial orientation of the cardiac segments", "Dextrocardia", 
    "Truncus arteriosus", "Pulmonic stenosis", "Double outlet right ventricle", "Pulmonary valve atresia"
);

temp_data <- HPO_matrix[HPO_term_list, ];

dend_raw <- as.dendrogram(hclust(dist(t(temp_data)), method = "ward.D2"));
dend_rotated <- dend_raw;
dend_temp_1 <- dend_rotated[[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[1]];
dend_temp_2 <- dend_rotated[[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]];
dend_rotated[[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[1]] <- dend_temp_2;
dend_rotated[[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]][[2]] <- dend_temp_1;
dend_rotated <- as.hclust(dend_rotated);

annotation_col <- data.frame(
    Cohort = sample_subtype$Cohort, 
    stringsAsFactors = FALSE
);
rownames(annotation_col) <- sample_subtype$Sample_ID;
for (subtype in subtype_list) {
    annotation_col[[subtype]] <- as.character(sample_subtype$Subtype == subtype);
}
annotation_col <- rev(annotation_col);

annotation_colors <- list("Cohort" = c(Clinical = "#293BA8", Research = "#B72025"));
for (subtype in subtype_list) {
    annotation_colors[[subtype]] <- c("TRUE" = subtype_color[[subtype]], "FALSE" = NA)
}

filename <- "figures/Fig_3c.pdf";
pheatmap(temp_data, color = colorRampPalette(c("#E8E8E8", "#B2182B"))(2), 
    cluster_rows = TRUE, cluster_cols = dend_rotated, clustering_method = "ward.D2", 
    annotation_col = annotation_col, annotation_colors = annotation_colors, 
    legend = FALSE, annotation_legend = FALSE, 
    cellwidth = 500 / ncol(temp_data), cellheight = 12, 
    show_rownames = TRUE, show_colnames = FALSE, filename=filename);