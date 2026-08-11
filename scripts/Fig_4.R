dir.create("figures", showWarnings = FALSE);

# === Functions ===
plot_gene_function_group <- function(data, group_width=NULL, color_list=NULL, height=7, width=7, filename=NULL) {
    # Step 1. Create gene count in each group
    gene_group <- as.character(sort(unique(data$Gene_group)));
    function_group <- as.character(sort(unique(data$Function_group)));
    gene_group_count <- data.frame(matrix(rep(0, length(gene_group) * length(function_group)), nrow = length(function_group)));
    rownames(gene_group_count) <- function_group;
    colnames(gene_group_count) <- gene_group;
    for (i in c(1:length(function_group))) {
        for (j in c(1:length(gene_group))) {
            gene_list <- data[data$Function_group == function_group[i] & data$Gene_group == gene_group[j], ]$Gene_name;
            gene_group_count[function_group[i], gene_group[j]] <- length(gene_list);
        }
    }
    # Step 2. Set parameters for plotting
    if (is.null(group_width)) {
        group_width <- rep(3, length(gene_group));
    }
    if (is.null(color_list) | length(color_list) < length(function_group)) {
        color_list <- rainbow(length(function_group));
    }
    x_gap <- 0.1;
    y_gap <- 0.5;
    group_height <- ceiling(sweep(gene_group_count, 2, group_width, "/"));
    box_height <- max(apply(group_height, 2, sum)) + y_gap * (length(function_group) - 1);
    box_width <- sum(group_width) + x_gap * (length(group_width) - 1);
    x_lim <- c(-1.4, box_width + 0.1);
    y_lim <- c(-1.4, box_height + 1.6);
    x_pos <- cumsum(c(0, group_width + x_gap))[1:length(group_width)];
    names(x_pos) <- gene_group;
    y_pos <- box_height - cumsum(rbind(c(0, 0), group_height + y_gap))[1:nrow(group_height), ];
    rownames(y_pos) <- function_group;
    colnames(y_pos) <- gene_group;
    # Step 3. Plot gene functional group
    # Set filename
    if (is.null(filename)) {
        filename <- "Gene_functional_group.png";
    }
    file_extension <- substr(filename, nchar(filename) - 3, nchar(filename));
    if (file_extension == ".png") {
        png(filename, height = height, width = width, units = "in", res = 600);
    } else if (file_extension == ".pdf") {
        pdf(filename, height = height, width = width);
    }
    par(mar=c(0, 0, 0, 0));
    plot(NULL, NULL, xlim=x_lim, ylim=y_lim, xaxt="n", yaxt="n", xaxs="i", yaxs="i", xlab="", ylab="", bty="n");
    for (i in c(1:length(function_group))) {
        for (j in c(1:length(gene_group))) {
            # Draw background box
            x_left <- x_pos[j];
            x_right <- x_left + group_width[j];
            y_top <- y_pos[i, j] + y_gap / 2;
            y_bottom <- y_top - group_height[i, j] - y_gap / 2;
            rect(x_left, y_bottom, x_right, y_top, col = color_list[i]);
            # Draw gene group
            if (i == 1) {
                x_text <- (x_left + x_right) / 2;
                y_text <- y_top + 0.6;
                temp_label <- paste(gene_group[j], " (", sum(gene_group_count[, j]), ")", sep = "");
                text(x_text, y_text, temp_label, font = 2, cex = 1.2);
            }
            # Draw functional group
            if (j == 1) {
                x_text <- x_left;
                y_text <- (y_top + y_bottom) / 2;
                line_count <- length(unlist(strsplit(function_group[i], " ")));
                line_height <- strheight("AA") * 1.5;
                text(x_text, y_text + line_height / 2, gsub(" ", "\n", function_group[i]), font = 2, pos = 2);
                text(x_text, y_text - line_count * line_height / 2, paste(sum(gene_group_count[i, ]), "genes"), pos = 2);
            }
            # Draw genes
            gene_list <- data[data$Function_group == function_group[i] & data$Gene_group == gene_group[j], ]$Gene_name;
            temp_data <- data[data$Gene_name %in% gene_list, ];
            temp_data <- temp_data[order(temp_data$Gene_name), ];
            temp_data$font <- 3;
            temp_data[temp_data$FDR < 0.01, ]$font <- 4;
            temp_data$str_width <- strwidth(temp_data$Gene_name, font = temp_data$font, cex = 1);
            x_text <- x_pos[j] + rep(c(1:group_width[j]), times = group_height[i, j])[1:length(gene_list)] - 1;
            y_text <- y_pos[i, j] - rep(c(1:group_height[i, j]), each = group_width[j])[1:length(gene_list)] + 0.5;
            text(x_text, y_text, temp_data$Gene_name, font = temp_data$font, pos = 4);
            text(x_text + temp_data$str_width + 0.02, y_text + 0.2, temp_data$Gene_label, cex = 0.6, pos = 4);
        }
    }
    # Step 4. Draw legend
    if (sum(group_height[, 1]) < sum(group_height[, 2])) {
        x_text <- x_pos[1] - 0.1;
        y_text <- sum(group_height[, 2]) - sum(group_height[, 1]) - 1 + y_gap / 2;
    } else {
        x_text <- x_pos[2] - 0.1;
        y_text <- sum(group_height[, 1]) - sum(group_height[, 2]) - 1 + y_gap / 2;
    }
    legend_text <- expression("Significance: " * bolditalic("FDR") * bold(" < 0.01") * ", " * italic("FDR") * " < 0.05");
    text(x_text, y_text, legend_text, pos = 4);
    text(x_text, y_text - 0.8, "†", cex = 0.6, pos = 4);
    text(x_text, y_text - 1, "  Known NDD genes", pos = 4);
    text(x_text, y_text - 1.8, "‡", cex = 0.6, pos = 4);
    text(x_text, y_text - 2, "  CHD-implicated genes (OMIM)", pos = 4);
    temp <- dev.off();
}

plot_gene_contribution <- function(data, subtype_list, title = NULL, gene_label = NULL, 
                                   height = NULL, width = NULL, filename = NULL) {
    x_lim <- c(-5, length(subtype_list) + 1);
    if (is.null(title)) {
        y_lim <- c(-3, nrow(data) + 1);
    } else {
        y_lim <- c(-3, nrow(data) + 2);
    }
    if (is.null(height)) {
        height <- (y_lim[2] - y_lim[1]) / 5;
    }
    if (is.null(width)) {
        width <- (x_lim[2] - x_lim[1]) / 5;
    }
    if (is.null(filename)) {
        filename <- "Gene_contribution.png";
    }
    file_extension <- substr(filename, nchar(filename) - 3, nchar(filename));
    if (file_extension == ".png") {
        png(filename, height = height, width = width, units = "in", res = 600);
    } else if (file_extension == ".pdf") {
        pdf(filename, height = height, width = width);
    }
    par(mar = c(0, 0, 0, 0));
    plot(NULL, NULL, xlim = x_lim, ylim = y_lim, xlab = "", ylab = "", 
         xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i", bty = "n");
    if (!is.null(title)) {
        x_text <- (1 + length(subtype_list)) / 2;
        y_text <- nrow(data) + 1;
        text(x_text, y_text, title, font = 2, cex = 1.2, pos = 3);
    }
    for (i in seq(2, length(subtype_list), 2)) {
        rect(i - 0.5, 0.5, i + 0.5, nrow(data) + 0.5, col = "#F0F0F0", border = NA);
    }
    for (i in c(1:length(subtype_list))) {
        text(i + 0.6, 0.1, subtype_list[i], srt = 60, pos = 2, xpd = TRUE);
    }
    for (i in c(1:nrow(data))) {
        if (!is.null(gene_label) & data$Gene_name[i] %in% gene_label) {
            color <- "#FF0000";
        } else {
            color <- "#000000";
        }
        text(0.7, nrow(data) - i + 1, data$Gene_name[i], col = color, font = 3, pos = 2, xpd = TRUE);
    }
    for (i in c(1:nrow(data))) {
        for (j in c(1:length(subtype_list))) {
            x_text <- j;
            y_text <- nrow(data) - i + 1;
            point_cex <- data[i, paste(subtype_list[j], ".Ratio", sep="")];
            point_cex <- sqrt(point_cex) * 2;
            points(x_text, y_text, pch = 19, cex = point_cex, col = data$Gene_color[i]);
        }
    }
    temp <- dev.off();
}

# === Fig. 4a ===

gene_function_group <- read.table("data/gene_function_group.txt", header = TRUE, stringsAsFactors = FALSE, 
                                  quote = "", comment.char = "", check.names = FALSE, sep = "\t");

gene_function_group$Gene_group <- factor(gene_function_group$Gene_group, levels = c("Putative new CHD genes", "Known CHD genes"));

color.function_group <- c("#DBE5F1", "#FDEADA", "#EBF1DD", "#EDEDED");
names(color.function_group) <- c("Gene expression regulation", "Developmental signaling", "Cytoskeleton", "Other");

filename <- "figures/Fig_4a.pdf";
plot_gene_function_group(gene_function_group, c(3, 3), color.function_group, 6.0, 7.6, filename);

# === Fig. 4b ===

burden <- read.table("data/burden_CHD_genes.txt", header = TRUE, stringsAsFactors = FALSE, 
                     quote = "", comment.char = "", check.names = FALSE, sep = "\t");

filename <- "figures/Fig_4b.pdf";
pdf(file = filename, height = 3.5, width = 7);

gene_group <- c("Novel CHD not NDD", "Novel CHD with NDD", "Known CHD not NDD", "Known CHD with NDD");
dnv_label <- c("Synonymous", "D-mis", "LoF");
group_color <- c("#C0392B", "#F0932B", "#3A6FB0", "#31AEC4");

par(mar = c(3, 4, 0.5, 12), mgp = c(2.5, 0.7, 0));
plot(NULL, NULL, xlim = c(0.5, 3.5), ylim = c(-1.8, 5.8), xlab = "", ylab = "Enrichment rate", 
     xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i", bty = "l");
abline(h = c(-1, 1:5), lty = 2, col = "#C5C5C5");
abline(h = 0, lty = 2);
axis(1, at = 1:3, labels = dnv_label);
axis(2, at = -1:5, labels = 2 ^ (-1:5), las = 1);
# Draw the enrichment rate of each gene group
for (i in 1:3) {
    for (j in 1:4) {
        temp <- burden[burden$CHD_gene_group == gene_group[j] & burden$DNV_name == dnv_label[i], ];
        x <- i - 0.5 + 0.2 * j;
        y <- log2(c(temp$Enrichment, temp$En.Lower_95CI, temp$En.Upper_95CI));
        segments(x, y[2], x, y[3], col = group_color[j], lwd = 2);
        segments(x - 0.05, y[2:3], x + 0.05, y[2:3], col = group_color[j], lwd = 2);
        points(x, y[1], col = group_color[j], pch = 19, cex = 1.5);
        text(x, y[3], gsub("n.s.", "", temp$Significance, fixed = TRUE), pos = 3, offset = -0.15, xpd = TRUE);
    }
}
# Legend
par(xpd = TRUE);
text(3.62, c(5.5, 3.0, 0.5), c("Putative new CHD genes", "Known CHD genes", "Significance"), pos = 4, font = 2);
segments(3.72, c(4.8, 4.1, 2.3, 1.6), 3.90, c(4.8, 4.1, 2.3, 1.6), col = group_color, lwd = 2);
points(rep(3.81, 4), c(4.8, 4.1, 2.3, 1.6), col = group_color, pch = 19, cex = 1.5);
text(3.90, c(4.8, 4.1, 2.3, 1.6), rep(c("Non-NDD", "Known-NDD"), 2), pos = 4);
text(3.80, c(-0.15, -0.85, -1.55), c("*", "**", "***"), cex = 1.2);
text(3.88, c(-0.2, -0.9, -1.6), expression(italic(P) < 0.05, italic(P) < 0.01, italic(P) < 0.001), pos = 4);
dev.off();

# === Fig. 4c ===

similarity <- read.table("data/carriers_phenotype_similarity.txt", header = TRUE, stringsAsFactors = FALSE, 
                         quote = "", comment.char = "", check.names = FALSE, sep = "\t");

x_lim <- range(similarity$log_N);
y_lim <- range(similarity$log_P);
# Draw the scatter plot
filename <- "figures/Fig_4c.pdf";
pdf(file = filename, height = 5, width = 7.5);
par(mar = c(3, 3, 1, 1), mgp = c(1.8, 0.6, 0));
y_lab = expression("Phenotypic similarity vs. random [" * -log[10] * "(" * italic(P) * ")]");
plot(NULL, NULL, xlim = x_lim, ylim = y_lim, xlab = "Number of probands", 
    ylab = y_lab, xaxt = "n", bty = "l", las = 1);
# Major ticks
tick_value <- c(5, 10, 20, 50);
axis(1, at = log10(tick_value), labels = tick_value);
# Minor ticks
tick_value <- c(2, 3, 4, 6, 7, 8, 9, 12, 14, 16, 18, 30, 40, 60, 70, 80, 90);
axis(1, at = log10(tick_value), labels = FALSE, tcl = -0.3);
abline(h = -log10(0.05), lty = 2);
abline(h = pretty(similarity$log_P), lty = 2, col = "#C5C5C5");
# Trend line of putative new CHD genes
x <- similarity[similarity$Gene_group == "Putative new CHD genes", ]$log_N;
y <- similarity[similarity$Gene_group == "Putative new CHD genes", ]$log_P;
abline(lm(y ~ x), col = "#E5B9B7", lwd = 2, lty = 2);
# Trend line of known CHD genes
x <- similarity[similarity$Gene_group == "Known CHD genes", ]$log_N;
y <- similarity[similarity$Gene_group == "Known CHD genes", ]$log_P;
abline(lm(y ~ x), col = "#B8CCE4", lwd = 2, lty = 2);
points(similarity$log_N, similarity$log_P, pch = 19, col = similarity$Color, cex = 1);
text(similarity$log_N, similarity$log_P, similarity$Label, font = 3, cex = 0.8, pos = 3, xpd = TRUE);
temp <- dev.off();

# === Fig. 4d ===

gene_subtype_ratio <- read.table("data/gene_subtype_ratio.txt", header = TRUE, stringsAsFactors = FALSE, 
                                 quote = "", comment.char = "", check.names = FALSE, sep = "\t");

subtype_list <- c("ASD", "AVC", "CTD", "D-TGA", "TOF", "LVO", "HLHS", "HTX");
subtype_enriched_genes <- c("CDKL2", "VEGFA", "ZMIZ1", "RBFOX2", "FOXF1", "SMAD2", "GATA6", "GATA4", "MYRF", "RPL11", "EHMT1", "ANKRD11");

filename <- "figures/Fig_4d.putative_new_CHD_genes.pdf";
plot_gene_contribution(gene_subtype_ratio[gene_subtype_ratio$Known_CHD != "Yes", ], subtype_list, title = NULL, 
    gene_label = subtype_enriched_genes, height = NULL, width = 3.2, filename = filename);

filename <- "figures/Fig_4d.known_CHD_genes.pdf";
plot_gene_contribution(gene_subtype_ratio[gene_subtype_ratio$Known_CHD == "Yes", ], subtype_list, title = NULL, 
    gene_label = subtype_enriched_genes, height = NULL, width = 3.2, filename = filename);