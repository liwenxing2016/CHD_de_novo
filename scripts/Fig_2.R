dir.create("figures", showWarnings = FALSE);

data <- read.table("data/burden_overall.txt", header = TRUE, sep = "\t", quote = "", check.names = FALSE);

DNV_list <- c("Synonymous", "Damaging", "D-mis",
    "MisFit_S < 0.002", "MisFit_S [0.002, 0.005)", "MisFit_S [0.005, 0.02)", "MisFit_S [0.02, 0.05)", "MisFit_S \u2265 0.05",
    "LoF",
    "S_het_Zeng < 0.01", "S_het_Zeng [0.01, 0.05)", "S_het_Zeng [0.05, 0.1)", "S_het_Zeng [0.1, 0.2)", "S_het_Zeng \u2265 0.2");
group_list <- c("All genes", "Excluding known genes");
group_color <- c("#C0504D", "#4F81BD");
shadow_color <- c(NA, NA, "#CCD8E6", rep("#E5EBF2", 5), "#FADAB5", rep("#FCECDA", 5));
metrics_list <- c("MisFit_S", "S_het_Zeng");
metrics_anno <- list(expression("Missense by MisFit-S score"), expression("LoF by " * italic(s)[het] * " score"));

result <- data[data$DNV_name %in% DNV_list, ];
result$DNV_name <- factor(result$DNV_name, levels = DNV_list);
result$Group <- factor(result$Group, levels = group_list);
result <- result[order(result$Group, result$DNV_name), ];
result$Metrics[is.na(result$Metrics)] <- "";
result$Significance <- gsub("n.s.", "", result$Significance, fixed = TRUE);
result$Enrichment <- log2(result$Enrichment);
result$En.Lower_95CI <- log2(result$En.Lower_95CI);
result$En.Upper_95CI <- log2(result$En.Upper_95CI);

n_DNV <- length(DNV_list);
n_group <- length(group_list);
x_gap <- 1 / (n_group + 1);
x_lim <- c(0.5, n_DNV + 0.5);
y_lim <- c(-0.8, 4.2);
y_at <- 0:4;
height <- 4;
width <- 10;
y_gap <- (y_lim[2] - y_lim[1]) * 0.1 / height;

cairo_pdf("figures/Fig_2.pdf", height = height, width = width);
par(mar = c(5.5, 3.5, 1, 1), mgp = c(2.0, 0.8, 0));
plot(NULL, NULL, xlim = x_lim, ylim = y_lim, xlab = "", ylab = "Enrichment rate", xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i", bty = "l");
for (i in 1:n_DNV) {
    if (!is.na(shadow_color[i])) {
        rect(i - 0.5, y_lim[1], i + 0.5, y_lim[2], border = NA, col = shadow_color[i]);
    }
}
lines(c(x_lim[1], x_lim[2]), c(y_lim[1], y_lim[1]));
axis(1, at = 1:n_DNV, labels = rep("", n_DNV));
axis(2, at = y_at, labels = 2 ^ y_at, las = 1);
abline(h = 0, lty = 2);
abline(h = setdiff(y_at, 0), lty = 2, col = "#C5C5C5");

for (i in 1:n_DNV) {
    for (j in 1:n_group) {
        index <- i + (j - 1) * n_DNV;
        x_point <- i - 0.5 + x_gap * j;
        y_point <- result$Enrichment[index];
        y_lCI <- result$En.Lower_95CI[index];
        y_uCI <- result$En.Upper_95CI[index];
        points(x_point, y_point, col = group_color[j], pch = 19, cex = 1.5);
        lines(c(x_point, x_point), c(y_lCI, y_uCI), col = group_color[j], lwd = 2);
        lines(c(x_point - 0.05, x_point + 0.05), c(y_lCI, y_lCI), col = group_color[j], lwd = 2);
        lines(c(x_point - 0.05, x_point + 0.05), c(y_uCI, y_uCI), col = group_color[j], lwd = 2);
        text(x_point, y_uCI - y_gap * 1.5, result$Significance[index], pos = 3, xpd = TRUE);
    }
    if (result$Metrics[i] == "") {
        text(i + 0.2, y_lim[1] - y_gap * 2.5, DNV_list[i], pos = 2, srt = 30, xpd = TRUE);
    } else {
        text(i + 0.2, y_lim[1] - y_gap * 2.5, trimws(gsub(result$Metrics[i], "", DNV_list[i], fixed = TRUE)), cex = 0.8, pos = 2, srt = 30, xpd = TRUE);
    }
}

for (i in 1:length(metrics_list)) {
    x_left <- x_lim[1] + min(which(result$Metrics == metrics_list[i])) - 1 + 0.1;
    x_right <- x_left + sum(result$Metrics == metrics_list[i]) / n_group - 0.2;
    y_anno <- y_lim[1] - y_gap * 10;
    lines(c(x_left, x_right), c(y_anno, y_anno), xpd = TRUE);
    lines(c(x_left, x_left), c(y_anno, y_anno + y_gap), xpd = TRUE);
    lines(c(x_right, x_right), c(y_anno, y_anno + y_gap), xpd = TRUE);
    text((x_left + x_right) / 2, y_anno, metrics_anno[[i]], pos = 1, xpd = TRUE);
}

x_pos <- x_lim[1] + 0.5;
for (i in 1:n_group) {
    y_text <- y_lim[2] - y_gap * 2 - (i - 1) * y_gap * 3;
    points(x_pos, y_text, col = group_color[i], pch = 19, cex = 1.5);
    lines(c(x_pos - 0.2, x_pos + 0.2), c(y_text, y_text), col = group_color[i], lwd = 2);
    text(x_pos + 0.2, y_text, group_list[i], pos = 4);
}
sig_label <- c(expression(italic(P) ~ "< 0.05"), expression(italic(P) ~ "< 0.01"), expression(italic(P) ~ "< 0.001"));
for (i in 1:3) {
    y_text <- y_lim[2] - n_group * y_gap * 3 - i * y_gap * 3;
    text(x_pos, y_text, paste(rep("*", i), collapse = ""));
    text(x_pos + 0.2, y_text, sig_label[i], pos = 4);
}
dev.off();
