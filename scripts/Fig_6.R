dir.create("figures", showWarnings = FALSE);

# === Functions ===
string_width <- function(text, units = "user", cex = 1, font = 1, srt = 30, family = "") {
    text[is.na(text)] <- "";
    result <- c();
    for (i in c(1:length(text))) {
        w <- strwidth(text[i], units = units, cex = cex, font = font, family = family);
        h <- strheight(text[i], units = units, cex = cex, font = font, family = family);
        theta <- srt * pi / 180;
        width <- abs(w * cos(theta)) + abs(h * sin(theta));
        result <- c(result, width);
    }
    return(result);
}

string_height <- function(text, units = "user", cex = 1, font = 1, srt = 30, family = "") {
    text[is.na(text)] <- "";
    result <- c();
    for (i in c(1:length(text))) {
        w <- strwidth(text[i], units = units, cex = cex, font = font, family = family);
        h <- strheight(text[i], units = units, cex = cex, font = font, family = family);
        theta <- srt * pi / 180;
        height <- abs(w * sin(theta)) + abs(h * cos(theta));
        result <- c(result, height);
    }
    return(result);
}

estimated_PAR.bar_plot <- function(
    burden_result,       # Results from the burden_analysis function
    split_list,          # Name list of the burden_analysis object
    split_label,         # Label list of the burden_analysis object
    group_list = NULL,   # List of Group_name in the burden_analysis object
    split_color = NULL,  # Color list of each group in the burden_analysis object
    shadow_color = NULL, # Color list of the shadow of each Group_name
    y_lim = NULL,        # Limit of the y-axis
    correct_PAR = TRUE,  # Whether to correct the estimated PAR
    srt.x_label = 30,    # Rotation angle of x-axis labels
    show_metrics = TRUE, # Whether to show metrics in x-axis labels
    metrics_anno = NULL, # Annotation of metrics
    show_legend = TRUE,  # Whether to show figure legend
    legend_pos.x = NULL, # x-axis position (ratio of the plot width) of legend
    height = 5,          # Height of the figure
    width = 10,          # Width of the figure
    filename = NULL      # Filename of the figure, can be ".png" or ".pdf" format
    ) {
    # Get required burden results
    for (i in c(1:length(split_list))) {
        group <- split_list[i];
        temp_result <- burden_result[[group]][burden_result[[group]]$Group_name %in% group_list, ];
        temp_result$Group_name <- factor(temp_result$Group_name, levels = group_list);
        temp_result$P.value <- as.numeric(temp_result$P.value);
        temp_result <- temp_result[order(temp_result$Group_name), ];
        if (correct_PAR == TRUE) {
            temp_result <- correct_burden_PAR(temp_result);
        }
        if (i == 1) {
            result <- temp_result;
        } else {
            result <- rbind(result, temp_result);
        }
    }
    result$Group <- rep(split_list, each = nrow(result) / length(split_list));
    result$Significance <- gsub("n.s.", "", result$Significance, fixed=TRUE);
    # === Start plot ===
    if (is.null(split_color)) {
        split_color <- c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B", "#E377C2", "#BCBD22", "#17BECF");
    }
    # Get height and width of de novo names
    Group_name.count <- length(group_list);
    temp_label <- c();
    for (i in c(1:Group_name.count)) {
        for (j in c(1:length(split_list))) {
            index <- i + (j - 1) * Group_name.count;
            temp_name <- as.character(result$Group_name[i]);
            if (result$Metrics[index] == "") {
                temp_label <- c(temp_label, temp_name);
            } else {
                temp_label <- c(temp_label, trimws(gsub(result$Metrics[index], "", temp_name)));
            }
        }
    }
    plot.new();
    Group_name.width <- string_width(temp_label, units = "inches", srt = srt.x_label);
    Group_name.height <- string_height(temp_label, units = "inches", srt = srt.x_label);
    temp <- dev.off();
    # Drawing parameters
    x_gap <- 1 / (length(split_list) + 1);
    x_lim <- c(0.5, Group_name.count + 0.5);
    if (is.null(y_lim)) {
        y_min <- min(result$Estimated.PAR);
        if (correct_PAR == TRUE) {
            y_min <- ifelse(y_min > 0, y_min, 0);
        }
        y_max <- max(result$Estimated.PAR);
        y_lim <- c(y_min - (y_max - y_min) * 0.04, y_max + (y_max - y_min) * 0.04);
    }
    y_range <- y_lim[2] - y_lim[1];
    y_gap <- (y_lim[2] - y_lim[1]) * 0.02;
    fig.height <- height + max(Group_name.height) + 0.2;
    fig.height <- ifelse(show_metrics, fig.height + 0.3, fig.height);
    fig.width  <- width;
    # Filename
    if (is.null(filename)) {
        filename <- "Estimated_PAR.bar_plot.png";
    }
    file_extension <- substr(filename, nchar(filename) - 3, nchar(filename));
    if (file_extension == ".png") {
        png(filename, height = fig.height, width = fig.width, units = "in", res = 600);
    } else if (file_extension == ".pdf") {
        pdf(filename, height = fig.height, width = fig.width);
    }
    # Start plot
    par(mai = c(fig.height - height, 0.9, 0.2, 0.2), mgp = c(3.0, 0.8, 0));
    plot(NULL, NULL, xlim=x_lim, ylim=y_lim, xlab="", xaxt="n", yaxt="n", ylab="Estimated PAR", xaxs="i", yaxs="i", bty="l");
    # Add shadow_color of each Group_name
    if (!is.null(shadow_color)) {
        for (i in c(1:length(shadow_color))) {
            if (!is.na(shadow_color[i])) {
                rect(i - 0.5, y_lim[1], i + 0.5, y_lim[2], border=NA, col=shadow_color[i]);
            }
        }
        lines(c(x_lim[1], x_lim[2]), c(y_lim[1], y_lim[1]));
    }
    # Add x-axis and y-axis
    axis(1, at = c(1:Group_name.count), labels = rep("", Group_name.count));
    y_at <- pretty(y_lim);
    y_label <- formatC(y_at, format = "f", digits = 2);
    axis(2, at = y_at, labels = y_label, las = 1);
    if (y_lim[1] < 0 & y_lim[2] > 0) {
        abline(h = 0, lty = 2);
    }
    abline(h = setdiff(y_at, 0), lty = 2, col = "#C5C5C5");
    metrics_list <- c();
    for (i in c(1:Group_name.count)) {
        x_pos <- i - 0.5;
        for (j in c(1:length(split_list))) {
            index <- i + (j - 1) * Group_name.count;
            if (!is.na(result$Estimated.PAR[index])) {
                # Draw bar
                x_left <- x_pos + x_gap * (j - 0.4);
                x_right <- x_pos + x_gap * (j + 0.4);
                y_bottom <- 0;
                y_top <- result$Estimated.PAR[index];
                rect(x_left, y_bottom, x_right, y_top, col=split_color[j]);
                if (correct_PAR == FALSE) {
                    # Draw confidence interval and significance
                    x_text <- (x_left + x_right) / 2;
                    bar_width <- x_gap * 0.2;
                    y_uCI <- result$PAR.Upper_95CI[index];
                    y_lCI <- result$PAR.Lower_95CI[index];
                    lines(c(x_text, x_text), c(y_lCI, y_uCI));
                    lines(c(x_text - bar_width, x_text + bar_width), c(y_uCI, y_uCI));
                    lines(c(x_text - bar_width, x_text + bar_width), c(y_lCI, y_lCI));
                    if (y_top > 0) {
                        text(x_text, y_uCI - y_gap * 2, result$Significance[index], pos=3, xpd=TRUE);
                    } else {
                        text(x_text, y_lCI + y_gap, result$Significance[index], pos=1, xpd=TRUE);
                    }
                }
            }
        }
        if (srt.x_label %% 180 == 0) {
            x_text <- x_pos + 0.5;
            pos <- NULL;
        } else {
            x_text <- x_pos + 0.7;
            pos <- 2;
        }
        y_text <- y_lim[1] - y_gap * 10 / height;
        if (result$Metrics[index] == "") {
            text(x_text, y_text, result$Group_name[i], pos = pos, srt = srt.x_label, xpd = TRUE);
        } else {
            temp_label <- trimws(gsub(result$Metrics[index], "", result$Group_name[i]));
            text(x_text, y_text, temp_label, cex = 0.8, pos = pos, srt = srt.x_label, xpd = TRUE);
        }
        if (result$Metrics[index] != "" & !(result$Metrics[index] %in% metrics_list)) {
            metrics_list <- c(metrics_list, result$Metrics[index]);
        }
    }
    # Annotation of Metrics
    if (show_metrics == TRUE) {
        for (i in c(1:length(metrics_list))) {
            metrics <- metrics_list[i];
            y_anno <- y_lim[2] - y_range * (height + max(Group_name.height) + 0.2) / height;
            x_left <- x_lim[1] + min(which(result$Metrics == metrics)) - 1 + 0.1;
            x_right <- x_left + nrow(result[result$Metrics == metrics, ]) / length(split_list) - 0.2;
            x_anno <- (x_left + x_right) / 2;
            lines(c(x_left, x_right), c(y_anno, y_anno), xpd=TRUE);
            lines(c(x_left, x_left), c(y_anno, y_anno + y_gap), xpd=TRUE);
            lines(c(x_right, x_right), c(y_anno, y_anno + y_gap), xpd=TRUE);
            if (!is.null(metrics_anno)) {
                text(x_anno, y_anno, metrics_anno[[metrics]], pos=1, xpd=TRUE);
            } else {
                text(x_anno, y_anno, metrics, pos=1, xpd=TRUE);
            }
        }
    }
    # Legend
    if (show_legend == TRUE) {
        if (is.null(legend_pos.x)) {
            x_pos <- x_lim[1] + 0.5;
        } else {
            x_pos <- x_lim[1] + (x_lim[2] - x_lim[1]) * legend_pos.x;
        }
        y_pos <- y_lim[2] - y_gap * 6 / height;
        for (i in c(1:length(split_label))) {
            x_text <- x_pos;
            y_text <- y_pos - (i - 1) * y_gap * 10 / height;
            points(x_text, y_text, col=split_color[i], pch=15, cex=1.5);
            text(x_text + 0.05, y_text, split_label[i], pos=4);
        }
    }
    temp <- dev.off();
}

# Load required data
estimated_PAR <- readRDS("data/Estimated_PAR.rds");

split_list  <- c("Risk_genes", "Other_genes");
split_label <- c("CHD risk genes", "Other genes");
split_color <- c("#D62728", "#1F77B4");
subtype_list <- c("ASD", "AVC", "CTD", "D-TGA", "TOF", "LVO", "HLHS", "HTX", "Other");

# === Fig. 6a ===

cohort_list <- c("Combined", "Clinical", "Research");
filename <- "figures/Fig_6a.left.pdf";
estimated_PAR.bar_plot(estimated_PAR[["Combined"]], split_list, split_label, cohort_list, split_color, shadow_color = NULL, 
    y_lim = c(0, 0.108), correct_PAR = FALSE, srt.x_label = 30, show_metrics = FALSE, metrics_anno = NULL, 
    show_legend = TRUE, legend_pos.x = 0.08, height = 3, width = 3.5, filename = filename);

cohort_list <- c("Isolated CHD", "Syndromic CHD");
filename <- "figures/Fig_6a.middle.pdf";
estimated_PAR.bar_plot(estimated_PAR[["Research"]], split_list, split_label, cohort_list, split_color, shadow_color = NULL, 
    y_lim = c(0, 0.13), correct_PAR = FALSE, srt.x_label = 30, show_metrics = FALSE, metrics_anno = NULL, 
    show_legend = FALSE, legend_pos.x = 0.1, height = 3, width = 3, filename = filename);

cohort_list <- c("CHD + ECA only", "CHD + NDD only", "CHD + Both");
filename <- "figures/Fig_6a.right.pdf";
estimated_PAR.bar_plot(estimated_PAR[["Syndromic"]], split_list, split_label, cohort_list, split_color, shadow_color = NULL, 
    y_lim = c(0, 0.25), correct_PAR = FALSE, srt.x_label = 30, show_metrics = FALSE, metrics_anno = NULL, 
    show_legend = FALSE, legend_pos.x = 0.08, height = 3, width = 3.5, filename = filename);

# === Fig. 6b ===

filename <- "figures/Fig_6b.pdf";
estimated_PAR.bar_plot(estimated_PAR[["Subtype.gene"]], split_list, split_label, subtype_list, split_color, shadow_color = NULL, 
    y_lim = c(-0.095, 0.2), correct_PAR = FALSE, srt.x_label = 0, show_metrics = FALSE, metrics_anno = NULL, 
    show_legend = TRUE, legend_pos.x = 0.02, height = 3, width = 10, filename = filename);

# === Fig. 6c ===

split_list <- c("D-mis", "LoF");
split_color <- c("#17BECF", "#FF7F0E");

filename <- "figures/Fig_6c.pdf";
estimated_PAR.bar_plot(estimated_PAR[["Subtype.dnv"]], split_list, split_list, subtype_list, split_color, shadow_color = NULL, 
    y_lim = c(-0.07, 0.2), correct_PAR = FALSE, srt.x_label = 0, show_metrics = FALSE, metrics_anno = NULL, 
    show_legend = TRUE, legend_pos.x = 0.02, height = 3, width = 10, filename = filename);