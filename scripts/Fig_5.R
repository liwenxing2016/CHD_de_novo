dir.create("figures", showWarnings = FALSE);

library(trackViewer);
library(grid);

# === Fig. 5a lollipop plot ===

PIK3CA_lollipop <- read.table("data/PIK3CA_lollipop.txt", header = TRUE, stringsAsFactors = FALSE, 
                              quote = "", comment.char = "", check.names = FALSE, sep = "\t");

PIK3CA_domain   <- read.table("data/PIK3CA_protein_domain.txt", header = TRUE, stringsAsFactors = FALSE, 
                              quote = "", comment.char = "", check.names = FALSE, sep = "\t");

domain_color <- c("PI3K-ABD" = "#E9A3B4", "PI3K-RBD" = "#EFA13B", "C2 PI3K-type" = "#7DA894", 
                  "PIK helical" = "#8FA8C8", "PI3K/PI4K catalytic" = "#A99BC8", 
                  "G-loop" = "#F57C20", "Catalytic loop" = "#7DC242", "Activation loop" = "#4EC3F0");
dnv_color <- c("D-mis-1" = "#4F81BD", "D-mis-2" = "#4BACC6", "Other" = "#9BBB59");
aa_len <- 1068;

pos_list <- sort(unique(PIK3CA_lollipop$AA_pos));
sample.gr <- GRanges("chr3", IRanges(start = pos_list, width = 1, 
                     names = sapply(pos_list, function(p) PIK3CA_lollipop$Variant_name[PIK3CA_lollipop$AA_pos == p][1])));
sample.gr$score  <- as.integer(table(PIK3CA_lollipop$AA_pos)[as.character(pos_list)]);
sample.gr$color  <- lapply(pos_list, function(p) unname(dnv_color[PIK3CA_lollipop$DNV_group[PIK3CA_lollipop$AA_pos == p]]));
sample.gr$shape  <- lapply(pos_list, function(p) ifelse(PIK3CA_lollipop$Cohort[PIK3CA_lollipop$AA_pos == p] == "Clinical", "circle", "diamond"));
sample.gr$border <- "#404040";
sample.gr$label.parameter.rot <- 45;
sample.gr$cex <- 0.9;

# Domains first, regions afterwards so that loops are drawn on top of the catalytic domain
PIK3CA_domain <- PIK3CA_domain[order(match(PIK3CA_domain$Feature_type, c("Domain", "Region"))), ];
features <- GRanges("chr3", IRanges(start = PIK3CA_domain$Start_pos, end = PIK3CA_domain$End_pos));
features$fill <- unname(domain_color[PIK3CA_domain$Description]);
features$height <- 0.04;
features$featureLayerID <- "1";

pdf(file = "figures/Fig_5a.lollipop.pdf", height = 4.2, width = 12);
grid.newpage();
pushViewport(viewport(x = 0.5, y = 0.5, width = 0.97, height = 0.96, 
                      layout = grid.layout(2, 1, heights = unit(c(0.80, 3.60), "null"))));

pushViewport(viewport(layout.pos.row = 1, xscale = c(0, aa_len), yscale = c(0, 2)));
grid.text("PIK3CA", unit(10, "native"), unit(1.45, "native"), just = "left", gp = gpar(fontface = "bold", cex = 1.3));
grid.text("NM_006218", unit(10, "native"), unit(0.5, "native"), just = "left", gp = gpar(cex = 0.85));
grid.text(c("Domain", "Region"), unit(250, "native"), unit(c(1.45, 0.5), "native"), just = "right", gp = gpar(fontface = "bold", cex = 0.9));
grid.rect(unit(seq(280, 880, length.out = 5), "native"), unit(1.45, "native"), unit(2.6, "mm"), unit(2.6, "mm"), gp = gpar(fill = domain_color[1:5], col = NA));
grid.text(names(domain_color)[1:5], unit(seq(280, 880, length.out = 5) + 20, "native"), unit(1.45, "native"), just = "left", gp = gpar(cex = 0.85));
grid.rect(unit(seq(280, 580, length.out = 3), "native"), unit(0.5, "native"), unit(2.6, "mm"), unit(2.6, "mm"), gp = gpar(fill = domain_color[6:8], col = NA));
grid.text(names(domain_color)[6:8], unit(seq(280, 580, length.out = 3) + 20, "native"), unit(0.5, "native"), just = "left", gp = gpar(cex = 0.85));
popViewport();

pushViewport(viewport(layout.pos.row = 2));
lolliplot(sample.gr, features, ranges = GRanges("chr3", IRanges(0, aa_len)), 
          yaxis = FALSE, ylab = "", xaxis = FALSE, newpage = FALSE);
popViewport();

popViewport();
dev.off();

# === Fig. 5a tracks ===

PIK3CA_cancer  <- read.table("data/PIK3CA_cancer_hotspots.txt", header = TRUE, stringsAsFactors = FALSE, 
                              quote = "", comment.char = "", check.names = FALSE, sep = "\t");

PIK3CA_NDD     <- read.table("data/PIK3CA_NDD_sites.txt", header = TRUE, stringsAsFactors = FALSE, 
                              quote = "", comment.char = "", check.names = FALSE, sep = "\t");

site_label <- setNames(sub("[A-Za-z*]+$", "", sapply(pos_list, function(p) PIK3CA_lollipop$Variant_name[PIK3CA_lollipop$AA_pos == p][1])), pos_list);

pdf(file = "figures/Fig_5a.tracks.pdf", height = 2.4, width = 12);
layout(matrix(1:2, ncol = 1), heights = c(1, 1.25));

par(mar = c(0, 3.2, 0.3, 1), mgp = c(1.6, 0.8, 0), xaxs = "i", yaxs = "i", xpd = TRUE);
shared <- PIK3CA_cancer$AA_pos %in% pos_list;
plot(NULL, NULL, xlim = c(-30, aa_len + 30), ylim = c(-0.25, 3.9), axes = FALSE, xlab = "", ylab = "");
segments(PIK3CA_cancer$AA_pos, 0, PIK3CA_cancer$AA_pos, PIK3CA_cancer$log_count, col = "#808080");
points(PIK3CA_cancer$AA_pos, PIK3CA_cancer$log_count, pch = 21, col = "#808080", 
       cex = ifelse(shared, 1.7, 1.0), bg = ifelse(shared, "#D62728", "#FFC000"));
text(PIK3CA_cancer$AA_pos[shared], PIK3CA_cancer$log_count[shared], 
     site_label[as.character(PIK3CA_cancer$AA_pos[shared])], pos = 3, offset = 0.45, cex = 0.8);
segments(0, 0, aa_len, 0, lwd = 1.5);
axis(2, at = 0:3, las = 1, cex.axis = 0.8, pos = -30);
mtext(expression(log[10] * "(Count)"), side = 2, line = 1.6, cex = 0.8);
text(-10, 3.6, "Cancer Hotspots", adj = 0, font = 3, cex = 0.95);

par(mar = c(2.6, 3.2, 0.3, 1));
ndd <- as.data.frame(table(PIK3CA_NDD$AA_pos), stringsAsFactors = FALSE);
ndd$AA_pos <- as.numeric(ndd$Var1);
shared <- ndd$AA_pos %in% pos_list;
plot(NULL, NULL, xlim = c(-30, aa_len + 30), ylim = c(-0.25, 2.9), axes = FALSE, xlab = "", ylab = "");
segments(ndd$AA_pos, 0, ndd$AA_pos, ndd$Freq, col = "#808080");
points(ndd$AA_pos, ndd$Freq, pch = 21, col = "#808080", 
       cex = ifelse(shared, 1.7, 1.0), bg = ifelse(shared, "#4E67C8", "#5ECCF3"));
text(ndd$AA_pos[shared], ndd$Freq[shared], site_label[as.character(ndd$AA_pos[shared])], pos = 3, offset = 0.45, cex = 0.8);
segments(0, 0, aa_len, 0, lwd = 1.5);
axis(2, at = 0:2, las = 1, cex.axis = 0.8, pos = -30);
mtext("Count", side = 2, line = 1.6, cex = 0.8);
text(-10, 2.6, "NDD Sites", adj = 0, font = 3, cex = 0.95);
axis(1, at = c(0, 200, 400, 600, 800, aa_len), labels = c(0, 200, 400, 600, 800, "1068aa"), cex.axis = 0.9);

dev.off();

# === Fig. 5b ===

PIK3CA_AF_vs_DP <- read.table("data/PIK3CA_AF_vs_DP.txt", header = TRUE, stringsAsFactors = FALSE, 
                              quote = "", comment.char = "", check.names = FALSE, sep = "\t");

dnv_color <- c("D-mis-1" = "#4F81BD", "D-mis-2" = "#4BACC6", "Other" = "#9BBB59");

# Offset exactly overlapping points vertically so both remain visible
key <- paste(PIK3CA_AF_vs_DP$Allele_fraction, PIK3CA_AF_vs_DP$Read_depth);
PIK3CA_AF_vs_DP$DP_plot <- PIK3CA_AF_vs_DP$Read_depth + 
    ave(seq_along(key), key, FUN = function(i) (seq_along(i) - (length(i) + 1) / 2) * 2.5);

pdf(file = "figures/Fig_5b.pdf", height = 4, width = 6.5);
par(mar = c(3, 3.5, 2, 0.5), mgp = c(2.0, 0.7, 0), xpd = TRUE);
plot(NULL, NULL, xlim = c(0, 1), ylim = c(0, 100), xlab = "Allele fraction", ylab = "Read depth", 
     las = 1, bty = "l");
points(PIK3CA_AF_vs_DP$Allele_fraction, PIK3CA_AF_vs_DP$DP_plot, cex = 1.8, lwd = 1.2, 
       pch = ifelse(PIK3CA_AF_vs_DP$Cohort == "Clinical", 21, 23), 
       bg = dnv_color[PIK3CA_AF_vs_DP$DNV_group], 
       col = ifelse(PIK3CA_AF_vs_DP$Variant_origin %in% "Germline", "#FF0000", "#7F7F7F"));
# Label variants that are not likely-germline
temp <- PIK3CA_AF_vs_DP[!(PIK3CA_AF_vs_DP$Variant_origin %in% "Germline"), ];
text(temp$Allele_fraction, temp$DP_plot, temp$Variant_name, pos = 1, offset = 0.7, cex = 0.85);
legend(0.08, 118, c("Likely-germline", "Likely-somatic/Unknown"), pch = 21, pt.cex = 1.8, pt.lwd = 1.2, 
       col = c("#FF0000", "#7F7F7F"), pt.bg = "white", bty = "n", horiz = TRUE, x.intersp = 0.6);
dev.off();

# === Fig. 5c ===

PIK3CA_HPO <- read.table("data/PIK3CA_carriers_HPO.txt", header = TRUE, stringsAsFactors = FALSE, 
                         quote = "", comment.char = "", check.names = FALSE, sep = "\t");

term_list <- c("Cardiomegaly", "Macrocephaly", "Overgrowth", "Any of the above");
cohort_list <- c("PIK3CA carriers", "Combined");
group_color <- c("#C0504D", "#4F81BD");
prop <- matrix(PIK3CA_HPO$Prop[match(paste(rep(cohort_list, each = 4), term_list), 
                                     paste(PIK3CA_HPO$Cohort, PIK3CA_HPO$HPO_term))], nrow = 2, byrow = TRUE);

pdf(file = "figures/Fig_5c.pdf", height = 4, width = 6.5);
par(mar = c(2.5, 4, 2, 0.5), mgp = c(2.5, 0.7, 0));
x <- barplot(prop, beside = TRUE, ylim = c(0, 0.84), col = group_color, border = NA, 
             names.arg = term_list, ylab = "Proportion", las = 1, space = c(0, 0.6), yaxs = "i");
abline(h = seq(0.2, 0.8, by = 0.2), lty = 2, col = "#C5C5C5");
barplot(prop, beside = TRUE, col = group_color, border = NA, space = c(0, 0.6), add = TRUE, axes = FALSE);
axis(1, at = par("usr")[1:2], labels = FALSE, tcl = 0);
text(x, prop, sprintf("%.1f%%", prop * 100), pos = 3, offset = 0.3, cex = 0.9);
par(xpd = TRUE);
legend(mean(par("usr")[1:2]), 0.95, expression(italic("PIK3CA") ~ "carriers", "Combined cohort"), 
       fill = group_color, border = NA, bty = "n", horiz = TRUE, xjust = 0.5, x.intersp = 0.5);
dev.off();