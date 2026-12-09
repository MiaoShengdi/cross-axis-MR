## 09_fig_supp.R  --  supplementary figures S1-S3
## S1 correlation matrix, S2 within- vs between-axis by phenotype,
## S3 power by axis. Same fonts and palette as the four main figures.
source("R/00_config.R")
suppressMessages({library(data.table); library(ggplot2); library(cowplot); library(magick)})

NAVY <- "#24476B"; BRICK <- "#B04A3A"; TEAL <- "#6FA0A8"; SAND <- "#E3B04B"

th <- theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.line   = element_line(linewidth = 0.5, colour = "black"),
        axis.ticks  = element_line(linewidth = 0.5, colour = "black"),
        axis.ticks.length = unit(1.3, "mm"),
        axis.text   = element_text(colour = "black", size = 8),
        axis.title  = element_text(colour = "black", size = 8.5),
        legend.text = element_text(size = 8),
        legend.title = element_blank(),
        legend.key.size = unit(0.28, "cm"),
        legend.background = element_blank(),
        plot.margin = margin(4, 8, 4, 4))

axcol <- c(Gut = NAVY, Skin = BRICK, Brain = TEAL, Metab = SAND)

axdf <- data.frame(
  pheno = c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
            "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
            "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE",
            "NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"),
  lab = c("IBS","IBD","UC","CD","Coeliac",
          "Atopic","Psoriasis","Psor. vulg.","Urticaria","Acne","Rosacea",
          "Depression","Anxiety","Migraine",
          "NAFLD","Cirrhosis","T2D","Obesity"),
  axis = c(rep("Gut",5), rep("Skin",6), rep("Brain",3), rep("Metab",4)),
  stringsAsFactors = FALSE)

## ---------- S1: 18 x 18 correlation matrix ----------
mz <- fread(file.path(OUT, "matrix_Z.csv"))
mz <- as.data.frame(mz)

keep <- intersect(axdf$pheno, names(mz))
cm   <- cor(mz[, keep], method = "spearman")

od <- axdf[match(keep, axdf$pheno), ]
od <- od[order(match(od$axis, c("Gut","Skin","Brain","Metab"))), ]
oi <- match(od$pheno, keep)
cm <- cm[oi, oi]
labs <- od$lab
n <- length(labs)

d1 <- data.frame(ix = rep(seq_len(n), times = n),
                 iy = rep(seq_len(n), each  = n),
                 r  = as.vector(cm))
d1$r[d1$ix == d1$iy] <- NA
d1$x <- factor(labs[d1$ix], levels = labs)
d1$y <- factor(labs[d1$iy], levels = rev(labs))

pS1 <- ggplot(d1, aes(x, y, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#8FA9C4", mid = "white", high = NAVY,
                       midpoint = 0, limits = c(-0.3, 0.72),
                       breaks = c(-0.2, 0, 0.2, 0.4, 0.6), na.value = "grey96") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, fill = "Spearman r") +
  th + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7.2),
             axis.text.y = element_text(size = 7.2),
             axis.line = element_blank(), axis.ticks = element_blank(),
             legend.position = "right",
             legend.key.height = unit(0.7, "cm"),
             legend.key.width  = unit(0.22, "cm"))

## axis block guides
brk <- c(0.5, 5.5, 11.5, 14.5)
for (b in brk) {
  pS1 <- pS1 + annotate("segment", x = b, xend = b, y = 0.5, yend = n + 0.5,
                        colour = "grey35", linewidth = 0.35)
  pS1 <- pS1 + annotate("segment", x = 0.5, xend = n + 0.5, y = b, yend = b,
                        colour = "grey35", linewidth = 0.35)
}

## ---------- S2: within- vs between-axis by phenotype ----------
t11 <- fread(file.path(OUT, "Table11_axis_consistency.csv"))
ax2 <- axdf[, c("pheno","lab","axis")]; names(ax2) <- c("pheno","lab","axn")
t11 <- merge(t11, ax2, by.x = "code", by.y = "pheno", all.x = TRUE)
t11 <- t11[!is.na(t11$lab), ]
t11 <- as.data.frame(t11)
t11$axis <- factor(t11$axn, levels = c("Gut","Skin","Brain","Metab"))
t11 <- t11[order(t11$axis, t11$within), ]
t11$lab <- factor(t11$lab, levels = t11$lab)

pS2 <- ggplot(t11, aes(y = lab)) +
  geom_vline(xintercept = 0, linewidth = 0.45, colour = "grey70") +
  geom_segment(aes(x = between, xend = within, yend = lab), linewidth = 0.55, colour = "grey55") +
  geom_point(aes(x = between), shape = 21, size = 2.3, fill = "white",
             colour = "black", stroke = 0.45) +
  geom_point(aes(x = within, fill = axis), shape = 21, size = 2.3,
             colour = "black", stroke = 0.45) +
  scale_fill_manual(values = axcol, labels = c("Gut","Skin","Brain","Metabolic")) +
  labs(x = "Mean MR Z correlation", y = NULL) +
  th + theme(legend.position = c(0.98, 0.06), legend.justification = c(1, 0),
             legend.direction = "horizontal",
             axis.text.y = element_text(size = 8))

## ---------- S3: power ----------
pw <- fread(file.path(OUT, "Table28_power.csv"))
pw <- as.data.frame(pw)
pw$axis <- as.character(pw$axis)
pw$axis[pw$axis == "Metabolic-liver"] <- "Metab"
pw$axis[pw$axis == "Metabolic"] <- "Metab"
if (!all(c("Gut","Skin") %in% pw$axis)) {
  mp <- axdf[, c("pheno","axis")]; names(mp) <- c("pheno","axn")
  pw <- merge(pw, mp, by = "pheno", all.x = TRUE); pw$axis <- pw$axn
}
pw <- pw[!is.na(pw$axis) & pw$axis %in% c("Gut","Skin","Brain","Metab"), ]
pw$axis <- factor(pw$axis, levels = c("Gut","Skin","Brain","Metab"))

pS3a <- ggplot(pw, aes(axis, mdes80, fill = axis)) +
  geom_boxplot(width = 0.55, outlier.size = 0.7, outlier.colour = "grey45",
               linewidth = 0.4, colour = "black") +
  geom_hline(yintercept = 1, linewidth = 0.45, linetype = 2, colour = "grey40") +
  scale_fill_manual(values = axcol) +
  scale_x_discrete(labels = c("Gut","Skin","Brain","Metab")) +
  scale_y_continuous(limits = c(1, 1.45), breaks = c(1.0, 1.1, 1.2, 1.3, 1.4)) +
  labs(x = NULL, y = "Minimum detectable OR\nat 80% power") +
  th + theme(legend.position = "none")

pS3b <- ggplot(pw, aes(power, colour = axis)) +
  stat_ecdf(linewidth = 0.6, geom = "step", pad = FALSE) +
  scale_colour_manual(values = axcol, labels = c("Gut","Skin","Brain","Metabolic")) +
  scale_x_continuous(limits = c(0, 0.35), breaks = c(0, 0.1, 0.2, 0.3), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = c(0, 0)) +
  labs(x = "Power (alpha = 0.05, two-sided)", y = "Cumulative fraction of pairs") +
  th + theme(legend.position = c(0.98, 0.95), legend.justification = c(1, 1),
             legend.direction = "vertical",
             legend.background = element_rect(fill = alpha("white", 0.75), colour = NA))

s3 <- plot_grid(pS3a, pS3b, nrow = 1, rel_widths = c(1, 1.15),
                labels = c("A", "B"), label_size = 9, label_fontface = "bold",
                label_x = 0.01, label_y = 0.99)

ggsave(file.path(FIG, "FigS1_correlation_matrix.png"), pS1, width = 180, height = 160,
       units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS1_correlation_matrix.pdf"), pS1, width = 180, height = 160,
       units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(FIG, "FigS2_within_between.png"), pS2, width = 180, height = 150,
       units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS2_within_between.pdf"), pS2, width = 180, height = 150,
       units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(FIG, "FigS3_power.png"), s3, width = 180, height = 95,
       units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS3_power.pdf"), s3, width = 180, height = 95,
       units = "mm", device = cairo_pdf, bg = "white")

for (f in c("FigS1_correlation_matrix","FigS2_within_between","FigS3_power")) {
  image_write(image_convert(image_read(file.path("03_figures", paste0(f, ".png"))), colorspace = "gray"),
              file.path("03_figures", paste0(f, "_gray.png")))
}

## ---------------------------------------------------------------- FigS4
## Reverse MR forest plot; requires 10_reverse_mr.R to have been run.
revf <- file.path(OUT, "reverse_MR_results.csv")
if (file.exists(revf)) {
  rv <- fread(revf)[!is.na(beta)]
  rv[, `:=`(lci = beta - 1.96 * se, uci = beta + 1.96 * se)]
  rv[, p_lab := fifelse(p < 0.01, formatC(p, format = "e", digits = 1),
                        formatC(p, format = "f", digits = 2))]
  rv[, lab := paste0(gsub("^\\.", "", exposure), " \u2192 ", SHORT[pheno])]
  rv <- rv[order(-beta)]
  rv[, lab := factor(lab, levels = rev(lab))]

  pS4 <- ggplot(rv, aes(beta, lab)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.45, colour = "grey45") +
    geom_errorbar(aes(xmin = lci, xmax = uci), width = 0, linewidth = 0.5,
                  colour = "grey35", orientation = "y") +
    geom_point(shape = 22, size = 2.1, fill = NAVY, colour = "black", stroke = 0.4) +
    geom_text(aes(x = max(uci) * 0.92, label = p_lab), hjust = 0, size = 2.6,
              colour = "grey20") +
    labs(x = "Reverse IVW estimate (SD taxon abundance per log-odds of disease)", y = NULL) +
    th + theme(plot.margin = margin(4, 10, 4, 4))

  ggsave(file.path(FIG, "FigS4_reverse_MR.png"), pS4, width = 180, height = 122,
         units = "mm", dpi = 300, bg = "white")
  ggsave(file.path(FIG, "FigS4_reverse_MR.pdf"), pS4, width = 180, height = 122,
         units = "mm", device = cairo_pdf, bg = "white")
  image_write(image_convert(image_read(file.path(FIG, "FigS4_reverse_MR.png")), colorspace = "gray"),
              file.path(FIG, "FigS4_reverse_MR_gray.png"))
}

cat("supp figs ok; n =", n, "\n")