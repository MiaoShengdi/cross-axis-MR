## 08b_fig2.R  --  Figure 2: screening against the null
## Panels: (A) QQ plot, (B) observed vs expected counts, (C) FDR, (D) lambda.
## 180 x 200 mm, 300 dpi.
source("R/00_config.R")
suppressMessages({library(data.table); library(ggplot2); library(cowplot); library(magick)})

NAVY <- "#24476B"; BRICK <- "#B04A3A"; TEAL <- "#6FA0A8"; SAND <- "#E3B04B"
INK <- "#1A1A1A"

th <- theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.line   = element_line(linewidth = 0.5, colour = "black"),
        axis.ticks  = element_line(linewidth = 0.5, colour = "black"),
        axis.ticks.length = unit(1.3, "mm"),
        axis.text   = element_text(colour = "black", size = 8),
        axis.title  = element_text(colour = "black", size = 8.5),
        legend.text = element_text(size = 8),
        legend.title = element_blank(),
        legend.key.size = unit(0.3, "cm"),
        legend.background = element_blank(),
        plot.margin = margin(4, 8, 4, 4))

short_tax <- function(x) {
  x <- sub("^\\.", "", x)
  x <- gsub("Ruminococcaceae", "R.", x); x <- gsub("Ruminococcus", "R.", x)
  x <- gsub("Eubacteriumfissicatenagroup", "Eub. fissi.", x)
  x <- gsub("CandidatusSoleaferrea", "Cand. Solea.", x)
  x <- gsub("LachnospiraceaeNC2004group", "Lachno. NC2004", x)
  x <- gsub("Enterobacteriaceae", "Enterobact.", x)
  x <- gsub("Butyricimonas", "Butyricim.", x)
  x <- gsub("Negativicutes", "Negativic.", x)
  x <- gsub("Selenomonadales", "Selenom.", x)
  x <- gsub("Veillonellaceae", "Veillonell.", x)
  x <- gsub("MollicutesRF9", "Molli. RF9", x)
  x <- gsub("AD3011group", "", x)
  x
}
short_ph <- function(x) {
  x <- gsub("K11_", "", x); x <- gsub("L12_", "", x)
  x <- gsub("_STRICT2", "", x); x <- gsub("_STRICT", "", x)
  x <- gsub("PSORI_VULG", "Psor. vulg.", x); x <- gsub("ROSACEANAS", "Rosacea", x)
  x <- gsub("ATOPIC", "Atopic", x); x <- gsub("URTICARIA", "Urticaria", x)
  x <- gsub("F5_DEPRESSIO", "Depression", x)
  x <- gsub("COELIAC", "Coeliac", x); x <- gsub("E4_OBESITY", "Obesity", x)
  x
}

pr <- fread(file.path(OUT, "MR_primary.csv"))

## ---------- panel A: volcano ----------
p2A <- ggplot(pr, aes(b, -log10(pval))) +
  geom_vline(xintercept = 0, linetype = 3, linewidth = 0.45, colour = "grey70") +
  geom_point(size = 0.55, colour = "grey60", stroke = 0, alpha = 0.55) +
  geom_point(data = pr[pval < 0.001], size = 1.8, colour = BRICK, stroke = 0) +
  geom_hline(yintercept = -log10(0.05 / nrow(pr)), linetype = 2, linewidth = 0.5, colour = "grey25") +
  annotate("text", x = -0.60, y = -log10(0.05 / nrow(pr)) + 0.18, hjust = 0, size = 2.8,
           colour = "grey15", label = "Bonferroni") +
  annotate("text", x = -0.60, y = 0.86, hjust = 0, size = 2.8, colour = "grey15",
           lineheight = 1.15, label = "3,798 pairs\n0 pass FDR") +
  coord_cartesian(xlim = c(-0.64, 0.64), ylim = c(0, 5.3)) +
  labs(x = "log OR per SD of abundance", y = expression(-log[10] * "P")) + th

## ---------- panel B: forest ----------
c1 <- fread(file.path(OUT, "Table1_candidate_pairs.csv"))
c1[, `:=`(OR = as.numeric(OR), lci = as.numeric(OR_lci), uci = as.numeric(OR_uci),
          pp = as.numeric(coloc_PP.H4))]
c1[, lab := paste0(short_tax(exposure), " | ", short_ph(pheno))]
c1 <- c1[order(OR)]
c1[, lab := factor(lab, levels = lab)]
c1[, sig := !is.na(pp) & pp > 0.5]

p2B <- ggplot(c1, aes(OR, lab)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.45, colour = "grey45") +
  geom_errorbarh(aes(xmin = lci, xmax = uci), height = 0, linewidth = 0.5, colour = "grey35") +
  geom_point(aes(fill = sig), shape = 22, size = 2.3, colour = "black", stroke = 0.4) +
  scale_fill_manual(values = c(`TRUE` = BRICK, `FALSE` = "white"),
                    labels = c(`TRUE` = "PP.H4 > 0.5", `FALSE` = "PP.H4 \u2264 0.5")) +
  scale_x_log10(limits = c(0.33, 2.3), breaks = c(0.4, 0.6, 1.0, 1.5, 2.0),
                labels = c("0.4", "0.6", "1.0", "1.5", "2.0")) +
  labs(x = "OR (95% CI)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 8),
             legend.position = c(0.995, 0.02), legend.justification = c(1, 0),
             legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0))

## ---------- panel C: distribution by axis ----------
c1[, dir := ifelse(OR < 1, "Protective", "Risk")]
cd <- c1[, .N, by = .(axis, dir)]
cd[, axis := factor(axis, levels = c("Gut", "Skin", "Brain", "Metabolic-liver"),
                    labels = c("Gut", "Skin", "Brain", "Metab-liver"))]
cd[, dir := factor(dir, levels = c("Risk", "Protective"))]

p2C <- ggplot(cd, aes(axis, N, fill = dir)) +
  geom_col(position = position_dodge(0.62), width = 0.58,
           colour = "black", linewidth = 0.45) +
  scale_fill_manual(values = c(Risk = NAVY, Protective = "#E9E9E9")) +
  scale_y_continuous(limits = c(0, 8.5), breaks = 0:8, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Pairs") +
  th + theme(axis.text.x = element_text(size = 8),
             legend.position = c(0.99, 0.88), legend.justification = c(1, 1),
             legend.direction = "horizontal", legend.margin = margin(0, 0, -2, 0))

top <- plot_grid(p2A, p2B, ncol = 2, rel_widths = c(1, 1.35),
                 labels = c("A", "B"), label_size = 11, label_fontface = "bold",
                 label_x = 0.005, label_y = 0.995)
bot <- plot_grid(p2C, NULL, ncol = 2, rel_widths = c(1.35, 1))
f2 <- plot_grid(top, p2C, ncol = 1, rel_heights = c(2.85, 1),
                labels = c("", "C"), label_size = 11, label_fontface = "bold",
                label_x = 0.005, label_y = 0.995)

ggsave(file.path(FIG, "Fig2_v6.png"), f2, width = 180, height = 212, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "Fig2_v6.pdf"), f2, width = 180, height = 212, units = "mm", device = cairo_pdf, bg = "white")
image_write(image_convert(image_read(file.path(FIG, "Fig2_v6.png")), colorspace = "gray"),
            file.path(FIG, "Fig2_v6_gray.png"))
cat("Fig2 v6 ok; candidates", nrow(c1), " PP>0.5", sum(c1$sig), "\n")