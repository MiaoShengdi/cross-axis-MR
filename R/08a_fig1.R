## 08a_fig1.R  --  Figure 1: the 3,798-pair landscape
## Panels: (A) volcano of all pairs, (B) OR distribution, (C) instruments per pair,
##         (D) the single powered pair. 180 x 200 mm, 300 dpi, cairo_pdf.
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
        legend.key.size = unit(0.32, "cm"),
        legend.background = element_blank(),
        plot.margin = margin(4, 8, 4, 4))

short_ph <- function(x) {
  x <- gsub("K11_", "", x); x <- gsub("L12_", "", x)
  x <- gsub("_STRICT2", "", x); x <- gsub("_STRICT", "", x)
  x <- gsub("PSORI_VULG", "Psor. vulg.", x); x <- gsub("ROSACEANAS", "Rosacea", x)
  x <- gsub("ATOPIC", "Atopic", x); x <- gsub("URTICARIA", "Urticaria", x)
  x <- gsub("COELIAC", "Coeliac", x); x <- gsub("DEPRESSIO", "Depression", x)
  x <- gsub("KRA_PSY_ANXIETY_EXMORE", "Anxiety", x); x <- gsub("CIRRHOSIS_BROAD", "Cirrhosis", x)
  x <- gsub("E4_OBESITY", "Obesity", x); x <- gsub("G6_MIGRAINE", "Migraine", x)
  x
}

## ---------- A ----------
dA <- data.table(th = factor(c("P < 0.05", "P < 0.01", "P < 0.001"),
                             levels = c("P < 0.05", "P < 0.01", "P < 0.001")),
                 Observed = c(166, 25, 2), `Expected under null` = c(190, 38, 3.8))
dA <- melt(dA, id.vars = "th", variable.name = "type", value.name = "n")
dA[, lab := c("166", "25", "2", "190", "38", "3.8")]

p1A <- ggplot(dA, aes(th, n, fill = type)) +
  geom_col(position = position_dodge(0.72), width = 0.62,
           colour = "black", linewidth = 0.45) +
  geom_text(aes(label = lab), position = position_dodge(0.72),
            vjust = -0.55, size = 2.8) +
  scale_fill_manual(values = c(INK, "white")) +
  scale_y_log10(limits = c(1, 700), breaks = c(1, 10, 100)) +
  labs(x = NULL, y = "Pairs (log scale)") +
  th + theme(legend.position = "top", legend.justification = "left",
             legend.margin = margin(0, 0, -2, 0))

## ---------- B ----------
qq <- fread(file.path(OUT, "qq_data.csv"))
qq <- qq[is.finite(exp) & is.finite(clower) & is.finite(cupper)]
p1B <- ggplot(qq, aes(exp, -log10(obs))) +
  geom_ribbon(aes(ymin = clower, ymax = cupper), fill = "grey88", colour = NA) +
  geom_abline(slope = 1, intercept = 0, linetype = 3, linewidth = 0.45, colour = "grey55") +
  geom_point(size = 0.75, colour = INK, stroke = 0) +
  annotate("text", x = 0.12, y = 4.7, hjust = 0, size = 2.8, family = "Arial",
           label = expression(lambda[GC] == 0.735)) +
  coord_cartesian(xlim = c(0, 4.05), ylim = c(0, 5.1)) +
  labs(x = expression("Expected " * -log[10] * "P"),
       y = expression("Observed " * -log[10] * "P")) + th

## ---------- C ----------
pw <- fread(file.path(OUT, "Table28_power.csv"))
pr <- fread(file.path(OUT, "MR_primary.csv"))
om <- median(exp(abs(pr$b)))

ag <- pw[, .(med = median(mdes80), lo = min(mdes80), hi = max(mdes80)), by = .(axis, pheno)]
ag[, axis := factor(axis, levels = c("Gut", "Skin", "Brain", "Metabolic"))]
setorder(ag, axis, med)
grpn <- ag[, .N, by = axis][order(axis)]
grpn[, off := cumsum(c(0, head(N + 2, -1)))]
ag <- merge(ag, grpn[, .(axis, off)], by = "axis")
ag[, axis := factor(axis, levels = c("Gut", "Skin", "Brain", "Metabolic"))]
setorder(ag, axis, med)
ag[, ypos := seq_len(.N) + off, by = axis]

ax_fill <- c(Gut = NAVY, Skin = BRICK, Brain = TEAL, Metabolic = SAND)
ax_shp  <- c(Gut = 22, Skin = 21, Brain = 24, Metabolic = 23)

p1C <- ggplot(ag) +
  geom_vline(xintercept = om, linetype = 2, linewidth = 0.55, colour = "grey45") +
  geom_segment(aes(x = lo, xend = hi, y = ypos, yend = ypos), colour = "grey60", linewidth = 0.55) +
  geom_point(aes(x = med, y = ypos, shape = axis, fill = axis),
             size = 2.5, colour = "black", stroke = 0.45) +
  scale_fill_manual(values = ax_fill, name = NULL) +
  scale_shape_manual(values = ax_shp, name = NULL) +
  scale_y_continuous(breaks = ag$ypos, labels = short_ph(ag$pheno),
                     expand = expansion(add = 0.6)) +
  scale_x_log10(limits = c(0.96, 2.30), breaks = c(1.0, 1.25, 1.5, 2.0),
                labels = c("1.00", "1.25", "1.50", "2.00")) +
  labs(x = "Minimum detectable OR (80% power)", y = NULL) +
  th + theme(legend.position = "top", legend.justification = "left",
             legend.direction = "horizontal",
             legend.key.size = unit(0.26, "cm"),
             legend.margin = margin(0, 0, -3, 0),
             legend.spacing.x = unit(0.15, "cm"))

## ---------- D ----------
e <- fread(file.path(OUT, "exposure_clean.csv"))
e <- e[is.finite(beta.exposure) & is.finite(se.exposure)]
e[, Fsnp := beta.exposure^2 / se.exposure^2]
e <- e[is.finite(Fsnp) & Fsnp > 0]

p1D <- ggplot(e, aes(Fsnp)) +
  geom_histogram(binwidth = 2.5, boundary = 0, fill = "grey80", colour = "black", linewidth = 0.35) +
  geom_vline(xintercept = 10, linetype = 2, linewidth = 0.55, colour = "grey30") +
  annotate("text", x = 50, y = 1360, hjust = 0, size = 2.8,
           colour = "grey15", label = "F = 10 (minimum 14.6)") +
  coord_cartesian(xlim = c(8, 92)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = "F statistic per SNP", y = "SNPs") + th

f1 <- plot_grid(p1A, p1B, p1C, p1D, ncol = 2,
                rel_heights = c(0.9, 2.1), rel_widths = c(1.15, 1),
                labels = c("A", "B", "C", "D"), label_size = 11,
                label_fontface = "bold",
                label_x = 0.01, label_y = 0.995)

ggsave(file.path(FIG, "Fig1_v6.png"), f1, width = 180, height = 200, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "Fig1_v6.pdf"), f1, width = 180, height = 200, units = "mm", device = cairo_pdf, bg = "white")
image_write(image_convert(image_read(file.path(FIG, "Fig1_v6.png")), colorspace = "gray"),
            file.path(FIG, "Fig1_v6_gray.png"))
cat("Fig1 v6 ok; OR median", round(om, 3), "\n")