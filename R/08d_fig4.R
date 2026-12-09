## 08d_fig4.R  --  Figure 4: the four robustness panels
## Panels: (A) heterogeneity, (B) fixed vs random effects, (C) colocalisation,
##         (D) positive controls. 180 x 195 mm, 300 dpi.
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
        legend.key.size = unit(0.28, "cm"),
        legend.background = element_blank(),
        plot.margin = margin(4, 8, 4, 4))

## ---------- A ----------
pr <- fread(file.path(OUT, "MR_primary.csv"))
pr <- pr[is.finite(Q) & is.finite(Q_df) & Q_df > 0 & Q > 0]
pr[, qdf := Q / Q_df]
n_up <- sum(pr$qdf > 1); n_dn <- sum(pr$qdf <= 1)
pp <- pr[qdf > 0.05 & qdf < 30]

pA <- ggplot(pp, aes(qdf, fill = qdf > 1)) +
  geom_histogram(bins = 40, boundary = 0, colour = NA) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.55, colour = "grey25") +
  scale_fill_manual(values = c(`TRUE` = BRICK, `FALSE` = "#E8E8E8"),
                    labels = c(`TRUE` = paste0("Q > df: ", format(n_up, big.mark = ",")),
                               `FALSE` = paste0("Q \u2264 df: ", format(n_dn, big.mark = ",")))) +
  scale_x_log10(limits = c(0.05, 30), breaks = c(0.05, 0.2, 1, 5, 20),
                labels = c("0.05", "0.2", "1", "5", "20")) +
  annotate("text", x = 2.6, y = 445, hjust = 0, size = 2.8, colour = "grey15",
           label = "SE inflated up to 15.9-fold") +
  annotate("text", x = 2.6, y = 405, hjust = 0, size = 2.6, colour = "grey35",
           label = paste0(sum(pr$qdf >= 30), " pair \u2265 30, off scale")) +
  labs(x = expression(italic(Q) / italic(df)), y = "Pairs") +
  th + theme(legend.position = c(0.02, 0.99), legend.justification = c(0, 1),
             legend.direction = "vertical",
             legend.background = element_blank())

## ---------- B ----------
dB <- data.table(method = factor(c("Fixed effect", "Q-inflated RE"),
                                 levels = c("Fixed effect", "Q-inflated RE")),
                 n = c(206, 166))
pB <- ggplot(dB, aes(method, n)) +
  geom_col(width = 0.46, fill = "grey85", colour = "black", linewidth = 0.45) +
  geom_text(aes(label = n), vjust = -0.8, size = 2.9) +
  annotate("text", x = 1.5, y = 232, size = 2.7, colour = "grey30",
           label = "FDR < 0.05 in both: 0") +
  scale_y_continuous(limits = c(0, 258), breaks = c(0, 100, 200),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "Pairs, nominal P < 0.05") +
  th + theme(axis.text.x = element_text(size = 8))

## ---------- C ----------
t4 <- fread(file.path(OUT, "Table4_coloc.csv"))
t4[, pp := as.numeric(PP.H4)]
t4[, gname := {v <- gene_name[!is.na(gene_name) & gene_name != ""]; if (length(v)) v[1] else gene }, by = gene]
best <- t4[order(-pp), .SD[1], by = .(gene)]
best <- best[order(-pp)][1:12]

t7 <- fread(file.path(OUT, "Table7_coloc_sensitivity.csv"))
t7[, pp := as.numeric(PP.H4)]
t7[, sc := sub("^p12=", "", scenario)]
strict <- t7[sc == "1e-05", .(pp_strict = max(pp)), by = gene]
best <- merge(best, strict, by = "gene", all.x = TRUE)
best <- best[order(-pp)]
best[, robust := !is.na(pp_strict) & pp_strict > 0.5]
best[, gname := factor(gname, levels = rev(gname))]

pC <- ggplot(best, aes(y = gname)) +
  geom_vline(xintercept = 0.5, linetype = 2, linewidth = 0.5, colour = "grey45") +
  geom_segment(aes(x = 0, xend = pp, yend = gname), linewidth = 0.5, colour = "grey70") +
  geom_point(aes(x = pp, fill = robust), shape = 22, size = 2.4,
             colour = "black", stroke = 0.4) +
  scale_fill_manual(values = c(`TRUE` = BRICK, `FALSE` = "white")) +
  scale_x_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "PP.H4 (default priors)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 8), legend.position = "none")

## ---------- D ----------
gmap <- unique(t4[, .(gene, gene_name)])
keep_g <- c("FAM163B", "CARD8-AS1", "FUT2", "RASIP1", "NTN5")
sel <- gmap[gene_name %in% keep_g]
d7 <- merge(t7, sel, by = "gene")
d7[, sc := factor(sc, levels = c("0.001", "1e-04", "1e-05", "1e-06",
                                "drop_top_snp", "window_250kb"),
                  labels = c("1e-3", "1e-4", "1e-5", "1e-6", "drop\nSNP", "\u00b1250 kb"))]
d7[, gene_name := factor(gene_name, levels = keep_g)]

pD <- ggplot(d7, aes(sc, pp, group = gene_name)) +
  geom_hline(yintercept = 0.5, linetype = 2, linewidth = 0.5, colour = "grey45") +
  geom_line(aes(colour = gene_name), linewidth = 0.65) +
  geom_point(aes(shape = gene_name, colour = gene_name), size = 2.2, stroke = 0.5) +
  scale_shape_manual(values = c(15, 16, 17, 18, 3)) +
  scale_colour_manual(values = c(NAVY, BRICK, TEAL, SAND, "grey35")) +
  scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Prior variance p12 / window", y = "PP.H4") +
  th + theme(axis.text.x = element_text(size = 7.5),
             legend.position = "right",
             legend.spacing.y = unit(0.01, "cm")) +
  guides(colour = guide_legend(override.aes = list(size = 2)),
         shape = guide_legend(override.aes = list(size = 2)))

pD <- pD + theme(legend.box = "vertical")

top <- plot_grid(pA, pB, nrow = 1, rel_widths = c(1.28, 1),
                 labels = c("A", "B"), label_size = 11, label_fontface = "bold",
                 label_x = 0.005, label_y = 0.995)
bot <- plot_grid(pC, pD, nrow = 1, rel_widths = c(1, 1.12),
                 labels = c("C", "D"), label_size = 11, label_fontface = "bold",
                 label_x = 0.005, label_y = 0.995)
f4 <- plot_grid(top, bot, ncol = 1, rel_heights = c(0.82, 1.28))

ggsave(file.path(FIG, "Fig4_v6.png"), f4, width = 180, height = 195, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "Fig4_v6.pdf"), f4, width = 180, height = 195, units = "mm", device = cairo_pdf, bg = "white")
image_write(image_convert(image_read(file.path(FIG, "Fig4_v6.png")), colorspace = "gray"),
            file.path(FIG, "Fig4_v6_gray.png"))
cat("Fig4 v6 ok; Q>df", n_up, "Q<=df", n_dn, "\n")