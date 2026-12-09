## 08c_fig3.R  --  Figure 3: axis structure and its explanation
## Panels: (A) correlation matrix, (B) D under permutation, (C) axis vs spectrum
##         regression, (D) D after spectrum de-duplication. 180 x 190 mm, 300 dpi.
source("R/00_config.R")
suppressMessages({library(data.table); library(ggplot2); library(cowplot); library(magick)})
set.seed(20261209)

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
        plot.margin = margin(4, 6, 4, 4))

Z <- fread(file.path(OUT, "matrix_Z.csv"))
Zm <- as.matrix(Z[, -1, with = FALSE])
R <- cor(Zm, method = "spearman", use = "pairwise.complete.obs")
ph <- colnames(Zm)

axis_of <- c(K11_IBS="Gut", K11_IBD_STRICT="Gut", K11_UC_STRICT2="Gut", K11_CD_STRICT2="Gut",
             K11_COELIAC="Gut", L12_ATOPIC="Skin", L12_PSORIASIS="Skin", L12_PSORI_VULG="Skin",
             L12_URTICARIA="Skin", L12_ACNE="Skin", L12_ROSACEANAS="Skin", F5_DEPRESSIO="Brain",
             KRA_PSY_ANXIETY_EXMORE="Brain", G6_MIGRAINE="Brain", NAFLD="Metab",
             CIRRHOSIS_BROAD="Metab", T2D="Metab", E4_OBESITY="Metab")
spec_of <- c(K11_IBD_STRICT="IBD", K11_UC_STRICT2="IBD", K11_CD_STRICT2="IBD", L12_PSORIASIS="PSO",
             L12_PSORI_VULG="PSO", NAFLD="LIVER", CIRRHOSIS_BROAD="LIVER", F5_DEPRESSIO="MOOD",
             KRA_PSY_ANXIETY_EXMORE="MOOD", K11_IBS="IBS", K11_COELIAC="COELIAC", L12_ATOPIC="ATOPIC",
             L12_URTICARIA="URTICARIA", L12_ACNE="ACNE", L12_ROSACEANAS="ROSACEA", G6_MIGRAINE="MIGRAINE",
             T2D="T2D", E4_OBESITY="OBESITY")
ax <- axis_of[ph]; sp <- spec_of[ph]

pj <- CJ(i = seq_along(ph), j = seq_along(ph))[i < j]
pj[, `:=`(r = R[cbind(i, j)], sa = ax[i] == ax[j], ss = sp[i] == sp[j])]
pj[, grp := fifelse(sa & ss, "same", fifelse(sa & !ss, "same axis", "different"))]
pj[, grp := factor(grp, levels = c("same", "same axis", "different"))]
r_btw <- mean(pj[sa == FALSE]$r)

## ---------- panel A: correlation heatmap ----------
AXC <- c(Gut = NAVY, Skin = BRICK, Brain = TEAL, Metab = SAND)
mtx <- matrix(NA_real_, 4, 4, dimnames = list(names(AXC), names(AXC)))
for (a in rownames(mtx)) for (b in colnames(mtx)) {
  idx <- which(ax == a); jdx <- which(ax == b)
  if (a == b) {
    sub <- expand.grid(i = idx, j = jdx); sub <- sub[sub$i < sub$j, ]
    mtx[a, b] <- if (nrow(sub) == 0) NA_real_ else mean(R[cbind(sub$i, sub$j)])
  } else {
    rv <- rep(idx, each = length(jdx)); cv <- rep(jdx, times = length(idx))
    mtx[a, b] <- mean(R[cbind(rv, cv)])
  }
}
hd <- as.data.table(as.table(mtx)); setnames(hd, c("a1", "a2", "r"))
hd[, `:=`(a1 = factor(a1, levels = rownames(mtx)), a2 = factor(a2, levels = rev(colnames(mtx))))]
pA <- ggplot(hd, aes(a1, a2, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", r), colour = abs(r) > 0.10),
            size = 2.8, show.legend = FALSE) +
  scale_fill_gradient2(low = "#FFFFFF", mid = "#DCE5EC", high = NAVY,
                       midpoint = 0.06, limits = c(0, 0.36),
                       guide = guide_colourbar(barheight = 3, barwidth = 1.1, ticks = FALSE)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  labs(x = NULL, y = NULL, fill = "mean r") +
  th + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8),
             legend.position = "right",
             legend.title = element_text(size = 8))

## ---------- panel B: permutation null ----------
nh <- fread(file.path(OUT, "null_H2.csv"))
Dall <- 0.0935
pB <- ggplot(nh, aes(D_null)) +
  geom_histogram(bins = 44, fill = "grey85", colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = Dall, colour = BRICK, linewidth = 0.75) +
  annotate("text", x = Dall - 0.005, y = Inf, vjust = 2.0, hjust = 1,
           label = "D = 0.093", size = 2.8, colour = BRICK) +
  annotate("text", x = Dall - 0.005, y = Inf, vjust = 4.2, hjust = 1,
           label = "raw, before spectrum adjustment", size = 2.6, colour = "grey35") +
  scale_x_continuous(limits = c(-0.055, 0.132), breaks = c(-0.05, 0, 0.05, 0.10)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(x = "D under permuted axis labels", y = "Count") + th

## ---------- panel C: axis versus spectrum ----------
pC <- ggplot(pj, aes(grp, r)) +
  geom_hline(yintercept = r_btw, linetype = 3, linewidth = 0.5, colour = "grey45") +
  stat_summary(fun = median, fun.min = median, fun.max = median,
               geom = "errorbar", width = 0.34, linewidth = 1.1, colour = "black") +
  geom_jitter(aes(colour = grp == "same"), width = 0.13, size = 1.0, alpha = 0.75, stroke = 0) +
  scale_colour_manual(values = c(`TRUE` = BRICK, `FALSE` = "grey45"), guide = "none") +
  scale_x_discrete(labels = c("Same axis,\nsame spectrum", "Same axis,\ndiff. spectrum",
                              "Different\naxes")) +
  scale_y_continuous(breaks = c(-0.1, 0, 0.25, 0.5, 0.75)) +
  coord_cartesian(ylim = c(-0.15, 0.92)) +
  labs(x = NULL, y = "Correlation of MR Z scores") +
  annotate("text", x = 1, y = 0.80, label = "n = 4", size = 2.8, colour = BRICK) +
  annotate("text", x = 2, y = 0.80, label = "n = 30", size = 2.8, colour = "grey40") +
  annotate("text", x = 3, y = 0.80, label = "n = 119", size = 2.8, colour = "grey40") +
  annotate("text", x = 3.45, y = 0.92, hjust = 1, size = 2.6, lineheight = 1.0,
           label = "axis alone: \u03b2 = 0.093\nwith spectrum: \u03b2 = 0.021 (P = 0.37)") +
  th + theme(axis.text.x = element_text(size = 7.5, lineheight = 1.0))

## ---------- panel D: dumbbell ----------
keep <- c("K11_IBS","K11_IBD_STRICT","K11_COELIAC",
          "L12_ATOPIC","L12_PSORIASIS","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
          "F5_DEPRESSIO","G6_MIGRAINE","CIRRHOSIS_BROAD","T2D","E4_OBESITY")
idx <- match(keep, ph); axc <- ax[idx]; Rc <- R[idx, idx]
dd <- rbindlist(lapply(names(AXC), function(a) {
  s1 <- pj[ax[i] == a & sa == TRUE]
  k2 <- which(axc == a)
  s2 <- CJ(i = k2, j = k2)[i < j]
  data.table(axis = a, nominal = mean(s1$r),
             dedup = if (nrow(s2) == 0) NA_real_ else mean(Rc[cbind(s2$i, s2$j)]))
}))
dd[, axis := factor(axis, levels = c("Metab", "Brain", "Gut", "Skin"))]
pD <- ggplot(dd, aes(y = axis)) +
  geom_vline(xintercept = r_btw, linetype = 3, linewidth = 0.5, colour = "grey45") +
  geom_segment(aes(x = nominal, xend = dedup, yend = axis), colour = "grey55", linewidth = 0.7) +
  geom_point(aes(x = nominal, fill = "Nominal"), shape = 21, size = 2.6,
             colour = "black", stroke = 0.45) +
  geom_point(aes(x = dedup, fill = "Spectrum-deduplicated"), shape = 22, size = 2.6,
             colour = "black", stroke = 0.45) +
  scale_fill_manual(values = c(Nominal = "white", `Spectrum-deduplicated` = NAVY)) +
  scale_x_continuous(limits = c(-0.02, 0.40), breaks = c(0, 0.1, 0.2, 0.3, 0.4)) +
  labs(x = "Mean within-axis r", y = NULL) +
  annotate("text", x = 0.395, y = 0.55, hjust = 1, size = 2.6, colour = "grey35",
           label = "Metab: n = 6 to 3, the only axis\nwithout a decrease") +
  th + theme(legend.position = "top", legend.justification = "right",
             legend.direction = "horizontal", legend.margin = margin(0, 0, -3, 0)) +
  guides(fill = guide_legend(override.aes = list(size = 2)))

top <- plot_grid(pA, pB, nrow = 1, rel_widths = c(1.1, 1),
                 labels = c("A", "B"), label_size = 11, label_fontface = "bold",
                 label_x = 0.005, label_y = 0.995)
bot <- plot_grid(pC, pD, nrow = 1, rel_widths = c(1.1, 1),
                 labels = c("C", "D"), label_size = 11, label_fontface = "bold",
                 label_x = 0.005, label_y = 0.995)
f3 <- plot_grid(top, bot, ncol = 1, rel_heights = c(1, 1.05))

ggsave(file.path(FIG, "Fig3_v6.png"), f3, width = 180, height = 190, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG, "Fig3_v6.pdf"), f3, width = 180, height = 190, units = "mm", device = cairo_pdf, bg = "white")
image_write(image_convert(image_read(file.path(FIG, "Fig3_v6.png")), colorspace = "gray"),
            file.path(FIG, "Fig3_v6_gray.png"))
cat("Fig3 v6 ok\n")
print(dd)