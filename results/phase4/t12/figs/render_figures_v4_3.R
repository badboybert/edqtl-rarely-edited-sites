# Author: Bertrand Chin-Ming Tan
# T12, version 4.3 (written by run/92_make_v4_3.py from render_figures_v4_2.R; changes: 'reconstructed' in the labels of Fig 2D and Fig 4C; Fig 3B and S3 Fig A in neutral colours; Fig 4A digits; S1 Fig connectors, margins and white background; S2 Fig lines, colours and shapes; S3 Fig B zeros and 'Undecided'): renders Figs 1-4 and S1-S3 Figs from figs/data/*.tsv (run/100_figdata.py and run/101_figdata_v4.py) into figs/v4/. Display only.
# Written by run/102_make_render_v4.py.
# PLOS Genetics: width at most 19.05 cm, height at most 22.23 cm, Arial 8 to 12 pt. Output: PDF, TIFF (600 dpi, LZW), PNG (200 dpi).
# Run from the project root: Rscript results/phase4/t12/figs/render_figures.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table); library(scales)})
args <- commandArgs(trailingOnly = FALSE); here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
D <- file.path(here, "data"); rd <- function(n) fread(file.path(D, paste0(n, ".tsv")), sep = "\t", quote = "")
CR <- "#D55E00"; CO <- "#0072B2"; RE <- "Rarely edited sites"; OT <- "Other sites"; COLS <- setNames(c(CR, CO), c(RE, OT)); W2 <- c("Rarely edited\nsites", "Other\nsites")
th <- theme_classic(base_size = 8, base_family = "sans") + theme(plot.tag = element_text(face = "bold", size = 11), plot.tag.position = c(0.005, 0.995), axis.text = element_text(colour = "black", size = 8), axis.title = element_text(size = 8), legend.text = element_text(size = 8), legend.title = element_text(size = 8), plot.subtitle = element_text(size = 8),
      legend.position = "none", strip.background = element_blank(), strip.text = element_text(size = 8), plot.title = element_text(size = 8, face = "plain"), plot.margin = margin(10, 6, 4, 10))
pc <- function(x) paste0(formatC(100 * x, format = "f", digits = 1), "%"); cm <- function(x) formatC(x, format = "d", big.mark = ",")
half <- geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.3)
ysh <- function(l = c(0.2, 1)) scale_y_continuous(labels = percent_format(accuracy = 1), limits = l, breaks = seq(0, 1, 0.2))
row_ <- function(...) wrap_elements(full = wrap_plots(..., nrow = 1))
dir.create(file.path(here, "v4"), showWarnings = FALSE)
save <- function(p, name, w, h) {
  stopifnot(w <= 19.05, h <= 22.23)
  ggsave(file.path(here, "v4_3", paste0(name, ".pdf")), p, width = w, height = h, units = "cm", device = cairo_pdf)
  ggsave(file.path(here, "v4_3", paste0(name, ".tiff")), p, width = w, height = h, units = "cm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")
  ggsave(file.path(here, "v4_3", paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 200, device = ragg::agg_png); cat("rendered", name, "\n") }
lab <- function(d) d[, txt := sprintf("%s\n%s of %s", pc(share), cm(k), cm(n))]
grp2 <- function(d) d[, g := factor(ifelse(label == RE, W2[1], W2[2]), W2)]
# ============================== Fig 1 ==============================
a <- grp2(lab(rd("fig1a")))
pA <- ggplot(a, aes(g, share, colour = label)) + half + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.35, linewidth = 0.5) + geom_text(aes(label = txt, y = hi + 0.03), vjust = 0, size = 2.85, colour = "black", lineheight = 0.9) +
  scale_colour_manual(values = COLS) + ysh(c(0.2, 1.08)) + labs(x = NULL, y = "Host genes with opposite effects", title = "Nine tissues", tag = "A") + th
b <- grp2(lab(rd("fig1b"))); b[, set := factor(ifelse(grepl("new", set), "Host genes the nine\nhad not contributed", "Forty other tissues"), c("Forty other tissues", "Host genes the nine\nhad not contributed"))]
pB <- ggplot(b, aes(g, share, colour = label)) + half + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.35, linewidth = 0.5) + geom_text(aes(label = sub(" of ", " of\n", txt, fixed = TRUE), y = hi + 0.03), vjust = 0, size = 2.85, colour = "black", lineheight = 0.9) +
  facet_wrap(~set) + scale_colour_manual(values = COLS) + ysh(c(0.2, 1.08)) + labs(x = NULL, y = "Host genes with opposite effects", tag = "B") + th
cc <- rd("fig1c_s1table")[eligible == TRUE]; cc[, grp := ifelse(first_nine, "First nine", "Forty other tissues: the 31 with\n20 or more host genes in both groups")]
cc[, tl := sprintf("%s (%d)", gsub("-", " ", tissue), samples)]; setorder(cc, samples); cc[, tl := factor(tl, unique(tl))]
cl <- melt(cc, id.vars = c("tl", "grp"), measure.vars = c("share_zero", "share_above")); cl[, g := factor(ifelse(variable == "share_zero", RE, OT), c(RE, OT))]
pC <- ggplot(cl, aes(value, tl)) + geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.3) + geom_line(aes(group = tl), colour = "grey75", linewidth = 0.3) + geom_point(aes(colour = g), size = 1.2) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") + scale_colour_manual(values = COLS, name = NULL) + scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0.3, 1), breaks = c(0.5, 0.75, 1)) +
  labs(x = "Host genes with opposite effects", y = NULL, tag = "C", title = "By tissue (number of samples)") + th + theme(legend.position = "bottom", legend.justification = "right", legend.text = element_text(size = 8), strip.text.y = element_text(size = 8), axis.text.y = element_text(size = 8))
save(wrap_plots(wrap_elements(full = pA / pB), wrap_elements(full = pC), widths = c(1, 1.25)), "Fig1", 19, 21.5)
# ============================== Fig 2 ==============================
g <- rd("fig2a"); BL <- c(Z1 = "under\n50%", Z2 = "50% to\n80%", Z3 = "80% to\n95%", Z4 = "95% or\nmore"); g[, bl := factor(BL[band], BL)]; g[, region := ifelse(region == "exonic", "Exonic sites", "Intronic sites")]
p2A <- ggplot(g, aes(bl, share, colour = region, group = region)) + half + geom_line(linewidth = 0.4, position = position_dodge(0.25)) + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.25, linewidth = 0.4, position = position_dodge(0.25)) +
  scale_colour_manual(values = c("Exonic sites" = "black", "Intronic sites" = "#009E73"), name = NULL) + ysh(c(0.3, 1)) + labs(x = "Samples with no edited read", y = "Host genes with\nopposite effects", tag = "A") + th + theme(legend.position = c(0.75, 0.2), legend.text = element_text(size = 8), legend.key.height = unit(0.3, "cm"), legend.background = element_blank())
bb <- rd("fig2b"); bb[, label := gsub(" | ", " ", label, fixed = TRUE)]; bb[, label := factor(label, rev(label))]; bb[, group := factor(group, unique(group))]; xj <- jsonlite::fromJSON(file.path(D, "fig2b_extra.json"))
exp_d <- data.table(label = bb[grepl("do not overlap", label), label], group = bb[grepl("do not overlap", label), group], x = xj$expected_share_other_genes)
p2B <- ggplot(bb, aes(share, label)) + geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25, linewidth = 0.4) +
  geom_text(aes(label = pc(share), x = ifelse(share > 0.85, lo - 0.02, hi + 0.02), hjust = ifelse(share > 0.85, 1, 0)), size = 2.85) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") + scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0.25, 1.05), breaks = seq(0.4, 1, 0.2)) +
  labs(x = "Opposite effects", y = NULL, tag = "A") + th + theme(strip.text.y = element_blank(), axis.text.y = element_text(size = 8), panel.spacing = unit(0.6, "lines"))
vio <- function(d, ylab, tag, top = 1.2, fmt = "median %.2f\nn = %s") { d[, g := factor(ifelse(stratum == "median_zero", W2[1], W2[2]), W2)]; m <- d[, .(med = median(median_rho), n = .N), by = g]
  ggplot(d, aes(g, median_rho, fill = g, colour = g)) + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) + geom_violin(alpha = 0.25, linewidth = 0.3, scale = "width", width = 0.8) +
    geom_errorbar(data = m, aes(x = g, ymin = med, ymax = med), width = 0.27, linewidth = 0.9, colour = "black", inherit.aes = FALSE) + geom_text(data = m, aes(g, top, label = sprintf(fmt, med, cm(n))), size = 2.85, colour = "black", lineheight = 0.9, vjust = 0) +
    scale_fill_manual(values = setNames(c(CR, CO), W2)) + scale_colour_manual(values = setNames(c(CR, CO), W2)) + scale_y_continuous(limits = c(-1, top + 0.5), breaks = seq(-1, 1, 0.5)) + labs(x = NULL, y = ylab, tag = tag) + th }
p2C <- vio(rd("fig2c"), "Correlation, non-zero editing\nlevel and expression", "C", 0.6)
hh <- rd("fig2d_hist"); hh[, g := factor(ifelse(stratum == "median_zero", RE, OT), c(RE, OT))]; hh <- hh[lo > 0]; hh[, mid := sqrt(lo * hi)]
p2D1 <- ggplot(hh, aes(mid, share, fill = g)) + geom_col(width = 0.085, alpha = 0.9) + geom_vline(xintercept = 2.5, linetype = "dashed", linewidth = 0.3) + facet_wrap(~g, ncol = 1) + scale_fill_manual(values = COLS) +
  scale_x_log10(breaks = c(1, 2.5, 10, 100, 1000), labels = c("1", "2.5", "10", "100", "1,000")) + scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "Implied edited reads (editing level × depth)\nin samples with an edited read", y = "Share of values", tag = "D") + th
p2D2 <- vio(rd("fig2d_rho"), "Correlation, read depth\nand expression", "", 1.05)
ee <- rd("fig2e"); ee[, cell := sprintf("%s, %s", c(clip_0.001 = "clip", offset_0.01 = "offset", depth_dependent = "depth-dependent")[zero], impute)]; ee[, normf := ifelse(norm == "zscore", "z-score normalization", "Rank-based normalization")]
ee[, impl := ifelse(implementation == "first", "First implementation", "Second implementation")]; ee[, readable := significant >= 100]; ee[, cell := factor(cell, rev(unique(cell)))]
p2E <- ggplot(ee, aes(opposite_share, cell)) + geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.3) + geom_vline(xintercept = 0.85, linetype = "dotted", colour = "grey50", linewidth = 0.3) +
  geom_point(data = ee[readable == TRUE], aes(shape = impl), size = 1.6, colour = CR) + geom_text(data = ee[implementation == "first"], aes(x = 1.06, label = cm(significant)), hjust = 0, size = 2.85) +
  facet_wrap(~normf, ncol = 1, scales = "free_y") + scale_shape_manual(values = c(16, 1), name = NULL) + scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0.4, 1.2), breaks = c(0.5, 0.7, 0.85, 1)) +
  labs(x = "Significant simulated edQTLs opposite to the eQTL\n(numbers: significant of 20,000, first implementation)", y = "Handling of zeros, of missing values", tag = "E") + th + theme(axis.text.y = element_text(size = 8)) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"))
p2F <- vio(rd("fig2f"), "Correlation, edQTL and eQTL\nz-scores across the locus", "F", 0.95, "median\n%.2f\nn = %s")
gg <- rd("fig2g"); mir <- function(gn, tag) { x <- gg[gene == gn]; x[, mb := pos / 1e6]; l <- melt(x, id.vars = c("mb", "is_lead"), measure.vars = c("z_edqtl", "z_eqtl")); l[, tr := factor(ifelse(variable == "z_edqtl", "Editing QTL", "Host-gene expression QTL"), c("Editing QTL", "Host-gene expression QTL"))]
  sp <- x$site_pos[1] / 1e6; tis <- c("Heart-Atrial-Appendage" = "atrial appendage", "Adipose-Subcutaneous" = "subcutaneous adipose")[x$tissue[1]]
  ggplot(l, aes(mb, value)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = sp, linetype = "dotted", colour = "grey40", linewidth = 0.3) + geom_point(aes(colour = tr), size = 0.35, alpha = 0.6) +
    geom_point(data = l[is_lead == TRUE], shape = 23, size = 2, fill = "gold", colour = "black", stroke = 0.4) + facet_wrap(~tr, ncol = 1, scales = "free_y") + scale_colour_manual(values = c("Editing QTL" = CR, "Host-gene expression QTL" = "grey25")) +
    labs(x = sprintf("Position on chromosome %s (Mb, GRCh38)", sub("chr", "", sub("_.*", "", x$site[1]))), y = "z-score (per alternative allele)", tag = tag, title = bquote(italic(.(gn)) * ", " * .(unname(tis)) * " (" * .(cm(nrow(x))) * " shared variants)")) + th }
loci <- unique(gg$gene); pG <- if (length(loci) == 2) row_(mir("MYOZ1", "G"), mir("TRAP1", "")) else row_(mir(loci[1], "G"))
# ---------------- new panels, version 4 ----------------
nb <- rd("v4_fig2b"); nb[, label := factor(label, rev(label))]
p2Bn <- ggplot(nb, aes(share, label)) + geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50", linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.45, colour = CR) +
  geom_text(aes(label = sprintf("%s  (%s of %s)", pc(share), cm(k), cm(n)), x = 0.52), hjust = 0, vjust = -1.1, size = 2.85) + scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0.5, 1), breaks = seq(0.5, 1, 0.1)) +
  scale_y_discrete(labels = label_wrap(22)) + labs(x = "Host genes with opposite effects, 49 tissues", y = NULL, tag = "B") + th
pC1 <- vio(rd("fig2d_rho"), "Correlation, read depth\nand expression", "C", 1.05)
pC2 <- p2D1 + labs(tag = "")
ld <- rd("v4_fig2c_level_depth"); ldm <- ld[, .(med = median(median_rho), n = .N)]
pC3 <- ggplot(ld, aes("Rarely edited\nsites", median_rho)) + geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) + geom_violin(alpha = 0.25, linewidth = 0.3, scale = "width", width = 0.6, fill = CR, colour = CR) +
  geom_errorbar(data = ldm, aes(x = "Rarely edited\nsites", ymin = med, ymax = med), width = 0.146, linewidth = 0.9, colour = "black", inherit.aes = FALSE) + geom_text(data = ldm, aes("Rarely edited\nsites", 0.45, label = sprintf("median %.2f\nn = %s", med, cm(n))), size = 2.85, lineheight = 0.9, vjust = 0) +
  scale_y_continuous(limits = c(-1, 0.95), breaks = seq(-1, 1, 0.5)) + labs(x = NULL, y = "Correlation, editing level and read\ndepth in samples with an edited read", tag = "") + th
sd4 <- rd("v4_fig2d"); sd4[, g := factor(ifelse(cls == "rarely_edited", RE, OT), c(RE, OT))]; exs <- sd4[example != ""]; lim <- quantile(abs(c(sd4$predicted, sd4$observed)), 0.995)
p2Dn <- ggplot(sd4, aes(predicted, observed)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_point(aes(colour = g), size = 0.25, alpha = 0.25) + geom_point(data = exs, shape = 23, size = 1.8, fill = "gold", colour = "black", stroke = 0.4) + ggrepel::geom_text_repel(data = exs, aes(label = example), fontface = "italic", size = 2.85, seed = 1, min.segment.length = 0, segment.size = 0.3, segment.colour = "black", nudge_x = 0.55 * lim - exs$predicted, nudge_y = -0.35 * lim - exs$observed + c(-0.3, 0, 0.3)[rank(exs$observed)] * lim, direction = "y", hjust = 0, box.padding = 0.3, point.padding = 0.25, max.overlaps = Inf) +
  facet_wrap(~g) + scale_colour_manual(values = COLS) + coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) + labs(x = "Predicted edQTL slope (correlation of the
reconstructed value with expression × eQTL slope)", y = "Released edQTL slope", tag = "D") + th
se <- rd("v4_fig2e"); LVL <- c("0", "0.04%", "0.2%", "0.5%", "2%", "10%", "30%"); se[, lv := factor(LVL[match(level, c(0, 0.0004, 0.002, 0.005, 0.02, 0.10, 0.30))], LVL)]; stopifnot(!anyNA(se$lv))
se[, runf := factor(ifelse(run == "A", "Published steps", "Published steps, expression\nremoved from the value"), c("Published steps", "Published steps, expression\nremoved from the value"))]
p2En <- ggplot(se, aes(lv, yield_share, colour = runf, group = runf)) + geom_line(linewidth = 0.4) + geom_pointrange(aes(ymin = yield_min, ymax = yield_max), size = 0.25, linewidth = 0.4) +
  geom_text(data = se[run == "A"], aes(label = cm(significant), y = yield_max + 0.012), size = 2.85, colour = "black", vjust = 0, hjust = -0.15) + scale_colour_manual(values = c(CR, "grey35"), name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.25)) + labs(x = "True editing level of the simulated site", y = "Sites with a significant edQTL", tag = "E") + th +
  theme(legend.position = c(0.7, 0.75), legend.text = element_text(size = 8), legend.background = element_blank(), legend.key.height = unit(0.55, "cm"))
save(row_(p2A, p2Bn) / row_(pC1, pC2, pC3) / row_(p2Dn, p2En) + plot_layout(heights = c(0.85, 1, 1.15)), "Fig2", 19, 22)
# ============================== Fig 3 ==============================
cb <- rd("v4_fig3b"); W3 <- c("Rarely\nedited\nsites", "Other\nsites"); cb[, g := factor(ifelse(site_class == "rarely edited", W3[1], W3[2]), W3)]; cb[, cl := factor(c(shared = "One shared signal", distinct = "Two distinct signals", undecided = "Undecided")[coloc], c("Undecided", "Two distinct signals", "One shared signal"))]
p3Bn <- ggplot(cb, aes(g, pairs, fill = cl)) + geom_col(width = 0.65, colour = "white", linewidth = 0.3) + geom_text(aes(label = pairs, colour = cl), position = position_stack(vjust = 0.5), size = 2.85, fontface = "bold", show.legend = FALSE) + scale_colour_manual(values = c("Undecided" = "black", "Two distinct signals" = "white", "One shared signal" = "white"), guide = "none") +
  scale_fill_manual(values = c("Undecided" = "grey85", "Two distinct signals" = "grey45", "One shared signal" = "grey15"), name = NULL, breaks = c("One shared signal", "Two distinct signals", "Undecided")) +
  labs(x = NULL, y = "Pairs of a site and a tissue", tag = "B") + th + theme(legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.3, "cm")) + guides(fill = guide_legend(ncol = 1))
p3Cn <- p2F + labs(tag = "C")
pG3 <- row_(mir("MYOZ1", "D"), mir("TRAP1", ""))
save(wrap_elements(full = wrap_plots(p2B, p3Bn, p3Cn, nrow = 1, widths = c(1.45, 0.85, 1.1))) / pG3 + plot_layout(heights = c(1, 1)), "Fig3", 19, 19)
# ============================== Fig 4 ==============================
fa <- rd("v4_fig4a"); GL <- c("Anthropometric" = "Height and body mass index", "Immune-mediated" = "Immune-mediated diseases", "Cardiometabolic" = "Cardiometabolic traits", "Neurological and psychiatric" = "Neurological and psychiatric traits")
fa[, grp := factor(sprintf("%s (%d)", GL[group], assessable_pairs), rev(sprintf("%s (%d)", GL[group], assessable_pairs)))]; fl <- melt(fa, id.vars = "grp", measure.vars = c("every", "some", "none"))
CLV <- c(every = "Every assessable site rarely edited with inverse effects", some = "Some assessable sites", none = "No site with the pattern"); fl[, cls := factor(unname(CLV[as.character(variable)]), rev(unname(CLV)))]
p4A <- ggplot(fl, aes(value, grp, fill = cls)) + geom_col(width = 0.65, colour = "white", linewidth = 0.3) + geom_text(aes(label = ifelse(value >= 5, value, ""), colour = cls), position = position_stack(vjust = 0.5), size = 2.85, fontface = "bold", show.legend = FALSE) + geom_text(aes(label = ifelse(value > 0 & value < 5, value, "")), position = position_stack(vjust = 0.5), vjust = -2.15, size = 2.85, colour = "black") + scale_colour_manual(values = setNames(c("white", "black", "white"), unname(CLV)), guide = "none") +
  scale_fill_manual(values = setNames(c(CR, "#E69F00", CO), unname(CLV)), name = NULL, breaks = unname(CLV)) + scale_y_discrete(labels = label_wrap(22)) + labs(x = "Assessable published pairs of a gene and a trait", y = NULL, tag = "A") + th +
  theme(legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.3, "cm"), legend.justification = "left") + guides(fill = guide_legend(ncol = 1))
fb <- rd("v4_fig4b"); PL <- c(ALL = "Every site", SOME = "Some sites", NONE = "No site"); fb[, pat := factor(PL[pattern], rev(PL))]; fb[, sup := factor(paste(best_support, "support"), c("Moderate support", "Strong support"))]
p4B <- ggplot(fb, aes(genes, pat, fill = sup)) + geom_col(width = 0.65, colour = "white", linewidth = 0.3) + geom_text(data = fb[genes > 0], aes(label = genes), position = position_stack(vjust = 0.5), size = 2.85, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("Strong support" = CR, "Moderate support" = "#E6A57E"), name = NULL, breaks = c("Strong support", "Moderate support")) + labs(x = "Host genes of the screen", y = "Sites rarely edited\nwith inverse effects", tag = "B") + th +
  theme(legend.position = "bottom", legend.text = element_text(size = 8), legend.key.size = unit(0.3, "cm"))
fc <- rd("v4_fig4c"); SCL <- c("No edited read" = "grey55", "Edited read" = CR, "Below 20 reads (site mean)" = "#56B4E9"); TL <- c(TNFRSF14 = "pancreas", MYOZ1 = "atrial appendage", TRAP1 = "subcutaneous adipose")
sc4 <- function(gn, tag, leg = FALSE) { x <- fc[gene == gn]; x[, sample_class := factor(sample_class, names(SCL))]; n <- x[, .N, by = sample_class]; setkey(n, sample_class)
  ggplot(x, aes(host_tpm, value_z, colour = sample_class)) + geom_point(data = x[sample_class != "Edited read"], size = 0.45, alpha = 0.7) + geom_point(data = x[sample_class == "Edited read"], size = 0.8) + scale_colour_manual(values = SCL, name = NULL, drop = FALSE) + scale_x_log10() +
    labs(x = bquote(italic(.(gn)) * " expression (TPM)"), y = "Published value, reconstructed\n(standardized within the site)", tag = tag, title = bquote(italic(.(gn)) * ", " * .(unname(TL[gn]))),
    subtitle = sprintf("no edited read %d; edited read %d;
below 20 reads %d", n["No edited read", N], n["Edited read", N], n["Below 20 reads (site mean)", N])) + th + theme(plot.subtitle = element_text(size = 8), legend.position = if (leg) "bottom" else "none", legend.text = element_text(size = 8)) + guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) }
save(row_(p4A, p4B) / row_(sc4("TNFRSF14", "C"), sc4("MYOZ1", "", TRUE), sc4("TRAP1", "")) + plot_layout(heights = c(1, 1.2)), "Fig4", 19, 19)
# ============================== S1 Fig ==============================
s1 <- rd("s1fig"); s1[, y := -c(1, 2, 3, 4, 5.2, 5.2)]; s1[, x := c(0, 0, 0, 0, -0.55, 0.55)]
s1l <- rbind(s1[, .(x, y, set = "Nine tissues", txt = sprintf("%s\n%s", step, cm(nine_tissues)))], s1[, .(x, y, set = "Forty other tissues", txt = sprintf("%s\n%s", step, cm(forty_tissues)))]); s1l[, set := factor(set, unique(set))]
pS1 <- ggplot(s1l, aes(x, y)) + annotate("segment", x = 0, xend = 0, y = -1, yend = -4, colour = "grey40", linewidth = 0.3) + annotate("segment", x = 0, xend = c(-0.55, 0.55), y = -4, yend = -5.2, colour = "grey40", linewidth = 0.3) +
  geom_label(aes(label = txt), size = 2.85, label.padding = unit(0.25, "lines"), lineheight = 0.95, fill = "white") + facet_wrap(~set) + xlim(-1.15, 1.15) + ylim(-5.6, -0.6) + theme_void(base_size = 8, base_family = "sans") + theme(strip.text = element_text(size = 9, face = "bold", margin = margin(6, 0, 6, 0)), plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(10, 6, 6, 6))
save(pS1, "S1_Fig", 19, 11)
# ============================== S2 Fig ==============================
# version 4.3: points are placed by hand beside each other, and a line joins only neighbouring cells that are both plotted
sx <- function(d, g, by) { d <- copy(d); d[, bi := as.integer(bl)]; K <- length(unique(d[[g]])); d[, xd := bi + (as.integer(factor(get(g))) - (K + 1) / 2) * 0.4 / K]; setorderv(d, c(by, "bi")); d[, run := cumsum(c(1, diff(bi) != 1)), by = by]; d }
x <- rd("s2fig_a"); x[, bl := factor(BL[band], BL)]; x[, region := ifelse(region == "exonic", "Exonic sites", "Intronic sites")]; MB <- c(M1 = "under 5%", M2 = "5% to 30%", M3 = "over 30%"); x[, miss := factor(MB[missing], MB)]
x <- sx(x[n >= 20], "miss", c("region", "miss")); pa <- ggplot(x, aes(xd, share, colour = miss)) + half + geom_line(aes(group = interaction(region, miss, run)), linewidth = 0.3) + geom_pointrange(aes(ymin = lo, ymax = hi, group = miss), size = 0.2, linewidth = 0.35) + scale_x_continuous(breaks = 1:4, labels = unname(BL), limits = c(0.6, 4.4)) + facet_wrap(~region) +
  scale_colour_manual(values = c("black", "#E69F00", "#56B4E9"), name = "Samples without a value") + ysh(c(0.2, 1)) + labs(x = "Samples with no edited read", y = "Host genes with opposite effects", tag = "A") + th + theme(legend.position = "bottom", legend.title = element_text(size = 8), legend.text = element_text(size = 8))
x <- rd("s2fig_b"); x[, bl := factor(BL[band], BL)]
UL <- function(v) sub("UTR \\(([35])'\\)", "\\1\u2032 UTR", v); x <- sx(x[n >= 20], "kind", "kind"); pb <- ggplot(x, aes(xd, share, colour = kind, shape = kind)) + half + geom_line(aes(group = interaction(kind, run)), linewidth = 0.3) + geom_pointrange(aes(ymin = lo, ymax = hi, group = kind), size = 0.25, linewidth = 0.35) + scale_x_continuous(breaks = 1:4, labels = unname(BL), limits = c(0.6, 4.4)) +
  scale_colour_manual(values = c("CDS" = "black", "UTR (3')" = "#CC79A7", "UTR (5')" = "#6A3D9A", "exon (non-coding transcript)" = "grey55", "intronic" = "#009E73"), name = "Region of the site", labels = UL) + scale_shape_manual(values = c("CDS" = 16, "UTR (3')" = 17, "UTR (5')" = 15, "exon (non-coding transcript)" = 18, "intronic" = 1), name = "Region of the site", labels = UL) + ysh(c(0.2, 1)) + labs(x = "Samples with no edited read", y = "Host genes with opposite effects", tag = "B") + th + theme(legend.position = "bottom", legend.title = element_text(size = 8), legend.text = element_text(size = 8)) + guides(colour = guide_legend(nrow = 2))
x <- lab(rd("s2fig_c")); x[, label := gsub(" of the site", "", label)]
pcx <- ggplot(x, aes(label, share)) + half + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.4) + geom_text(aes(label = txt, y = hi + 0.03), vjust = 0, size = 2.85, lineheight = 0.9) + ysh(c(0.2, 1)) + scale_x_discrete(labels = label_wrap(16)) + labs(x = NULL, y = "Other genes with opposite effects", tag = "C") + th
save(wrap_elements(full = pa) / row_(pb, pcx), "S2_Fig", 19, 19)
# ============================== S3 Fig ==============================
x <- rd("s3fig_a"); xl <- rbind(x[, .(scope, grp = "Lead variants without a supported colocalization", k = other_spec, n = other_units)], x[, .(scope, grp = "Lead variants with a supported colocalization", k = coloc_spec, n = coloc_units)])
xl[, share := k / n]; ci_ <- t(sapply(seq_len(nrow(xl)), function(i) binom.test(xl$k[i], xl$n[i])$conf.int)); xl[, lo := ci_[, 1]]; xl[, hi := ci_[, 2]]; xl[, scope := gsub("index tissue", "tested tissue", scope)]; xl[, scope := factor(scope, rev(unique(scope)))]
pa <- ggplot(xl, aes(share, scope, colour = grp)) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25, linewidth = 0.4, position = position_dodge(0.5)) + geom_text(aes(label = sprintf("%d of %d", k, n), x = hi + 0.02, group = grp), hjust = 0, size = 2.85, colour = "black", position = position_dodge(0.5), show.legend = FALSE) +
  scale_colour_manual(values = c("black", "grey55"), name = NULL) + scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.75)) + labs(x = "Lead variants with no significant eQTL or splicing QTL in the scope", y = "Scope searched", tag = "A") + th + theme(legend.position = "bottom", legend.text = element_text(size = 8)) + guides(colour = guide_legend(ncol = 1))
x <- rd("s3fig_b"); x <- merge(CJ(lookup_call_r1_3way = unique(x$lookup_call_r1_3way), call_1e5_rel = c("SHARED", "DISTINCT", "NOT ASSESSABLE")), x, by = c("lookup_call_r1_3way", "call_1e5_rel"), all.x = TRUE); x[is.na(pairs), pairs := 0L]; stopifnot(nrow(x) == 9, sum(x$pairs == 0) == 2); CL <- c("SHARED" = "Shared", "DISTINCT" = "Distinct", "NOT ASSESSABLE" = "Undecided"); x[, call := factor(CL[call_1e5_rel], CL)]; LK <- c("editing-specific" = "Lead is neither a host-gene eQTL nor a splicing QTL", "lead is host eQTL" = "Lead is a host-gene eQTL", "lead is host sQTL only" = "Lead is a host-gene splicing QTL only"); stopifnot(all(x$lookup_call_r1_3way %in% names(LK))); x[, lookup_call_r1_3way := factor(LK[lookup_call_r1_3way], LK)]
pb <- ggplot(x, aes(call, lookup_call_r1_3way)) + geom_tile(aes(fill = pairs), colour = "white") + geom_text(aes(label = pairs), size = 2.85) + scale_fill_gradient(low = "grey95", high = "#E69F00") + scale_y_discrete(labels = label_wrap(22)) + labs(x = "Colocalization of the edQTL\nwith the host-gene eQTL", y = "Lookup of the lead variant", tag = "B") + th
x <- rd("s3fig_c"); x[, class := factor(class, rev(class))]
pcx <- ggplot(x, aes(sites, class)) + geom_col(width = 0.6, fill = "grey45") + geom_text(aes(label = cm(sites)), hjust = -0.1, size = 2.85) + scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.2))) + scale_y_discrete(labels = label_wrap(28)) + labs(x = "Sites with a significant edQTL\nin any tissue", y = NULL, tag = "C") + th + coord_cartesian(clip = "off") + theme(plot.margin = margin(10, 26, 4, 10))
save(wrap_elements(full = pa) / row_(pb, pcx), "S3_Fig", 19, 18)
