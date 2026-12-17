library(data.table)
library(ggplot2)
library(ggrepel)
library(ggtext)
library(patchwork)
library(grid)

#* 单细胞 QTL 共定位区域关联图：散点为 CIMA cis-QTL 名义 p 值，颜色为与环境锚定变异的 LD r2，
#* 说明区写两组先验下的 PP.H4、SNP.PP.H4、共享变异数与五项判定结果。由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
qtl_association_file <- arg_value[["qtl-association"]]
qtl_colocalization_file <- arg_value[["qtl-colocalization"]]
locus_file <- arg_value[["locus"]]
candidate_variant_file <- arg_value[["candidate-variant"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
loci <- strsplit(arg_value[["loci"]], ",")[[1]]                    #* 从左到右的列
column_ratio <- as.numeric(strsplit(arg_value[["column-ratio"]], ",")[[1]]) #* 两列宽度比
note_x <- c(EGLN1 = 0.30, EPAS1 = 0.012)     #* 说明区左端位置（绘图区宽度比例）
label_top <- 0.45                            #* p 值注释允许的最高位置（纵轴上限比例）
page_width <- as.numeric(arg_value[["page-width"]])                #* 页宽（英寸）
panel_height <- as.numeric(arg_value[["panel-height"]])            #* 绘图区高度（英寸）
p_threshold <- as.numeric(arg_value[["p-threshold"]])              #* 判定标准：交集内两侧最小 p 值上限
pp_threshold <- as.numeric(arg_value[["pp-threshold"]])            #* 判定标准：两组先验 PP.H4 下限
mass_threshold <- as.numeric(arg_value[["mass-threshold"]])        #* 判定标准：后验质量保留比例下限
shared_threshold <- as.numeric(arg_value[["shared-threshold"]])    #* 判定标准：共享变异数下限
suggestive_colour <- "#C00000"               #* 未满足全部判定标准时的说明颜色
r2_breaks <- c(0, 0.2, 0.4, 0.6, 0.8, 1)
r2_labels <- c("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0")
r2_colors <- c("#313695", "#74ADD1", "#66BD63", "#FDAE61", "#D73027", "grey72")
marker_fill <- c(anchor = "#7B3294", other = "#E66101")
base_size <- 5.4                             #* 坐标轴标题字号（pt）
small_size <- 4.6                            #* 坐标轴刻度字号
note_size <- 3.7                             #* 绘图区内说明字号
note_lead <- 4.3                             #* 说明行距（pt）
point_size <- 0.34
diamond_size <- 1.10
label_size <- 1.28                           #* 菱形注释字号（mm）
footer_size <- 4
footer <- c(
  "Single-cell cis-QTL from CIMA (Chinese Immune Multi-Omics Atlas, Yin et al. 2026): EXOC8 eQTL in CD4 Treg FOXP3 (n = 406) and caQTL of peak chr2:46,369,717-46,370,218 in MAIT SLC4A10 (n = 386). Points give the nominal QTL <i>p</i> value.",
  "PP.H4, coloc posterior probability that the environmental PC1 association and the molecular trait share one causal variant, under the custom prior (<i>p</i><sub>1</sub> = 10<sup>-3</sup>, <i>p</i><sub>2</sub> = 10<sup>-4</sup>, <i>p</i><sub>12</sub> = 5 \u00d7 10<sup>-5</sup>) and the coloc default prior (<i>p</i><sub>1</sub> = <i>p</i><sub>2</sub> = 10<sup>-4</sup>, <i>p</i><sub>12</sub> = 10<sup>-5</sup>).",
  "SNP.PP.H4, conditional posterior of the leading shared variant. Colour gives the LD (<i>r</i><sup>2</sup>) with the environmental anchor variant (purple diamond); grey points have no <i>r</i><sup>2</sup>.",
  "Colocalization criteria: minimum <i>p</i> < 5 \u00d7 10<sup>-7</sup> on both sides within the shared variants, posterior mass retained >= 0.5, PP.H4 >= 0.8 at both priors and >= 100 shared variants; results failing any criterion are labelled suggestive evidence (red).",
  "Diamonds, candidate variants with their QTL <i>p</i> value; dashed vertical lines, candidate variants. Coordinates are GRCh38.")

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取数据=====
df1 <- fread(qtl_association_file, sep = "\t", data.table = FALSE)
df2 <- fread(qtl_colocalization_file, sep = "\t", data.table = FALSE)
df3 <- fread(locus_file, sep = "\t", data.table = FALSE)
df4 <- fread(candidate_variant_file, sep = "\t", data.table = FALSE)
knitr::kable(head(df1))
knitr::kable(df2)

#* =====绘图=====
plots <- list()
for (locus in loci) {
  # 整理单个位点的散点
  window <- unname(unlist(df3[df3$locus == locus, c("window_start_GRCh38", "window_end_GRCh38")]))
  chromosome <- df3$chromosome[df3$locus == locus]
  marks <- df4$position_GRCh38[df4$locus == locus]
  df5 <- df1[df1$locus == locus & is.finite(df1$nominal_p_value) & df1$nominal_p_value > 0, ]
  df5$nlog10p <- -log10(df5$nominal_p_value)
  df5$bin <- as.character(cut(df5$linkage_r_squared, breaks = r2_breaks, labels = r2_labels,
                              include.lowest = TRUE))
  df5$bin <- factor(ifelse(is.na(df5$bin), "not available", df5$bin),
                    levels = c(r2_labels, "not available"))
  df5 <- df5[order(df5$bin != "not available", df5$bin), ]
  top <- max(df5$nlog10p)
  # 菱形注释：该轨道的名义 p 值（科学计数法）
  df6 <- df5[df5$marker %in% c("anchor", "other"), ]
  exponent <- floor(log10(df6$nominal_p_value))
  df6$label <- sprintf('italic(p) == "%s \u00d7 10"^"%d"',
                       formatC(df6$nominal_p_value / 10^exponent, format = "f", digits = 1),
                       exponent)
  left <- df6$position_GRCh38 > window[1] + 0.6 * diff(window)
  # 说明区：分子表型、共定位后验与五项判定
  row <- df2[df2$locus == locus, ]
  phenotype <- row$molecular_phenotype
  if (grepl("^chr[0-9XY]+:[0-9]+-[0-9]+$", phenotype)) {
    edge <- as.numeric(strsplit(sub("^chr[^:]+:", "", phenotype), "-")[[1]])
    phenotype <- sprintf("%s:%s-%s", sub(":.*$", "", phenotype),
                         format(edge[1], big.mark = ","), format(edge[2], big.mark = ","))
  }
  failed <- character(0)
  if (!(row$environment_minimum_p_in_the_intersection < p_threshold)) {
    exponent <- floor(log10(row$environment_minimum_p_in_the_intersection))
    failed <- c(failed, sprintf('"environment min "*italic(p)*" = %s \u00d7 10"^"%d"',
      formatC(row$environment_minimum_p_in_the_intersection / 10^exponent, format = "f", digits = 1),
      exponent))
  }
  if (!(row$external_minimum_p_in_the_intersection < p_threshold)) {
    exponent <- floor(log10(row$external_minimum_p_in_the_intersection))
    failed <- c(failed, sprintf('"QTL min "*italic(p)*" = %s \u00d7 10"^"%d"',
      formatC(row$external_minimum_p_in_the_intersection / 10^exponent, format = "f", digits = 1),
      exponent))
  }
  if (!(row$fraction_of_the_window_posterior_mass_retained >= mass_threshold)) {
    failed <- c(failed, sprintf('"posterior mass retained %s"',
      ifelse(row$fraction_of_the_window_posterior_mass_retained < 0.001, "< 0.001",
             sprintf("= %.3f", row$fraction_of_the_window_posterior_mass_retained))))
  }
  if (!(min(row$PP_H4_custom_prior, row$PP_H4_default_prior) >= pp_threshold)) {
    failed <- c(failed, sprintf('"PP.H4 < %s"', pp_threshold))
  }
  if (!(row$number_of_shared_variants >= shared_threshold)) {
    failed <- c(failed, sprintf('"shared variants < %d"', shared_threshold))
  }
  note <- c(sprintf('"%s %s %s, %s"', row$resource, phenotype, row$modality, row$cell_type),
            sprintf('"PP.H4 = %.3f (custom prior), %.3f (default prior)"',
                    row$PP_H4_custom_prior, row$PP_H4_default_prior),
            sprintf('"SNP.PP.H4 = %.2f at %s; %s shared variants"', row$SNP_PP_H4,
                    row$shared_variant, format(row$number_of_shared_variants, big.mark = ",")),
            if (length(failed)) paste(c('"Suggestive evidence"', failed), collapse = '*"; "*')
            else '"Meets all five colocalization criteria"')
  note_colour <- c("black", "grey25", "grey25", if (length(failed)) suggestive_colour else "grey25")

  p <- ggplot(df5, aes(position_GRCh38, nlog10p)) +
    geom_vline(xintercept = marks, linetype = "22", colour = "grey60", linewidth = 0.2) +
    geom_point(aes(colour = bin), size = point_size, stroke = 0) +
    geom_point(data = df6, aes(fill = marker), shape = 23, size = diamond_size, stroke = 0.22,
               colour = "black") +
    geom_text_repel(data = df6, aes(label = label), parse = TRUE, size = label_size,
                    family = "Arial", colour = "grey15", lineheight = 0.90, direction = "both",
                    seed = 1, nudge_x = ifelse(left, -1, 1) * 0.02 * diff(window),
                    nudge_y = -0.10 * top,
                    ylim = c(0.02 * top, top * label_top), xlim = window,
                    box.padding = 0.09, point.padding = 0.05, min.segment.length = 0,
                    segment.colour = "grey55", segment.size = 0.13, max.overlaps = Inf,
                    bg.colour = "white", bg.r = 0.09, force = 2, force_pull = 0.4,
                    max.time = 2, max.iter = 40000) +
    annotation_custom(textGrob(parse(text = note), x = unit(note_x[[locus]], "npc"),
                               y = unit(1, "npc") - unit((seq_along(note) - 1) * note_lead + 1.2, "pt"),
                               hjust = 0, vjust = 1,
                               gp = gpar(fontsize = note_size, fontfamily = "Arial",
                                         col = note_colour))) +
    scale_colour_manual(values = setNames(r2_colors, c(r2_labels, "not available")),
                        drop = FALSE, guide = "none") +
    scale_fill_manual(values = marker_fill, guide = "none") +
    scale_x_continuous(limits = window, expand = expansion(mult = 0.012),
                       labels = function(x) sprintf("%.2f", x / 1e6),
                       breaks = scales::breaks_pretty(5)) +
    scale_y_continuous(expand = expansion(), breaks = scales::breaks_pretty(3)) +
    coord_cartesian(xlim = window, ylim = c(0, top * 1.06), clip = "off") +
    theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.text = element_text(colour = "black", size = small_size),
          axis.title = element_text(colour = "black", size = base_size),
          axis.title.y = element_text(margin = margin(r = 1.5)),
          axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1, "pt"),
          plot.margin = margin(t = 2, r = 4, b = 1, l = 2)) +
    labs(x = bquote(italic(.(locus)) ~ "in" ~ .(chromosome) ~ "(GRCh38, Mb)"),
         y = expression("-" * log[10] * italic(p)))
  plots[[locus]] <- p
}

#* =====排版=====
p2 <- wrap_plots(plots, nrow = 1, widths = column_ratio, heights = unit(panel_height, "in")) +
  plot_annotation(caption = paste(footer, collapse = "<br>"),
                  theme = theme(plot.caption = element_markdown(size = footer_size, hjust = 0,
                                                                family = "Arial", colour = "grey30",
                                                                lineheight = 1.15)))
# 按实际内容测量页高
grDevices::pdf(NULL, width = page_width, height = 11.69)
page_height <- sum(convertHeight(patchworkGrob(p2)$heights, "in", valueOnly = TRUE))
grDevices::dev.off()

#* =====出图=====
grDevices::pdf(output_file, width = page_width, height = page_height, family = "Arial",
               useDingbats = FALSE)
print(p2)
grDevices::dev.off()
cat("[OK]", output_file, sprintf("%.2f x %.2f in\n", page_width, page_height))
