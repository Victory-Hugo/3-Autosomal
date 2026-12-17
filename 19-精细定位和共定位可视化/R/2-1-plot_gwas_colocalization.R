library(data.table)
library(ggplot2)
library(ggrepel)
library(ggtext)
library(patchwork)
library(grid)

#* GWAS 表型共定位区域关联图：散点为外部 GWAS 名义 p 值，颜色为与环境锚定变异的 LD r2，
#* 左上角写两组先验下的 PP.H4 与领先共享变异的 SNP.PP.H4。由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
gwas_association_file <- arg_value[["gwas-association"]]
gwas_colocalization_file <- arg_value[["gwas-colocalization"]]
locus_file <- arg_value[["locus"]]
candidate_variant_file <- arg_value[["candidate-variant"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
loci <- strsplit(arg_value[["loci"]], ",")[[1]]                    #* 从左到右的列
column_ratio <- as.numeric(strsplit(arg_value[["column-ratio"]], ",")[[1]]) #* 两列宽度比
label_left <- c(EGLN1 = 0, EPAS1 = 0.45)     #* p 值注释允许的最左位置（窗口宽度比例）
label_top <- c(EGLN1 = 0.78, EPAS1 = 0.42)   #* p 值注释允许的最高位置（纵轴上限比例）
page_width <- as.numeric(arg_value[["page-width"]])                #* 页宽（英寸）
panel_height <- as.numeric(arg_value[["panel-height"]])            #* 绘图区高度（英寸）
threshold <- as.numeric(arg_value[["threshold"]])                  #* 全基因组显著性参考线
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
  "Red blood cell count GWAS, BioBank Japan (BBJ), n = 153,512; oxygenated haemoglobin GWAS, Jeong et al. 2018 high-altitude cohort, n = 984. Points give the nominal GWAS <i>p</i> value.",
  "PP.H4, coloc posterior probability that the environmental PC1 association and the trait share one causal variant, under the custom prior (<i>p</i><sub>1</sub> = 10<sup>-3</sup>, <i>p</i><sub>2</sub> = 10<sup>-4</sup>, <i>p</i><sub>12</sub> = 5 \u00d7 10<sup>-5</sup>) and the coloc default prior (<i>p</i><sub>1</sub> = <i>p</i><sub>2</sub> = 10<sup>-4</sup>, <i>p</i><sub>12</sub> = 10<sup>-5</sup>).",
  "SNP.PP.H4, conditional posterior of the leading shared variant. Colour gives the LD (<i>r</i><sup>2</sup>) with the environmental anchor variant (purple diamond); grey points have no <i>r</i><sup>2</sup>.",
  "Diamonds, candidate variants with their GWAS <i>p</i> value; dashed vertical lines, candidate variants; dotted horizontal line, <i>p</i> = 5 \u00d7 10<sup>-8</sup>. Coordinates are GRCh38.")

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取数据=====
df1 <- fread(gwas_association_file, sep = "\t", data.table = FALSE)
df2 <- fread(gwas_colocalization_file, sep = "\t", data.table = FALSE)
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
  df5 <- df1[df1$locus == locus & is.finite(df1$external_p_value) & df1$external_p_value > 0, ]
  df5$nlog10p <- -log10(df5$external_p_value)
  df5$bin <- as.character(cut(df5$linkage_r_squared, breaks = r2_breaks, labels = r2_labels,
                              include.lowest = TRUE))
  df5$bin <- factor(ifelse(is.na(df5$bin), "not available", df5$bin),
                    levels = c(r2_labels, "not available"))
  df5 <- df5[order(df5$bin != "not available", df5$bin), ]
  top <- max(df5$nlog10p)
  # 菱形注释：该轨道的名义 p 值（科学计数法）
  df6 <- df5[df5$marker %in% c("anchor", "other"), ]
  exponent <- floor(log10(df6$external_p_value))
  df6$label <- sprintf('italic(p) == "%s \u00d7 10"^"%d"',
                       formatC(df6$external_p_value / 10^exponent, format = "f", digits = 1),
                       exponent)
  left <- df6$position_GRCh38 > window[1] + 0.6 * diff(window)
  # 左上角说明：性状与共定位后验
  row <- df2[df2$locus == locus, ]
  note <- c(sprintf("%s (%s)", row$trait, row$source),
            sprintf("PP.H4 = %.3f (custom prior)", row$PP_H4_custom_prior),
            sprintf("PP.H4 = %.3f (default prior)", row$PP_H4_default_prior),
            sprintf("SNP.PP.H4 = %.2f at %s", row$SNP_PP_H4, row$shared_variant))

  p <- ggplot(df5, aes(position_GRCh38, nlog10p)) +
    geom_vline(xintercept = marks, linetype = "22", colour = "grey60", linewidth = 0.2) +
    (if (-log10(threshold) <= top * 1.06)
       geom_hline(yintercept = -log10(threshold), linetype = "11", colour = "grey45",
                  linewidth = 0.22)) +
    geom_point(aes(colour = bin), size = point_size, stroke = 0) +
    geom_point(data = df6, aes(fill = marker), shape = 23, size = diamond_size, stroke = 0.22,
               colour = "black") +
    geom_text_repel(data = df6, aes(label = label), parse = TRUE, size = label_size,
                    family = "Arial", colour = "grey15", lineheight = 0.90, direction = "both",
                    seed = 1, nudge_x = ifelse(left, -1, 1) * 0.02 * diff(window),
                    nudge_y = -0.10 * top,
                    ylim = c(0.02 * top, top * label_top[[locus]]),
                    xlim = c(window[1] + label_left[[locus]] * diff(window), window[2]),
                    box.padding = 0.09, point.padding = 0.05, min.segment.length = 0,
                    segment.colour = "grey55", segment.size = 0.13, max.overlaps = Inf,
                    bg.colour = "white", bg.r = 0.09, force = 2, force_pull = 0.4,
                    max.time = 2, max.iter = 40000) +
    annotation_custom(textGrob(note, x = unit(0.012, "npc"),
                               y = unit(1, "npc") - unit((seq_along(note) - 1) * note_lead + 1.2, "pt"),
                               hjust = 0, vjust = 1,
                               gp = gpar(fontsize = note_size, fontfamily = "Arial",
                                         col = c("black", "grey25", "grey25", "grey25")))) +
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
