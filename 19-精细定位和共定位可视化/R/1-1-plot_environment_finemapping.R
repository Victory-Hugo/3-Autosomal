library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(grid)
library(ggtext)

#* 环境 PC1 关联与 ABF 精细定位区域关联图：散点为校准 p 值，颜色为与锚定变异的 LD r2，
#* 菱形为锚定（紫）与候选（橙）变异并标注 PIP。由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
input_file <- arg_value[["environment-association"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
loci <- strsplit(arg_value[["loci"]], ",")[[1]]                    #* 从左到右的列
column_ratio <- as.numeric(strsplit(arg_value[["column-ratio"]], ",")[[1]]) #* 两列宽度比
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
  "Environmental PC1 association in 1,149 individuals; points give the calibrated <i>p</i> value of each variant.",
  "PIP, posterior inclusion probability from single-causal-variant approximate Bayes factor (ABF) fine-mapping of the PC1 association.",
  "Colour gives the linkage disequilibrium (LD, <i>r</i><sup>2</sup>) with the anchor variant (purple diamond) in the study genotypes; grey points have no <i>r</i><sup>2</sup>.",
  "Orange diamonds, other candidate variants; dashed vertical lines, candidate variants; dotted horizontal line, <i>p</i> = 5 \u00d7 10<sup>-8</sup>. Coordinates are GRCh38.")

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取数据=====
df1 <- fread(input_file, sep = "\t", data.table = FALSE)
knitr::kable(head(df1))

#* =====绘图=====
plots <- list()
for (locus in loci) {
  # 整理单个位点的散点
  df2 <- df1[df1$locus == locus, ]
  window <- range(df2$position_GRCh38)
  marks <- df2$position_GRCh38[df2$marker %in% c("anchor", "other")]
  df2 <- df2[is.finite(df2$calibrated_p_value) & df2$calibrated_p_value > 0, ]
  df2$nlog10p <- -log10(df2$calibrated_p_value)
  df2$bin <- as.character(cut(df2$linkage_r_squared, breaks = r2_breaks, labels = r2_labels,
                              include.lowest = TRUE))
  df2$bin <- factor(ifelse(is.na(df2$bin), "not available", df2$bin),
                    levels = c(r2_labels, "not available"))
  df2 <- df2[order(df2$bin != "not available", df2$bin), ]
  top <- max(df2$nlog10p)
  # 菱形注释：变异名与 PIP
  df3 <- df2[df2$marker %in% c("anchor", "other"), ]
  df3$label <- sprintf("%s\nPIP = %s", df3$variant,
                       formatC(df3$posterior_inclusion_probability, format = "g", digits = 2))
  left <- df3$position_GRCh38 > window[1] + 0.6 * diff(window)

  p <- ggplot(df2, aes(position_GRCh38, nlog10p)) +
    geom_vline(xintercept = marks, linetype = "22", colour = "grey60", linewidth = 0.2) +
    (if (-log10(threshold) <= top * 1.06)
       geom_hline(yintercept = -log10(threshold), linetype = "11", colour = "grey45",
                  linewidth = 0.22)) +
    geom_point(aes(colour = bin), size = point_size, stroke = 0) +
    geom_point(data = df3, aes(fill = marker), shape = 23, size = diamond_size, stroke = 0.22,
               colour = "black") +
    geom_text_repel(data = df3, aes(label = label), size = label_size, family = "Arial",
                    colour = "grey15", lineheight = 0.90, direction = "both", seed = 1,
                    nudge_x = ifelse(left, -1, 1) * 0.02 * diff(window),
                    nudge_y = -0.10 * top,
                    ylim = c(0.02 * top, top * 0.62), xlim = window,
                    box.padding = 0.09, point.padding = 0.05, min.segment.length = 0,
                    segment.colour = "grey55", segment.size = 0.13, max.overlaps = Inf,
                    bg.colour = "white", bg.r = 0.09, force = 2, force_pull = 0.4,
                    max.time = 2, max.iter = 40000) +
    annotation_custom(textGrob(c("Environmental", "PC1"), x = unit(0.012, "npc"),
                               y = unit(1, "npc") - unit(c(0, note_lead) + 1.2, "pt"),
                               hjust = 0, vjust = 1,
                               gp = gpar(fontsize = note_size, fontfamily = "Arial"))) +
    scale_colour_manual(values = setNames(r2_colors, c(r2_labels, "not available")),
                        breaks = r2_labels, drop = FALSE, name = expression(italic(r)^2),
                        guide = guide_legend(ncol = 1, override.aes = list(size = 0.75),
                                             keyheight = unit(3, "pt"), keywidth = unit(3, "pt"))) +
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
          legend.position = "inside", legend.position.inside = c(1, 1),
          legend.justification = c(1, 1), legend.direction = "vertical",
          legend.title = element_text(size = note_size, hjust = 0.5, margin = margin(b = 0.5)),
          legend.text = element_text(size = note_size, margin = margin(l = 0.5)),
          legend.key.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(), legend.key = element_blank(),
          plot.margin = margin(t = 2, r = 4, b = 1, l = 2)) +
    labs(x = bquote(italic(.(locus)) ~ "in" ~ .(df2$chromosome[1]) ~ "(GRCh38, Mb)"),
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
