library(data.table)
library(ggplot2)
library(ggtext)
library(patchwork)
library(grid)

#* Cicero 染色质共可及性弧线图：每条弧连接远端峰与目标基因 TSS 峰，弧深与颜色均为共可及性分值；
#* 每个细胞类型一条子轨道，纵轴按该轨道最强连接缩放。由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
link_file <- arg_value[["link"]]
peak_file <- arg_value[["peak"]]
tss_file <- arg_value[["tss"]]
locus_file <- arg_value[["locus"]]
candidate_variant_file <- arg_value[["candidate-variant"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
loci <- strsplit(arg_value[["loci"]], ",")[[1]]                    #* 从左到右的列
column_ratio <- as.numeric(strsplit(arg_value[["column-ratio"]], ",")[[1]]) #* 两列宽度比
page_width <- as.numeric(arg_value[["page-width"]])                #* 页宽（英寸）
panel_height <- as.numeric(arg_value[["panel-height"]])            #* 绘图区高度（英寸）
arc_points <- 90                             #* 每条弧的采样点数
link_colours <- viridisLite::mako(64, direction = -1)[6:60]
link_width <- c(highlighted = 1.00, background = 0.26)
link_alpha <- c(highlighted = 1.00, background = 0.52)
peak_fill <- c(highlighted = "#D94801", background = "grey45")
tss_colour <- "#08306B"
peak_label_gap <- 0.035                      #* 峰编号最小间距（窗口宽度比例）
base_size <- 5.4
small_size <- 4.6
note_size <- 3.7
footer_size <- 4
footer <- c(
  "Cicero co-accessibility between ATAC peaks within one cell type of FUSION skeletal muscle snATAC-seq; this is statistical co-accessibility, not a direct peak-to-gene regulatory link or a physical contact.",
  "Each arc joins a distal peak to the peak at the TSS of the target gene (triangle); arc depth and colour give the co-accessibility score. Each track is scaled to its own strongest link.",
  "Orange boxes and labels, highlighted peaks (colocalized caQTL peak or TSS peak carrying a candidate variant); grey boxes, other peaks; thick arcs end in a colocalized caQTL peak.",
  "Track labels give the PP.H4 of the FUSION caQTL colocalization at the highlighted peak in that cell type (custom prior); tracks without a colocalized peak carry no value. Coordinates are GRCh38.")

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取数据=====
df1 <- fread(link_file, sep = "\t", data.table = FALSE)
df2 <- fread(peak_file, sep = "\t", data.table = FALSE)
df3 <- fread(tss_file, sep = "\t", data.table = FALSE)
df4 <- fread(locus_file, sep = "\t", data.table = FALSE)
df5 <- fread(candidate_variant_file, sep = "\t", data.table = FALSE)
knitr::kable(head(df1))

#* =====绘图=====
plots <- list()
for (locus in loci) {
  window <- unname(unlist(df4[df4$locus == locus, c("window_start_GRCh38", "window_end_GRCh38")]))
  chromosome <- df4$chromosome[df4$locus == locus]
  marks <- df5$position_GRCh38[df5$locus == locus]
  df6 <- df1[df1$locus == locus, ]
  # 子轨道标签：附上该细胞类型共定位峰的 PP.H4，缺失者不写
  best <- tapply(df6$peak_PP_H4, df6$track, function(x) suppressWarnings(max(x, na.rm = TRUE)))
  label <- setNames(ifelse(is.finite(best), sprintf("%s; peak PP.H4 = %.4f (custom prior)",
                                                    names(best), best), names(best)), names(best))
  level <- sort(unname(label))                #* 子轨道按细胞类型名称排序
  df6$track <- factor(label[df6$track], levels = level)
  df6 <- df6[order(df6$emphasis == "highlighted"), ]
  # 二次 Bezier 弧：t = 0.5 处深度等于共可及性分值，两端为真实峰中点
  step <- seq(0, 1, length.out = arc_points)
  df7 <- rbindlist(lapply(seq_len(nrow(df6)), function(index) {
    x0 <- min(df6$distal_peak_midpoint[index], df6$gene_tss_peak_midpoint[index])
    x2 <- max(df6$distal_peak_midpoint[index], df6$gene_tss_peak_midpoint[index])
    data.frame(link_id = df6$link_id[index], track = df6$track[index],
               x = (1 - step)^2 * x0 + 2 * step * (1 - step) * (x0 + x2) / 2 + step^2 * x2,
               y = -4 * step * (1 - step) * df6$coaccessibility[index],
               score = df6$coaccessibility[index], emphasis = df6$emphasis[index])
  }))
  # 每条子轨道的深度、峰高与纵轴范围
  df8 <- aggregate(coaccessibility ~ track, data = df6, FUN = max)
  df8$tick <- df8$coaccessibility * 0.10
  df8$x <- window[1]
  df9 <- rbind(data.frame(track = df8$track, x = window[1], y = -df8$coaccessibility * 1.02),
               data.frame(track = df8$track, x = window[1], y = df8$tick * 2.4))
  df10 <- df2[df2$locus == locus & df2$end >= window[1] & df2$start <= window[2], ]
  df10$track <- factor(label[df10$track], levels = level)
  df10$tick <- df8$tick[match(df10$track, df8$track)]
  # 峰编号：只标高亮峰，按坐标贪心保留间距足够者
  df11 <- df10[df10$emphasis == "highlighted", ]
  df11 <- df11[!duplicated(paste(df11$track, df11$peak_label)), ]
  df11$centre <- (df11$start + df11$end) / 2
  df11 <- df11[order(df11$track, df11$centre), ]
  keep <- logical(nrow(df11))
  last <- setNames(rep(-Inf, length(level)), level)
  for (index in seq_len(nrow(df11))) {
    if (df11$centre[index] - last[[as.character(df11$track[index])]] >= peak_label_gap * diff(window)) {
      keep[index] <- TRUE
      last[[as.character(df11$track[index])]] <- df11$centre[index]
    }
  }
  df11 <- df11[keep, ]
  df12 <- df3[df3$locus == locus, ]
  df12$track <- factor(label[df12$track], levels = level)
  # 色标刻度向下取两位有效数字，保证落在色标范围内
  deepest <- max(df6$coaccessibility)
  scale_breaks <- c(0, deepest / 2, deepest)
  unit_size <- 10^(floor(log10(scale_breaks[-1])) - 1)
  scale_breaks[-1] <- floor(scale_breaks[-1] / unit_size) * unit_size

  p <- ggplot() +
    geom_blank(data = df9, aes(x = x, y = y)) +
    geom_vline(xintercept = marks, linetype = "22", colour = "grey60", linewidth = 0.2) +
    geom_rect(data = df10, aes(xmin = start, xmax = end, ymin = 0, ymax = tick, fill = emphasis),
              colour = NA) +
    geom_line(data = df7, aes(x, y, group = link_id, colour = score, linewidth = emphasis,
                              alpha = emphasis)) +
    geom_text(data = df11, aes(x = centre, y = tick * 1.15, label = peak_label), size = 1.55,
              family = "Arial", colour = peak_fill[["highlighted"]], vjust = 0) +
    geom_point(data = df12, aes(x = position_GRCh38, y = 0), shape = 25, size = 1.1,
               fill = tss_colour, colour = tss_colour, stroke = 0) +
    geom_text(data = df8, aes(x = x, y = tick * 1.15, label = track), size = 1.75,
              family = "Arial", colour = "grey25", hjust = 0, vjust = 0) +
    facet_wrap(~track, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = peak_fill, guide = "none") +
    scale_colour_gradientn(colours = link_colours, limits = c(0, ceiling(deepest * 20) / 20),
                           breaks = scale_breaks, labels = scales::label_number(0.01),
                           name = "Cicero co-accessibility",
                           guide = guide_colourbar(barwidth = unit(48, "pt"),
                                                   barheight = unit(2.6, "pt"),
                                                   title.vjust = 1, label.vjust = 1)) +
    scale_linewidth_manual(values = link_width, guide = "none") +
    scale_alpha_manual(values = link_alpha, guide = "none") +
    scale_x_continuous(limits = window, expand = expansion(mult = 0.012),
                       labels = function(x) sprintf("%.2f", x / 1e6),
                       breaks = scales::breaks_pretty(5)) +
    scale_y_continuous(breaks = function(limit) {
                         depth <- -limit[1] / 1.02
                         unit_size <- 10^(floor(log10(depth)) - 1)
                         c(0, -floor(depth / unit_size) * unit_size)
                       },
                       labels = function(x) sprintf("%.2f", abs(x)), expand = expansion()) +
    coord_cartesian(xlim = window, clip = "off") +
    theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.text = element_text(colour = "black", size = small_size),
          axis.title = element_text(colour = "black", size = base_size),
          axis.title.y = element_text(margin = margin(r = 1.5)),
          axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1, "pt"),
          strip.text = element_blank(), strip.background = element_blank(),
          panel.spacing.y = unit(4, "pt"),
          plot.title = element_text(size = base_size, hjust = 0, margin = margin(b = 0.8)),
          plot.title.position = "plot",
          legend.position = "top", legend.justification = c(1, 0),
          legend.direction = "horizontal", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(t = -1, b = -1, r = 2), legend.box.spacing = unit(0, "pt"),
          legend.title = element_text(size = note_size), legend.text = element_text(size = note_size),
          legend.background = element_blank(), legend.ticks = element_blank(),
          plot.margin = margin(t = 2, r = 4, b = 1, l = 2)) +
    labs(x = bquote(italic(.(locus)) ~ "in" ~ .(chromosome) ~ "(GRCh38, Mb)"), y = "Co-access.",
         title = sprintf("FUSION Cicero co-accessibility (peak to %s TSS)", df6$linked_gene[1]))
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
