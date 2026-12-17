library(data.table)
library(ggplot2)
library(ggtext)
library(patchwork)
library(grid)

#* CMS 自然选择信号热图：每个人群一行，彩色竖线为逐变异原始 CMS（-log10 p），
#* 淡紫色带为该人群显著 CMS clump，灰色短线为未被 CMS 打分的变异（缺失，不等同于低值）。
#* 由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
cms_variant_file <- arg_value[["cms-variant"]]
cms_clump_file <- arg_value[["cms-clump"]]
locus_file <- arg_value[["locus"]]
candidate_variant_file <- arg_value[["candidate-variant"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
loci <- strsplit(arg_value[["loci"]], ",")[[1]]                    #* 从左到右的列
column_ratio <- as.numeric(strsplit(arg_value[["column-ratio"]], ",")[[1]]) #* 两列宽度比
page_width <- as.numeric(arg_value[["page-width"]])                #* 页宽（英寸）
panel_height <- as.numeric(arg_value[["panel-height"]])            #* 绘图区高度（英寸）
population_order <- c("TB1", "Monba", "Yunnan.x8", "Han", "Tangwang", "Pamir")
population_label <- c(TB1 = "TB1 (C)", Monba = "Monba (S)", Yunnan.x8 = "Yunnan (SE)",
                      Han = "Han (E)", Tangwang = "Tangwang (NE)", Pamir = "Pamir (W)")
cms_colours <- c("#08306B", "#2171B5", "#6BAED6", "#FFF7A0", "#FDAE61", "#E31A1C", "#67000D")
cms_limit <- c(0, 6)                         #* 色阶范围，超过上限按上限着色
clump_fill <- "#D9D2E9"                      #* 显著 clump 色带
missing_colour <- "grey78"                   #* 未打分变异
base_size <- 5.4
small_size <- 4.6
note_size <- 3.7
footer_size <- 4
footer <- c(
  "CMS, composite of multiple signals of positive selection computed in each population; coloured ticks give the raw per-variant CMS <i>p</i> value (-log<sub>10</sub> scale, values above 6 shown at 6).",
  "Lilac bands mark significant CMS clumps of that population (lifted from GRCh37 to GRCh38); grey short ticks mark variants not scored by CMS (missing values, not low scores).",
  "Populations: TB1 (central Tibetan), Monba (south), Yunnan (south-east), Han (east), Tangwang (north-east), Pamir (west). Dashed vertical lines, candidate variants. Coordinates are GRCh38.")

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取数据=====
df1 <- fread(cms_variant_file, sep = "\t", data.table = FALSE)
df2 <- fread(cms_clump_file, sep = "\t", data.table = FALSE)
df3 <- fread(locus_file, sep = "\t", data.table = FALSE)
df4 <- fread(candidate_variant_file, sep = "\t", data.table = FALSE)
knitr::kable(head(df1))
knitr::kable(df2)

#* =====绘图=====
rows <- data.frame(population = population_order, y = rev(seq_along(population_order)))
plots <- list()
for (locus in loci) {
  window <- unname(unlist(df3[df3$locus == locus, c("window_start_GRCh38", "window_end_GRCh38")]))
  chromosome <- df3$chromosome[df3$locus == locus]
  marks <- df4$position_GRCh38[df4$locus == locus]
  # 已打分与未打分变异分开
  df5 <- df1[df1$locus == locus & df1$population %in% population_order, ]
  df5$y <- rows$y[match(df5$population, rows$population)]
  df6 <- df5[df5$scored & is.finite(df5$raw_cms_p_value), ]
  df6$extremity <- -log10(df6$raw_cms_p_value)
  df6 <- df6[order(df6$extremity), ]
  df7 <- df5[!df5$scored, ]
  # 显著 clump 截取到窗口内
  df8 <- df2[df2$locus == locus & df2$population %in% population_order, ]
  df8$y <- rows$y[match(df8$population, rows$population)]
  df8$start_GRCh38 <- pmax(df8$start_GRCh38, window[1])
  df8$end_GRCh38 <- pmin(df8$end_GRCh38, window[2])
  df8 <- df8[df8$end_GRCh38 > df8$start_GRCh38, ]

  p <- ggplot() +
    geom_vline(xintercept = marks, linetype = "22", colour = "grey60", linewidth = 0.2) +
    geom_rect(data = df8, aes(xmin = start_GRCh38, xmax = end_GRCh38, ymin = y - 0.40,
                              ymax = y + 0.40), fill = clump_fill, colour = NA) +
    geom_segment(data = df7, aes(x = position_GRCh38, xend = position_GRCh38, y = y - 0.12,
                                 yend = y + 0.12), colour = missing_colour, linewidth = 0.12) +
    geom_segment(data = df6, aes(x = position_GRCh38, xend = position_GRCh38, y = y - 0.34,
                                 yend = y + 0.34, colour = extremity), linewidth = 0.30) +
    scale_colour_gradientn(colours = cms_colours, limits = cms_limit, oob = scales::squish,
                           breaks = c(0, 3, 6), labels = expression(0, 3, "" >= 6),
                           name = expression("-" * log[10] * italic(p)[CMS]),
                           guide = guide_colourbar(barwidth = unit(30, "pt"),
                                                   barheight = unit(2.4, "pt"),
                                                   title.vjust = 1, label.vjust = 1)) +
    scale_x_continuous(limits = window, expand = expansion(mult = 0.012),
                       labels = function(x) sprintf("%.2f", x / 1e6),
                       breaks = scales::breaks_pretty(5)) +
    scale_y_continuous(breaks = rows$y, labels = population_label[rows$population],
                       expand = expansion()) +
    coord_cartesian(xlim = window, ylim = c(0.5, nrow(rows) + 0.5), clip = "off") +
    theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.text = element_text(colour = "black", size = small_size),
          axis.text.y = element_text(size = note_size, margin = margin(r = 1)),
          axis.title = element_text(colour = "black", size = base_size),
          axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1, "pt"),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.title = element_text(size = base_size, hjust = 0, margin = margin(b = 0.8)),
          plot.title.position = "plot",
          legend.position = "top", legend.justification = c(1, 0),
          legend.direction = "horizontal", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(t = -1, b = -1, r = 2), legend.box.spacing = unit(0, "pt"),
          legend.title = element_text(size = note_size), legend.text = element_text(size = note_size),
          legend.background = element_blank(), legend.ticks = element_blank(),
          plot.margin = margin(t = 2, r = 4, b = 1, l = 2)) +
    labs(x = bquote(italic(.(locus)) ~ "in" ~ .(chromosome) ~ "(GRCh38, Mb)"), y = NULL,
         title = "CMS selection signal in six populations")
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
