library(data.table)
library(ggplot2)
library(ggtext)
library(patchwork)
library(grid)

#* 基因组结构注释轨道：横线为基因体，矩形为外显子，小箭头为转录方向；
#* 深蓝为重点基因，浅蓝为窗口内其他基因。由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
gene_file <- arg_value[["gene"]]
exon_file <- arg_value[["exon"]]
locus_file <- arg_value[["locus"]]
candidate_variant_file <- arg_value[["candidate-variant"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
loci <- strsplit(arg_value[["loci"]], ",")[[1]]                    #* 从左到右的列
column_ratio <- as.numeric(strsplit(arg_value[["column-ratio"]], ",")[[1]]) #* 两列宽度比
page_width <- as.numeric(arg_value[["page-width"]])                #* 页宽（英寸）
panel_height <- as.numeric(arg_value[["panel-height"]])            #* 绘图区高度（英寸）
#* 重点基因：位点:基因,基因;位点:基因,...
highlight_gene <- strsplit(sub("^[^:]+:", "", strsplit(arg_value[["highlight-gene"]], ";")[[1]]), ",")
names(highlight_gene) <- sub(":.*$", "", strsplit(arg_value[["highlight-gene"]], ";")[[1]])
gene_colour <- c("TRUE" = "#08306B", "FALSE" = "#9ECAE1") #* 重点基因 / 其他基因
label_char <- 1 / 56                         #* 每个字符的横向占位（窗口宽度比例）
arrow_step <- 1 / 36                         #* 方向箭头间隔（窗口宽度比例）
max_labelled <- 18                           #* 基因数超过该值时只标注重点基因与最宽的 9 个基因
label_size <- 1.45                           #* 基因名字号（mm）
base_size <- 5.4
small_size <- 4.6
footer_size <- 4
footer <- c(
  "Gene models from GENCODE v44 basic annotation (GRCh38); lines, gene bodies; boxes, exons; arrows, direction of transcription. Genes without an approved symbol (Ensembl identifiers only) are not drawn.",
  "Dark blue, genes highlighted in this locus; light blue, other genes in the window. Dashed vertical lines, candidate variants of the environmental PC1 association.")

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取数据=====
df1 <- fread(gene_file, sep = "\t", data.table = FALSE)
df2 <- fread(exon_file, sep = "\t", data.table = FALSE)
df3 <- fread(locus_file, sep = "\t", data.table = FALSE)
df4 <- fread(candidate_variant_file, sep = "\t", data.table = FALSE)
knitr::kable(df1)

#* =====绘图=====
plots <- list()
for (locus in loci) {
  window <- unname(unlist(df3[df3$locus == locus, c("window_start_GRCh38", "window_end_GRCh38")]))
  chromosome <- df3$chromosome[df3$locus == locus]
  marks <- df4$position_GRCh38[df4$locus == locus]
  # 取窗口内有正式符号的基因
  df5 <- df1[df1$locus == locus & df1$end >= window[1] & df1$start <= window[2] &
               !grepl("^ENSG", df1$gene_symbol), ]
  df5$visible_start <- pmax(df5$start, window[1])
  df5$visible_end <- pmin(df5$end, window[2])
  df5 <- df5[order(df5$visible_start), ]
  # 按基因体与标签的横向占位贪心分行
  character_width <- diff(window) * label_char
  df5$label_extent <- nchar(df5$gene_symbol) * character_width
  centre <- (df5$visible_start + df5$visible_end) / 2
  df5$extent_start <- pmin(df5$visible_start, centre - df5$label_extent / 2) - 1.2 * character_width
  df5$extent_end <- pmax(df5$visible_end, centre + df5$label_extent / 2) + 1.2 * character_width
  occupied <- numeric(0)
  df5$row <- NA_integer_
  for (index in seq_len(nrow(df5))) {
    free <- which(df5$extent_start[index] > occupied)[1]
    if (is.na(free)) free <- length(occupied) + 1
    df5$row[index] <- free
    occupied[free] <- df5$extent_end[index]
  }
  df5$y <- -df5$row
  df5$highlighted <- df5$gene_symbol %in% highlight_gene[[locus]]
  df5$labelled <- TRUE
  if (nrow(df5) > max_labelled) {
    df5$labelled <- df5$highlighted |
      rank(-(df5$visible_end - df5$visible_start), ties.method = "first") <= 9
  }
  df5$label_x <- pmin(pmax(centre, window[1] + df5$label_extent / 2), window[2] - df5$label_extent / 2)
  # 外显子与方向箭头
  df6 <- df2[df2$locus == locus & df2$gene_symbol %in% df5$gene_symbol, ]
  df6$y <- df5$y[match(df6$gene_symbol, df5$gene_symbol)]
  df6$highlighted <- df5$highlighted[match(df6$gene_symbol, df5$gene_symbol)]
  step <- diff(window) * arrow_step
  df7 <- rbindlist(lapply(seq_len(nrow(df5)), function(index) {
    data.frame(x = seq(df5$visible_start[index], df5$visible_end[index], by = step),
               y = df5$y[index], strand = df5$strand[index], highlighted = df5$highlighted[index])
  }))
  df7$xend <- df7$x + ifelse(df7$strand == "+", step / 5, -step / 5)

  p <- ggplot() +
    geom_vline(xintercept = marks, linetype = "22", colour = "grey60", linewidth = 0.2) +
    geom_segment(data = df5, aes(x = visible_start, xend = visible_end, y = y, yend = y,
                                 colour = highlighted), linewidth = 0.28) +
    geom_rect(data = df6, aes(xmin = start, xmax = end, ymin = y - 0.16, ymax = y + 0.16,
                              fill = highlighted), colour = NA) +
    geom_segment(data = df7, aes(x = x, xend = xend, y = y, yend = y, colour = highlighted),
                 linewidth = 0.2, arrow = arrow(length = unit(1.1, "pt"), type = "open")) +
    geom_text(data = df5[df5$labelled, ], aes(x = label_x, y = y + 0.42, label = gene_symbol,
                                              colour = highlighted),
              fontface = "italic", size = label_size, family = "Arial") +
    scale_colour_manual(values = gene_colour, guide = "none") +
    scale_fill_manual(values = gene_colour, guide = "none") +
    scale_x_continuous(limits = window, expand = expansion(mult = 0.012),
                       labels = function(x) sprintf("%.2f", x / 1e6),
                       breaks = scales::breaks_pretty(5)) +
    scale_y_continuous(expand = expansion(add = c(0.45, 0.85))) +
    coord_cartesian(xlim = window, clip = "off") +
    theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.text = element_text(colour = "black", size = small_size),
          axis.title = element_text(colour = "black", size = base_size),
          axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1, "pt"),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          plot.margin = margin(t = 2, r = 4, b = 1, l = 2)) +
    labs(x = bquote(italic(.(locus)) ~ "in" ~ .(chromosome) ~ "(GRCh38, Mb)"), y = NULL)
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
