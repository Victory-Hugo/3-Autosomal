#!/usr/bin/env Rscript
#* 区域关联图：四个面板纵向排列，前三个共用同一条横轴
#* (a) 各环境变量的区域关联，信号最强的变量以强调色绘制，先导变异以十字标出
#* (b) 信号最强变量的偏相关系数，颜色为次等位基因频率
#* (c) 蛋白编码基因轨道，先导变异所在或最近的基因单独着色
#* (d) 先导变异的环境梯度：按计数等位基因拷贝数分组的环境变量分布
#* 面板 (a) 需要引线与自绘阈值图例，用 ggplot2 实现，其余面板用 tidyplots

library(optparse)
library(data.table)
library(BEDMatrix)
library(tidyplots)
library(ggplot2)
library(patchwork)
library(grDevices)

option_list <- list(
    make_option("--association", type = "character"),
    make_option("--summary", type = "character"),
    make_option("--regions", type = "character"),
    make_option("--genes", type = "character"),
    make_option("--region-genotype", type = "character"),
    make_option("--environment-matrix", type = "character"),
    make_option("--sample-site", type = "character"),
    make_option("--afm-dir", type = "character"),
    make_option("--threshold", type = "double", default = 5e-8),
    make_option("--colour-leading", type = "character", default = "#B4442E"),
    make_option("--colour-other", type = "character", default = "#8EA9D8"),
    make_option("--colour-highlight", type = "character", default = "#111111"),
    make_option("--page-width", type = "double", default = 8.27),
    make_option("--page-height", type = "double", default = 11.0),
    make_option("--point-size", type = "double", default = 0.9),
    make_option("--base-size", type = "double", default = 8),
    make_option("--figure-out", type = "character"),
    make_option("--data-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

#* =====注册 Arial 字体度量=====
afm <- file.path(opt$`afm-dir`, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm",
                                  "Arial-BoldItalic.afm"))
font_family <- ""
if (all(file.exists(afm))) {
    grDevices::pdfFonts(Arial = grDevices::Type1Font("Arial", afm))
    font_family <- "Arial"
}

display_name <- c("Elevation" = "Elevation", "Longitude" = "Longitude",
                  "Latitude" = "Latitude", "Temperature" = "Temperature",
                  "Radiation" = "Solar radiation", "Precipitation" = "Precipitation",
                  "Environmental PC1" = "Environmental principal component 1",
                  "Environmental PC2" = "Environmental principal component 2")

#* =====读取数据=====
df1 <- fread(cmd = sprintf("gzip -dc %s", shQuote(opt$association)))
knitr::kable(head(df1[, 1:8]))
df2 <- fread(opt$summary)
df3 <- fread(opt$regions)
df4 <- fread(opt$genes)

df1[, `:=`(position_in_megabases = position / 1e6,
           negative_log_p = -log10(pmax(calibrated_p_value, 1e-300)))]
threshold_height <- -log10(opt$threshold)

# 信号最强的环境变量作为主变量，其余变量只作背景
leading_variable <- df1[which.min(calibrated_p_value), variable]
lead_variant <- df1[variable == leading_variable][which.min(calibrated_p_value)]
fdr_cut <- df2[variable == leading_variable &
                   metric == paste("largest calibrated p-value passing the false",
                                   "discovery rate threshold"), value]
fdr_height <- if (length(fdr_cut) == 1L) -log10(fdr_cut) else NA_real_

df1[, variable_label := display_name[variable]]
df1[, is_leading := variable == leading_variable]
setorder(df1, is_leading) #* 主变量最后绘制，不被背景点覆盖

window <- c(min(df1$position), max(df1$position))
parts <- strsplit(lead_variant$variant_id, "_", fixed = TRUE)[[1]]
lead_label <- sprintf("%s:%s %s to %s", parts[1], parts[2], parts[3], parts[4])

#* =====面板一：各环境变量的区域关联=====
# 上方留白放置先导变异的标注与阈值说明
panel_top <- max(c(df1$negative_log_p, threshold_height, fdr_height), na.rm = TRUE) * 1.32

p <- ggplot(df1, aes(x = position_in_megabases, y = negative_log_p)) +
    geom_point(data = df1[is_leading == FALSE], colour = opt$`colour-other`,
               size = opt$`point-size` * 0.6, alpha = 0.55) +
    geom_point(data = df1[is_leading == TRUE], colour = opt$`colour-leading`,
               size = opt$`point-size`, alpha = 0.95) +
    geom_hline(yintercept = threshold_height, linetype = "dashed",
               linewidth = 0.3, colour = "#111111") +
    geom_point(data = lead_variant, aes(x = position_in_megabases, y = negative_log_p),
               shape = 3, size = 2.2, stroke = 0.6, colour = opt$`colour-highlight`) +
    annotate("segment", x = lead_variant$position_in_megabases,
             xend = lead_variant$position_in_megabases + diff(window) / 1e6 * 0.06,
             y = lead_variant$negative_log_p,
             yend = lead_variant$negative_log_p + panel_top * 0.12,
             linewidth = 0.25, colour = opt$`colour-highlight`) +
    annotate("text", x = lead_variant$position_in_megabases + diff(window) / 1e6 * 0.07,
             y = lead_variant$negative_log_p + panel_top * 0.13, hjust = 0, vjust = 0,
             size = opt$`base-size` * 0.28, family = font_family, fontface = "plain",
             label = lead_label) +
    labs(title = paste0("Environmental association across the chromosome ", parts[1],
                        " candidate region"),
         x = NULL,
         #* 减号写成字符串，避免 plotmath 取 Symbol 字体的减号字形
         y = expression(paste("-", log[10], " calibrated ", italic(p)))) +
    scale_x_continuous(limits = window / 1e6, expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, panel_top), expand = expansion(mult = c(0.02, 0))) +
    theme_classic(base_size = opt$`base-size`, base_family = font_family) +
    theme(plot.title = element_text(face = "plain"), axis.text.x = element_blank(),
          axis.ticks.x = element_blank())

if (is.finite(fdr_height)) {
    p <- p + geom_hline(yintercept = fdr_height, linetype = "dotted",
                        linewidth = 0.3, colour = "#2A7F62")
}

# 自绘图例：主变量、其余变量与两条阈值线
legend_rows <- data.table(
    # 标签中不写连字符：Arial 度量把 45 号字符映射为减号字形
    label = c(display_name[leading_variable], "Other environmental variables",
              "Genome wide significance threshold", "False discovery rate threshold"),
    y = panel_top * c(0.99, 0.93, 0.87, 0.81))
p <- p +
    annotate("point", x = window[1] / 1e6 + diff(window) / 1e6 * 0.015,
             y = legend_rows$y[1], size = opt$`point-size` * 1.4,
             colour = opt$`colour-leading`) +
    annotate("point", x = window[1] / 1e6 + diff(window) / 1e6 * 0.015,
             y = legend_rows$y[2], size = opt$`point-size` * 1.4,
             colour = opt$`colour-other`) +
    annotate("segment", x = window[1] / 1e6 + diff(window) / 1e6 * 0.005,
             xend = window[1] / 1e6 + diff(window) / 1e6 * 0.025,
             y = legend_rows$y[3], yend = legend_rows$y[3],
             linetype = "dashed", linewidth = 0.3, colour = "#111111") +
    annotate("segment", x = window[1] / 1e6 + diff(window) / 1e6 * 0.005,
             xend = window[1] / 1e6 + diff(window) / 1e6 * 0.025,
             y = legend_rows$y[4], yend = legend_rows$y[4],
             linetype = "dotted", linewidth = 0.3, colour = "#2A7F62") +
    annotate("text", x = window[1] / 1e6 + diff(window) / 1e6 * 0.035, y = legend_rows$y,
             hjust = 0, vjust = 0.5, size = opt$`base-size` * 0.26,
             family = font_family, fontface = "plain", label = legend_rows$label)

#* =====面板二：主变量的偏相关系数=====
df5 <- df1[is_leading == TRUE]
setorder(df5, minor_allele_frequency)

p2 <- df5 |>
    tidyplot(x = position_in_megabases, y = partial_correlation,
             color = minor_allele_frequency) |>
    add_data_points(size = opt$`point-size`, alpha = 0.9) |>
    adjust_colors(new_colors = colors_continuous_viridis) |>
    adjust_y_axis_title("Partial correlation") |>
    adjust_legend_title("Minor allele\nfrequency") |>
    adjust_font(family = font_family, face = "plain") |>
    adjust_size(width = NA, height = NA)

p2 <- p2 +
    labs(x = NULL) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "#9AA7B1") +
    scale_x_continuous(limits = window / 1e6, expand = expansion(mult = 0.01)) +
    guides(colour = guide_colorbar(ticks = FALSE)) + #* 图例不显示刻度
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

#* =====面板三：蛋白编码基因轨道=====
# 跨出窗口边界的基因截断到窗口内，避免整条基因被丢弃
df6 <- df4[chromosome == lead_variant$chromosome]
setorder(df6, gene_start)
df6[, `:=`(gene_start_in_megabases = pmax(gene_start, window[1]) / 1e6,
           gene_end_in_megabases = pmin(gene_end, window[2]) / 1e6,
           track = (seq_len(.N) - 1L) %% 4L)]
nearest_gene <- df3[variable == leading_variable &
                        lead_variant_id == lead_variant$variant_id,
                    nearest_protein_coding_gene][1L]
df6[, is_nearest := gene_name == nearest_gene]

p3 <- ggplot(df6) +
    geom_segment(aes(x = gene_start_in_megabases, xend = gene_end_in_megabases,
                     y = track, yend = track, colour = is_nearest), linewidth = 1.4) +
    geom_text(aes(x = (gene_start_in_megabases + gene_end_in_megabases) / 2,
                  y = track + 0.34, label = gene_name, colour = is_nearest),
              size = opt$`base-size` * 0.24, family = font_family, fontface = "italic") +
    scale_colour_manual(values = c(`FALSE` = opt$`colour-other`,
                                   `TRUE` = opt$`colour-leading`), guide = "none") +
    scale_x_continuous(limits = window / 1e6, expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(-0.4, 3.8), breaks = NULL) +
    labs(x = paste0("Position on chromosome ", lead_variant$chromosome, " (Mb)"),
         y = "Genes") +
    theme_classic(base_size = opt$`base-size`, base_family = font_family) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

#* =====面板四：先导变异的环境梯度=====
# 计数等位基因为备择等位基因，横轴即备择等位基因的拷贝数
geno_handle <- BEDMatrix(opt$`region-genotype`, simple_names = TRUE)
dosage <- as.numeric(geno_handle[, lead_variant$variant_id])
df7 <- fread(opt$`environment-matrix`)
stopifnot(identical(as.character(df7$sample_id), rownames(geno_handle)))
df8 <- data.table(sample_id = df7$sample_id,
                  dosage = dosage,
                  value = df7[[leading_variable]])
df8 <- df8[!is.na(dosage)]
df8[, genotype := factor(dosage, levels = c(0, 1, 2),
                         labels = c("0 copies", "1 copy", "2 copies"))]

p4 <- df8 |>
    tidyplot(x = genotype, y = value, color = genotype) |>
    add_boxplot(show_outliers = FALSE) |>
    add_data_points_beeswarm(size = 0.35, alpha = 0.5) |>
    adjust_colors(c("0 copies" = "#8EA9D8", "1 copy" = "#2E5C8A",
                    "2 copies" = opt$`colour-leading`)) |>
    adjust_x_axis_title(paste0("Copies of the ", lead_variant$alternate_allele,
                               " allele at ", lead_label)) |>
    adjust_y_axis_title(paste0(display_name[leading_variable], " (standardised)")) |>
    remove_legend() |>
    adjust_font(family = font_family, face = "plain") |>
    adjust_size(width = NA, height = NA)

#* =====拼版与导出=====
p5 <- p / p2 / p3 / p4 +
    plot_layout(heights = c(1.5, 1, 0.8, 1.2)) +
    plot_annotation(tag_levels = "a",
                    theme = theme(plot.title = element_text(face = "plain")))

grDevices::pdf(opt$`figure-out`, width = opt$`page-width`, height = opt$`page-height`,
               family = font_family, useDingbats = FALSE)
print(p5)
grDevices::dev.off()

#* =====出图数据=====
df9 <- rbindlist(list(
    df1[, .(panel = "a", variable = variable_label, variant_id, position,
            value_1 = negative_log_p, value_2 = calibrated_p_value,
            value_3 = minor_allele_frequency, label = "")],
    df5[, .(panel = "b", variable = variable_label, variant_id, position,
            value_1 = partial_correlation, value_2 = test_statistic,
            value_3 = minor_allele_frequency, label = "")],
    df6[, .(panel = "c", variable = "", variant_id = "", position = gene_start,
            value_1 = gene_end, value_2 = track, value_3 = NA_real_, label = gene_name)],
    df8[, .(panel = "d", variable = display_name[leading_variable],
            variant_id = lead_variant$variant_id, position = lead_variant$position,
            value_1 = value, value_2 = dosage, value_3 = NA_real_, label = sample_id)]
))
fwrite(df9, opt$`data-out`, sep = "\t")

cat(sprintf("[OK] region plot of %d variants, leading variable %s, lead variant %s\n",
            uniqueN(df1$variant_id), leading_variable, lead_variant$variant_id))
