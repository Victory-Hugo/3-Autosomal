#!/usr/bin/env Rscript
#* 环境变量的个体分布与变量之间的相关性
#* 全部变量已转为 Z 分数，可在同一坐标尺度下直接比较

library(optparse)
library(data.table)
library(tidyplots)
library(ggplot2)
library(grDevices)

option_list <- list(
    make_option("--long", type = "character"),
    make_option("--afm-dir", type = "character"),
    make_option("--figure-dir", type = "character")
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

dir.create(opt$`figure-dir`, showWarnings = FALSE, recursive = TRUE)

#* =====读取环境变量长表=====
df1 <- fread(opt$long)
knitr::kable(head(df1))

# 展示名称：输出中不出现程序字段名，专业术语保持原有大小写
display_name <- c("Elevation" = "Elevation", "Longitude" = "Longitude",
                  "Latitude" = "Latitude", "Temperature" = "Temperature",
                  "Radiation" = "Solar radiation", "Precipitation" = "Precipitation",
                  "Environmental PC1" = "Environmental principal component 1",
                  "Environmental PC2" = "Environmental principal component 2")
display_order <- unname(display_name)

df2 <- df1[scale == "standardised"]
df2[, variable_label := factor(display_name[variable], levels = display_order)]

#* =====标准化环境变量的个体分布=====
p <- df2 |>
    tidyplot(x = variable_label, y = value, color = variable_label) |>
    add_boxplot(show_outliers = FALSE) |>
    adjust_colors(colors_discrete_friendly_long) |>
    adjust_title("Distribution of standardised environmental variables") |>
    adjust_x_axis_title("Environmental variable") |>
    adjust_y_axis_title("Standardised value") |>
    adjust_x_axis(rotate_labels = 90) |> #* 刻度标签只允许旋转 90 度
    remove_legend() |>
    adjust_font(family = font_family, face = "plain") |>
    adjust_size(width = NA, height = NA)

grDevices::pdf(file.path(opt$`figure-dir`, "1-1-environmental_variable_distribution.pdf"),
               width = 7.2, height = 6.6, family = font_family, useDingbats = FALSE)
print(p)
grDevices::dev.off()
fwrite(df2[, .(sample_id, variable = as.character(variable_label), value)],
       file.path(opt$`figure-dir`, "1-1-environmental_variable_distribution.tsv"), sep = "\t")

#* =====环境变量之间的相关性=====
df3 <- dcast(df2, sample_id ~ variable_label, value.var = "value")
correlation <- cor(as.matrix(df3[, ..display_order]), method = "pearson")
df4 <- as.data.table(as.table(correlation))
setnames(df4, c("variable_1", "variable_2", "correlation"))
df4[, variable_1 := factor(variable_1, levels = display_order)]
df4[, variable_2 := factor(variable_2, levels = rev(display_order))]

p2 <- df4 |>
    tidyplot(x = variable_1, y = variable_2, color = correlation) |>
    add_heatmap() |>
    adjust_colors(new_colors = colors_diverging_blue2red) |>
    adjust_title("Correlation between environmental variables") |>
    adjust_x_axis_title("Environmental variable") |>
    adjust_y_axis_title("Environmental variable") |>
    adjust_x_axis(rotate_labels = 90) |>
    adjust_legend_title("Correlation") |>
    adjust_font(family = font_family, face = "plain") |>
    adjust_size(width = NA, height = NA)

p2 <- p2 + guides(fill = guide_colorbar(ticks = FALSE),
                  colour = guide_colorbar(ticks = FALSE)) #* 图例不显示刻度

grDevices::pdf(file.path(opt$`figure-dir`, "1-2-environmental_variable_correlation.pdf"),
               width = 7.6, height = 6.2, family = font_family, useDingbats = FALSE)
print(p2)
grDevices::dev.off()
fwrite(df4, file.path(opt$`figure-dir`, "1-2-environmental_variable_correlation.tsv"),
       sep = "\t")

cat(sprintf("[OK] plotted %d environmental variables of %d individuals\n",
            uniqueN(df2$variable), uniqueN(df2$sample_id)))
