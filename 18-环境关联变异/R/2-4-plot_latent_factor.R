#!/usr/bin/env Rscript
#* 交叉验证误差曲线与剪枝基因型的特征值碎石图
#* 两张图合起来回答同一个问题：潜在因子取多少个才足以吸收群体结构

library(optparse)
library(data.table)
library(tidyplots)
library(ggplot2)
library(grDevices)

option_list <- list(
    make_option("--selection", type = "character"),
    make_option("--eigenvalue", type = "character"),
    make_option("--k-file", type = "character"),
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
k_selected <- as.integer(readLines(opt$`k-file`)[1])

#* =====交叉验证预测误差=====
df1 <- fread(opt$selection)
knitr::kable(head(df1))

# 一倍标准误容差：曲线平坦时据此选出同等拟合水平下最简的潜在因子数目
tolerance <- min(df1$mean_squared_prediction_error) +
    df1[which.min(mean_squared_prediction_error), standard_error_across_folds]
k_minimum <- df1[which.min(mean_squared_prediction_error), number_of_latent_factors]

p <- df1 |>
    tidyplot(x = number_of_latent_factors, y = mean_squared_prediction_error) |>
    add_line(color = "#2E5C8A") |>
    add_data_points(size = 1.1, color = "#2E5C8A") |>
    adjust_title("Cross validation error across numbers of latent factors") |>
    adjust_x_axis_title("Number of latent factors") |>
    adjust_y_axis_title("Mean squared prediction error") |>
    adjust_font(family = font_family, face = "plain") |>
    adjust_size(width = NA, height = NA)

p <- p +
    geom_errorbar(aes(ymin = mean_squared_prediction_error - standard_error_across_folds,
                      ymax = mean_squared_prediction_error + standard_error_across_folds),
                  width = 0.25, linewidth = 0.3, colour = "#2E5C8A") +
    geom_hline(yintercept = tolerance, linetype = "dotted",
               linewidth = 0.3, colour = "#2A7F62") +  #* 一倍标准误容差
    geom_vline(xintercept = k_minimum, linetype = "dotdash",
               linewidth = 0.3, colour = "#9AA7B1") +  #* 误差最小处
    geom_vline(xintercept = k_selected, linetype = "dashed",
               linewidth = 0.3, colour = "#B4442E")    #* 最终选用的数目

grDevices::pdf(file.path(opt$`figure-dir`, "2-1-latent_factor_cross_validation.pdf"),
               width = 6, height = 4.5, family = font_family, useDingbats = FALSE)
print(p)
grDevices::dev.off()
fwrite(df1, file.path(opt$`figure-dir`, "2-1-latent_factor_cross_validation.tsv"), sep = "\t")

#* =====剪枝基因型的特征值碎石图=====
df2 <- fread(opt$eigenvalue)

p2 <- df2 |>
    tidyplot(x = component, y = eigenvalue) |>
    add_line(color = "#2A7F62") |>
    add_data_points(size = 1.1, color = "#2A7F62") |>
    adjust_title("Eigenvalues of the pruned genotype matrix") |>
    adjust_x_axis_title("Principal component") |>
    adjust_y_axis_title("Eigenvalue") |>
    adjust_font(family = font_family, face = "plain") |>
    adjust_size(width = NA, height = NA)

p2 <- p2 + geom_vline(xintercept = k_selected, linetype = "dashed",
                      linewidth = 0.3, colour = "#B4442E")

grDevices::pdf(file.path(opt$`figure-dir`, "2-2-pruned_genotype_eigenvalues.pdf"),
               width = 6, height = 4.5, family = font_family, useDingbats = FALSE)
print(p2)
grDevices::dev.off()
fwrite(df2, file.path(opt$`figure-dir`, "2-2-pruned_genotype_eigenvalues.tsv"), sep = "\t")

cat(sprintf("[OK] selected %d latent factors, minimum of the curve at %d\n",
            k_selected, k_minimum))
