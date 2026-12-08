#!/usr/bin/env Rscript
#* 区域关联图：五个纵向排列的面板共用同一条横轴
#* (a) 外部表型与环境关联叠加在同一绘图区，左右两条纵轴各自标度，候选因果变异以十字标出
#* (b)(c)(d) 分层展示环境关联、外部关联与多因果变异后验概率，(e) 为蛋白编码基因轨道
#* 叠加面板需要双纵轴、引线与自绘图例，用 ggplot2 实现，其余面板用 tidyplots

library(optparse)
library(data.table)
library(tidyplots)
library(ggplot2)
library(patchwork)
library(grDevices)

option_list <- list(
    make_option("--finemapping-variants", type = "character"),
    make_option("--susie-variants", type = "character"),
    make_option("--colocalization-summary", type = "character"),
    make_option("--colocalization-variants", type = "character"),
    make_option("--genes", type = "character"),
    make_option("--region", type = "character"),
    make_option("--afm-dir", type = "character"),
    make_option("--threshold", type = "double", default = 5e-8),
    make_option("--colour-external", type = "character", default = "#6BAED6"),
    make_option("--colour-environment", type = "character", default = "#C62828"),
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
if (all(file.exists(afm))) {
    grDevices::pdfFonts(Arial = grDevices::Type1Font("Arial", afm))
    font_family <- "Arial"
} else {
    font_family <- ""
}

#* =====读取数据=====
df1 <- fread(opt$`finemapping-variants`)
df2 <- fread(opt$`susie-variants`)
df3 <- fread(opt$`colocalization-variants`)
df4 <- fread(opt$genes)
df5 <- fread(opt$`colocalization-summary`)
region <- fread(opt$region)
span <- c(region$window_start[1L], region$window_end[1L]) / 1e6
threshold_height <- -log10(opt$threshold)

# 后验概率最高的外部表型作为主表型，其余达成共定位的表型写进标注
df5 <- df5[outcome == "analysed"]
setorder(df5, -posterior_probability_of_a_shared_causal_variant)
leading_trait <- df5$trait_id[1L]
df3 <- df3[trait_id == leading_trait]

# 环境关联：纵轴为校准后的 p 值，颜色为单因果变异后验概率
df1[, `:=`(position_in_megabases = position / 1e6,
           negative_log_p = -log10(calibrated_p_value))]
# 后验概率高的点最后绘制，不被背景点覆盖
setorder(df1, posterior_inclusion_probability)
# 外部研究关联：只有与环境侧共享的变异才进入共定位，因此也只画这些变异
df3[, `:=`(position_in_megabases = position / 1e6,
           negative_log_p = -log10(external_p_value))]
setorder(df3, conditional_probability_of_a_shared_causal_variant)
# 多因果变异：可信集合成员单独着色
df2[, `:=`(position_in_megabases = position / 1e6,
           credible_set = fifelse(is.na(credible_set_index), "Outside a credible set",
                                  paste("Credible set", credible_set_index)))]
setorder(df2, credible_set)
# 跨出窗口边界的基因截断到窗口内，避免整条基因被丢弃
df4[, `:=`(gene_start_in_megabases = pmax(gene_start, region$window_start[1L]) / 1e6,
           gene_end_in_megabases = pmin(gene_end, region$window_end[1L]) / 1e6,
           track = (seq_len(.N) - 1L) %% 4L)]

#* =====面板一：外部表型与环境关联叠加=====
# 左轴为外部表型，右轴为环境关联，两侧各自按最大值定标，上方留白放标注
headroom <- 2.45
left_top <- max(c(df3$negative_log_p, threshold_height)) * headroom
right_top <- max(c(df1$negative_log_p, threshold_height)) * headroom
ratio <- left_top / right_top
df1[, drawn := negative_log_p * ratio]

candidate <- df3[which.max(conditional_probability_of_a_shared_causal_variant)]
parts <- strsplit(candidate$variant_id, "_", fixed = TRUE)[[1]]
candidate_label <- sprintf("%s:%s %s to %s", parts[1], parts[2], parts[3], parts[4])
other_traits <- df5[trait_id != leading_trait]
annotation <- c(
    sprintf("Posterior inclusion probability for the environment: %s",
            formatC(candidate$posterior_inclusion_probability, format = "f", digits = 4)),
    sprintf("Posterior probability of a shared causal variant: %s",
            formatC(candidate$posterior_probability_of_a_shared_causal_variant,
                    format = "f", digits = 4)),
    sprintf("Joint posterior probability for this variant: %s",
            formatC(candidate$joint_posterior_probability, format = "f", digits = 4)))
if (nrow(other_traits)) {
    annotation <- c(annotation, "Other traits sharing this region:",
                    sprintf("  %s (%s)", other_traits$trait_label,
                            formatC(other_traits$posterior_probability_of_a_shared_causal_variant,
                                    format = "f", digits = 4)))
}

at_x <- function(fraction) span[1L] + diff(span) * fraction
at_y <- function(fraction) left_top * fraction
legend_entries <- data.table(
    y = at_y(c(0.97, 0.91, 0.85, 0.79, 0.73)),
    label = c("External trait", "Environment", "Threshold, external trait",
              "Threshold, environment", "Candidate causal variant"))

p <- ggplot() +
    geom_hline(yintercept = threshold_height, linetype = "22",
               linewidth = 0.3, colour = opt$`colour-external`) +
    geom_hline(yintercept = threshold_height * ratio, linetype = "22",
               linewidth = 0.3, colour = opt$`colour-environment`) +
    geom_point(data = df3, aes(position_in_megabases, negative_log_p),
               colour = opt$`colour-external`, shape = 16,
               size = opt$`point-size`, alpha = 0.85) +
    geom_point(data = df1, aes(position_in_megabases, drawn),
               colour = opt$`colour-environment`, shape = 17,
               size = opt$`point-size`, alpha = 0.85) +
    geom_curve(aes(x = at_x(0.17), y = at_y(0.985),
                   xend = candidate$position_in_megabases,
                   yend = candidate$negative_log_p + left_top * 0.02),
               curvature = 0.25, linewidth = 0.3, colour = "black") +
    geom_point(data = candidate, aes(position_in_megabases, negative_log_p),
               shape = 4, stroke = 1.1, size = 2.6, colour = opt$`colour-highlight`) +
    annotate("text", x = at_x(0.015), y = at_y(0.985), label = candidate_label,
             hjust = 0, vjust = 0.5, size = opt$`base-size` / .pt, family = font_family) +
    annotate("text", x = at_x(0.02), y = at_y(0.78), hjust = 0, vjust = 1,
             label = paste(annotation, collapse = "\n"), lineheight = 1.15,
             size = opt$`base-size` / .pt, family = font_family) +
    annotate("point", x = at_x(0.62), y = legend_entries$y[1L],
             colour = opt$`colour-external`, shape = 16, size = 1.8) +
    annotate("point", x = at_x(0.62), y = legend_entries$y[2L],
             colour = opt$`colour-environment`, shape = 17, size = 1.8) +
    annotate("segment", x = at_x(0.60), xend = at_x(0.64), y = legend_entries$y[3L],
             yend = legend_entries$y[3L], linetype = "22", linewidth = 0.3,
             colour = opt$`colour-external`) +
    annotate("segment", x = at_x(0.60), xend = at_x(0.64), y = legend_entries$y[4L],
             yend = legend_entries$y[4L], linetype = "22", linewidth = 0.3,
             colour = opt$`colour-environment`) +
    annotate("point", x = at_x(0.62), y = legend_entries$y[5L], shape = 4,
             stroke = 1.1, size = 2.2, colour = opt$`colour-highlight`) +
    annotate("text", x = at_x(0.66), y = legend_entries$y, label = legend_entries$label,
             hjust = 0, vjust = 0.5, size = opt$`base-size` / .pt, family = font_family) +
    scale_x_continuous(limits = span) +
    scale_y_continuous(limits = c(0, left_top),
                       sec.axis = sec_axis(~ . / ratio,
                                           name = expression(paste("Environmental PC1, ",
                                                                   "-", log[10], " ",
                                                                   italic(p))))) +
    labs(x = "", title = "(a) Shared causal variant at the EPAS1 region") +
    ylab(expression(paste("Oxygenated hemoglobin, ", "-", log[10], " ", italic(p)))) +
    theme_classic(base_size = opt$`base-size`, base_family = font_family) +
    theme(plot.title = element_text(hjust = 0), text = element_text(face = "plain"))

#* =====面板二：环境关联=====
p2 <- df1 |>
    tidyplot(x = position_in_megabases, y = negative_log_p,
             color = posterior_inclusion_probability) |>
    add_data_points(size = opt$`point-size`, alpha = 0.85) |>
    add_reference_lines(y = threshold_height) |>
    adjust_colors(colors_continuous_rocket) |>
    adjust_x_axis(title = "", limits = span) |>
    adjust_y_axis_title("") |>
    adjust_legend_title("Posterior\nprobability of\na causal variant") |>
    adjust_size(width = NA, height = NA) |>
    add_title("(b) Environmental association") +
    ylab(expression(paste("Environmental PC1, ", "-", log[10], " ", italic(p))))

#* =====面板三：外部研究关联=====
p3 <- df3 |>
    tidyplot(x = position_in_megabases, y = negative_log_p,
             color = conditional_probability_of_a_shared_causal_variant) |>
    add_data_points(size = opt$`point-size`, alpha = 0.85) |>
    adjust_colors(colors_continuous_viridis) |>
    adjust_x_axis(title = "", limits = span) |>
    adjust_y_axis_title("") |>
    adjust_legend_title("Probability of\na shared variant") |>
    adjust_size(width = NA, height = NA) |>
    add_title("(c) Tibetan highland association for the same region") +
    ylab(expression(paste("Oxygenated hemoglobin, ", "-", log[10], " ", italic(p))))

#* =====面板四：多因果变异后验概率=====
p4 <- df2 |>
    tidyplot(x = position_in_megabases,
             y = posterior_inclusion_probability_multiple_causal_variants,
             color = credible_set) |>
    add_data_points(size = opt$`point-size`, alpha = 0.85) |>
    adjust_colors(colors_discrete_friendly) |>
    adjust_x_axis(title = "", limits = span) |>
    adjust_y_axis_title("Posterior probability, multiple causal variants") |>
    adjust_legend_title("") |>
    adjust_size(width = NA, height = NA) |>
    add_title("(d) Sum of single effects model")

#* =====面板五：基因轨道=====
p5 <- ggplot(df4) +
    geom_segment(aes(x = gene_start_in_megabases, xend = gene_end_in_megabases,
                     y = track, yend = track), linewidth = 1.2,
                 colour = ifelse(df4$gene_name == "EPAS1", "#B4302E", "#9A9A9A")) +
    geom_text(aes(x = (gene_start_in_megabases + gene_end_in_megabases) / 2,
                  y = track + 0.32, label = gene_name),
              size = opt$`base-size` / .pt, family = font_family, fontface = "plain") +
    scale_x_continuous(limits = span) +
    scale_y_continuous(limits = c(-0.5, 3.9)) +
    labs(x = "Chromosome 2, GRCh37 (Mb)", y = "",
         title = "(e) Protein coding genes") +
    theme_classic(base_size = opt$`base-size`, base_family = font_family) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), plot.title = element_text(hjust = 0),
          text = element_text(face = "plain"))

#* =====组合与导出=====
p6 <- p + p2 + p3 + p4 + p5 +
    plot_layout(ncol = 1, heights = c(2.2, 1, 1, 1, 0.6)) &
    theme(text = element_text(family = font_family, face = "plain"),
          legend.ticks = element_blank())

grDevices::pdf(opt$`figure-out`, width = opt$`page-width`, height = opt$`page-height`,
               family = font_family, useDingbats = FALSE)
print(p6)
grDevices::dev.off()

#* 出图数据以长表保存，保留完整精度
df7 <- rbindlist(list(
    df1[, .(layer = "environmental association", variant_id, position,
            metric = "negative log p value", value = negative_log_p)],
    df1[, .(layer = "environmental association", variant_id, position,
            metric = "posterior inclusion probability",
            value = posterior_inclusion_probability)],
    df3[, .(layer = "external trait association", variant_id, position,
            metric = "negative log p value", value = negative_log_p)],
    df3[, .(layer = "external trait association", variant_id, position,
            metric = "conditional probability of a shared causal variant",
            value = conditional_probability_of_a_shared_causal_variant)],
    df2[, .(layer = "multiple causal variant fine mapping", variant_id, position,
            metric = "posterior inclusion probability",
            value = posterior_inclusion_probability_multiple_causal_variants)],
    df2[, .(layer = "multiple causal variant fine mapping", variant_id, position,
            metric = "credible set index", value = as.numeric(credible_set_index))],
    df4[, .(layer = "protein coding gene", variant_id = gene_name, position = gene_start,
            metric = "gene end", value = as.numeric(gene_end))]),
    use.names = TRUE)
fwrite(df7, opt$`data-out`, sep = "\t")
cat(sprintf("[OK] region plot written to %s\n", opt$`figure-out`))
