#!/usr/bin/env Rscript
#* 单因果变异近似贝叶斯因子精细定位：区域内所有变异一次性交给 coloc::finemap.abf
#* 似然输入为环境尺度的效应量与标准误，按响应标准差缩放后响应方差为一
#* 输出同时给出无条件后验概率、条件后验概率与 95% 可信集合成员资格

suppressPackageStartupMessages({
    library(data.table)
    library(coloc)
    library(optparse)
})

option_list <- list(
    make_option("--statistics", type = "character"),
    make_option("--region", type = "character"),
    make_option("--estimates", type = "character"),
    make_option("--prior-causal", type = "double", default = 1e-3),
    make_option("--coverage", type = "double", default = 0.95),
    make_option("--calibration-mode", type = "character", default = "standard error"),
    make_option("--variant-out", type = "character"),
    make_option("--region-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

#* =====读取输入=====
region <- fread(opt$region)
estimates <- fread(opt$estimates)
value_of <- function(name) estimates[quantity == name, as.numeric(value)][1L]
response_sd <- value_of("estimated standard deviation of the response variable")
inflation <- value_of("genomic inflation factor")
if (!is.finite(response_sd) || !is.finite(inflation)) {
    stop("the upstream estimates do not provide the response standard deviation ",
         "and the genomic inflation factor", call. = FALSE)
}

statistics <- fread(cmd = sprintf("gzip -dc %s", shQuote(opt$statistics)))
statistics <- statistics[is.finite(effect_size_on_environment) &
                             is.finite(standard_error_on_environment) &
                             standard_error_on_environment > 0]
statistics <- statistics[!duplicated(variant_id)]
if (nrow(statistics) < 2L) stop("fewer than two usable variants in the window", call. = FALSE)

#* =====把统计量放到单位方差的响应尺度上=====
# 膨胀因子只作用于标准误，使贝叶斯因子与校准后的 p 值处在同一尺度
calibrated_standard_error <- statistics$standard_error_on_environment
if (identical(opt$`calibration-mode`, "standard error")) {
    calibrated_standard_error <- calibrated_standard_error * sqrt(inflation)
}
dataset <- list(beta = as.numeric(statistics$effect_size_on_environment / response_sd),
                varbeta = as.numeric((calibrated_standard_error / response_sd)^2),
                snp = as.character(statistics$variant_id),
                position = as.integer(statistics$position),
                type = "quant", sdY = 1)

#* =====精细定位=====
messages_seen <- character(0)
fit <- withCallingHandlers(
    coloc::finemap.abf(dataset = dataset, p1 = opt$`prior-causal`),
    warning = function(w) {
        messages_seen <<- c(messages_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
fit <- as.data.table(fit)
null_row <- fit[snp == "null"]
df1 <- fit[snp != "null"]
prior_applied <- df1$prior[1L]
null_probability <- if (nrow(null_row)) null_row$SNP.PP[1L] else NA_real_

#* =====合并等位基因与检验统计量=====
df1 <- merge(df1, statistics[, .(snp = variant_id, chromosome, reference_allele,
                                 alternate_allele, minor_allele_frequency,
                                 effect_size = effect_size_on_environment,
                                 standard_error = calibrated_standard_error,
                                 test_statistic, unadjusted_p_value, calibrated_p_value)],
             by = "snp", all.x = TRUE)
setnames(df1, c("snp", "SNP.PP", "lABF."),
         c("variant_id", "posterior_inclusion_probability", "log_approximate_bayes_factor"))
#* 条件后验概率以“区域内存在因果变异”为条件，只在变异之间归一化
df1[, conditional_posterior_inclusion_probability :=
        posterior_inclusion_probability / sum(posterior_inclusion_probability)]

# 按条件后验概率降序累加至覆盖率，得到可信集合
order_index <- order(df1$conditional_posterior_inclusion_probability, decreasing = TRUE)
cumulative <- cumsum(df1$conditional_posterior_inclusion_probability[order_index])
set_size <- which(cumulative >= opt$coverage)
set_size <- if (length(set_size) == 0L) nrow(df1) else set_size[1L]
df1[, in_credible_set := FALSE]
df1[order_index[seq_len(set_size)], in_credible_set := TRUE]

df1[, `:=`(component = region$component[1L], locus_identifier = region$locus_identifier[1L],
           window_start = region$window_start[1L], window_end = region$window_end[1L],
           central_start = region$central_start[1L], central_end = region$central_end[1L],
           prior_probability_applied = prior_applied,
           posterior_probability_of_the_null_model = null_probability)]
front <- c("component", "locus_identifier", "variant_id", "chromosome", "position",
           "reference_allele", "alternate_allele", "minor_allele_frequency",
           "effect_size", "standard_error", "test_statistic", "unadjusted_p_value",
           "calibrated_p_value", "log_approximate_bayes_factor",
           "posterior_inclusion_probability",
           "conditional_posterior_inclusion_probability", "in_credible_set")
setcolorder(df1, c(front, setdiff(names(df1), front)))
setorder(df1, -posterior_inclusion_probability)

#* =====区域级摘要=====
df2 <- df1[in_credible_set == TRUE]
setorder(df2, -conditional_posterior_inclusion_probability)
top <- df1[1L]
lead <- region$top_lead_variant[1L]
summary_table <- data.table(
    component = region$component[1L], locus_identifier = region$locus_identifier[1L],
    chromosome = region$chromosome[1L], window_start = region$window_start[1L],
    window_end = region$window_end[1L],
    number_of_variants_in_the_window = nrow(df1),
    prior_probability_requested = opt$`prior-causal`,
    prior_probability_applied = prior_applied,
    prior_probability_was_reduced = !isTRUE(all.equal(prior_applied, opt$`prior-causal`)),
    posterior_probability_of_the_null_model = null_probability,
    posterior_probability_of_an_association = 1 - null_probability,
    credible_set_size = nrow(df2),
    credible_set_cumulative_probability =
        sum(df2$conditional_posterior_inclusion_probability),
    credible_set_start = min(df2$position), credible_set_end = max(df2$position),
    credible_set_span = max(df2$position) - min(df2$position),
    highest_posterior_variant = top$variant_id,
    highest_posterior_probability = top$conditional_posterior_inclusion_probability,
    highest_posterior_position = top$position,
    top_lead_variant = lead,
    top_lead_calibrated_p_value = region$top_lead_calibrated_p_value[1L],
    highest_posterior_variant_is_the_lead_variant = identical(top$variant_id, lead),
    lead_variant_posterior_probability =
        df1[variant_id == lead, conditional_posterior_inclusion_probability][1L],
    lead_variant_rank_by_posterior_probability = which(df1$variant_id == lead)[1L],
    software_message = paste(unique(messages_seen), collapse = " | "))

fwrite(df1, opt$`variant-out`, sep = "\t")
fwrite(summary_table, opt$`region-out`, sep = "\t")
cat(sprintf("[OK] %d variants fine-mapped, credible set of %d variants\n",
            nrow(df1), nrow(df2)))
