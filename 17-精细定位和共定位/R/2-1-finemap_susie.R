#!/usr/bin/env Rscript
#* 多因果变异精细定位：以区域内带符号的残差连锁不平衡矩阵运行 susieR 的 SuSiE-RSS
#* 连锁不平衡与关联统计量来自同一批个体、同一计数等位基因与同一组协变量：
#* 基因型先对截距与潜在因子回归取残差，再求相关矩阵，
#* 使连锁矩阵与条件于潜在因子的关联统计量来自同一个模型

suppressPackageStartupMessages({
    library(data.table)
    library(susieR)
    library(optparse)
})

option_list <- list(
    make_option("--finemapping-variants", type = "character"),
    make_option("--dosage", type = "character"),
    make_option("--latent-factor", type = "character"),
    make_option("--estimates", type = "character"),
    make_option("--single-effects", type = "integer", default = 10L),
    make_option("--coverage", type = "double", default = 0.95),
    make_option("--minimum-correlation", type = "double", default = 0.5),
    make_option("--random-seed", type = "integer", default = 20261202L),
    make_option("--variant-out", type = "character"),
    make_option("--credible-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
set.seed(opt$`random-seed`)

#* =====读取输入=====
estimates <- fread(opt$estimates)
sample_size <- estimates[quantity == "number of individuals in the environmental association",
                         as.integer(value)][1L]
own <- fread(opt$`finemapping-variants`)
own <- own[is.finite(effect_size) & is.finite(standard_error) & standard_error > 0]
if (nrow(own) < 2L) stop("fewer than two usable variants in the region", call. = FALSE)

df1 <- fread(cmd = sprintf("gzip -dc %s", shQuote(opt$dosage)))
factors <- fread(opt$`latent-factor`)
factors[, sample_id := as.character(sample_id)]
sample_order <- setdiff(names(df1), c("variant_id", "counted_allele", "other_allele"))
if (!identical(factors$sample_id, sample_order)) {
    stop("the latent factors and the genotype dosage disagree on sample order", call. = FALSE)
}
factor_matrix <- as.matrix(factors[, setdiff(names(factors), "sample_id"), with = FALSE])

#* =====计数等位基因必须是关联统计量的效应等位基因=====
# 两者不一致时效应方向与连锁符号不可比，这些变异直接剔除并计数备查
allele <- merge(df1[, .(variant_id, counted_allele)],
                own[, .(variant_id, alternate_allele)], by = "variant_id", sort = FALSE)
mismatched <- sum(allele$counted_allele != allele$alternate_allele)
keep <- allele[counted_allele == alternate_allele, variant_id]
df1 <- df1[variant_id %in% keep]

dosage <- t(as.matrix(df1[, sample_order, with = FALSE]))
colnames(dosage) <- df1$variant_id

#* =====对截距与潜在因子回归取残差后的相关矩阵=====
column_mean <- colMeans(dosage, na.rm = TRUE)
missing <- which(is.na(dosage), arr.ind = TRUE)
if (nrow(missing)) dosage[missing] <- column_mean[missing[, 2L]]
basis <- qr.Q(qr(cbind(1, factor_matrix)))
residual <- dosage - basis %*% crossprod(basis, dosage)
deviation <- sqrt(colSums(residual^2))
usable <- deviation > 0
scaled <- sweep(residual[, usable, drop = FALSE], 2L, deviation[usable], "/")
correlation <- crossprod(scaled)
dimnames(correlation) <- list(colnames(dosage)[usable], colnames(dosage)[usable])
if (nrow(correlation) < 2L) {
    stop("the correlation matrix could not be computed from the genotype dosage",
         call. = FALSE)
}

recovered <- nrow(correlation) / nrow(own)
own <- own[variant_id %in% rownames(correlation)]
correlation <- correlation[own$variant_id, own$variant_id, drop = FALSE]
if (anyNA(correlation)) correlation[is.na(correlation)] <- 0

#* =====多因果变异模型=====
z <- own$effect_size / own$standard_error
messages_seen <- character(0)
fit <- withCallingHandlers(
    susieR::susie_rss(z = z, R = correlation, n = sample_size,
                      L = opt$`single-effects`, coverage = opt$coverage,
                      min_abs_corr = opt$`minimum-correlation`,
                      estimate_residual_variance = FALSE),
    warning = function(w) {
        messages_seen <<- c(messages_seen, conditionMessage(w)); invokeRestart("muffleWarning")
    })

#* 统计量与连锁矩阵的一致性诊断：尺度参数越接近零越一致
consistency <- tryCatch(as.numeric(susieR::estimate_s_rss(z = z, R = correlation,
                                                          n = sample_size)),
                        error = function(e) NA_real_)
smallest_eigenvalue <- tryCatch(
    min(eigen(correlation, symmetric = TRUE, only.values = TRUE)$values),
    error = function(e) NA_real_)
inclusion <- susieR::susie_get_pip(fit)
sets <- susieR::susie_get_cs(fit, Xcorr = correlation, coverage = opt$coverage,
                             min_abs_corr = opt$`minimum-correlation`)
assignment <- rep(NA_integer_, nrow(own))
if (length(sets$cs)) {
    for (k in seq_along(sets$cs)) {
        assignment[sets$cs[[k]]] <- as.integer(sub("^L", "", names(sets$cs)[k]))
    }
}

df2 <- data.table(
    component = own$component, locus_identifier = own$locus_identifier,
    variant_id = own$variant_id, chromosome = own$chromosome, position = own$position,
    reference_allele = own$reference_allele, alternate_allele = own$alternate_allele,
    minor_allele_frequency = own$minor_allele_frequency,
    test_statistic = z, calibrated_p_value = own$calibrated_p_value,
    posterior_inclusion_probability_single_causal_variant =
        own$posterior_inclusion_probability,
    posterior_inclusion_probability_multiple_causal_variants = inclusion,
    credible_set_index = assignment)
setorder(df2, position)

diagnostics <- data.table(
    model_converged = fit$converged, number_of_iterations = length(fit$elbo),
    number_of_individuals = nrow(dosage),
    proportion_of_variants_with_a_linkage_estimate = recovered,
    number_of_variants_with_a_mismatching_counted_allele = mismatched,
    inconsistency_between_the_statistics_and_the_linkage_matrix = consistency,
    smallest_eigenvalue_of_the_linkage_matrix = smallest_eigenvalue,
    software_message = paste(unique(messages_seen), collapse = " | "))

if (length(sets$cs)) {
    df3 <- cbind(data.table(
        component = own$component[1L], locus_identifier = own$locus_identifier[1L],
        chromosome = own$chromosome[1L],
        number_of_variants_in_the_region = nrow(own),
        number_of_credible_sets = length(sets$cs),
        credible_set_index = as.integer(sub("^L", "", names(sets$cs))),
        credible_set_size = vapply(sets$cs, length, 0L),
        credible_set_coverage = sets$coverage,
        credible_set_purity = sets$purity$min.abs.corr,
        credible_set_start = vapply(sets$cs, function(i) min(own$position[i]), 0),
        credible_set_end = vapply(sets$cs, function(i) max(own$position[i]), 0),
        leading_variant = vapply(sets$cs, function(i)
            own$variant_id[i[which.max(inclusion[i])]], ""),
        leading_variant_posterior_probability = vapply(sets$cs, function(i)
            max(inclusion[i]), 0)), diagnostics)
} else {
    df3 <- cbind(data.table(
        component = own$component[1L], locus_identifier = own$locus_identifier[1L],
        chromosome = own$chromosome[1L],
        number_of_variants_in_the_region = nrow(own),
        number_of_credible_sets = 0L, credible_set_index = NA_integer_,
        credible_set_size = NA_integer_, credible_set_coverage = NA_real_,
        credible_set_purity = NA_real_, credible_set_start = NA_real_,
        credible_set_end = NA_real_, leading_variant = NA_character_,
        leading_variant_posterior_probability = NA_real_), diagnostics)
}

fwrite(df2, opt$`variant-out`, sep = "\t")
fwrite(df3, opt$`credible-out`, sep = "\t")
cat(sprintf("[OK] %d variants, %d credible sets\n", nrow(own), length(sets$cs)))
