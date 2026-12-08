#!/usr/bin/env Rscript
#* 环境关联与外部人群关联研究的共定位：等位基因协调、显著性预筛选与 coloc::coloc.abf
#* 环境侧已限定在候选区域内，外部研究按同一窗口取出后按位置与等位基因对配对
#* 清单中的每个外部表型独立运行一次，方法、先验与阈值完全相同，结果互相可比
#* 五个后验概率分别对应没有关联、只有一侧关联、两个独立因果变异与共享因果变异

suppressPackageStartupMessages({
    library(data.table)
    library(coloc)
    library(optparse)
})

option_list <- list(
    make_option("--finemapping-variants", type = "character"),
    make_option("--trait-manifest", type = "character"),
    make_option("--region", type = "character"),
    make_option("--estimates", type = "character"),
    make_option("--prior-one", type = "double", default = 1e-3),
    make_option("--prior-two", type = "double", default = 1e-4),
    make_option("--prior-shared", type = "double", default = 5e-5),
    make_option("--screening-threshold", type = "double", default = 5e-7),
    make_option("--variant-store-threshold", type = "double", default = 0.5),
    make_option("--summary-out", type = "character"),
    make_option("--variant-out", type = "character"),
    make_option("--harmonisation-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

COMPLEMENT <- c(A = "T", C = "G", G = "C", T = "A")

#* =====读取输入=====
region <- fread(opt$region)
estimates <- fread(opt$estimates)
response_sd <- estimates[quantity == "estimated standard deviation of the response variable",
                         as.numeric(value)][1L]
manifest <- fread(opt$`trait-manifest`)
manifest_dir <- dirname(opt$`trait-manifest`)
own <- fread(opt$`finemapping-variants`)

summary_rows <- list()
variant_rows <- list()
harmonisation_rows <- list()

for (index in seq_len(nrow(manifest))) {
    trait <- manifest[index]
    raw <- fread(cmd = sprintf("gzip -dc %s",
                               shQuote(file.path(manifest_dir, trait$statistics_file))))
    raw <- raw[is.finite(beta) & is.finite(standard_error) & standard_error > 0 &
                   is.finite(p_value) & p_value > 0 & p_value <= 1]
    raw[, chromosome := as.integer(chromosome)]
    raw[, base_pair_location := as.integer(base_pair_location)]
    raw[, effect_allele := toupper(effect_allele)]
    raw[, other_allele := toupper(other_allele)]
    setorder(raw, chromosome, base_pair_location)

    base <- data.table(component = region$component[1L],
                       locus_identifier = region$locus_identifier[1L],
                       chromosome = region$chromosome[1L],
                       window_start = region$window_start[1L],
                       window_end = region$window_end[1L],
                       dataset = trait$dataset, trait_id = trait$trait_id,
                       trait_label = trait$trait_label, trait_type = trait$trait_type,
                       sample_size = trait$sample_size,
                       number_of_variants_on_the_environmental_side = nrow(own))

    #* =====等位基因协调=====
    # 位置相同且等位基因对一致则保留，顺序相反则翻转效应方向与效应等位基因频率
    df1 <- merge(own[, .(variant_id, chromosome, position, reference_allele,
                         alternate_allele, minor_allele_frequency, effect_size,
                         standard_error, calibrated_p_value,
                         posterior_inclusion_probability, in_credible_set)],
                 raw[, .(chromosome, position = base_pair_location, effect_allele,
                         other_allele, external_effect_size = beta,
                         external_standard_error = standard_error,
                         external_effect_allele_frequency = effect_allele_frequency,
                         external_p_value = p_value, external_variant_id = variant_id)],
                 by = c("chromosome", "position"), allow.cartesian = TRUE)
    if (nrow(df1) == 0L) {
        summary_rows[[length(summary_rows) + 1L]] <- cbind(base, data.table(
            number_of_variants_on_the_external_side = nrow(raw),
            number_of_shared_variants = 0L,
            outcome = "no position is shared by the two datasets"))
        next
    }
    df1[, orientation := fifelse(reference_allele == other_allele &
                                     alternate_allele == effect_allele, "same",
                         fifelse(reference_allele == effect_allele &
                                     alternate_allele == other_allele, "flipped",
                                 "mismatch"))]
    positions_shared <- uniqueN(df1[, .(chromosome, position)])
    mismatch <- df1[orientation == "mismatch"]
    df1 <- df1[orientation != "mismatch"]
    df1 <- df1[!duplicated(variant_id)]
    #* 回文变异两条链上的等位基因对相同，方向只能靠频率判断，单独计数备查
    df1[, palindromic := unname(COMPLEMENT[reference_allele] == alternate_allele &
                                    nchar(reference_allele) == 1L &
                                    nchar(alternate_allele) == 1L)]
    df1[, aligned_effect_size := fifelse(orientation == "same", external_effect_size,
                                         -external_effect_size)]
    df1[, aligned_effect_allele_frequency :=
            fifelse(orientation == "same", external_effect_allele_frequency,
                    1 - external_effect_allele_frequency)]
    df1[, alternate_allele_frequency :=
            fifelse(minor_allele_frequency <= 0.5 &
                        abs(aligned_effect_allele_frequency - minor_allele_frequency) <=
                        abs(aligned_effect_allele_frequency - (1 - minor_allele_frequency)),
                    minor_allele_frequency, 1 - minor_allele_frequency)]
    frequency_gap <- abs(df1$aligned_effect_allele_frequency -
                             df1$alternate_allele_frequency)

    harmonisation_rows[[length(harmonisation_rows) + 1L]] <- cbind(base, data.table(
        number_of_variants_on_the_external_side = nrow(raw),
        number_of_positions_shared = positions_shared,
        number_of_variants_with_matching_alleles = nrow(df1),
        number_of_variants_with_mismatching_alleles = nrow(mismatch),
        number_of_variants_requiring_a_sign_flip = sum(df1$orientation == "flipped"),
        number_of_palindromic_variants = sum(df1$palindromic),
        proportion_of_the_environmental_side_covered = nrow(df1) / nrow(own),
        median_absolute_allele_frequency_difference = median(frequency_gap, na.rm = TRUE),
        number_of_variants_with_an_allele_frequency_difference_above_0.2 =
            sum(frequency_gap > 0.2, na.rm = TRUE),
        number_of_credible_set_variants_on_the_environmental_side = sum(own$in_credible_set),
        number_of_credible_set_variants_present_in_the_external_study =
            sum(own[in_credible_set == TRUE, variant_id] %in% df1$variant_id)))
    if (nrow(df1) < 2L) {
        summary_rows[[length(summary_rows) + 1L]] <- cbind(base, data.table(
            number_of_variants_on_the_external_side = nrow(raw),
            number_of_shared_variants = nrow(df1),
            outcome = "fewer than two variants shared by the two datasets"))
        next
    }

    #* =====显著性预筛选=====
    # 外部研究在整个候选区域内都达不到筛选阈值的表型不进入检验
    central <- df1[position >= region$central_start[1L] & position <= region$central_end[1L]]
    if (min(df1$external_p_value) >= opt$`screening-threshold`) {
        summary_rows[[length(summary_rows) + 1L]] <- cbind(base, data.table(
            number_of_variants_on_the_external_side = nrow(raw),
            number_of_shared_variants = nrow(df1),
            smallest_external_p_value_in_the_candidate_region = min(df1$external_p_value),
            smallest_external_p_value_in_the_central_region =
                if (nrow(central)) min(central$external_p_value) else NA_real_,
            outcome = paste("the external study does not reach the screening threshold",
                            "in the candidate region")))
        next
    }

    #* =====共定位=====
    # 环境侧按响应标准差缩放后响应方差为一，外部侧由次等位基因频率与样本量定标
    dataset_one <- list(beta = df1$effect_size / response_sd,
                        varbeta = (df1$standard_error / response_sd)^2,
                        snp = df1$variant_id, position = df1$position,
                        type = "quant", sdY = 1)
    dataset_two <- list(beta = df1$aligned_effect_size,
                        varbeta = df1$external_standard_error^2,
                        snp = df1$variant_id, position = df1$position,
                        MAF = pmin(df1$aligned_effect_allele_frequency,
                                   1 - df1$aligned_effect_allele_frequency),
                        N = trait$sample_size, type = "quant")
    messages_seen <- character(0)
    fit <- withCallingHandlers({
            invisible(utils::capture.output(
                value <- coloc::coloc.abf(dataset1 = dataset_one, dataset2 = dataset_two,
                                          p1 = opt$`prior-one`, p2 = opt$`prior-two`,
                                          p12 = opt$`prior-shared`)))
            value
        },
        warning = function(w) {
            messages_seen <<- c(messages_seen, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        message = function(m) {
            messages_seen <<- c(messages_seen, trimws(conditionMessage(m)))
            invokeRestart("muffleMessage")
        })

    posterior <- as.list(fit$summary)
    df2 <- as.data.table(fit$results)
    df2[, joint_posterior_probability := posterior$PP.H4.abf * SNP.PP.H4]
    setorder(df2, -SNP.PP.H4)
    top <- df2[1L]

    summary_rows[[length(summary_rows) + 1L]] <- cbind(base, data.table(
        number_of_variants_on_the_external_side = nrow(raw),
        number_of_shared_variants = nrow(df1),
        smallest_external_p_value_in_the_candidate_region = min(df1$external_p_value),
        smallest_external_p_value_in_the_central_region =
            if (nrow(central)) min(central$external_p_value) else NA_real_,
        smallest_environmental_calibrated_p_value_in_the_central_region =
            if (nrow(central)) min(central$calibrated_p_value) else NA_real_,
        outcome = "analysed",
        posterior_probability_of_no_association = posterior$PP.H0.abf,
        posterior_probability_of_the_environmental_association_only = posterior$PP.H1.abf,
        posterior_probability_of_the_external_association_only = posterior$PP.H2.abf,
        posterior_probability_of_two_distinct_causal_variants = posterior$PP.H3.abf,
        posterior_probability_of_a_shared_causal_variant = posterior$PP.H4.abf,
        number_of_variants_used_by_the_colocalisation = posterior$nsnps,
        leading_shared_variant = top$snp,
        leading_shared_variant_conditional_probability = top$SNP.PP.H4,
        leading_shared_variant_joint_probability = top$joint_posterior_probability,
        leading_shared_variant_environmental_posterior_probability =
            df1[variant_id == top$snp, posterior_inclusion_probability][1L],
        software_message = paste(unique(messages_seen), collapse = " | ")))

    #* 后验概率足够高才保留变异级结果，避免为无证据的表型写出大表
    if (posterior$PP.H4.abf >= opt$`variant-store-threshold`) {
        df3 <- merge(df2[, .(variant_id = snp, log_bayes_factor_environmental = lABF.df1,
                             log_bayes_factor_external = lABF.df2,
                             conditional_probability_of_a_shared_causal_variant = SNP.PP.H4,
                             joint_posterior_probability)],
                     df1[, .(variant_id, chromosome, position, reference_allele,
                             alternate_allele, minor_allele_frequency, effect_size,
                             standard_error, calibrated_p_value,
                             posterior_inclusion_probability, aligned_effect_size,
                             external_standard_error, external_p_value,
                             aligned_effect_allele_frequency, orientation, palindromic)],
                     by = "variant_id")
        df3[, `:=`(component = region$component[1L],
                   locus_identifier = region$locus_identifier[1L],
                   dataset = trait$dataset, trait_id = trait$trait_id,
                   trait_label = trait$trait_label,
                   posterior_probability_of_a_shared_causal_variant = posterior$PP.H4.abf)]
        setorder(df3, -conditional_probability_of_a_shared_causal_variant)
        variant_rows[[length(variant_rows) + 1L]] <- df3
    }
    cat(sprintf("[OK] %s: %d shared variants, posterior probability of a shared causal variant %.6f\n",
                trait$trait_id, nrow(df1), posterior$PP.H4.abf))
}

bind <- function(parts) {
    if (length(parts)) rbindlist(parts, use.names = TRUE, fill = TRUE) else data.table()
}
df4 <- bind(summary_rows)
if (nrow(df4)) setorder(df4, -posterior_probability_of_a_shared_causal_variant, na.last = TRUE)
fwrite(df4, opt$`summary-out`, sep = "\t")
fwrite(bind(variant_rows), opt$`variant-out`, sep = "\t")
fwrite(bind(harmonisation_rows), opt$`harmonisation-out`, sep = "\t")
cat(sprintf("[OK] %d external traits colocalised\n", nrow(manifest)))
