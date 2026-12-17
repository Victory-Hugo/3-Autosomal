library(data.table)
library(stringr)

#* 从原项目冻结的绘图数据中抽取七个绘图步骤的最小输入；原项目只读。
#* 参数由 pipe/0-extract_input.sh 按 conf/0-extract_input.toml 传入。

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
case_dir <- arg_value[["case-dir"]]            #* 111 冻结案例表（GRCh38）
figure_d_dir <- arg_value[["figure-d-dir"]]    #* 108 Figure D 矩阵（默认先验）
cms_file <- arg_value[["cms-file"]]            #* 107 CMS 证据等级
output_dir <- arg_value[["output-dir"]]
loci <- data.table(
  locus = strsplit(arg_value[["locus"]], ";")[[1]], case_id = strsplit(arg_value[["case-id"]], ";")[[1]],
                   gwas_series = strsplit(arg_value[["gwas-series"]], ";")[[1]], gwas_trait = strsplit(arg_value[["gwas-trait"]], ";")[[1]],
                   gwas_source = strsplit(arg_value[["gwas-source"]], ";")[[1]], qtl_track = strsplit(arg_value[["qtl-track"]], ";")[[1]])
p_threshold <- as.numeric(arg_value[["p-threshold"]])           #* 交集内两侧最小 p 值上限
pp_threshold <- as.numeric(arg_value[["pp-threshold"]])         #* 两组先验 PP.H4 下限
mass_threshold <- as.numeric(arg_value[["mass-threshold"]])     #* 环境后验质量保留比例下限
shared_threshold <- as.numeric(arg_value[["shared-threshold"]]) #* 共享变异数下限

#* =====读取案例表=====
out <- list()
for (k in seq_len(nrow(loci))) {
  one <- loci[k]
  env <- fread(file.path(case_dir, sprintf("%s-environment.tsv", one$case_id)), sep = "\t")
  quality <- fread(file.path(case_dir, sprintf("%s-quality.tsv", one$case_id)), sep = "\t")
  # 变异显示名：优先 rsID，否则 GRCh38 坐标
  env[, display := ifelse(nzchar(rsid), rsid, variant_id_GRCh38)]
  locus_row <- data.table(locus = one$locus, chromosome = sprintf("chr%s", env$chromosome[1]),
                          window_start_GRCh38 = min(env$position_GRCh38),
                          window_end_GRCh38 = max(env$position_GRCh38))
  candidate <- env[marker %in% c("anchor", "other"),
                   .(locus = one$locus, variant = display, position_GRCh38, role = marker)]

  # 环境关联与精细定位
  out$environment[[k]] <- env[, .(locus = one$locus, chromosome = sprintf("chr%s", chromosome),
                                  position_GRCh38, variant = display,
                                  calibrated_p_value, posterior_inclusion_probability,
                                  linkage_r_squared, marker)]

  # GWAS 区域关联与共定位
  external <- fread(file.path(case_dir, sprintf("%s-external_regional.tsv", one$case_id)), sep = "\t")[series == one$gwas_series]
  gwas_row <- quality[panel == "forest" & series == one$gwas_series][1]
  out$gwas_association[[k]] <- external[, .(locus = one$locus, position_GRCh38, external_p_value,
                                            linkage_r_squared, marker)]
  out$gwas_colocalization[[k]] <- gwas_row[, .(locus = one$locus, trait = one$gwas_trait,
                                               source = one$gwas_source, sample_size,
                                               PP_H4_custom_prior = PP_H4_project_prior,
                                               PP_H4_default_prior,
                                               SNP_PP_H4 = shared_variant_conditional_posterior,
                                               shared_variant = env$display[match(gsub(":", "_", shared_variant), env$variant_id)],
                                               number_of_shared_variants)]

  # 单细胞 QTL 区域关联与共定位
  track <- fread(file.path(case_dir, sprintf("%s-molecular_regional.tsv", one$case_id)), sep = "\t")[track_id == one$qtl_track]
  qtl_row <- quality[panel == "track" & track_id == one$qtl_track][1]
  verdict <- c(environment_minimum_p_in_the_intersection =
                 qtl_row$environment_minimum_p_in_the_intersection < p_threshold,
               external_minimum_p_in_the_intersection =
                 qtl_row$external_minimum_p_in_the_intersection < p_threshold,
               fraction_of_the_window_posterior_mass_retained =
                 qtl_row$fraction_of_the_window_posterior_mass_retained >= mass_threshold,
               PP_H4_project_prior = qtl_row$PP_H4_project_prior >= pp_threshold,
               PP_H4_default_prior = qtl_row$PP_H4_default_prior >= pp_threshold,
               number_of_shared_variants = qtl_row$number_of_shared_variants >= shared_threshold)
  stopifnot(setequal(names(verdict)[!verdict],
                     strsplit(as.character(qtl_row$failed_columns), ";")[[1]]))
  out$qtl_association[[k]] <- track[, .(locus = one$locus, position_GRCh38, nominal_p_value = value,
                                        linkage_r_squared, marker)]
  out$qtl_colocalization[[k]] <- qtl_row[, .(locus = one$locus, resource,
                                             modality = ifelse(modality == "caqtl", "caQTL", "eQTL"),
                                             molecular_phenotype = trait_or_phenotype,
                                             cell_type = str_replace_all(cell_type, "_", " "),
                                             sample_size,
                                             PP_H4_custom_prior = PP_H4_project_prior,
                                             PP_H4_default_prior,
                                             SNP_PP_H4 = shared_variant_conditional_posterior,
                                             shared_variant = env$display[match(gsub(":", "_", shared_variant), env$variant_id)],
                                             number_of_shared_variants,
                                             environment_minimum_p_in_the_intersection,
                                             external_minimum_p_in_the_intersection,
                                             fraction_of_the_window_posterior_mass_retained)]

  # CMS 自然选择
  out$cms_variant[[k]] <- fread(file.path(case_dir, sprintf("%s-selection_variant.tsv", one$case_id)), sep = "\t")[
    , .(locus = one$locus, population, position_GRCh38, raw_cms_p_value,
        scored = the_variant_was_scored)]
  out$cms_clump[[k]] <- fread(file.path(case_dir, sprintf("%s-selection_clump.tsv", one$case_id)), sep = "\t")[
    , .(locus = one$locus, population, start_GRCh38, end_GRCh38, cms_p_value)]

  # 基因结构（GENCODE v44 basic）
  out$gene[[k]] <- fread(file.path(case_dir, sprintf("%s-gene.tsv", one$case_id)), sep = "\t")[
    , .(locus = one$locus, gene_symbol, chromosome, start, end, strand)]
  out$exon[[k]] <- fread(file.path(case_dir, sprintf("%s-exon.tsv", one$case_id)), sep = "\t")[, .(locus = one$locus, gene_symbol, start, end)]

  # Cicero 共可及性
  link <- fread(file.path(case_dir, sprintf("%s-link.tsv", one$case_id)), sep = "\t")
  stopifnot(all(link$depth == link$coaccessibility), all(link$left_end == link$distal_peak_midpoint),
            all(link$right_end == link$gene_tss_peak_midpoint))
  out$link[[k]] <- link[, .(locus = one$locus, track = facet_label, link_id, linked_gene,
                            distal_peak_midpoint, gene_tss_peak_midpoint,
                            coaccessibility, emphasis,
                            peak_PP_H4 = posterior_probability_shared_variant_in_this_cell_type)]
  out$peak[[k]] <- fread(file.path(case_dir, sprintf("%s-peak.tsv", one$case_id)), sep = "\t")[
    , .(locus = one$locus, track = facet_label, start, end, emphasis, peak_label)]
  out$tss[[k]] <- fread(file.path(case_dir, sprintf("%s-link_anchor.tsv", one$case_id)), sep = "\t")[
    kind == "target gene TSS", .(locus = one$locus, track = facet_label, gene = label, position_GRCh38)]

  out$locus[[k]] <- locus_row
  out$candidate[[k]] <- candidate
}
out <- lapply(out, rbindlist)

#* =====整理输入表=====
df1 <- fread(file.path(figure_d_dir, "108-6-matrix_default_prior.tsv"), sep = "\t")
df2 <- fread(file.path(figure_d_dir, "108-6-column_default_prior.tsv"), sep = "\t")
df3 <- fread(file.path(figure_d_dir, "108-6-row_default_prior.tsv"), sep = "\t")
df4 <- fread(cms_file, sep = "\t")
#* 文件名前缀为使用该表的绘图步骤编号；common 为步骤 2–6 共用
inputs <- list(
  "1-environment_association" = out$environment,
  "2-gwas_association" = out$gwas_association, "2-gwas_colocalization" = out$gwas_colocalization,
  "3-qtl_association" = out$qtl_association, "3-qtl_colocalization" = out$qtl_colocalization,
  "4-cms_variant" = out$cms_variant, "4-cms_clump" = out$cms_clump,
  "5-gene" = out$gene, "5-exon" = out$exon,
  "6-cicero_link" = out$link, "6-cicero_peak" = out$peak, "6-cicero_tss" = out$tss,
  "7-cell_matrix" = df1[, .(block, signal_id, dataset_short, cell_type, value, status,
                            has_nominal_eqtl_support)],
  "7-cell_column" = df2[, .(block, dataset_short, cell_type, cell_type_label)],
  "7-cell_row" = df3[, .(signal_id, column_order, figure_label)],
  "7-cms_evidence" = df4[, .(signal_id, population, geographic_region, evidence_level)],
  "common-locus_window" = out$locus, "common-candidate_variant" = out$candidate)

#* =====写出输入=====
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
for (name in names(inputs)) {
  fwrite(inputs[[name]], file.path(output_dir, paste0(name, ".tsv")), sep = "\t")
}
cat("[OK] input extracted:", length(inputs), "tables\n")
