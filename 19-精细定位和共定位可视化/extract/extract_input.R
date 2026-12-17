library(data.table)
library(stringr)

#* 从原项目冻结的绘图数据中抽取七个案例的最小输入；原项目只读。
#* 运行：Rscript extract/extract_input.R（在本仓库根目录执行）

#* =====参数=====
project <- "/home/luolintao/P7-临时项目-OLQ-环青藏高原/8-QTL"
case_dir <- file.path(project, "output/result/111-figure_abc_extended/case") #* 111 冻结案例表（GRCh38）
figure_d_dir <- file.path(project, "output/result/108-figure_d_cima")        #* 108 Figure D 矩阵（默认先验）
cms_file <- file.path(project, "output/result/107-figure_d_v2/107-1-cms_annotation.tsv")
font_dir <- file.path(project, "input/font")
loci <- data.table(locus = c("EGLN1", "EPAS1"),
                   case_id = c("A1_EGLN1", "A2_EPAS1"),
                   gwas_series = c("bbj | Red blood cell count",
                                   "jeong2018 | Oxygenated hemoglobin concentration"),
                   gwas_trait = c("Red blood cell count", "Oxygenated hemoglobin"),
                   gwas_source = c("BBJ", "Jeong et al. 2018"),
                   qtl_track = c("cima1", "cima1b"))
case_name <- c(environment = "1-environment_finemapping_regional",
               gwas = "2-gwas_colocalization_regional",
               qtl = "3-qtl_colocalization_regional",
               cms = "4-cms_selection_heatmap",
               gene = "5-gene_structure_track",
               cicero = "6-cicero_coaccessibility_arc",
               cell = "7-cell_type_colocalization_heatmap")
p_threshold <- 5e-7       #* 交集内两侧最小 p 值上限
pp_threshold <- 0.8       #* 两组先验 PP.H4 下限
mass_threshold <- 0.5     #* 环境后验质量保留比例下限
shared_threshold <- 100   #* 共享变异数下限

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

#* =====整理各案例输入=====
df1 <- fread(file.path(figure_d_dir, "108-6-matrix_default_prior.tsv"), sep = "\t")
df2 <- fread(file.path(figure_d_dir, "108-6-column_default_prior.tsv"), sep = "\t")
df3 <- fread(file.path(figure_d_dir, "108-6-row_default_prior.tsv"), sep = "\t")
df4 <- fread(cms_file, sep = "\t")
inputs <- list(
  environment = list(environment_association = out$environment),
  gwas = list(locus = out$locus, candidate_variant = out$candidate,
              gwas_association = out$gwas_association, gwas_colocalization = out$gwas_colocalization),
  qtl = list(locus = out$locus, candidate_variant = out$candidate,
             qtl_association = out$qtl_association, qtl_colocalization = out$qtl_colocalization),
  cms = list(locus = out$locus, candidate_variant = out$candidate,
             cms_variant = out$cms_variant, cms_clump = out$cms_clump),
  gene = list(locus = out$locus, candidate_variant = out$candidate, gene = out$gene, exon = out$exon),
  cicero = list(locus = out$locus, candidate_variant = out$candidate,
                link = out$link, peak = out$peak, tss = out$tss),
  cell = list(cell_matrix = df1[, .(block, signal_id, dataset_short, cell_type, value, status,
                                    has_nominal_eqtl_support)],
              cell_column = df2[, .(block, dataset_short, cell_type, cell_type_label)],
              cell_row = df3[, .(signal_id, column_order, figure_label)],
              cms_evidence = df4[, .(signal_id, population, geographic_region, evidence_level)]))

#* =====写出输入与字体度量=====
for (case in names(inputs)) {
  directory <- file.path(case_name[[case]], "input")
  dir.create(file.path(directory, "font"), recursive = TRUE, showWarnings = FALSE)
  for (name in names(inputs[[case]])) {
    fwrite(inputs[[case]][[name]], file.path(directory, paste0(name, ".tsv")), sep = "\t")
  }
  file.copy(list.files(font_dir, "\\.afm$", full.names = TRUE), file.path(directory, "font"),
            overwrite = TRUE)
}
cat("[OK] input extracted\n")
