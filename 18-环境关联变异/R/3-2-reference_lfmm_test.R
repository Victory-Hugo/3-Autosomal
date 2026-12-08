#!/usr/bin/env Rscript
#* 用 lfmm 官方 lfmm_test() 在同一批变异上重算统计量，作为分块实现的参考
#* 官方实现把整个区域一次性读入内存，与分块实现形成独立的两条计算路径

library(optparse)
library(data.table)
library(BEDMatrix)
library(lfmm)

option_list <- list(
    make_option("--region-genotype", type = "character"),
    make_option("--environment-matrix", type = "character"),
    make_option("--latent-factor-dir", type = "character"),
    make_option("--estimates", type = "character"),
    make_option("--reference-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

#* =====读取上游估计量中的正则化参数=====
df1 <- fread(opt$estimates)
lambda_ridge <- as.numeric(df1[quantity == "regularisation parameter", value][1L])
stopifnot(is.finite(lambda_ridge))

#* =====读取区域基因型并按位点均值填充缺失=====
geno_handle <- BEDMatrix(opt$`region-genotype`, simple_names = TRUE)
df2 <- fread(opt$`environment-matrix`)
knitr::kable(head(df2[, 1:4]))
stopifnot(identical(as.character(df2$sample_id), rownames(geno_handle))) #* 严格同序

geno_region <- as.matrix(geno_handle[, , drop = FALSE])
locus_mean <- colMeans(geno_region, na.rm = TRUE)
missing_index <- which(is.na(geno_region))
geno_region[missing_index] <- locus_mean[((missing_index - 1L) %/% nrow(geno_region)) + 1L]

#* =====逐环境变量调用官方 lfmm_test=====
variables <- setdiff(names(df2), "sample_id")
reference_rows <- vector("list", length(variables))

for (i in seq_along(variables)) {
    variable <- variables[i]
    df3 <- fread(file.path(opt$`latent-factor-dir`,
                           paste0("latent_factor.", gsub(" ", "_", variable), ".tsv")))
    stopifnot(identical(as.character(df3$sample_id), rownames(geno_handle)))
    u_matrix <- as.matrix(df3[, -1, with = FALSE])

    # 只有潜在因子参与检验，故直接构造一个带 U 的 ridgeLFMM 对象交给 lfmm_test
    model <- list(U = u_matrix, V = NULL, B = NULL, K = ncol(u_matrix), lambda = lambda_ridge)
    class(model) <- "ridgeLFMM"

    result <- lfmm_test(Y = geno_region, X = matrix(df2[[variable]], ncol = 1),
                        lfmm = model, calibrate = NULL)
    reference_rows[[i]] <- data.table(
        variant_id = colnames(geno_region),
        variable = variable,
        reference_beta = as.numeric(result$B[, 1]),
        reference_score = as.numeric(result$score[, 1]),
        reference_p_value = as.numeric(result$pvalue[, 1])
    )
    message("reference computed for ", variable)
}

df4 <- rbindlist(reference_rows)
fwrite(df4, opt$`reference-out`, sep = "\t")

cat(sprintf("[OK] official statistics for %d variants x %d environmental variables\n",
            ncol(geno_region), length(variables)))
