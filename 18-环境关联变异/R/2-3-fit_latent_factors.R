#!/usr/bin/env Rscript
#* 逐环境变量拟合 Ridge LFMM 2 并导出潜在因子
#* 潜在因子依赖环境变量本身，故每个变量单独拟合；拟合只使用 LD 剪枝后的变异

library(optparse)
library(data.table)
library(BEDMatrix)
library(lfmm)

option_list <- list(
    make_option("--pruned-genotype", type = "character"),
    make_option("--environment-matrix", type = "character"),
    make_option("--k-file", type = "character"),
    make_option("--lambda-ridge", type = "double"),
    make_option("--latent-dir", type = "character"),
    make_option("--summary-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

k_selected <- as.integer(readLines(opt$`k-file`)[1])

#* =====读取剪枝基因型并按位点均值填充缺失=====
geno_handle <- BEDMatrix(opt$`pruned-genotype`, simple_names = TRUE)
df1 <- fread(opt$`environment-matrix`)
knitr::kable(head(df1[, 1:4]))
stopifnot(identical(as.character(df1$sample_id), rownames(geno_handle))) #* 严格同序

geno_all <- as.matrix(geno_handle[, , drop = FALSE])
locus_mean <- colMeans(geno_all, na.rm = TRUE)
missing_index <- which(is.na(geno_all))
geno_all[missing_index] <- locus_mean[((missing_index - 1L) %/% nrow(geno_all)) + 1L]

#* =====逐环境变量拟合=====
dir.create(opt$`latent-dir`, showWarnings = FALSE, recursive = TRUE)
variables <- setdiff(names(df1), "sample_id")
summary_rows <- vector("list", length(variables))

for (i in seq_along(variables)) {
    variable <- variables[i]
    fit <- lfmm_ridge(Y = geno_all, X = matrix(df1[[variable]], ncol = 1),
                      K = k_selected, lambda = opt$`lambda-ridge`,
                      algorithm = "analytical")

    df2 <- data.table(sample_id = df1$sample_id)
    df2 <- cbind(df2, as.data.table(fit$U))
    setnames(df2, c("sample_id", paste0("latent_factor_", seq_len(k_selected))))
    fwrite(df2, file.path(opt$`latent-dir`,
                          paste0("latent_factor.", gsub(" ", "_", variable), ".tsv")),
           sep = "\t")

    summary_rows[[i]] <- data.table(
        variable = variable,
        number_of_latent_factors = k_selected,
        regularisation_parameter = opt$`lambda-ridge`,
        metric = "variance of latent factor",
        reference = paste0("latent_factor_", seq_len(k_selected)),
        value = apply(fit$U, 2, var)
    )
    message("fitted ", variable)
}

df3 <- rbindlist(summary_rows)
fwrite(df3, opt$`summary-out`, sep = "\t")

cat(sprintf("[OK] fitted %d latent factors for %d environmental variables\n",
            k_selected, length(variables)))
