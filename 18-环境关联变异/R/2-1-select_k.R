#!/usr/bin/env Rscript
#* 潜在因子数目的交叉验证与剪枝基因型的特征值碎石数据
#* 交叉验证为矩阵补全式：随机遮蔽基因型条目并以训练均值填充，拟合后重建，
#* 比较遮蔽位置的预测误差；遮蔽条目被训练均值取代，不携带自身真值，故无信息泄漏

library(optparse)
library(data.table)
library(BEDMatrix)
library(lfmm)
library(RSpectra)

option_list <- list(
    make_option("--pruned-genotype", type = "character"),
    make_option("--environment-matrix", type = "character"),
    make_option("--k-minimum", type = "integer"),
    make_option("--k-maximum", type = "integer"),
    make_option("--lambda-ridge", type = "double"),
    make_option("--folds", type = "integer"),
    make_option("--mask-proportion", type = "double"),
    make_option("--variants", type = "integer"),
    make_option("--random-seed", type = "integer"),
    make_option("--cross-validation-out", type = "character"),
    make_option("--eigenvalue-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

set.seed(opt$`random-seed`)

#* =====读取剪枝基因型并按位点均值填充缺失=====
geno_handle <- BEDMatrix(opt$`pruned-genotype`, simple_names = TRUE)
df1 <- fread(opt$`environment-matrix`)
knitr::kable(head(df1[, 1:4]))
stopifnot(identical(as.character(df1$sample_id), rownames(geno_handle))) #* 严格同序

geno_all <- as.matrix(geno_handle[, , drop = FALSE])
locus_mean <- colMeans(geno_all, na.rm = TRUE)
missing_index <- which(is.na(geno_all))
geno_all[missing_index] <- locus_mean[((missing_index - 1L) %/% nrow(geno_all)) + 1L]

#* =====剪枝基因型的特征值=====
# 中心化后由 Gram 矩阵求特征值，作为潜在因子数目的旁证
geno_centred <- scale(geno_all, center = TRUE, scale = FALSE)
gram <- tcrossprod(geno_centred) / ncol(geno_centred)
total_variance <- sum(diag(gram))
eigen_values <- eigs_sym(gram, k = opt$`k-maximum` + 10, which = "LA")$values
df2 <- data.table(
    component = seq_along(eigen_values),
    eigenvalue = eigen_values,
    proportion_of_variance_explained = eigen_values / total_variance
)
fwrite(df2, opt$`eigenvalue-out`, sep = "\t")
rm(geno_centred, gram)
gc()

#* =====矩阵补全式交叉验证=====
cv_columns <- sort(sample.int(ncol(geno_all), min(opt$variants, ncol(geno_all))))
geno_cv <- geno_all[, cv_columns]
env_cv <- as.matrix(df1[, -1, with = FALSE])
k_grid <- opt$`k-minimum`:opt$`k-maximum`

cv_rows <- vector("list", opt$folds * length(k_grid))
slot <- 1L
for (fold in seq_len(opt$folds)) {
    mask_index <- sample.int(length(geno_cv), floor(opt$`mask-proportion` * length(geno_cv)))
    mask_column <- ((mask_index - 1L) %/% nrow(geno_cv)) + 1L

    # 训练均值只由未遮蔽条目计算
    observed_sum <- colSums(geno_cv)
    masked_sum <- tapply(geno_cv[mask_index],
                         factor(mask_column, levels = seq_len(ncol(geno_cv))),
                         sum, default = 0)
    masked_count <- tabulate(mask_column, nbins = ncol(geno_cv))
    train_mean <- (observed_sum - as.numeric(masked_sum)) / (nrow(geno_cv) - masked_count)

    geno_train <- sweep(geno_cv, 2, train_mean, FUN = "-")
    truth <- geno_train[mask_index]
    geno_train[mask_index] <- 0 #* 遮蔽条目取训练均值，中心化后即为零

    for (k in k_grid) {
        fit <- lfmm_ridge(Y = geno_train, X = env_cv, K = k, lambda = opt$`lambda-ridge`,
                          algorithm = "analytical")
        prediction <- (tcrossprod(env_cv, fit$B) + tcrossprod(fit$U, fit$V))[mask_index]
        cv_rows[[slot]] <- data.table(
            fold = fold,
            number_of_latent_factors = k,
            metric = "mean squared prediction error",
            value = mean((truth - prediction)^2)
        )
        slot <- slot + 1L
        message("fold ", fold, " K = ", k, " done")
    }
}
df3 <- rbindlist(cv_rows)
fwrite(df3, opt$`cross-validation-out`, sep = "\t")

cat(sprintf("[OK] cross-validated %d values of K on %d pruned variants of %d individuals\n",
            length(k_grid), length(cv_columns), nrow(geno_cv)))
