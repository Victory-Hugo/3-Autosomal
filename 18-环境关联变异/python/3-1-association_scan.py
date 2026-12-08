#!/usr/bin/env python3
"""区域内逐变异的 LFMM 2 关联检验，按变异分块流式读取基因型。

实现与 lfmm 官方 lfmm_test() 完全一致：以 [环境变量, 潜在因子] 为设计矩阵做岭回归，
残差方差用 n - (1 + K) 自由度，检验统计量为
beta / sqrt(diag(inv(X'X + lambda I))[1] * sigma2)，原始 p 值取 t 分布的双侧尾概率。
每个变异的统计量只依赖固定的潜在因子与该变异自身的列中心化，因此分块扫描与一次性
计算严格等价；膨胀因子校准是全基因组量，留到下一步进行。

效应量同时给出两个方向：LFMM 原生方向（等位基因剂量随环境变量变化）与 GWAS 惯用方向
（环境变量随等位基因剂量变化），后者可直接交给精细定位与共定位。

示例：
    python 3-1-association_scan.py --region-genotype input/02-region_genotype.bed \
        --environment-matrix temp/1-environment/environment_matrix.tsv \
        --latent-factor-dir input/04-latent_factor \
        --estimates input/05-upstream_estimates.tsv \
        --block-size 1000 --npz-out temp/3-association/region.association.npz
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

log = logging.getLogger(__name__)

# PLINK1 bed 的两位编码：0 为计数等位基因纯合，1 为缺失，2 为杂合，3 为另一等位基因纯合
_CODE_TO_DOSAGE = np.array([2.0, np.nan, 1.0, 0.0])


def _build_lookup() -> np.ndarray:
    """把一个字节展开为四个个体的剂量，避免逐位解码。"""
    table = np.empty((256, 4), dtype=np.float64)
    for byte in range(256):
        for slot in range(4):
            table[byte, slot] = _CODE_TO_DOSAGE[(byte >> (2 * slot)) & 3]
    return table


def _read_designs(environment_matrix: str, latent_factor_dir: str, sample_order: list):
    """逐环境变量拼出设计矩阵，并核对三份输入的样本顺序完全一致。"""
    environment = pd.read_csv(environment_matrix, sep="\t")
    environment["sample_id"] = environment["sample_id"].astype(str)
    if environment["sample_id"].tolist() != sample_order:
        raise ValueError("the environment matrix and the genotype file disagree on sample order")

    designs = {}
    for variable in [c for c in environment.columns if c != "sample_id"]:
        path = Path(latent_factor_dir) / f"latent_factor.{variable.replace(' ', '_')}.tsv"
        if not path.is_file():
            raise FileNotFoundError(f"missing latent factor file: {path}")
        factors = pd.read_csv(path, sep="\t")
        factors["sample_id"] = factors["sample_id"].astype(str)
        if factors["sample_id"].tolist() != sample_order:
            raise ValueError(f"the latent factors of {variable} disagree on sample order")
        columns = [c for c in factors.columns if c != "sample_id"]
        # 与 lfmm_test 一致：环境变量列中心化，潜在因子按拟合结果原样使用
        values = environment[variable].to_numpy(dtype=float)
        designs[variable] = np.column_stack([values - values.mean(),
                                             factors[columns].to_numpy(dtype=float)])
    return designs


def run(region_genotype: str, environment_matrix: str, latent_factor_dir: str,
        estimates: str, block_size: int, npz_out: str) -> int:
    prefix = str(region_genotype)[:-4] if str(region_genotype).endswith(".bed") \
        else str(region_genotype)

    estimate_table = pd.read_csv(estimates, sep="\t")
    penalty = estimate_table.loc[
        estimate_table["quantity"] == "regularisation parameter", "value"]
    if penalty.empty:
        raise ValueError("the upstream estimates do not provide the regularisation parameter")
    lambda_ridge = float(penalty.iloc[0])

    fam = pd.read_csv(f"{prefix}.fam", sep=r"\s+", header=None, dtype=str)
    sample_order = fam.iloc[:, 1].tolist()
    n_sample = len(sample_order)

    bim = pd.read_csv(f"{prefix}.bim", sep=r"\s+", header=None,
                      names=["chromosome", "variant_id", "centimorgan",
                             "position", "allele_1", "allele_2"],
                      dtype={"variant_id": str, "chromosome": str})
    n_variant = len(bim)

    designs = _read_designs(environment_matrix, latent_factor_dir, sample_order)
    variables = list(designs)

    #* =====预分解每个环境变量的设计矩阵=====
    # 设计矩阵与变异无关，分解一次即可，循环中只做矩阵乘法
    prepared = {}
    for variable, design in designs.items():
        gram = design.T @ design
        ridge_inverse = np.linalg.inv(gram + lambda_ridge * np.eye(design.shape[1]))
        prepared[variable] = {
            "design": design,
            "gram": gram,
            "ridge_inverse": ridge_inverse,
            "leverage": ridge_inverse[0, 0],
            # 环境变量对潜在因子回归后的残差平方和，用于反解 GWAS 方向的效应量
            "environment_residual_sum_of_squares": 1.0 / ridge_inverse[0, 0],
            "degrees_of_freedom": n_sample - design.shape[1],
        }

    stacked = np.column_stack([prepared[v]["design"] for v in variables])
    stacked_column_sum = stacked.sum(axis=0)
    slices, start = {}, 0
    for variable in variables:
        width = prepared[variable]["design"].shape[1]
        slices[variable] = slice(start, start + width)
        start += width

    lookup = _build_lookup()
    bytes_per_variant = (n_sample + 3) // 4

    beta = {v: np.empty(n_variant) for v in variables}
    standard_error = {v: np.empty(n_variant) for v in variables}
    beta_reverse = {v: np.empty(n_variant) for v in variables}
    standard_error_reverse = {v: np.empty(n_variant) for v in variables}
    partial_correlation = {v: np.empty(n_variant) for v in variables}
    score = {v: np.empty(n_variant) for v in variables}
    pvalue = {v: np.empty(n_variant) for v in variables}
    allele_frequency = np.empty(n_variant)
    call_rate = np.empty(n_variant)

    #* =====分块扫描=====
    with open(f"{prefix}.bed", "rb") as handle:
        if handle.read(3) != b"\x6c\x1b\x01":
            raise ValueError("unsupported PLINK bed format: variant-major magic bytes expected")

        for begin in range(0, n_variant, block_size):
            width = min(block_size, n_variant - begin)
            raw = np.frombuffer(handle.read(bytes_per_variant * width), dtype=np.uint8)
            # 保持变异主序（行为变异）以便后续矩阵乘法使用连续内存
            dosage = lookup[raw.reshape(width, bytes_per_variant)]
            dosage = dosage.reshape(width, bytes_per_variant * 4)[:, :n_sample]

            observed = ~np.isnan(dosage)
            observed_count = observed.sum(axis=1)
            if (observed_count == 0).any():
                raise ValueError("a variant has no observed genotype after quality control")
            observed_sum = np.nansum(dosage, axis=1)
            observed_square = np.nansum(dosage * dosage, axis=1)

            # 缺失基因型按位点均值填充，填充后该位点的均值不变
            locus_mean = observed_sum / observed_count
            dosage = np.where(observed, dosage, locus_mean[:, None])
            total_square = observed_square + (n_sample - observed_count) * locus_mean ** 2
            centred_square = total_square - n_sample * locus_mean ** 2

            projection = np.ascontiguousarray((dosage @ stacked).T)
            projection -= np.outer(stacked_column_sum, locus_mean)

            index = slice(begin, begin + width)
            allele_frequency[index] = locus_mean / 2.0
            call_rate[index] = observed_count / n_sample

            for variable in variables:
                item = prepared[variable]
                moment = projection[slices[variable], :]
                coefficient = item["ridge_inverse"] @ moment
                residual = (centred_square
                            - 2.0 * np.einsum("ij,ij->j", coefficient, moment)
                            + np.einsum("ij,ij->j", coefficient, item["gram"] @ coefficient))
                degrees = item["degrees_of_freedom"]
                # 方差为零的变异统计量无定义，直接写成缺失
                sigma2 = np.where(centred_square > 0,
                                  np.maximum(residual, 0.0), np.nan) / degrees
                effect = coefficient[0, :]
                error = np.sqrt(item["leverage"] * sigma2)
                statistic = effect / error

                # 反解 GWAS 方向（环境变量随等位基因剂量变化）的效应量与标准误
                sum_xx = item["environment_residual_sum_of_squares"]
                sum_yy = degrees * sigma2 + effect ** 2 * sum_xx
                effect_reverse = effect * sum_xx / sum_yy
                error_reverse = np.sqrt(
                    np.maximum(sum_xx * (1.0 - effect_reverse * effect), 0.0)
                    / (degrees * sum_yy))

                beta[variable][index] = effect
                standard_error[variable][index] = error
                beta_reverse[variable][index] = effect_reverse
                standard_error_reverse[variable][index] = error_reverse
                partial_correlation[variable][index] = statistic / np.sqrt(
                    statistic ** 2 + degrees)
                score[variable][index] = statistic
                pvalue[variable][index] = 2.0 * stats.t.sf(np.abs(statistic), df=degrees)

            log.info("%d / %d variants", begin + width, n_variant)

    minor_allele_frequency = np.minimum(allele_frequency, 1.0 - allele_frequency)
    Path(npz_out).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        npz_out,
        # 字符串统一存为定宽 Unicode，读取时不依赖 pickle
        variables=np.asarray(variables, dtype="U"),
        chromosome=np.asarray(bim["chromosome"], dtype="U"),
        variant_id=np.asarray(bim["variant_id"], dtype="U"),
        position=bim["position"].to_numpy(dtype=np.int64),
        alternate_allele=np.asarray(bim["allele_1"], dtype="U"),
        reference_allele=np.asarray(bim["allele_2"], dtype="U"),
        minor_allele_frequency=minor_allele_frequency,
        call_rate=call_rate,
        degrees_of_freedom=np.array([prepared[v]["degrees_of_freedom"] for v in variables]),
        beta=np.column_stack([beta[v] for v in variables]),
        standard_error=np.column_stack([standard_error[v] for v in variables]),
        beta_reverse=np.column_stack([beta_reverse[v] for v in variables]),
        standard_error_reverse=np.column_stack([standard_error_reverse[v] for v in variables]),
        partial_correlation=np.column_stack([partial_correlation[v] for v in variables]),
        score=np.column_stack([score[v] for v in variables]),
        pvalue=np.column_stack([pvalue[v] for v in variables]),
    )
    log.info("wrote %d variants x %d environmental variables", n_variant, len(variables))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--region-genotype", required=True)
    p.add_argument("--environment-matrix", required=True)
    p.add_argument("--latent-factor-dir", required=True)
    p.add_argument("--estimates", required=True)
    p.add_argument("--block-size", required=True, type=int)
    p.add_argument("--npz-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
