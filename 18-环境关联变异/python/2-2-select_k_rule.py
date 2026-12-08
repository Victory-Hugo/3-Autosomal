#!/usr/bin/env python3
"""由交叉验证结果确定潜在因子数目。

默认使用一倍标准误规则：取平均预测误差落在最小值一个标准误之内的最小潜在因子数目。
当交叉验证曲线在较宽的区间内平坦、折间波动超过各 K 之间的差异时，直接取最小值会
选出过度参数化的模型，一倍标准误规则给出同样拟合水平下最简的选择。

示例：
    python 2-2-select_k_rule.py \
        --cross-validation output/result/2-latent_factor/2-1-latent_factor_cross_validation.tsv \
        --rule "one standard error" --k-out temp/2-latent_factor/selected_k.txt \
        --table-out output/result/2-latent_factor/2-3-latent_factor_selection.tsv
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def run(cross_validation: str, rule: str, k_out: str, table_out: str) -> int:
    folds = pd.read_csv(cross_validation, sep="\t")
    summary = folds.groupby("number_of_latent_factors")["value"].agg(
        mean_squared_prediction_error="mean",
        standard_deviation_across_folds="std",
        number_of_folds="count").reset_index()
    summary["standard_error_across_folds"] = (
        summary["standard_deviation_across_folds"] / np.sqrt(summary["number_of_folds"]))

    best = summary.loc[summary["mean_squared_prediction_error"].idxmin()]
    minimum_k = int(best["number_of_latent_factors"])
    tolerance = float(best["mean_squared_prediction_error"]
                      + best["standard_error_across_folds"])
    within = summary.loc[summary["mean_squared_prediction_error"] <= tolerance,
                         "number_of_latent_factors"]
    one_standard_error_k = int(within.min())

    if rule == "one standard error":
        selected = one_standard_error_k
    elif rule == "minimum":
        selected = minimum_k
    else:
        raise ValueError(f"unsupported selection rule: {rule}")

    summary["within_one_standard_error_of_the_minimum"] = (
        summary["mean_squared_prediction_error"] <= tolerance)
    summary["selected"] = summary["number_of_latent_factors"] == selected
    Path(table_out).parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(table_out, sep="\t", index=False)

    Path(k_out).parent.mkdir(parents=True, exist_ok=True)
    Path(k_out).write_text(f"{selected}\n")

    log.info("minimum at K=%d, one standard error rule gives K=%d, selected K=%d (rule: %s)",
             minimum_k, one_standard_error_k, selected, rule)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cross-validation", required=True)
    p.add_argument("--rule", required=True)
    p.add_argument("--k-out", required=True)
    p.add_argument("--table-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
