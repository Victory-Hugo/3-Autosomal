#!/usr/bin/env python3
"""比对分块关联检验与 lfmm 官方 lfmm_test() 的结果，输出一致性核查表。

相对差超过容许上限即抛出异常，使这一步可以直接当作验收关卡。

示例：
    python 3-3-check_implementation.py --npz temp/3-association/region.association.npz \
        --reference temp/3-association/region.reference.tsv --tolerance 1e-6 \
        --table-out output/result/3-association/3-1-implementation_check.tsv
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def run(npz: str, reference: str, tolerance: float, table_out: str) -> int:
    data = np.load(npz, allow_pickle=False)
    variables = [str(v) for v in data["variables"]]
    variant_id = pd.Index([str(v) for v in data["variant_id"]])

    official = pd.read_csv(reference, sep="\t")
    official["variant_id"] = official["variant_id"].astype(str)

    rows = []
    for column, variable in enumerate(variables):
        subset = official.loc[official["variable"] == variable]
        if subset.empty:
            raise ValueError(f"the reference results lack the variable: {variable}")
        position = variant_id.get_indexer(subset["variant_id"])
        if (position < 0).any():
            raise ValueError(f"reference variants absent from the block results: {variable}")

        pairs = {
            "effect size on allele dosage": (
                data["beta"][position, column], subset["reference_beta"].to_numpy()),
            "test statistic": (
                data["score"][position, column], subset["reference_score"].to_numpy()),
            "unadjusted p value": (
                data["pvalue"][position, column], subset["reference_p_value"].to_numpy()),
        }
        for quantity, (block, expected) in pairs.items():
            scale = np.maximum(np.abs(expected), 1e-300)
            rows.append({
                "variable": variable,
                "quantity": quantity,
                "number_of_variants_compared": len(expected),
                "maximum_absolute_difference": float(np.abs(block - expected).max()),
                "maximum_relative_difference": float((np.abs(block - expected) / scale).max()),
                "pearson_correlation": float(np.corrcoef(block, expected)[0, 1]),
            })

    df = pd.DataFrame(rows)
    Path(table_out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(table_out, sep="\t", index=False)

    worst = float(df["maximum_relative_difference"].max())
    log.info("largest relative difference against the official implementation: %.3g", worst)
    if worst > tolerance:
        raise ValueError("the block implementation deviates from lfmm_test "
                         f"(relative difference {worst:.3g} above the tolerance {tolerance:.3g})")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--npz", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--tolerance", required=True, type=float)
    p.add_argument("--table-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
