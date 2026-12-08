#!/usr/bin/env python3
"""用上游的全基因组膨胀因子校准区域内的检验统计量，并判定显著性。

校准方式与 lfmm 官方 calibrate = "gif" 一致：校准 p 值由 score^2 / gif 在自由度为一的
卡方分布上取上尾概率。膨胀因子取全基因组检验统计量平方的中位数，Benjamini-Hochberg
的分母是全基因组的变异数，二者都无法在一个窗口内重算，因此由上游估计量提供：
一个变异在全基因组错误发现率低于 0.05 的条件，等价于它的校准 p 值不超过上游给出的
错误发现率截断值。

示例：
    python 4-1-calibrate_associations.py --npz temp/3-association/region.association.npz \
        --estimates input/05-upstream_estimates.tsv --genome-wide-threshold 5e-8 \
        --region-window 250000 \
        --association-out output/result/4-calibration/4-1-region_association.tsv.gz \
        --significant-out output/result/4-calibration/4-2-significant_associations.tsv \
        --summary-out output/result/4-calibration/4-3-calibration_summary.tsv \
        --region-out temp/4-calibration/candidate_regions.tsv
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

log = logging.getLogger(__name__)

_COLUMN_ORDER = [
    "variable", "chromosome", "position", "variant_id",
    "reference_allele", "alternate_allele", "minor_allele_frequency", "degrees_of_freedom",
    "effect_size_on_allele_dosage", "standard_error_on_allele_dosage",
    "effect_size_on_environment", "standard_error_on_environment",
    "partial_correlation", "test_statistic",
    "unadjusted_p_value", "calibrated_p_value",
]


def run(npz: str, estimates: str, genome_wide_threshold: float, region_window: int,
        association_out: str, significant_out: str, summary_out: str, region_out: str) -> int:
    data = np.load(npz, allow_pickle=False)
    variables = [str(v) for v in data["variables"]]
    n_variant = len(data["position"])

    estimate_table = pd.read_csv(estimates, sep="\t")
    lookup = {(r["variable"], r["quantity"]): r["value"]
              for _, r in estimate_table.iterrows()}

    base = pd.DataFrame({
        "chromosome": pd.to_numeric(data["chromosome"].astype(str)).astype(np.int64),
        "position": data["position"].astype(np.int64),
        "variant_id": data["variant_id"].astype(str),
        "reference_allele": data["reference_allele"].astype(str),
        "alternate_allele": data["alternate_allele"].astype(str),
        "minor_allele_frequency": data["minor_allele_frequency"],
    })

    chi_median = stats.chi2.ppf(0.5, df=1)
    frames, significant_frames, summary_rows = [], [], []

    for column, variable in enumerate(variables):
        for quantity in ("genomic inflation factor",
                         "largest calibrated p value passing the false discovery rate threshold",
                         "number of variants tested genome wide"):
            if (variable, quantity) not in lookup:
                raise ValueError(f"the upstream estimates lack '{quantity}' for {variable}")
        inflation = float(lookup[(variable, "genomic inflation factor")])
        fdr_cut = float(lookup[
            (variable, "largest calibrated p value passing the false discovery rate threshold")])
        genome_wide_variants = int(float(lookup[
            (variable, "number of variants tested genome wide")]))

        statistic = data["score"][:, column]
        calibrated = stats.chi2.sf(statistic ** 2 / inflation, df=1)

        frame = base.copy()
        frame.insert(0, "variable", variable)
        frame["degrees_of_freedom"] = data["degrees_of_freedom"][column]
        frame["effect_size_on_allele_dosage"] = data["beta"][:, column]
        frame["standard_error_on_allele_dosage"] = data["standard_error"][:, column]
        frame["effect_size_on_environment"] = data["beta_reverse"][:, column]
        frame["standard_error_on_environment"] = data["standard_error_reverse"][:, column]
        frame["partial_correlation"] = data["partial_correlation"][:, column]
        frame["test_statistic"] = statistic
        frame["unadjusted_p_value"] = data["pvalue"][:, column]
        frame["calibrated_p_value"] = calibrated
        frame = frame[_COLUMN_ORDER]

        # 错误发现率的判定直接用上游的全基因组截断值，不在窗口内重做多重检验校正
        passes_fdr = calibrated <= fdr_cut
        passes_threshold = calibrated < genome_wide_threshold
        frame["passes_false_discovery_rate_threshold"] = passes_fdr
        frame["passes_genome_wide_threshold"] = passes_threshold
        frames.append(frame)
        significant_frames.append(frame.loc[passes_fdr | passes_threshold])

        summary_rows.extend([
            {"variable": variable, "metric": "genomic inflation factor applied",
             "value": inflation},
            {"variable": variable, "metric": "number of variants in the window",
             "value": n_variant},
            {"variable": variable, "metric": "number of variants tested genome wide",
             "value": genome_wide_variants},
            {"variable": variable,
             "metric": "largest calibrated p-value passing the false discovery rate threshold",
             "value": fdr_cut},
            {"variable": variable,
             "metric": "number of variants below the false discovery rate threshold",
             "value": int(passes_fdr.sum())},
            {"variable": variable, "metric": "number of variants below the genome-wide threshold",
             "value": int(passes_threshold.sum())},
            {"variable": variable, "metric": "smallest calibrated p-value",
             "value": float(np.nanmin(calibrated))},
        ])
        log.info("%s: inflation factor %.4f, %d variants below the false discovery rate "
                 "threshold", variable, inflation, int(passes_fdr.sum()))

    association = pd.concat(frames, ignore_index=True)
    Path(association_out).parent.mkdir(parents=True, exist_ok=True)
    association.to_csv(association_out, sep="\t", index=False, compression="gzip")

    significant = pd.concat(significant_frames, ignore_index=True).sort_values(
        ["variable", "calibrated_p_value"])
    significant.to_csv(significant_out, sep="\t", index=False)

    pd.DataFrame(summary_rows).to_csv(summary_out, sep="\t", index=False)

    #* =====候选区域=====
    # 同一染色体上间距不超过设定窗口的显著变异合并为一个区域，区域内 p 值最小者为先导变异
    region_rows = []
    for (variable, chromosome), group in significant.groupby(["variable", "chromosome"],
                                                             sort=True):
        group = group.sort_values("position")
        break_point = (group["position"].diff() > region_window).cumsum()
        for _, block in group.groupby(break_point):
            lead = block.loc[block["calibrated_p_value"].idxmin()]
            region_rows.append({
                "variable": variable,
                "chromosome": int(chromosome),
                "region_start": int(block["position"].min()),
                "region_end": int(block["position"].max()),
                "region_size_in_base_pairs":
                    int(block["position"].max() - block["position"].min() + 1),
                "number_of_significant_variants": len(block),
                "lead_variant_id": lead["variant_id"],
                "lead_variant_position": int(lead["position"]),
                "lead_minor_allele_frequency": float(lead["minor_allele_frequency"]),
                "lead_effect_size_on_allele_dosage":
                    float(lead["effect_size_on_allele_dosage"]),
                "lead_effect_size_on_environment": float(lead["effect_size_on_environment"]),
                "lead_standard_error_on_environment":
                    float(lead["standard_error_on_environment"]),
                "lead_partial_correlation": float(lead["partial_correlation"]),
                "lead_test_statistic": float(lead["test_statistic"]),
                "lead_calibrated_p_value": float(lead["calibrated_p_value"]),
            })
    Path(region_out).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(region_rows).to_csv(region_out, sep="\t", index=False)

    log.info("variants=%d variables=%d significant rows=%d candidate regions=%d",
             n_variant, len(variables), len(significant), len(region_rows))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--npz", required=True)
    p.add_argument("--estimates", required=True)
    p.add_argument("--genome-wide-threshold", required=True, type=float)
    p.add_argument("--region-window", required=True, type=int)
    p.add_argument("--association-out", required=True)
    p.add_argument("--significant-out", required=True)
    p.add_argument("--summary-out", required=True)
    p.add_argument("--region-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
