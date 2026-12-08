#!/usr/bin/env python3
"""把本案例的结果与原始项目在同一数据上的结果逐项比对。

比对三类量：环境变量矩阵、环境主成分摘要与变异级关联统计量。等位基因等字符串字段
要求完全相同，数值字段在绝对差与相对差都超过容许上限时才记为不一致。
另外报告本案例自行拟合的潜在因子与上游潜在因子之间的正交子空间夹角余弦，
这一项是诊断量而非一致性要求：本案例只在剪枝子集上拟合，不可能复现全基因组的拟合结果。

发现任何不一致即返回非零状态码，可直接当作验收关卡。

示例：
    python 6-1-compare_with_reference.py \
        --environment-variables output/result/1-environment/1-1-environment_variables.tsv \
        --component-summary output/result/1-environment/1-2-environmental_pc_summary.tsv \
        --association output/result/4-calibration/4-1-region_association.tsv.gz \
        --fitted-latent-dir temp/2-latent_factor/latent_factor \
        --upstream-latent-dir input/04-latent_factor \
        --reference-environment input/08-reference_environment_variables.tsv.gz \
        --reference-component input/09-reference_environmental_pc_summary.tsv \
        --reference-association input/07-reference_results_variant.tsv.gz \
        --absolute-tolerance 1e-8 --relative-tolerance 1e-6 \
        --report-out output/result/6-validation/6-1-validation_report.tsv \
        --disagreement-out output/result/6-validation/6-2-disagreements.tsv
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

_ASSOCIATION_NUMERIC = [
    "minor_allele_frequency", "degrees_of_freedom",
    "effect_size_on_allele_dosage", "standard_error_on_allele_dosage",
    "effect_size_on_environment", "standard_error_on_environment",
    "partial_correlation", "test_statistic",
    "unadjusted_p_value", "calibrated_p_value",
]
_ASSOCIATION_TEXT = ["reference_allele", "alternate_allele"]


def _compare_numeric(comparison, quantity, produced, expected,
                     absolute_tolerance, relative_tolerance, keys):
    """逐元素比较两列数值，返回报告行与不一致明细。"""
    produced = np.asarray(produced, dtype=float)
    expected = np.asarray(expected, dtype=float)
    both_missing = np.isnan(produced) & np.isnan(expected)
    absolute = np.abs(produced - expected)
    relative = absolute / np.maximum(np.abs(expected), 1e-300)
    agrees = both_missing | (absolute <= absolute_tolerance) | (relative <= relative_tolerance)

    finite = ~both_missing & np.isfinite(absolute)
    row = {
        "comparison": comparison,
        "quantity": quantity,
        "number_of_entries_compared": int(len(produced)),
        "number_in_agreement": int(agrees.sum()),
        "maximum_absolute_difference": float(absolute[finite].max()) if finite.any() else 0.0,
        "maximum_relative_difference": float(relative[finite].max()) if finite.any() else 0.0,
        "verdict": "consistent" if bool(agrees.all()) else "inconsistent",
    }
    detail = pd.DataFrame({
        "comparison": comparison, "quantity": quantity,
        "key": np.asarray(keys, dtype=object)[~agrees],
        "value_of_this_case": produced[~agrees],
        "value_of_the_original_project": expected[~agrees],
        "absolute_difference": absolute[~agrees],
        "relative_difference": relative[~agrees],
    })
    return row, detail


def _compare_text(comparison, quantity, produced, expected, keys):
    produced = np.asarray(produced, dtype=object)
    expected = np.asarray(expected, dtype=object)
    agrees = produced == expected
    row = {
        "comparison": comparison, "quantity": quantity,
        "number_of_entries_compared": int(len(produced)),
        "number_in_agreement": int(agrees.sum()),
        "maximum_absolute_difference": 0.0, "maximum_relative_difference": 0.0,
        "verdict": "consistent" if bool(agrees.all()) else "inconsistent",
    }
    detail = pd.DataFrame({
        "comparison": comparison, "quantity": quantity,
        "key": np.asarray(keys, dtype=object)[~agrees],
        "value_of_this_case": produced[~agrees],
        "value_of_the_original_project": expected[~agrees],
        "absolute_difference": np.nan, "relative_difference": np.nan,
    })
    return row, detail


def run(environment_variables: str, component_summary: str, association: str,
        fitted_latent_dir: str, upstream_latent_dir: str,
        reference_environment: str, reference_component: str, reference_association: str,
        absolute_tolerance: float, relative_tolerance: float,
        report_out: str, disagreement_out: str) -> int:
    rows, details = [], []

    #* =====环境变量矩阵=====
    produced = pd.read_csv(environment_variables, sep="\t")
    expected = pd.read_csv(reference_environment, sep="\t")
    keys = ["sample_id", "variable", "scale"]
    merged = produced.merge(expected, on=keys, suffixes=("_produced", "_expected"),
                            validate="one_to_one")
    if len(merged) != len(expected):
        raise ValueError("the environmental variable tables do not cover the same entries")
    label = merged[keys].agg(" | ".join, axis=1)
    row, detail = _compare_numeric("environmental variables", "value",
                                   merged["value_produced"], merged["value_expected"],
                                   absolute_tolerance, relative_tolerance, label)
    rows.append(row)
    details.append(detail)

    #* =====环境主成分摘要=====
    produced = pd.read_csv(component_summary, sep="\t").fillna({"reference": ""})
    expected = pd.read_csv(reference_component, sep="\t").fillna({"reference": ""})
    keys = ["component", "metric", "reference"]
    merged = produced.merge(expected, on=keys, suffixes=("_produced", "_expected"),
                            validate="one_to_one")
    if len(merged) != len(expected):
        raise ValueError("the principal component summaries do not cover the same entries")
    label = merged[keys].astype(str).agg(" | ".join, axis=1)
    row, detail = _compare_numeric("environmental principal components", "value",
                                   merged["value_produced"], merged["value_expected"],
                                   absolute_tolerance, relative_tolerance, label)
    rows.append(row)
    details.append(detail)

    #* =====变异级关联统计量=====
    produced = pd.read_csv(association, sep="\t")
    expected = pd.read_csv(reference_association, sep="\t")
    keys = ["variable", "variant_id"]
    merged = produced.merge(expected, on=keys, suffixes=("_produced", "_expected"),
                            validate="one_to_one")
    if len(merged) != len(expected):
        raise ValueError("the association tables do not cover the same variants")
    label = merged[keys].agg(" | ".join, axis=1)
    for quantity in _ASSOCIATION_NUMERIC:
        row, detail = _compare_numeric(
            "variant level association statistics", quantity.replace("_", " "),
            merged[f"{quantity}_produced"], merged[f"{quantity}_expected"],
            absolute_tolerance, relative_tolerance, label)
        rows.append(row)
        details.append(detail)
    for quantity in _ASSOCIATION_TEXT:
        row, detail = _compare_text(
            "variant level association statistics", quantity.replace("_", " "),
            merged[f"{quantity}_produced"], merged[f"{quantity}_expected"], label)
        rows.append(row)
        details.append(detail)

    #* =====潜在因子子空间的诊断=====
    # 两组潜在因子张成的子空间之间的夹角余弦：取值接近一说明捕捉到同一群体结构
    for path in sorted(Path(upstream_latent_dir).glob("latent_factor.*.tsv")):
        fitted_path = Path(fitted_latent_dir) / path.name
        if not fitted_path.is_file():
            continue
        upstream = pd.read_csv(path, sep="\t").drop(columns="sample_id").to_numpy(dtype=float)
        fitted = pd.read_csv(fitted_path, sep="\t").drop(
            columns="sample_id").to_numpy(dtype=float)
        left = np.linalg.qr(upstream - upstream.mean(axis=0))[0]
        right = np.linalg.qr(fitted - fitted.mean(axis=0))[0]
        cosines = np.linalg.svd(left.T @ right, compute_uv=False)
        rows.append({
            "comparison": "latent factor subspace",
            "quantity": f"{path.stem.replace('latent_factor.', '').replace('_', ' ')}: "
                        "cosine of the principal angles",
            "number_of_entries_compared": int(len(cosines)),
            "number_in_agreement": int((cosines > 0.9).sum()),
            "largest_cosine_of_the_principal_angles": float(cosines.max()),
            "smallest_cosine_of_the_principal_angles": float(cosines.min()),
            "verdict": "diagnostic",
        })

    report = pd.DataFrame(rows)
    Path(report_out).parent.mkdir(parents=True, exist_ok=True)
    report.to_csv(report_out, sep="\t", index=False)

    disagreement = pd.concat(details, ignore_index=True)
    disagreement.to_csv(disagreement_out, sep="\t", index=False)

    checked = report.loc[report["verdict"] != "diagnostic"]
    log.info("compared %d values across %d quantities",
             int(checked["number_of_entries_compared"].sum()), len(checked))
    log.info("largest absolute difference %.3g, largest relative difference %.3g",
             float(checked["maximum_absolute_difference"].max()),
             float(checked["maximum_relative_difference"].max()))
    if len(disagreement):
        log.error("%d values disagree with the original project; see %s",
                  len(disagreement), disagreement_out)
        return 1
    log.info("every comparison is consistent with the original project")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--environment-variables", required=True)
    p.add_argument("--component-summary", required=True)
    p.add_argument("--association", required=True)
    p.add_argument("--fitted-latent-dir", required=True)
    p.add_argument("--upstream-latent-dir", required=True)
    p.add_argument("--reference-environment", required=True)
    p.add_argument("--reference-component", required=True)
    p.add_argument("--reference-association", required=True)
    p.add_argument("--absolute-tolerance", required=True, type=float)
    p.add_argument("--relative-tolerance", required=True, type=float)
    p.add_argument("--report-out", required=True)
    p.add_argument("--disagreement-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
