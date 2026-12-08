#!/usr/bin/env python3
"""把最小复现案例的结果与原始项目同一案例的结果逐项比较。

区域级指标按外部表型与名称一一对应；变异级指标再按变异标识对齐后逐个比较。数值用
相对容差与绝对容差共同判定，文本与逻辑值要求完全相同。任何一项不一致都会写入差异
明细并以非零状态码结束，因此这一步可以直接作为流程的验收关卡。

示例：
    python 5-1-compare_with_reference.py \
        --finemapping-variants finemapping_variants.tsv \
        --finemapping-region region_summary.tsv \
        --colocalization-summary colocalization_summary.tsv \
        --colocalization-variants colocalization_variants.tsv \
        --harmonisation harmonisation_quality_control.tsv \
        --susie-credible-sets susie_credible_sets.tsv \
        --reference-region reference_results_region.tsv \
        --reference-variant reference_results_variant.tsv.gz \
        --report-out validation_report.tsv --difference-out disagreements.tsv
"""
import argparse
import logging
import math
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)

#* 参考结果中的分析名称到本案例结果文件的对应关系
REGION_SOURCE = {"single causal variant fine mapping": "finemapping_region",
                 "colocalisation": "colocalization_summary",
                 "allele harmonisation": "harmonisation"}
VARIANT_SOURCE = {"single causal variant fine mapping": "finemapping_variants",
                  "colocalisation": "colocalization_variants"}


def select_rows(table, trait):
    """参考结果给出外部表型时只取该表型的行，否则取整张表。"""
    if isinstance(trait, str) and trait and "trait_id" in table.columns:
        return table[table["trait_id"] == trait].reset_index(drop=True)
    return table


def as_number(text):
    """能转换成有限浮点数就返回浮点数，否则返回 None。"""
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def agree(reference, obtained, relative_tolerance: float, absolute_tolerance: float):
    """返回是否一致、绝对差与相对差；文本与逻辑值按去空格后的字符串比较。"""
    left, right = as_number(reference), as_number(obtained)
    if left is None or right is None:
        same = str(reference).strip().upper() == str(obtained).strip().upper()
        return same, float("nan"), float("nan")
    absolute = abs(left - right)
    scale = max(abs(left), abs(right))
    relative = absolute / scale if scale > 0 else 0.0
    return (absolute <= absolute_tolerance or relative <= relative_tolerance,
            absolute, relative)


def run(finemapping_variants: str, finemapping_region: str, colocalization_summary: str,
        colocalization_variants: str, harmonisation: str, susie_credible_sets: str,
        reference_region: str, reference_variant: str, report_out: str,
        difference_out: str, relative_tolerance: float = 1e-6,
        absolute_tolerance: float = 1e-9) -> int:
    obtained = {name: pd.read_csv(path, sep="\t", dtype=str)
                for name, path in (("finemapping_variants", finemapping_variants),
                                   ("finemapping_region", finemapping_region),
                                   ("colocalization_summary", colocalization_summary),
                                   ("colocalization_variants", colocalization_variants),
                                   ("harmonisation", harmonisation))}
    susie = pd.read_csv(susie_credible_sets, sep="\t")
    region_reference = pd.read_csv(reference_region, sep="\t", dtype=str)
    variant_reference = pd.read_csv(reference_variant, sep="\t", dtype=str)

    report, differences = [], []

    #* 区域级：参考结果的每个指标在本案例同一外部表型的同名列里取值
    for (analysis, trait), group in region_reference.groupby(["analysis", "trait_id"],
                                                             sort=False, dropna=False):
        table = select_rows(obtained[REGION_SOURCE[analysis]], trait)
        checked = disagreeing = 0
        largest_absolute = largest_relative = 0.0
        for _, row in group.iterrows():
            metric = row["metric"]
            checked += 1
            if metric not in table.columns or not len(table):
                disagreeing += 1
                differences.append({"comparison": "region level", "analysis": analysis,
                                    "trait_id": trait, "metric": metric, "variant_id": "",
                                    "reference_value": row["value"],
                                    "obtained_value": "the value is absent"})
                continue
            same, absolute, relative = agree(row["value"], table[metric].iloc[0],
                                             relative_tolerance, absolute_tolerance)
            if math.isfinite(absolute):
                largest_absolute = max(largest_absolute, absolute)
                largest_relative = max(largest_relative, relative)
            if not same:
                disagreeing += 1
                differences.append({"comparison": "region level", "analysis": analysis,
                                    "trait_id": trait, "metric": metric, "variant_id": "",
                                    "reference_value": row["value"],
                                    "obtained_value": table[metric].iloc[0]})
        report.append({"comparison": "region level", "analysis": analysis,
                       "trait_id": trait, "metric": "all region level metrics",
                       "number_of_items_compared": checked,
                       "number_in_agreement": checked - disagreeing,
                       "number_disagreeing": disagreeing,
                       "largest_absolute_difference": largest_absolute,
                       "largest_relative_difference": largest_relative,
                       "verdict": "identical" if disagreeing == 0 else "different"})

    #* 变异级：先核对变异数量与等位基因，再逐个指标比较
    for (analysis, trait), group in variant_reference.groupby(["analysis", "trait_id"],
                                                              sort=False, dropna=False):
        table = select_rows(obtained[VARIANT_SOURCE[analysis]], trait).set_index("variant_id")
        reference_variants = group["variant_id"].unique()
        shared = [name for name in reference_variants if name in table.index]
        report.append({"comparison": "variant level", "analysis": analysis,
                       "trait_id": trait, "metric": "number of variants",
                       "number_of_items_compared": len(reference_variants),
                       "number_in_agreement": len(shared),
                       "number_disagreeing": len(reference_variants) - len(shared),
                       "largest_absolute_difference": 0.0,
                       "largest_relative_difference": 0.0,
                       "verdict": ("identical" if len(shared) == len(reference_variants)
                                   and len(table) == len(reference_variants)
                                   else "different")})
        allele = group.drop_duplicates("variant_id").set_index("variant_id")
        mismatching = [name for name in shared
                       if (allele.loc[name, "reference_allele"],
                           allele.loc[name, "alternate_allele"]) !=
                       (table.loc[name, "reference_allele"],
                        table.loc[name, "alternate_allele"])]
        for name in mismatching:
            differences.append({"comparison": "variant level", "analysis": analysis,
                                "trait_id": trait, "metric": "alleles", "variant_id": name,
                                "reference_value": "/".join(allele.loc[name, [
                                    "reference_allele", "alternate_allele"]]),
                                "obtained_value": "/".join(table.loc[name, [
                                    "reference_allele", "alternate_allele"]])})
        report.append({"comparison": "variant level", "analysis": analysis,
                       "trait_id": trait, "metric": "reference and alternate alleles",
                       "number_of_items_compared": len(shared),
                       "number_in_agreement": len(shared) - len(mismatching),
                       "number_disagreeing": len(mismatching),
                       "largest_absolute_difference": 0.0,
                       "largest_relative_difference": 0.0,
                       "verdict": "identical" if not mismatching else "different"})

        for metric, items in group.groupby("metric", sort=False):
            checked = disagreeing = 0
            largest_absolute = largest_relative = 0.0
            for _, row in items.iterrows():
                name = row["variant_id"]
                if name not in table.index or metric not in table.columns:
                    continue
                same, absolute, relative = agree(row["value"], table.loc[name, metric],
                                                 relative_tolerance, absolute_tolerance)
                checked += 1
                if math.isfinite(absolute):
                    largest_absolute = max(largest_absolute, absolute)
                    largest_relative = max(largest_relative, relative)
                if not same:
                    disagreeing += 1
                    if len(differences) < 1000:
                        differences.append({"comparison": "variant level",
                                            "analysis": analysis, "trait_id": trait,
                                            "metric": metric, "variant_id": name,
                                            "reference_value": row["value"],
                                            "obtained_value": table.loc[name, metric]})
            report.append({"comparison": "variant level", "analysis": analysis,
                           "trait_id": trait, "metric": metric,
                           "number_of_items_compared": checked,
                           "number_in_agreement": checked - disagreeing,
                           "number_disagreeing": disagreeing,
                           "largest_absolute_difference": largest_absolute,
                           "largest_relative_difference": largest_relative,
                           "verdict": "identical" if disagreeing == 0 else "different"})

    #* 多因果变异分析在原始项目的这一区域上没有数值结果，只报告本案例得到的信号
    for _, row in susie.iterrows():
        report.append({"comparison": "multiple causal variant fine mapping",
                       "analysis": "sum of single effects model", "trait_id": "",
                       "metric": (f"credible set {row['credible_set_index']}: "
                                  f"{int(row['credible_set_size'])} variants, "
                                  f"leading variant {row['leading_variant']}"),
                       "number_of_items_compared": 0, "number_in_agreement": 0,
                       "number_disagreeing": 0,
                       "largest_absolute_difference": float("nan"),
                       "largest_relative_difference": float("nan"),
                       "verdict": "no reference value in the original project"})

    Path(report_out).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(report).to_csv(report_out, sep="\t", index=False)
    frame = pd.DataFrame(differences, columns=["comparison", "analysis", "trait_id",
                                               "metric", "variant_id", "reference_value",
                                               "obtained_value"])
    Path(difference_out).parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(difference_out, sep="\t", index=False)

    disagreeing_total = int(sum(item["number_disagreeing"] for item in report))
    compared_total = int(sum(item["number_of_items_compared"] for item in report))
    log.info("%d values compared, %d disagree", compared_total, disagreeing_total)
    return 0 if disagreeing_total == 0 else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("finemapping-variants", "finemapping-region", "colocalization-summary",
                 "colocalization-variants", "harmonisation", "susie-credible-sets",
                 "reference-region", "reference-variant", "report-out", "difference-out"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--relative-tolerance", type=float, default=1e-6)
    p.add_argument("--absolute-tolerance", type=float, default=1e-9)
    return p


def main(argv=None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
