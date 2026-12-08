#!/usr/bin/env python3
"""构建与基因型严格对齐的环境变量矩阵。

逐样本环境变量直接取自总表；环境主成分由总表中的距离矩阵经经典多维标度反解
（欧氏距离矩阵可唯一还原主成分坐标，故不重新做一次主成分分析）；全部变量按
Z 分数标准化，并按基因型文件的样本顺序输出。主成分先在全部样本上反解，再取
最终样本集，以保证主成分的定义与上游全基因组扫描完全一致。

示例：
    python 1-1-build_environment.py \
        --environment-table input/01-environment_source_table.xlsx \
        --sample-order input/02-region_genotype.fam \
        --sheet-main 总表 --sheet-distance PCA距离 \
        --variables "Elevation Longitude Latitude Temperature Radiation Precipitation" \
        --component-prefix "Environmental PC" --component-minimum-variance 0.01 \
        --matrix-out temp/1-environment/environment_matrix.tsv \
        --site-out temp/1-environment/sample_site.tsv \
        --long-out output/result/1-environment/1-1-environment_variables.tsv \
        --component-out output/result/1-environment/1-2-environmental_pc_summary.tsv
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def recover_component_scores(distance: np.ndarray, minimum_variance: float):
    """经典多维标度：由欧氏距离矩阵还原主成分得分与各轴的方差贡献。

    只保留方差贡献达到 minimum_variance 的轴；其余轴的特征值源自距离矩阵存储时的
    四舍五入，属数值噪声，不构成真实的环境梯度。
    """
    n = distance.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centering @ (distance ** 2) @ centering
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]

    positive_total = eigenvalues[eigenvalues > 0].sum()
    n_axis = int((eigenvalues / positive_total >= minimum_variance).sum())
    if n_axis < 1:
        raise ValueError("the distance matrix carries no interpretable principal component axis")
    scores = eigenvectors[:, :n_axis] * np.sqrt(eigenvalues[:n_axis])
    explained = eigenvalues[:n_axis] / positive_total

    # 还原误差是这一步唯一的质量指标：误差大意味着距离矩阵不是欧氏的
    reconstructed = np.sqrt(np.maximum(
        ((scores[:, None, :] - scores[None, :, :]) ** 2).sum(axis=2), 0.0))
    maximum_error = float(np.abs(reconstructed - distance).max())
    return scores, eigenvalues[:n_axis], explained, maximum_error


def run(environment_table: str, sample_order: str, sheet_main: str, sheet_distance: str,
        variables: str, component_prefix: str, component_minimum_variance: float,
        matrix_out: str, site_out: str, long_out: str, component_out: str) -> int:
    variable_list = variables.split()

    main = pd.read_excel(environment_table, sheet_name=sheet_main)
    main["ID"] = main["ID"].astype(str)
    missing = set(variable_list) - set(main.columns)
    if missing:
        raise ValueError(f"the environment table lacks columns: {sorted(missing)}")

    fam = pd.read_csv(sample_order, sep=r"\s+", header=None, dtype=str)
    order = fam.iloc[:, 1].tolist()
    unknown = set(order) - set(main["ID"])
    if unknown:
        raise ValueError(f"{len(unknown)} genotyped individuals are absent from the "
                         "environment table")

    distance = pd.read_excel(environment_table, sheet_name=sheet_distance, index_col=0)
    distance.index = distance.index.astype(str)
    distance.columns = distance.columns.astype(str)
    if set(order) - set(distance.index):
        raise ValueError("genotyped individuals are absent from the distance matrix")

    #* =====由距离矩阵反解环境主成分=====
    identifiers = main["ID"].tolist()
    scores, eigenvalues, explained, maximum_error = recover_component_scores(
        distance.loc[identifiers, identifiers].to_numpy(dtype=float),
        float(component_minimum_variance))
    component_names = [f"{component_prefix}{i + 1}" for i in range(scores.shape[1])]
    components = pd.DataFrame(scores, index=identifiers, columns=component_names)

    #* =====标准化并按基因型顺序排列=====
    # 均值与标准差都在最终样本集上计算，使每个变量的 Z 分数均值为零、方差为一
    observed = main.set_index("ID")[variable_list].join(components).loc[order]
    standardised = (observed - observed.mean()) / observed.std(ddof=1)

    Path(matrix_out).parent.mkdir(parents=True, exist_ok=True)
    standardised.reset_index(names="sample_id").to_csv(matrix_out, sep="\t", index=False)

    long = pd.concat([
        observed.reset_index(names="sample_id").melt(
            id_vars="sample_id", var_name="variable", value_name="value").assign(scale="observed"),
        standardised.reset_index(names="sample_id").melt(
            id_vars="sample_id", var_name="variable", value_name="value").assign(
            scale="standardised"),
    ], ignore_index=True)
    Path(long_out).parent.mkdir(parents=True, exist_ok=True)
    long.to_csv(long_out, sep="\t", index=False)

    #* =====主成分摘要=====
    loadings = pd.DataFrame(
        {name: [np.corrcoef(components.loc[identifiers, name],
                            main.set_index("ID").loc[identifiers, v])[0, 1]
                for v in variable_list] for name in component_names}, index=variable_list)
    summary = pd.concat([
        pd.DataFrame({"component": component_names, "metric": "eigenvalue",
                      "reference": "", "value": eigenvalues}),
        pd.DataFrame({"component": component_names,
                      "metric": "proportion of variance explained",
                      "reference": "", "value": explained}),
        loadings.reset_index(names="reference").melt(
            id_vars="reference", var_name="component", value_name="value").assign(
            metric="correlation with environmental variable"),
        pd.DataFrame({"component": ["all"],
                      "metric": "maximum distance reconstruction error",
                      "reference": [""], "value": [maximum_error]}),
    ], ignore_index=True)[["component", "metric", "reference", "value"]]
    Path(component_out).parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(component_out, sep="\t", index=False)

    #* =====采样地点=====
    # 地点由经纬度唯一确定，供逐地点剔除的敏感性分析与作图分组使用
    coordinate = main.set_index("ID").loc[order, ["Latitude", "Longitude"]]
    key = (coordinate["Latitude"].round(6).astype(str) + "_"
           + coordinate["Longitude"].round(6).astype(str))
    rank = {value: index + 1 for index, value in enumerate(sorted(key.unique()))}
    sites = pd.DataFrame({
        "sample_id": order,
        "sampling_site": [f"site {rank[value]:02d}" for value in key],
        "latitude": coordinate["Latitude"].to_numpy(),
        "longitude": coordinate["Longitude"].to_numpy(),
    })
    Path(site_out).parent.mkdir(parents=True, exist_ok=True)
    sites.to_csv(site_out, sep="\t", index=False)

    log.info("individuals=%d variables=%d principal components=%d sampling sites=%d",
             len(order), len(variable_list), len(component_names),
             sites["sampling_site"].nunique())
    log.info("maximum distance reconstruction error %.4g", maximum_error)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--environment-table", required=True)
    p.add_argument("--sample-order", required=True)
    p.add_argument("--sheet-main", required=True)
    p.add_argument("--sheet-distance", required=True)
    p.add_argument("--variables", required=True)
    p.add_argument("--component-prefix", required=True)
    p.add_argument("--component-minimum-variance", required=True, type=float)
    p.add_argument("--matrix-out", required=True)
    p.add_argument("--site-out", required=True)
    p.add_argument("--long-out", required=True)
    p.add_argument("--component-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
