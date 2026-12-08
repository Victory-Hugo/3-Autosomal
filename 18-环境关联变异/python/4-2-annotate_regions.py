#!/usr/bin/env python3
"""为候选区域标注蛋白编码基因。

区域两侧各外扩 flank 个碱基对后与基因区间求交；同时给出与先导变异距离最近的基因，
基因体内的先导变异距离记为零。

示例：
    python 4-2-annotate_regions.py --regions temp/4-calibration/candidate_regions.tsv \
        --genes input/06-region_protein_coding_genes.tsv --flank 100000 \
        --table-out output/result/4-calibration/4-4-candidate_regions.tsv
"""
import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def run(regions: str, genes: str, flank: int, table_out: str) -> int:
    region_table = pd.read_csv(regions, sep="\t")
    gene_table = pd.read_csv(genes, sep="\t")

    annotated = []
    for _, region in region_table.iterrows():
        same_chromosome = gene_table.loc[
            gene_table["chromosome"].astype(str) == str(region["chromosome"])]
        overlapping = same_chromosome.loc[
            (same_chromosome["gene_end"] >= region["region_start"] - flank)
            & (same_chromosome["gene_start"] <= region["region_end"] + flank)]

        lead = region["lead_variant_position"]
        distance = np.maximum.reduce([
            same_chromosome["gene_start"].to_numpy() - lead,
            lead - same_chromosome["gene_end"].to_numpy(),
            np.zeros(len(same_chromosome)),
        ]) if len(same_chromosome) else np.empty(0)

        row = region.to_dict()
        row["number_of_protein_coding_genes"] = len(overlapping)
        row["protein_coding_genes"] = ";".join(sorted(overlapping["gene_name"].astype(str)))
        if len(same_chromosome):
            nearest = int(np.argmin(distance))
            row["nearest_protein_coding_gene"] = str(
                same_chromosome["gene_name"].iloc[nearest])
            row["distance_to_the_nearest_gene_in_base_pairs"] = int(distance[nearest])
        else:
            row["nearest_protein_coding_gene"] = ""
            row["distance_to_the_nearest_gene_in_base_pairs"] = pd.NA
        annotated.append(row)

    df = pd.DataFrame(annotated)
    Path(table_out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(table_out, sep="\t", index=False)

    log.info("annotated %d candidate regions with %d protein coding genes available",
             len(df), len(gene_table))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--regions", required=True)
    p.add_argument("--genes", required=True)
    p.add_argument("--flank", required=True, type=int)
    p.add_argument("--table-out", required=True)
    return p


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    return run(**vars(build_parser().parse_args(argv)))


if __name__ == "__main__":
    raise SystemExit(main())
