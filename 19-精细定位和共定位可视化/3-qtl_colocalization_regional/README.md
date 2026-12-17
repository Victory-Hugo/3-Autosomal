# 单细胞 QTL（eQTL / caQTL）共定位区域关联图

环境 PC1 关联与 CIMA 单细胞 cis-QTL 的共定位：EGLN1 位点为 EXOC8 eQTL（CD4 Treg FOXP3），EPAS1 位点为 ATAC 峰 chr2:46,369,717-46,370,218 的 caQTL（MAIT SLC4A10），与原图一致。说明区给出两组先验 PP.H4、SNP.PP.H4、共享变异数与五项判定结果；未全部满足者以红色标为 suggestive evidence，并写出未达标的指标。

## 运行

```bash
cd 3-qtl_colocalization_regional
Rscript script/plot_qtl_colocalization.R
```

输出：`output/qtl_colocalization_regional.pdf`（A4 宽，单页）。

## 输入

| 文件 | 大小 | 内容 |
|---|---|---|
| `qtl_association.tsv` | 63.5 KB | QTL 名义统计量（EGLN1 740 行、EPAS1 645 行） |
| `qtl_colocalization.tsv` | 0.6 KB | 每个位点一行共定位结果与判定所需统计量 |
| `locus.tsv`、`candidate_variant.tsv` | 0.3 KB | 绘图窗口与候选变异 |

`qtl_association.tsv`：`position_GRCh38`、`nominal_p_value`（CIMA cis-QTL 名义 *p* 值）、`linkage_r_squared`（与环境锚定变异，空值 = 缺失）、`marker`。

`qtl_colocalization.tsv`：`resource`、`modality`（eQTL / caQTL）、`molecular_phenotype`（基因或峰区间）、`cell_type`、`sample_size`；`PP_H4_custom_prior`、`PP_H4_default_prior`、`SNP_PP_H4`、`shared_variant`、`number_of_shared_variants` 含义同案例 2；`environment_minimum_p_in_the_intersection` 与 `external_minimum_p_in_the_intersection` 为共享变异内环境侧与 QTL 侧的最小 *p* 值；`fraction_of_the_window_posterior_mass_retained` 为共享变异保留的环境精细定位后验质量比例。

五项判定（脚本「参数」区）：两侧最小 *p* < 5 × 10<sup>-7</sup>；后验质量保留 ≥ 0.5；两组先验 PP.H4 ≥ 0.8；共享变异 ≥ 100。脚本据输入统计量计算判定，结果与原项目 `failed_columns` 一致（提取时已校验）。

## 数据来源

- CIMA（Chinese Immune Multi-Omics Atlas，Yin et al. 2026）cis-eQTL / cis-caQTL 汇总统计，原生 GRCh38；样本量 406（CD4 Treg FOXP3）与 386（MAIT SLC4A10）。
- coloc 由原项目 108/109 步骤在服务器上单线程计算，先验同案例 2。
- 提取自 `8-QTL/output/result/111-figure_abc_extended/case/` 的 `*-molecular_regional.tsv`（track `cima1` / `cima1b`）与 `*-quality.tsv`。
- 对应原图：`多组学注释.pdf` 面板 C、I。

## 依赖

R 4.6.0；data.table 1.18.4、ggplot2 4.0.3、ggrepel 0.9.8、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、knitr 1.51。
