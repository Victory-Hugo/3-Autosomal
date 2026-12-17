# 环境关联与精细定位区域关联图

EGLN1（chr1q42）与 EPAS1（chr2p21）两个位点的环境 PC1 区域关联图：散点为校准 *p* 值，颜色为与锚定变异的 LD *r*<sup>2</sup>，菱形为锚定与候选变异并标注 ABF PIP。

## 运行

```bash
cd 1-environment_finemapping_regional
Rscript script/plot_environment_finemapping.R
```

输出：`output/environment_finemapping_regional.pdf`（A4 宽，单页，左 EGLN1、右 EPAS1）。

## 输入

`input/environment_association.tsv`（136.7 KB，EGLN1 697 个、EPAS1 800 个变异）

| 字段 | 含义 |
|---|---|
| locus | 位点（EGLN1 / EPAS1） |
| chromosome | 染色体 |
| position_GRCh38 | GRCh38 坐标 |
| variant | 变异显示名：rsID，无 rsID 时为 GRCh38 `chr:pos:ref:alt` |
| calibrated_p_value | 环境 PC1 关联的校准 *p* 值（n = 1,149） |
| posterior_inclusion_probability | PIP：单因果变异近似贝叶斯因子（ABF）精细定位的后验包含概率 |
| linkage_r_squared | 与锚定变异的 LD *r*<sup>2</sup>（plink `--r2 --ld-snp`，项目基因型）；缺失记为空，图中灰色，不并入最低档 |
| marker | `anchor` 锚定变异（紫色菱形），`other` 其他候选变异（橙色菱形），`none` 普通变异 |

`input/font/`：Arial AFM 字体度量，用于输出可逐标签编辑的 Type 1 文本。

## 数据来源

- 环境 PC1 关联与 ABF 精细定位：本课题环境 GWAS（`6-精细定位和共定位/output/result/04-finemapping_ABF`），原始坐标 GRCh37，经 UCSC liftOver（hg19ToHg38）转换为 GRCh38。
- 直接提取自原项目冻结的绘图表 `8-QTL/output/result/111-figure_abc_extended/case/{A1_EGLN1,A2_EPAS1}-environment.tsv`，只保留绘图所需列。
- 对应原图：`111-figure_abc_extended/多组学注释.pdf` 面板 A、G。

## 参数

脚本「参数」区集中管理：位点顺序 `loci`、列宽比 `column_ratio`、页宽 `page_width`、绘图区高度 `panel_height`、显著性参考线 `threshold`（5 × 10<sup>-8</sup>）、LD 分档与配色、菱形配色、字号与点大小、图注。

## 依赖

R 4.6.0；data.table 1.18.4、ggplot2 4.0.3、ggrepel 0.9.8、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、knitr 1.51。
