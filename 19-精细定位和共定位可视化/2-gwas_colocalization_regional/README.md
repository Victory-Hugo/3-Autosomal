# GWAS 表型共定位区域关联图

环境 PC1 关联与外部表型 GWAS 的共定位：EGLN1 位点对应红细胞计数（BBJ），EPAS1 位点对应氧合血红蛋白（Jeong et al. 2018 高海拔队列）。散点为 GWAS 名义 *p* 值，颜色为与环境锚定变异的 LD *r*<sup>2</sup>；左上角给出两组先验下的 PP.H4 与 SNP.PP.H4。

## 运行

```bash
cd 2-gwas_colocalization_regional
Rscript script/plot_gwas_colocalization.R
```

输出：`output/gwas_colocalization_regional.pdf`（A4 宽，单页，左 EGLN1、右 EPAS1）。

## 输入

| 文件 | 大小 | 内容 |
|---|---|---|
| `gwas_association.tsv` | 43.7 KB | 共享变异上的 GWAS 统计量（EGLN1 672 行、EPAS1 483 行） |
| `gwas_colocalization.tsv` | 0.3 KB | 每个位点一行共定位结果 |
| `locus.tsv` | 0.1 KB | 绘图窗口（环境关联变异的 GRCh38 坐标范围） |
| `candidate_variant.tsv` | 0.2 KB | 候选变异坐标（竖直虚线） |

`gwas_association.tsv`：`position_GRCh38`；`external_p_value` GWAS 名义 *p* 值；`linkage_r_squared` 与环境锚定变异的 LD *r*<sup>2</sup>（空值 = 缺失，灰色）；`marker` 同案例 1（anchor / other / none）。

`gwas_colocalization.tsv`：`trait`、`source`、`sample_size`；`PP_H4_custom_prior`、`PP_H4_default_prior` 为 coloc 在两组先验下“两性状共享同一因果变异”的后验概率；`SNP_PP_H4` 为领先共享变异的条件后验（SNP.PP.H4）；`shared_variant` 为该变异（rsID 或 GRCh38 坐标）；`number_of_shared_variants` 为两侧共有的变异数。

`candidate_variant.tsv`：`variant`、`position_GRCh38`、`role`（anchor / other）。

## 数据来源

- BBJ 红细胞计数 GWAS（n = 153,512）；Jeong et al. 2018 高海拔队列氧合血红蛋白 GWAS（n = 984）；原始坐标 GRCh37，经 liftOver 转为 GRCh38。
- coloc ABF 共定位：原项目 `6-精细定位和共定位`（07-colocalization_ABF、15-highland_GWAS）。自定先验 *p*<sub>1</sub> = 10<sup>-3</sup>、*p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 5 × 10<sup>-5</sup>（coloc 要求时在区域内下调）；默认先验 *p*<sub>1</sub> = *p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 10<sup>-5</sup>。
- 提取自 `8-QTL/output/result/111-figure_abc_extended/case/` 的 `*-external_regional.tsv` 与 `*-quality.tsv`（`panel = forest` 对应性状行）。
- 对应原图：`多组学注释.pdf` 面板 B、H。

## 参数

「参数」区：`loci`、`column_ratio`、`label_left` / `label_top`（菱形 *p* 值注释的避让范围）、`page_width`、`panel_height`、`threshold`（5 × 10<sup>-8</sup>）、LD 分档与配色、字号、图注。

## 依赖

R 4.6.0；data.table 1.18.4、ggplot2 4.0.3、ggrepel 0.9.8、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、knitr 1.51。
