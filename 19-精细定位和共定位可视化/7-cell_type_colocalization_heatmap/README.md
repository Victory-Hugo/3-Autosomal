# 细胞类型特异性调控靶基因、caQTL、eQTL 共定位及 CMS 综合热图

16 个环境适应信号（行）在各资源、各细胞类型（列）中的证据：上层为预测调控靶基因（FUSION、CASCADE）、caQTL 共定位（CIMA、FUSION、CASCADE）与 CMS 选择信号，下层为 eQTL 共定位（CIMA、OneK1K、FUSION、CASCADE）。格子颜色为该细胞类型内最大 PP.H4（coloc 默认先验）；斜线格为无数据（资源未覆盖该细胞类型或窗口），白色为已检验但未共定位，二者严格区分。行聚类依据 FUSION 与 CASCADE caQTL 列；列在各资源内部聚类。

## 运行

```bash
cd 7-cell_type_colocalization_heatmap
Rscript script/plot_cell_type_colocalization.R
```

输出：`output/cell_type_colocalization_heatmap.pdf`（单页，10.8 × 4.5 英寸，由热图实测尺寸决定）。

## 输入

| 文件 | 大小 | 内容 |
|---|---|---|
| `cell_matrix.tsv` | 189.7 KB | 长表：信号 × 资源 × 细胞类型（target 320、caqtl 992、eqtl 1,648 行） |
| `cell_column.tsv` | 6.4 KB | 列定义与显示名（185 列） |
| `cell_row.tsv` | 0.4 KB | 16 个信号及显示名 |
| `cms_evidence.tsv` | 2.1 KB | 信号 × 人群的 CMS 证据等级 |

`cell_matrix.tsv`：`block`（target / caqtl / eqtl）、`signal_id`、`dataset_short`、`cell_type`；`value` 为最大 PP.H4（默认先验，target 块为空）；`status` 为格子状态（`no data` 无数据；`colocalized`、`tested, below threshold` 已检验；target 块为 `target with a functional link`、`target by promoter proximity only`、`no target found`、`target search not possible`、`no colocalization`）；`has_nominal_eqtl_support` 为靶基因在该细胞类型有名义 eQTL 支持（*p* < 0.05，图中星号）。

`cell_column.tsv`：`block`、`dataset_short`、`cell_type`、`cell_type_label`（显示名）。`cell_row.tsv`：`signal_id`、`column_order`、`figure_label`（基因 + 染色体:Mb）。`cms_evidence.tsv`：`signal_id`、`population`、`geographic_region`、`evidence_level`（2 = 候选基因与 CMS 信号重叠，1 = 仅窗口重叠，0 = 无重叠）。

## 数据来源

- FUSION 骨骼肌 snATAC / snRNA QTL、CASCADE（FinnGen 免疫多组学）、OneK1K、CIMA（Yin et al. 2026）的 cis-QTL 与环境 PC1 关联的 coloc 共定位（默认先验 *p*<sub>1</sub> = *p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 10<sup>-5</sup>）；CMS 证据来自本课题六人群 CMS。
- 提取自原项目 `output/result/108-figure_d_cima/108-6-{matrix,column,row}_default_prior.tsv` 与 `output/result/107-figure_d_v2/107-1-cms_annotation.tsv`，仅保留绘图列。
- 对应原图：`108-figure_d_cima/Figure_D_cell_type_colocalization_CIMA_default_prior_label30.pdf`（原脚本 `R/108-figure_d_cima/108-9-figure_D_cima_layout.R --column-rot=30`）。

## 参数

「参数」区：输入输出路径与列标签旋转角 `column_rot`；配色（PP.H4 色阶、靶基因状态、CMS 等级、分组色条）、格子尺寸与字号位于「配色与尺寸」区。

## 依赖

R 4.6.0；ComplexHeatmap 2.30.0、circlize 0.4.18、data.table 1.18.4、stringr 1.6.0、knitr 1.51。
