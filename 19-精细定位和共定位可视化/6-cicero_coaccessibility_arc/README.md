# Cicero 染色质共可及性弧线图

FUSION 骨骼肌 snATAC-seq 中以目标基因 TSS 峰为端点的 Cicero 共可及性：每条弧连接远端峰与 TSS 峰（三角），弧深与颜色均为共可及性分值；每个细胞类型一条子轨道，纵轴按该轨道最强连接缩放。子轨道标签附该细胞类型 FUSION caQTL 共定位峰的 PP.H4（自定先验）；无共定位峰的轨道不写数值（缺失，非零）。

## 运行

```bash
cd 6-cicero_coaccessibility_arc
Rscript script/plot_cicero_coaccessibility.R
```

输出：`output/cicero_coaccessibility_arc.pdf`（A4 宽，单页）。

## 输入

| 文件 | 大小 | 内容 |
|---|---|---|
| `link.tsv` | 4.8 KB | Cicero 连接（EGLN1 47 条、EPAS1 7 条） |
| `peak.tsv` | 3.3 KB | 各子轨道的 ATAC 峰区间 |
| `tss.tsv` | 0.1 KB | 目标基因 TSS 位置 |
| `locus.tsv`、`candidate_variant.tsv` | 0.3 KB | 绘图窗口与候选变异 |

`link.tsv`：`track`（基因, 细胞类型）、`link_id`、`linked_gene`、`distal_peak_midpoint`、`gene_tss_peak_midpoint`、`coaccessibility`（Cicero 共可及性分值）、`emphasis`（`highlighted` = 远端为共定位 caQTL 峰）、`peak_PP_H4`（该峰 caQTL 共定位 PP.H4，空值 = 无共定位峰）。

`peak.tsv`：`track`、`start`、`end`、`emphasis`（`highlighted` = 共定位 caQTL 峰或含候选变异的 TSS 峰）、`peak_label`。`tss.tsv`：`track`、`gene`、`position_GRCh38`。

## 数据来源

- FUSION 骨骼肌 snATAC-seq 的 Cicero gene-TSS 共可及性（原项目 `data/varshney_extracted/cicero_gene_tss`）与 FUSION caQTL 共定位（`16-colocalize_fusion`），GRCh38。
- 提取自 `111-figure_abc_extended/case/` 的 `*-link.tsv`、`*-peak.tsv`、`*-link_anchor.tsv`（`kind = target gene TSS`）。
- 对应原图：`多组学注释.pdf` 面板 F、L。

## 参数

「参数」区：弧线采样点数、色阶 `link_colours`、高亮与背景弧的线宽和透明度、峰配色、峰编号最小间距、页宽与绘图区高度、字号、图注。

## 依赖

R 4.6.0；data.table 1.18.4、ggplot2 4.0.3、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、viridisLite 0.4.3、knitr 1.51。
