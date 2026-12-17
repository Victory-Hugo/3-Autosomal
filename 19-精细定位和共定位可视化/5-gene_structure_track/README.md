# 基因组结构注释轨道图

窗口内 GENCODE 基因模型：横线为基因体，矩形为外显子，小箭头为转录方向；深蓝为重点基因，浅蓝为其他基因；基因按基因体与标签的横向占位贪心分行。

## 运行

```bash
cd 5-gene_structure_track
Rscript script/plot_gene_structure.R
```

输出：`output/gene_structure_track.pdf`（A4 宽，单页）。

## 输入

| 文件 | 大小 | 内容 |
|---|---|---|
| `gene.tsv` | 0.9 KB | 基因（EGLN1 13 个、EPAS1 8 个） |
| `exon.tsv` | 5.0 KB | 外显子（EGLN1 98 个、EPAS1 47 个） |
| `locus.tsv`、`candidate_variant.tsv` | 0.3 KB | 绘图窗口与候选变异 |

`gene.tsv`：`gene_symbol`、`chromosome`、`start`、`end`、`strand`（GRCh38，1-based）。仅有 Ensembl 编号（`ENSG…`）的基因不绘制。`exon.tsv`：`gene_symbol`、`start`、`end`。

## 数据来源

- GENCODE v44 basic 注释（`gencode.v44.basic.annotation.gtf.gz`，GRCh38），由原项目 106 组装步骤截取到窗口内。
- 提取自 `111-figure_abc_extended/case/` 的 `*-gene.tsv`、`*-exon.tsv`。
- 对应原图：`多组学注释.pdf` 面板 E、K。

## 参数

「参数」区：重点基因 `highlight_gene`、配色 `gene_colour`、标签占位 `label_char`、箭头间隔 `arrow_step`、基因过多时的标注上限 `max_labelled`、字号与尺寸。

## 依赖

R 4.6.0；data.table 1.18.4、ggplot2 4.0.3、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、knitr 1.51。
