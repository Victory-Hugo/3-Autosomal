# CMS 自然选择信号热图

六个人群逐变异的 CMS（composite of multiple signals）正选择信号：每个人群一行，彩色竖线为原始 CMS *p* 值（-log<sub>10</sub>，6 以上按 6 着色），淡紫色带为该人群显著 CMS clump，灰色短线为未被 CMS 打分的变异（缺失值，与低 CMS 值区分）。

## 运行

```bash
cd 4-cms_selection_heatmap
Rscript script/plot_cms_selection.R
```

输出：`output/cms_selection_heatmap.pdf`（A4 宽，单页）。

## 输入

| 文件 | 大小 | 内容 |
|---|---|---|
| `cms_variant.tsv` | 287.4 KB | 窗口内变异 × 人群（EGLN1 2,748 行、EPAS1 4,104 行） |
| `cms_clump.tsv` | 0.3 KB | 显著 CMS clump 区间 |
| `locus.tsv`、`candidate_variant.tsv` | 0.3 KB | 绘图窗口与候选变异 |

`cms_variant.tsv`：`population`（TB1、Monba、Yunnan.x8、Han、Tangwang、Pamir）、`position_GRCh38`、`raw_cms_p_value`（未打分时为空）、`scored`（是否被 CMS 打分）。

`cms_clump.tsv`：`population`、`start_GRCh38`、`end_GRCh38`、`cms_p_value`（clump 领先变异 *p* 值）。

## 数据来源

- 本课题六人群 CMS 结果：逐变异原始 CMS（原项目 `104-final_audit/⭐104-10-raw_cms_core_region.tsv`）与显著 clump（`102-cms/⭐102-1-cms_clump.tsv`），原始坐标 GRCh37，liftOver 转为 GRCh38。
- 提取自 `111-figure_abc_extended/case/` 的 `*-selection_variant.tsv`、`*-selection_clump.tsv`。
- 对应原图：`多组学注释.pdf` 面板 D、J。

## 参数

「参数」区：人群顺序与显示名、CMS 色阶 `cms_colours` 与范围 `cms_limit`、clump 色带与缺失值颜色、页宽与绘图区高度、字号、图注。

## 依赖

R 4.6.0；data.table 1.18.4、ggplot2 4.0.3、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、knitr 1.51。
