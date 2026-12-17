# 🧬 环境适应信号的多组学可视化

基于环境关联、精细定位、共定位及自然选择分析结果，开展 EGLN1、EPAS1 位点的多组学可视化，以及 16 个环境适应信号的细胞类型综合展示。

## 📂 目录结构

```text
├── conf/           # TOML 配置文件
├── pipe/           # Pipeline 总控脚本
├── R/              # R 绘图模块
├── script/         # 配置解析工具
├── font/           # Arial 字体
├── input/          # 绘图输入数据
├── output/figure/  # PDF 和 PNG 图片
├── temp/           # 中间文件
├── log/            # 运行日志
└── src/            # 代码打包工具
```

## 🚀 快速运行

```bash
# 运行全部步骤
bash pipe/00-run_all.sh

# 运行指定步骤
bash pipe/3-qtl_colocalization_regional.sh
```

## 📊 绘图流程

| Step | 分析内容 | 输出目录 |
|---|---|---|
| 1 | 环境关联与精细定位 | `1-environment_finemapping_regional` |
| 2 | GWAS 表型共定位 | `2-gwas_colocalization_regional` |
| 3 | 单细胞 eQTL 与 caQTL 共定位 | `3-qtl_colocalization_regional` |
| 4 | CMS 自然选择信号热图 | `4-cms_selection_heatmap` |
| 5 | 基因组结构注释 | `5-gene_structure_track` |
| 6 | Cicero 共可及性弧线 | `6-cicero_coaccessibility_arc` |
| 7 | 细胞类型共定位与 CMS 综合热图 | `7-cell_type_colocalization_heatmap` |

## 📦 输入数据

输入数据位于 `input/`，共 18 张表，约 750 KB。

| 数据类型 | 文件前缀 |
|---|---|
| 位点窗口与候选变异 | `common-*` |
| 环境关联、PIP 与 LD | `1-*` |
| GWAS 关联与共定位 | `2-*` |
| QTL 关联与共定位 | `3-*` |
| CMS 自然选择信号 | `4-*` |
| 基因与外显子注释 | `5-*` |
| Cicero 共可及性 | `6-*` |
| 细胞类型与 CMS 综合矩阵 | `7-*` |

参考基因组：**GRCh38**

## 🌍 数据来源

| 数据 | 来源 |
|---|---|
| 环境关联与精细定位 | 本项目环境 GWAS、ABF |
| 表型 GWAS | BBJ、Jeong et al. 2018 |
| 单细胞 QTL | CIMA、FUSION、CASCADE、OneK1K |
| 自然选择信号 | 本项目六个人群的 CMS |
| 基因组注释 | GENCODE v44 |
| 染色质共可及性 | FUSION、Cicero |

## 📐 统计指标

| 指标 | 含义 |
|---|---|
| PIP | 精细定位后验包含概率 |
| PP.H4 | 共享因果变异的后验概率 |
| SNP.PP.H4 | H4 条件下共享变异的后验概率 |
| LD | 与锚定变异的连锁不平衡（*r*²） |
| CMS | 综合自然选择统计量 |
| Coaccessibility | 染色质峰间共可及性分值 |

**QTL 共定位判定标准：**

- 环境关联最小 *p* < 5 × 10⁻⁷
- QTL 关联最小 *p* < 5 × 10⁻⁷
- 精细定位后验质量保留比例 ≥ 0.5
- 两组先验 PP.H4 ≥ 0.8
- 共享变异数量 ≥ 100

## ⚙️ 参数配置

通过 `conf/` 中各步骤对应的 TOML 文件配置：

- 位点顺序与绘图尺寸
- 显著性阈值与共定位标准
- 重点基因与热图标签
- PNG 输出分辨率

配色与字号在对应 R 模块中设置。

## 🛠️ 软件环境

| 软件 | 版本 |
|---|---|
| R | 4.6.0 |
| data.table | 1.18.4 |
| ggplot2 | 4.0.3 |
| ggrepel | 0.9.8 |
| ggtext | 0.1.2 |
| patchwork | 1.3.2 |
| scales | 1.4.0 |
| viridisLite | 0.4.3 |
| ComplexHeatmap | 2.30.0 |
| circlize | 0.4.18 |
| stringr | 1.6.0 |
| knitr | 1.51 |
| Python | ≥ 3.11，或安装 tomli |
| Poppler | pdftoppm |

## 🖼️ 输出结果

- **PDF**：矢量图，Arial 字体，支持文本编辑。
- **PNG**：600 dpi 高清图片。
- **LOG**：各步骤独立运行日志。

所有图片输出至 `output/figure/`。