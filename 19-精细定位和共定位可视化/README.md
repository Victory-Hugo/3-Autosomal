# README
本仓库使用精细定位和共定位得到的结果进行复杂的可视化。

七个可视化案例各自独立：每个案例目录含 `input/`（最小必要输入与 Arial AFM 字体度量）、`script/`（单个绘图脚本）、`output/`（矢量 PDF）与 `README.md`。脚本只读取本目录 `input/`，使用相对路径，在案例目录下执行。案例 1–6 每页左列为 EGLN1（chr1q42）、右列为 EPAS1（chr2p21），共用 GRCh38 坐标与候选变异虚线。

| 案例 | 目录 | 运行命令（在案例目录内） | 输入大小 | 对应原图 |
|---|---|---|---|---|
| 环境关联与精细定位（PIP、LD） | `1-environment_finemapping_regional/` | `Rscript script/plot_environment_finemapping.R` | 137 KB | 多组学注释 A、G |
| GWAS 表型共定位 | `2-gwas_colocalization_regional/` | `Rscript script/plot_gwas_colocalization.R` | 44 KB | 多组学注释 B、H |
| 单细胞 eQTL / caQTL 共定位 | `3-qtl_colocalization_regional/` | `Rscript script/plot_qtl_colocalization.R` | 64 KB | 多组学注释 C、I |
| CMS 自然选择信号热图 | `4-cms_selection_heatmap/` | `Rscript script/plot_cms_selection.R` | 288 KB | 多组学注释 D、J |
| 基因组结构注释轨道 | `5-gene_structure_track/` | `Rscript script/plot_gene_structure.R` | 6 KB | 多组学注释 E、K |
| Cicero 共可及性弧线 | `6-cicero_coaccessibility_arc/` | `Rscript script/plot_cicero_coaccessibility.R` | 9 KB | 多组学注释 F、L |
| 细胞类型共定位与 CMS 综合热图 | `7-cell_type_colocalization_heatmap/` | `Rscript script/plot_cell_type_colocalization.R` | 199 KB | Figure D（label30） |

输入大小不含 `input/font/`（四个 AFM 文件，共 62 KB）。

## 原图与原始脚本

- `多组学注释.pdf`（`8-QTL/output/figure/111-figure_abc_extended/`）由 `8-QTL/R/112-figure_mentor/112-1-figure_mentor.R` 生成，面板函数来自 `R/111-figure_abc_extended/111-1-case_module_extended.R` 与 `R/106-final_visualization/106-2{3,4}-*.R`，数据为 111 冻结案例表 `output/result/111-figure_abc_extended/case/{A1_EGLN1,A2_EPAS1}-*.tsv`。右列面板 M–P（效应量森林图、跨细胞类型 PP.H4、基序 logo）不在本仓库范围内。
- `Figure_D_cell_type_colocalization_CIMA_default_prior_label30.pdf` 由 `8-QTL/R/108-figure_d_cima/108-9-figure_D_cima_layout.R --column-rot=30` 生成，数据为 `output/result/108-figure_d_cima/108-6-*_default_prior.tsv` 与 `output/result/107-figure_d_v2/107-1-cms_annotation.tsv`。

## 输入提取

`extract/extract_input.R` 从上述冻结表中抽取七个案例的输入（只读原项目，在本仓库根目录执行 `Rscript extract/extract_input.R`）。复现绘图不需要运行它。提取时保留目标位点、目标性状、目标细胞类型的全部绘图行，只删去无关列，并校验：Cicero 弧深等于共可及性分值、弧端点等于峰中点、QTL 五项判定与原项目 `failed_columns` 一致。

## 坐标版本

全部坐标为 GRCh38。CIMA、FUSION 峰与 GENCODE v44 原生为 GRCh38；环境关联、BBJ / Jeong 2018 GWAS 与 CMS 原始为 GRCh37，原项目已用 UCSC liftOver（hg19ToHg38）转换，输入中只保留 GRCh38 坐标。

## 统计量

- PIP：环境 PC1 关联单因果变异 ABF 精细定位的后验包含概率。
- PP.H4：coloc 中两性状共享同一因果变异的后验概率；同时给出自定先验（*p*<sub>1</sub> = 10<sup>-3</sup>、*p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 5 × 10<sup>-5</sup>）与 coloc 默认先验（*p*<sub>1</sub> = *p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 10<sup>-5</sup>）。
- SNP.PP.H4：H4 成立时领先共享变异的条件后验。
- LD：与环境锚定变异的 *r*<sup>2</sup>（plink，项目基因型）。
- 缺失与零值：LD 缺失画灰色；CMS 未打分画灰色短线；无共定位峰的 Cicero 轨道不写 PP.H4；综合热图无数据格画斜线，已检验未共定位为白色。

## 软件

R 4.6.0（`/usr/bin/Rscript`，与原项目绘图所用版本相同）；data.table 1.18.4、ggplot2 4.0.3、ggrepel 0.9.8、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、viridisLite 0.4.3、ComplexHeatmap 2.30.0、circlize 0.4.18、stringr 1.6.0、knitr 1.51。PDF 用 `grDevices::pdf()` 与 Arial AFM 度量输出，文字为逐标签可编辑的 Type 1 文本。

## 复现验证

- 原始脚本基线：在临时目录重跑 `112-1-figure_mentor.R` 与 `108-9-figure_D_cima_layout.R`，文字与原 PDF 完全一致。
- 案例 1–6：PDF 中的统计量文字（PIP、*p* 值、PP.H4、SNP.PP.H4、共享变异数、判定结果、色标端点、轨道标签）与 `多组学注释.pdf` 逐条一致，散点、色带、基因模型与弧线目视一致。
- 案例 7：文字与原 PDF 除图例“Nominal eQTL”一行外完全一致，热图格子、聚类顺序目视一致。
- 独立性：七个案例分别复制到无关目录后运行，均成功，输出文字与本目录输出一致。
- 字体：七个 PDF 的 BaseFont 仅为 Arial、Arial-Italic 与 Symbol（plotmath 符号），每个 BT…ET 最多一个 Tj。

## 与原图的差异

- 不保留面板编号；每个案例独立显示横坐标轴，并在页脚写明数据来源与统计量含义。
- 两列铺满 A4 宽度，绘图区高度按列宽放大比例相应增加，字号保持原值。
- 显著性 *p* 一律小写斜体（原图为大写 *P*）；高亮基因名改为常规斜体（原图粗斜体），仍以深蓝色区分；色标不显示刻度线。
- EPAS1 GWAS 标题补充来源：“Oxygenated hemoglobin (Jeong et al. 2018)”；caQTL 标题改为与 eQTL 一致的“资源 表型 类型, 细胞类型”顺序。
- 修正原图 Cicero 面板的分轨错误：原脚本给子轨道标签加 PP.H4 后缀时未同步 TSS 与峰表，导致 EGLN1 多出一条只有 TSS 三角的空轨道，Endothelial（EGLN1）与 FAP（EPAS1）轨道丢失峰框与峰编号。本案例中 TSS 三角与 P20、P26、P8 峰均回到所属轨道。

## 存在的问题

- 综合热图按热图实测尺寸出图（10.8 × 4.5 英寸），宽于 A4，与原图相同；列标签沿用原图的 30° 旋转（参数 `column_rot`）。
- 案例 3 中 EPAS1 的三个候选变异不在 CIMA caQTL 统计量中，轨道上无菱形，与原图一致。
- ggrepel 注释在少数位置与散点重叠，与原图相同（固定随机种子 `seed = 1`）。
