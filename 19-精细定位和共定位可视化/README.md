# README
本仓库使用精细定位和共定位得到的结果进行复杂的可视化。

流程按生物信息学 pipeline 规范组织：step 0 从原项目冻结结果中提取最小输入，step 1–7 各绘制一种图。步骤 1–6 每页左列 EGLN1（chr1q42）、右列 EPAS1（chr2p21），共用 GRCh38 坐标与候选变异虚线；step 7 为 16 个环境适应信号的细胞类型综合热图。

## 目录

```text
conf/           每步同名 TOML 配置：路径、工具、参数
pipe/           每步总控脚本；00-run_all.sh 依次运行全部步骤
R/              业务模块 <N>-1-*.R，只接收命名 CLI 参数，不读 conf
script/         load_config.sh / load_config.py（解析 conf 为 CFG_<SECTION>_<KEY>）
font/Arial/     Arial AFM 字体度量（PDF 输出可逐标签编辑的 Type 1 文本）
input/          step 0 提取的最小绘图输入（只读）
output/figure/  <N>-<name>/ 下的 PDF 与 600 dpi PNG
temp/、log/     中间文件与运行日志（不入库）
src/            打包重要代码的辅助脚本
```

## 运行

```bash
bash pipe/00-run_all.sh                       # 全部步骤
bash pipe/3-qtl_colocalization_regional.sh    # 单个步骤
```

每个绘图步骤先在 `temp/<N>-<name>/` 写出 PDF 并转换 PNG，成功后移入 `output/figure/<N>-<name>/`，日志写入 `log/<N>-<name>.log`。Step 0 在 `input/` 已完整时跳过；需重新提取时把 `conf/0-extract_input.toml` 的 `runtime.overwrite` 设为 `true`（需能访问原项目目录）。

## 步骤

| 步骤 | 图 | 模块 | 专用输入（`input/`，另加 common 表） | 输出 | 对应原图 |
|---|---|---|---|---|---|
| 0 | 提取最小输入 | `R/0-1-extract_input.R` | 原项目冻结表 | `input/*.tsv` | — |
| 1 | 环境关联与精细定位（PIP、LD） | `R/1-1-plot_environment_finemapping.R` | `1-environment_association`（137 KB） | `environment_finemapping_regional` | 多组学注释 A、G |
| 2 | GWAS 表型共定位 | `R/2-1-plot_gwas_colocalization.R` | `2-gwas_association`、`2-gwas_colocalization`（44 KB） | `gwas_colocalization_regional` | 多组学注释 B、H |
| 3 | 单细胞 eQTL / caQTL 共定位 | `R/3-1-plot_qtl_colocalization.R` | `3-qtl_association`、`3-qtl_colocalization`（64 KB） | `qtl_colocalization_regional` | 多组学注释 C、I |
| 4 | CMS 自然选择信号热图 | `R/4-1-plot_cms_selection.R` | `4-cms_variant`、`4-cms_clump`（288 KB） | `cms_selection_heatmap` | 多组学注释 D、J |
| 5 | 基因组结构注释轨道 | `R/5-1-plot_gene_structure.R` | `5-gene`、`5-exon`（6 KB） | `gene_structure_track` | 多组学注释 E、K |
| 6 | Cicero 共可及性弧线 | `R/6-1-plot_cicero_coaccessibility.R` | `6-cicero_link`、`6-cicero_peak`、`6-cicero_tss`（9 KB） | `cicero_coaccessibility_arc` | 多组学注释 F、L |
| 7 | 细胞类型共定位与 CMS 综合热图 | `R/7-1-plot_cell_type_colocalization.R` | `7-cell_matrix`、`7-cell_column`、`7-cell_row`、`7-cms_evidence`（199 KB） | `cell_type_colocalization_heatmap` | Figure D（label30） |

`input/` 共 18 张表，合计约 750 KB。文件名前缀即使用它的步骤编号，与 `output/figure/<N>-<name>/` 一一对应；`common-locus_window.tsv`（绘图窗口）与 `common-candidate_variant.tsv`（候选变异虚线）由步骤 2–6 共用。常用参数集中在各步 conf 的 `[settings]`：位点顺序 `loci`、列宽比 `column_ratio`、页宽 `page_width`、绘图区高度 `panel_height`、显著性阈值、五项共定位判定标准、重点基因 `highlight_gene`、热图列标签旋转角 `column_rot`、PNG 分辨率。配色、字号等样式常量位于各模块开头的「参数」区。

## 输入字段

共用表（步骤 2–6）：

- `common-locus_window.tsv`：`locus`（EGLN1 / EPAS1）、`chromosome`、`window_start_GRCh38`、`window_end_GRCh38`（绘图窗口 = 环境关联变异的坐标范围）。
- `common-candidate_variant.tsv`：`variant`（rsID，无 rsID 时为 GRCh38 `chr:pos:ref:alt`）、`position_GRCh38`、`role`（`anchor` 锚定变异，`other` 其他候选变异）。

Step 1 `1-environment_association.tsv`（EGLN1 697、EPAS1 800 个变异）：`calibrated_p_value` 环境 PC1 关联校准 *p* 值（n = 1,149）；`posterior_inclusion_probability` PIP；`linkage_r_squared` 与锚定变异的 LD *r*<sup>2</sup>（空值 = 缺失）；`marker`（anchor / other / none）；`variant`、`chromosome`、`position_GRCh38`。

Step 2 `2-gwas_association.tsv`（672 / 483 行）：`position_GRCh38`、`external_p_value`（GWAS 名义 *p* 值）、`linkage_r_squared`、`marker`。`2-gwas_colocalization.tsv`：`trait`、`source`、`sample_size`、`PP_H4_custom_prior`、`PP_H4_default_prior`、`SNP_PP_H4`、`shared_variant`、`number_of_shared_variants`。

Step 3 `3-qtl_association.tsv`（740 / 645 行）：`position_GRCh38`、`nominal_p_value`（CIMA cis-QTL 名义 *p* 值）、`linkage_r_squared`、`marker`。`3-qtl_colocalization.tsv`：`resource`、`modality`、`molecular_phenotype`、`cell_type`、`sample_size`、两组先验 PP.H4、`SNP_PP_H4`、`shared_variant`、`number_of_shared_variants`，以及判定所需的 `environment_minimum_p_in_the_intersection`、`external_minimum_p_in_the_intersection`（共享变异内两侧最小 *p* 值）和 `fraction_of_the_window_posterior_mass_retained`（共享变异保留的环境精细定位后验质量比例）。

Step 4 `4-cms_variant.tsv`（2,748 / 4,104 行）：`population`（TB1、Monba、Yunnan.x8、Han、Tangwang、Pamir）、`position_GRCh38`、`raw_cms_p_value`（未打分为空）、`scored`。`4-cms_clump.tsv`：`population`、`start_GRCh38`、`end_GRCh38`、`cms_p_value`。

Step 5 `5-gene.tsv`（13 / 8 个基因）：`gene_symbol`、`chromosome`、`start`、`end`、`strand`；仅有 Ensembl 编号的基因不绘制。`5-exon.tsv`（98 / 47 个外显子）：`gene_symbol`、`start`、`end`。

Step 6 `6-cicero_link.tsv`（47 / 7 条）：`track`（基因, 细胞类型）、`link_id`、`linked_gene`、`distal_peak_midpoint`、`gene_tss_peak_midpoint`、`coaccessibility`（Cicero 共可及性分值）、`emphasis`（`highlighted` = 远端为共定位 caQTL 峰）、`peak_PP_H4`（空值 = 无共定位峰）。`6-cicero_peak.tsv`：`track`、`start`、`end`、`emphasis`（共定位 caQTL 峰或含候选变异的 TSS 峰为 `highlighted`）、`peak_label`。`6-cicero_tss.tsv`：`track`、`gene`、`position_GRCh38`。

Step 7 `7-cell_matrix.tsv`（target 320、caqtl 992、eqtl 1,648 行）：`block`、`signal_id`、`dataset_short`、`cell_type`；`value` 为该细胞类型最大 PP.H4（默认先验）；`status`（`no data` 无数据；`colocalized`、`tested, below threshold` 已检验；target 块为 `target with a functional link`、`target by promoter proximity only`、`no target found`、`target search not possible`、`no colocalization`）；`has_nominal_eqtl_support`（靶基因有名义 eQTL 支持，*p* < 0.05，图中星号）。`7-cell_column.tsv`：`block`、`dataset_short`、`cell_type`、`cell_type_label`（185 列）。`7-cell_row.tsv`：`signal_id`、`column_order`、`figure_label`（16 行）。`7-cms_evidence.tsv`：`signal_id`、`population`、`geographic_region`、`evidence_level`（2 = 候选基因与 CMS 信号重叠，1 = 仅窗口重叠，0 = 无重叠）。

## 数据来源

Step 0 只读以下原项目文件（路径见 `conf/0-extract_input.toml`），保留目标位点、性状、细胞类型的全部绘图行，只删去无关列：

- `8-QTL/output/result/111-figure_abc_extended/case/{A1_EGLN1,A2_EPAS1}-*.tsv`：多组学注释图的冻结案例表。
- `8-QTL/output/result/108-figure_d_cima/108-6-{matrix,column,row}_default_prior.tsv` 与 `107-figure_d_v2/107-1-cms_annotation.tsv`：Figure D 矩阵。

提取时校验：Cicero 弧深等于共可及性分值、弧端点等于峰中点、step 3 五项判定与原项目 `failed_columns` 一致。

上游资源：

- 环境 PC1 关联与 ABF 精细定位：本课题环境 GWAS（`6-精细定位和共定位/04-finemapping_ABF`）。LD 由 plink `--r2 --ld-snp` 在项目基因型中相对锚定变异计算。
- 外部 GWAS：BBJ 红细胞计数（n = 153,512）；Jeong et al. 2018 高海拔队列氧合血红蛋白（n = 984）。coloc ABF 结果见 `6-精细定位和共定位/07-colocalization_ABF`、`15-highland_GWAS`。
- CIMA（Chinese Immune Multi-Omics Atlas，Yin et al. 2026）cis-eQTL / cis-caQTL：EXOC8 eQTL（CD4 Treg FOXP3，n = 406）；caQTL 峰 chr2:46,369,717-46,370,218（MAIT SLC4A10，n = 386）。
- CMS：本课题六人群逐变异原始 CMS（`104-final_audit/⭐104-10-raw_cms_core_region.tsv`）与显著 clump（`102-cms/⭐102-1-cms_clump.tsv`）。
- 基因模型：GENCODE v44 basic（GRCh38）。
- Cicero：FUSION 骨骼肌 snATAC-seq 的 Cicero gene-TSS 共可及性与 FUSION caQTL 共定位。
- Figure D：FUSION、CASCADE（FinnGen 免疫多组学）、OneK1K、CIMA 的 cis-QTL 共定位与 CMS 证据。

原图由 `8-QTL/R/112-figure_mentor/112-1-figure_mentor.R`（多组学注释，依赖 `R/111-figure_abc_extended/` 与 `R/106-final_visualization/106-2{3,4}-*.R`）和 `8-QTL/R/108-figure_d_cima/108-9-figure_D_cima_layout.R --column-rot=30`（Figure D）生成。多组学注释右列 M–P（效应量森林图、跨细胞类型 PP.H4、基序 logo）不在本仓库范围内。

## 坐标版本

全部坐标为 GRCh38。CIMA、FUSION 峰与 GENCODE v44 原生为 GRCh38；环境关联、BBJ / Jeong 2018 GWAS 与 CMS 原始为 GRCh37，原项目已用 UCSC liftOver（hg19ToHg38）转换，输入中只保留 GRCh38 坐标。

## 统计量

- PIP：环境 PC1 关联单因果变异近似贝叶斯因子（ABF）精细定位的后验包含概率。
- PP.H4：coloc 中两性状共享同一因果变异的后验概率；同时给出自定先验（*p*<sub>1</sub> = 10<sup>-3</sup>、*p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 5 × 10<sup>-5</sup>，coloc 要求时在区域内下调）与 coloc 默认先验（*p*<sub>1</sub> = *p*<sub>2</sub> = 10<sup>-4</sup>、*p*<sub>12</sub> = 10<sup>-5</sup>）。Step 7 使用默认先验。
- SNP.PP.H4：H4 成立时领先共享变异的条件后验。
- LD：与环境锚定变异的 *r*<sup>2</sup>。
- 五项共定位判定（step 3）：共享变异内两侧最小 *p* < 5 × 10<sup>-7</sup>；后验质量保留 ≥ 0.5；两组先验 PP.H4 ≥ 0.8；共享变异 ≥ 100。未全部满足者以红色标为 suggestive evidence 并写出未达标指标。
- 缺失与零值：LD 缺失画灰色；CMS 未打分画灰色短线；无共定位峰的 Cicero 轨道不写 PP.H4；综合热图无数据格画斜线，已检验未共定位为白色。

## 软件

R 4.6.0（`/usr/bin/Rscript`，与原项目绘图所用版本相同）；data.table 1.18.4、ggplot2 4.0.3、ggrepel 0.9.8、ggtext 0.1.2、patchwork 1.3.2、scales 1.4.0、viridisLite 0.4.3、ComplexHeatmap 2.30.0、circlize 0.4.18、stringr 1.6.0、knitr 1.51；poppler `pdftoppm`（PNG 转换）；Python ≥ 3.11 或 tomli（解析 conf，BigLin 环境 Python 3.10 + tomli 2.3.0）。

## 复现验证

- 原始脚本基线：在临时目录重跑 `112-1-figure_mentor.R` 与 `108-9-figure_D_cima_layout.R`，文字与原 PDF 完全一致。
- Step 0：以 `overwrite = true` 重新提取，18 张表与入库的 `input/` 逐字节一致。
- Step 1–6：统计量文字（PIP、*p* 值、PP.H4、SNP.PP.H4、共享变异数、判定结果、色标端点、轨道标签）与 `多组学注释.pdf` 逐条一致，散点、色带、基因模型与弧线目视一致。
- Step 7：文字与原 PDF 除图例“Nominal eQTL”一行外完全一致，热图格子与聚类顺序目视一致。
- 字体：全部 PDF 的 BaseFont 仅为 Arial、Arial-Italic 与 Symbol（plotmath 符号），每个 BT…ET 最多一个 Tj。

## 与原图的差异

- 不保留面板编号；每张图独立显示横坐标轴，并在页脚写明数据来源与统计量含义。
- 两列铺满 A4 宽度，绘图区高度随列宽按比例增加，字号保持原值。
- 显著性 *p* 一律小写斜体（原图为大写 *P*）；高亮基因名改为常规斜体（原图粗斜体），仍以深蓝色区分；色标不显示刻度线。
- EPAS1 GWAS 标题补充来源“(Jeong et al. 2018)”；caQTL 标题与 eQTL 统一为“资源 表型 类型, 细胞类型”。
- 修正原图 Cicero 面板的分轨错误：原脚本给子轨道标签加 PP.H4 后缀时未同步 TSS 与峰表，导致 EGLN1 多出一条只有 TSS 三角的空轨道，Endothelial（EGLN1）与 FAP（EPAS1）轨道丢失峰框与峰编号。现 TSS 三角与 P20、P26、P8 峰均回到所属轨道。

## 存在的问题

- Step 7 按热图实测尺寸出图（10.8 × 4.5 英寸），宽于 A4，与原图相同；列标签沿用原图的 30° 旋转（`column_rot`）。
- Step 3 中 EPAS1 的三个候选变异不在 CIMA caQTL 统计量中，轨道上无菱形，与原图一致。
- ggrepel 注释在少数位置与散点重叠，与原图相同（固定随机种子）。
