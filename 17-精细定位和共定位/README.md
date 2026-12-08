# 精细定位与共定位最小复现案例

本目录是一个可独立运行的教学案例：以 EPAS1 区域为例，完整演示**单因果变异精细定位**、
**多因果变异精细定位**、**共定位**与**区域关联作图**，并把结果与原始项目的同一案例逐项比对。
所有路径均为相对路径，整个目录复制到任何一台机器上都能运行。

案例内容：环青藏高原人群环境主成分一的关联信号，与尼泊尔藏族女性血红蛋白相关表型关联研究
（Jeong 等 2018）在 2 号染色体 46.02–47.48 Mb（EPAS1 所在区域）上的共享因果变异证据。

---

## 〇、目录结构

```text
17-精细定位和共定位/
├── run_pipeline.sh          一键运行，也可单独运行某一步
├── conf/                    每个步骤一个配置文件，另有绘图用的 Arial 字体度量
├── input/                   最小必要输入，约 1.5 MB
├── pipe/                    每个步骤一个总控脚本
├── R/                       精细定位、共定位与绘图
├── python/                  结果比对
├── script/                  读取配置的辅助工具
├── output/result/<步骤>/    完整精度的结果表
├── output/figure/<步骤>/    图及其同名数据文件
├── temp/<步骤>/             中间文件
├── log/                     运行日志
└── README.md
```

---

## 一、分析原理

### 1. 为什么需要精细定位

关联扫描给出的显著区域往往包含成百上千个彼此高度连锁的变异，单看 *p* 值无法区分哪一个是
因果变异。精细定位的做法是：把每个变异"是因果变异"当作一个假设，用**近似贝叶斯因子**
（approximate Bayes factor, ABF）衡量数据对该假设的支持程度，再结合先验概率得到
**后验概率**（posterior inclusion probability, PIP）。把变异按后验概率从高到低累加，
直到累计达到 95%，得到 **95% 可信集合**。

ABF 的前提是**区域内只有一个因果变异**。本案例因此还运行 **SuSiE**（sum of single effects），
它允许区域内存在多个独立信号，代价是需要一个与统计量匹配的**连锁不平衡（LD）矩阵**。

### 2. 共定位在回答什么问题

两份关联统计量（这里是"环境梯度"和"血红蛋白表型"）在同一区域都显著，有两种可能：
它们由**同一个**因果变异驱动，或者由**两个不同**但互相连锁的因果变异驱动。
`coloc` 把这两种可能连同其它情形写成五个互斥假设：

| 假设 | 含义 |
| --- | --- |
| H0 | 两侧都没有因果变异 |
| H1 | 只有环境关联一侧有因果变异 |
| H2 | 只有外部研究一侧有因果变异 |
| H3 | 两侧各有一个因果变异，但不是同一个 |
| H4 | 两侧共享同一个因果变异 |

输出是五个后验概率 PP.H0–PP.H4，和为一。**PP.H4 大于 0.8** 通常视为共定位证据充分。
注意 PP.H4 是**区域**的属性；某个变异"是那个共享因果变异"的概率，等于 PP.H4 乘以该变异在
H4 条件下的条件概率。

### 3. 本案例的三处关键统计处理

1. **响应标准差缩放。** 上游关联模型的响应变量是扣除潜在因子后的环境主成分，其标准差小于一
   （本例 0.7298）。效应量与标准误同除以这个数，再声明 `sdY = 1`，似然才正确。
2. **基因组膨胀因子校正。** 标准误乘以膨胀因子的平方根（本例 √1.7979），使贝叶斯因子与
   校准后的 *p* 值处在同一尺度。
3. **等位基因协调。** 两份统计量按染色体与位置配对后，还要比对等位基因对：方向一致的保留，
   顺序相反的把效应量取负、效应等位基因频率取 1 减。等位基因对对不上的直接剔除。
   回文变异（A/T、C/G）单独计数备查。

### 4. 整体流程

```text
输入：区域环境关联统计量 ──► 1-finemapping_ABF ──► 变异后验概率 + 95% 可信集合
                                    │
         区域基因型剂量 + 潜在因子 ──┼──► 2-finemapping_SuSiE ──► 独立信号 + 可信集合
                                    │
             外部研究区域统计量 ─────┴──► 3-colocalization_ABF ──► PP.H0–PP.H4 + 共享变异
                                                  │
                                                  ├──► 4-visualization ──► 区域关联图
                                                  └──► 5-validation ─────► 与原始项目比对
```

---

## 二、软件依赖与安装

计算与绘图分别在两个环境中进行，与原始项目一致。

| 用途 | 软件 | 本案例使用的版本 |
| --- | --- | --- |
| 精细定位与共定位 | R | 4.5.1（conda 环境 `GWAS`） |
| | coloc | 5.2.3 |
| | susieR | 0.14.2 |
| | data.table | 1.18.6.1 |
| | optparse | 1.9.1 |
| 作图 | R | 4.6.0（系统 R） |
| | tidyplots | 0.4.0 |
| | ggplot2 | 4.0.3 |
| | patchwork | 1.3.2 |
| 结果比对 | Python | 3.10.19（conda 环境 `BigLin`） |
| | pandas | 2.3.3 |
| 准备输入（仅在更换数据时需要） | PLINK | 1.9.0-b.8 |

安装：

```bash
conda create -n GWAS -c conda-forge -c bioconda r-base=4.5 r-data.table r-optparse \
    r-coloc r-susier plink
conda create -n BigLin -c conda-forge python=3.10 pandas
# 系统 R 中安装绘图包
Rscript -e 'install.packages(c("tidyplots", "patchwork"), repos = "https://cloud.r-project.org")'
```

换到别的机器后，只需修改 `conf/*.yaml` 中 `tools:` 一节的 `conda_sh`、`conda_env`、
`rscript_bin`、`python_bin`，其余内容不用动。

---

## 三、输入文件

全部位于 `input/`，总计约 1.5 MB。`input/00-input_provenance.tsv` 逐个记录了每份文件
在原始项目中的来源与截取方式。

### 1. `01-environmental_PC1_region_statistics.tsv.gz` — 环境关联统计量

候选区域内 3,529 个变异，每行一个变异。

| 字段 | 含义 |
| --- | --- |
| `component` | 环境变量名称，本例为环境主成分一 |
| `chromosome` / `position` | GRCh37 坐标 |
| `variant_id` | `染色体_位置_参考等位基因_备择等位基因` |
| `reference_allele` / `alternate_allele` | 参考与备择等位基因；效应量以**备择等位基因**为效应等位基因 |
| `minor_allele_frequency` | 次等位基因频率 |
| `degrees_of_freedom` | 回归自由度 |
| `effect_size_on_environment` | 环境尺度上的效应量，即每增加一个备择等位基因，环境值的变化 |
| `standard_error_on_environment` | 对应的标准误（**未**做膨胀因子校正，流程内再校正） |
| `test_statistic` | 检验统计量 |
| `unadjusted_p_value` / `calibrated_p_value` | 校正前、按基因组膨胀因子校正后的 *p* 值 |

### 2. `02-highland_GWAS_region_statistics/` — 外部研究统计量

同一窗口内三个外部表型，每个表型一份文件，各 2,458 个变异，字段顺序与通用外部研究格式一致：
`chromosome`、`base_pair_location`、`effect_allele`、`other_allele`、`beta`、
`standard_error`、`effect_allele_frequency`、`p_value`、`variant_id`、`rsid`。
效应量以 `effect_allele` 为参照。

`00-trait_manifest.tsv` 是表型清单，共定位按它逐个运行：

| 字段 | 含义 |
| --- | --- |
| `dataset` | 数据集代号 |
| `trait_id` | 表型标识，也是结果表里的主键 |
| `trait_label` | 表型的可读名称 |
| `trait_type` | `quantitative` 或 `case control` |
| `sample_size` | 该表型的样本量，定量性状用于由频率推定响应方差 |
| `statistics_file` | 统计量文件名，相对于清单所在目录 |

本例的三个表型分别是携氧血红蛋白浓度、以血氧饱和度为协变量的血红蛋白浓度、
不以血氧饱和度为协变量的血红蛋白浓度，均来自同一项研究的 984 名个体。
要加入新的外部表型，放一份同格式文件并在清单里追加一行即可。

### 3. `03-region_genotype_dosage.tsv.gz` — 区域基因型剂量

SuSiE 计算 LD 用。第一列 `variant_id`，第二、三列 `counted_allele`、`other_allele`，
其后 1,149 列为个体，取值 0/1/2，表示**备择等位基因**的拷贝数，缺失为 `NA`。
计数等位基因必须等于关联统计量的效应等位基因，否则效应方向与连锁符号不可比。

### 4. `04-latent_factor_environmental_PC1.tsv` — 潜在因子

上游关联模型所用的 9 个潜在因子（群体结构与隐藏混杂的代理变量），每行一个个体，
**行序必须与剂量矩阵的列序完全一致**。LD 矩阵要在扣除这些因子之后计算，才能与
条件于同一批协变量的关联统计量匹配。

### 5. `05-region_definition.tsv` — 区域定义

窗口范围、中心区域范围、先导变异及其校准 *p* 值。中心区域是由 clump 结果界定的核心区间，
窗口是中心区域两侧各外扩 500 kb 的范围。

### 6. `06-upstream_estimates.tsv` — 上游估计量

响应标准差、基因组膨胀因子、两侧样本量。这四个数来自上游的统计量验证与校准，不能臆造。

### 7. `07-region_protein_coding_genes.tsv` — 蛋白编码基因

窗口内 13 个蛋白编码基因的坐标，仅供作图。

### 8–9. `08-reference_results_region.tsv`、`09-reference_results_variant.tsv.gz`

原始项目在同一案例上的结果，供第 5 步比对使用，不参与任何计算。

---

## 四、运行

一键运行全部五步：

```bash
bash run_pipeline.sh
```

单独运行某一步（步骤之间有依赖，需按编号顺序）：

```bash
bash run_pipeline.sh 1-finemapping_ABF
bash run_pipeline.sh 2-finemapping_SuSiE
bash run_pipeline.sh 3-colocalization_ABF
bash run_pipeline.sh 4-visualization
bash run_pipeline.sh 5-validation
```

全流程约 16 秒，内存峰值约 1.2 GB（主要来自 SuSiE 的 3,529 × 3,529 相关矩阵）。
日志写入 `log/<步骤名>.log`。第 5 步在发现任何不一致时返回非零状态码，可直接当作验收关卡。

---

## 五、输出文件与指标解释

### `output/result/1-finemapping_ABF/`

- `⭐1-1-finemapping_variants.tsv`：每个变异一行。
  - `log_approximate_bayes_factor`：近似贝叶斯因子的对数，数据对"该变异是因果变异"的支持。
  - `posterior_inclusion_probability`：无条件后验概率，分母含"区域内没有因果变异"这一项。
  - `conditional_posterior_inclusion_probability`：以"区域内存在因果变异"为条件的后验概率，
    所有变异之和为一，可信集合由它构建。
  - `in_credible_set`：是否属于 95% 可信集合。
  - `standard_error`：已乘以膨胀因子平方根的标准误，后两步直接沿用。
- `⭐1-2-region_summary.tsv`：区域级摘要。`prior_probability_applied` 可能小于请求的先验，
  因为 `coloc` 在 `先验 × 变异数 ≥ 1` 时会自动把先验压到 `1/(变异数+1)`，这是软件行为，不是错误。

### `output/result/2-finemapping_SuSiE/`

- `⭐2-1-susie_variants.tsv`：并列给出单因果变异假设下与多因果变异假设下的后验概率，便于对照。
- `⭐2-2-susie_credible_sets.tsv`：每个独立信号一行。
  - `credible_set_purity`：集合内变异两两相关系数绝对值的最小值，低于 0.5 的集合会被丢弃。
  - `inconsistency_between_the_statistics_and_the_linkage_matrix`：统计量与 LD 矩阵的一致性
    诊断，越接近零越好。数值偏大说明 LD 与统计量不是同一批样本或同一组协变量。
  - `smallest_eigenvalue_of_the_linkage_matrix`：接近零的负值属于数值误差，正常。

### `output/result/3-colocalization_ABF/`

- `⭐3-1-colocalization_summary.tsv`：每个外部表型一行，按 PP.H4 降序。给出五个后验概率、
  参与检验的变异数、最可能的共享变异及其条件概率与联合概率（联合概率 = PP.H4 × 条件概率）。
  未通过显著性预筛选的表型保留一行，`outcome` 写明原因。
- `⭐3-2-colocalization_variants.tsv`：共享变异候选，按表型与条件概率排列。
  只有 PP.H4 ≥ 0.5 的表型才写出变异级结果。
- `3-3-harmonisation_quality_control.tsv`：等位基因协调的质控，包括翻转数、等位基因对不符数、
  回文变异数、频率差异中位数。覆盖率过低或频率差异过大时，共定位结果需谨慎解读。

### `output/figure/4-visualization/`

`⭐4-1-region_plot.pdf` 为 A4 竖版，五个面板共用横轴：

- **(a)** 外部表型与环境关联叠加在同一绘图区，左轴为外部表型、右轴为环境关联，两条虚线是各自
  标度上的全基因组显著性阈值；十字标出后验概率最高的候选共享因果变异，引线连到变异标注；
  文字块给出该变异的环境侧后验概率、区域的共享因果变异后验概率、二者之积（联合后验概率），
  以及同一区域内其它达成共定位的表型及其 PP.H4。
- **(b)** 环境关联，颜色为单因果变异后验概率。
- **(c)** 外部研究关联，颜色为共享因果变异的条件概率。
- **(d)** 多因果变异后验概率，按可信集合着色。
- **(e)** 蛋白编码基因轨道，EPAS1 单独着色。

`⭐4-1-region_plot.tsv` 是出图所用的全部数据，保留完整精度。
面板 (a) 需要双纵轴、引线与自绘图例，用 ggplot2 实现，其余面板用 tidyplots。

### `output/result/5-validation/`

`⭐5-1-validation_report.tsv` 给出每一类指标的比较条目数、一致条目数、最大绝对差与最大相对差。
`5-2-disagreements.tsv` 列出所有不一致项，正常情况下只有表头。

---

## 六、换成自己的数据

最少只需替换 `input/` 中的两份统计量，并更新 `input/05`、`input/06`：

1. **自己的关联统计量**（替换 `input/01`）：保持字段名不变；若没有做过基因组膨胀因子校正，
   把 `conf/1-finemapping_ABF.yaml` 的 `calibration_mode` 改为 `none`，
   并把 `input/06` 的膨胀因子填 1。
2. **响应标准差**（`input/06`）：若响应变量已标准化为单位方差，填 1。
   定量性状也可以改为直接向 `coloc` 提供 `sdY`，或改用 `type = "cc"` 并给出病例比例。
3. **外部 GWAS**（替换 `input/02-highland_GWAS_region_statistics/`）：转成同样的十列格式，
   坐标必须与自己的统计量同一参考基因组，不同则先用 `liftOver` 或 `CrossMap` 转换；
   再在 `00-trait_manifest.tsv` 中登记。要加几个表型就加几行，共定位会逐个运行。
   病例对照性状把清单里的 `trait_type` 写成 `case control`。
4. **区域定义**（`input/05`）：填自己的窗口与中心区间。窗口过窄会把真实信号截断，
   过宽会引入独立信号而违反单因果变异假设，常用做法是先导变异两侧各 500 kb。
5. **LD 来源**（替换 `input/03`、`input/04`）：见下一节。没有个体基因型时可跳过第 2 步，
   第 1、3 步不需要 LD。

---

## 七、到哪里取更多汇总统计量

以下服务器目录与下载地址均来自原始项目的配置与数据清单，未经核实的不列。
计算服务器为**华西服务器**（`10.91.202.34`，无外网，需先在本地下载再上传）。

### 人类表型 GWAS

| 数据集 | 华西服务器目录 | 公开下载地址 |
| --- | --- | --- |
| BioBank Japan（220 个性状） | `/home/libowen/Database/BBJ/` | GWAS Catalog，`http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/`，逐性状的 GCST 编号见 `/home/libowen/Database/GWAS_SumStats/traits_master.tsv` |
| China Kadoorie Biobank（218 个性状） | `/home/libowen/Database/CKB/GVP000017/` | 原始项目的数据清单未记录下载地址，取数前请向数据管理者确认 |
| Pan-UK Biobank 东亚亚群（62 个性状） | `/home/libowen/Database/pan-UKBB/` | `s3://pan-ukb-us-east-1/sumstats_flat_files/` |
| Taiwan Precision Medicine Initiative（719 个性状） | `/home/libowen/Database/TPMI/tpmi_gwas_data/` | `https://pheweb.ibms.sinica.edu.tw/download/saige_gwas/<性状编号>` |
| 已协调为统一格式的上述四套数据 | `/home/libowen/Database/GWAS_SumStats/harmonized/{bbj,ckb,panukbb,tpmi}` | 同上 |
| 本案例使用的尼泊尔藏族女性生理表型 GWAS | `/home/07-luolintao/57-OLQ-finemap-coloc/data/jeong_2018/physiological/TBTN_GWAS_Physiological` | Dryad，`doi:10.5061/dryad.bp46m`，文件 `JEONG_TBTN_GWAS_PHYSIOLOGICAL.tar` |

性状、样本量与下载地址的总清单：`/home/libowen/Database/GWAS_SumStats/traits_master.tsv`。

### 表达与剪接数量性状

| 资源 | 华西服务器目录 | 说明 |
| --- | --- | --- |
| GTEx v8 显著 eQTL | `/home/libowen/Database/FunctionalAnnot/GTEx_Analysis_v8_eQTL` | 按组织分文件，坐标为 GRCh38 |
| GTEx v8 eQTL 与 sQTL 的 mashr 顶点变异 | `/home/libowen/Database/FunctionalAnnot/gtex_v8_cis_qtls_mashr.tar.gz` | 其中 `gtex_v8.sqtls.all_top.z_beta.txt.gz` 为剪接数量性状 |
| 坐标转换链文件 | `/home/libowen/Database/liftOver/hg19ToHg38.over.chain.gz` | GRCh37 统计量与 GTEx 比对前必须转换 |

GTEx 的公开下载入口为 GTEx Portal 的下载页面（`https://gtexportal.org/home/downloads/adult-gtex`）。

**重要提醒：** 上述 GTEx 文件只包含达到显著的变异–基因对与每个基因的顶点变异，**不含 cis 窗口内
全部变异的名义统计量**，因此不能用来算共定位后验概率，只能做查找。要做 eQTL 共定位，需要
提供全量名义统计量的资源（例如 eQTL Catalogue 的完整汇总统计量）。

---

## 八、LD 矩阵怎么来

SuSiE 对 LD 与统计量的匹配程度非常敏感，错配会制造假的独立信号。按可靠性从高到低：

1. **同一批个体的基因型（本案例的做法）。** 取区域内变异的等位基因剂量，先对截距与潜在因子
   回归取残差，再求相关矩阵。这样 LD 与"条件于潜在因子"的关联统计量来自同一个模型。
   准备方式（在有个体基因型的机器上执行一次）：

   ```bash
   plink --bfile <基因型前缀> --extract <区域变异列表> --chr <染色体> \
         --recode A-transpose --keep-allele-order --out region
   ```

   把 `region.traw` 的第 2、5、6 列与第 7 列起的剂量整理成 `input/03` 的格式即可。
   务必加 `--keep-allele-order`，否则计数等位基因会被 PLINK 换成次等位基因，符号全错。

2. **同祖源的外部参考面板。** 华西服务器上有千人基因组第三阶段数据
   （`/home/libowen/Database/1000G_Phase3_v5_Reference/`，GRCh37）与 LD 参考
   （`/home/libowen/Database/LDREF/GRCh37/`）。选与研究人群祖源最接近的亚群，
   用 `plink --r square` 计算相关矩阵。样本量小于数百时估计噪声很大。

3. **与统计量不匹配的面板。** 不建议。此时请只报告第 1、3 步（ABF 精细定位与共定位）的结果，
   它们不需要 LD。

无论用哪种来源，都要检查 `⭐2-2-susie_credible_sets.tsv` 中的一致性诊断与可信集合纯度。

---

## 九、与原始项目的一致性

第 5 步在 52,281 个数值上逐项比较（3 个外部表型的区域级与变异级结果、3,529 个变异的精细定位
结果、全部等位基因信息），结果全部一致，最大绝对差 1.0×10⁻¹³，最大相对差 4.7×10⁻¹³，
属于浮点运算的正常范围。三个表型的共享因果变异后验概率分别为 0.9816、0.9780、0.9751，
与原始项目完全对应。

多因果变异分析在原始项目的 EPAS1 区域上没有数值结果可比（该步骤使用的区域清单带有过时的
区域标识，这一区域因此未被计算）。为确认本案例的 SuSiE 实现与原始代码等价，另取原始项目中
有 SuSiE 结果的区域 `PC1_chr16_33073990_34073990` 作了一次交叉核对：

| 指标 | 原始项目 | 本案例代码 |
| --- | --- | --- |
| 可信集合数 | 1 | 1 |
| 集合大小 | 1 | 1 |
| 覆盖率 | 0.999883094833087 | 0.999883094833384 |
| 纯度 | 1 | 1 |
| 主导变异 | 16_33573990_T_C | 16_33573990_T_C |
| 主导变异后验概率 | 0.999884071377074 | 0.999884071377364 |

---

## 十、软件与文献

| 软件 | 仓库 | 原始文献 |
| --- | --- | --- |
| coloc | https://github.com/chr1swallace/coloc | Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genetics*. 2014;10(5):e1004383. |
| | | Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genetics*. 2021;17(9):e1009440. |
| susieR | https://github.com/stephenslab/susieR | Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with application to genetic fine mapping. *Journal of the Royal Statistical Society Series B*. 2020;82(5):1273–1300. |
| | | Zou Y, Carbonetto P, Wang G, Stephens M. Fine-mapping from summary data with the "sum of single effects" model. *PLoS Genetics*. 2022;18(7):e1010299. |
| PLINK | https://github.com/chrchang/plink-ng | Chang CC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience*. 2015;4:7. |
| data.table | https://github.com/Rdatatable/data.table | — |
| tidyplots | https://github.com/jbengler/tidyplots | Engler JB. tidyplots empowers life scientists with easy code-based data visualization. *iMeta*. 2025;e70018. doi:10.1002/imt2.70018 |

近似贝叶斯因子的精细定位方法：Wakefield J. A Bayesian measure of the probability of false discovery
in genetic epidemiology studies. *American Journal of Human Genetics*. 2007;81(2):208–227.

本案例的外部关联研究：Jeong C, Witonsky DB, Basnyat B, et al. Detecting past and ongoing natural
selection among ethnically Tibetan women at high altitude in Nepal. *PLoS Genetics*. 2018;14(9):e1007650.
