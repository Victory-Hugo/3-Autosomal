# 环境关联变异最小复现案例

本目录是一个可独立运行的教学案例：以 EPAS1 区域为例，完整演示**环境变量准备**、
**潜在因子确定与拟合**、**LFMM 2 环境关联检验**、**膨胀因子校准与显著性判定**与
**区域关联作图**，并把结果与原始项目的同一案例逐项比对。所有路径均为相对路径，
整个目录复制到任何一台机器上都能运行。

案例内容：环青藏高原 1149 名个体的八个环境变量，与 2 号染色体 46.02–47.48 Mb（EPAS1 所在区域）3529 个变异的关联证据。

---

## 〇、目录结构

```text
18-环境关联变异/
├── run_pipeline.sh          一键运行，也可单独运行某一步
├── conf/                    每个步骤一个配置文件，另有绘图用的 Arial 字体度量
├── input/                   最小必要输入，约 24 MB
├── lib/R/                   案例自带的 R 包（lfmm、BEDMatrix 及其依赖）
├── pipe/                    每个步骤一个总控脚本
├── python/                  环境变量准备、关联检验、校准与比对
├── R/                       潜在因子拟合、官方实现核对与作图
├── script/                  读取配置的辅助工具
├── output/result/<步骤>/    完整精度的结果表
├── output/figure/<步骤>/    图及其同名数据文件
├── temp/<步骤>/             中间文件
├── log/                     运行日志
└── README.md
```

---

## 一、分析原理

### 1. 环境关联分析在回答什么问题

全基因组关联研究把表型作为响应变量；**环境关联分析**（genotype–environment association）把个体所处的环境作为响应变量，寻找等位基因频率随环境梯度系统变化的位点，用来发现**局部适应**的候选变异。本案例的环境梯度是海拔、经度、纬度、温度、太阳辐射、降水量，以及由这六个变量张成的两个环境主成分。

难点在于**群体结构**：祖源不同的人群既在遗传上分化，又往往居住在不同的环境里，
于是任何一个随祖源变化的位点都会与环境"相关"。不处理这一混杂，假阳性会淹没真信号。

### 2. LFMM 2 怎么处理群体结构

**潜在因子混合模型**（latent factor mixed model, LFMM）把基因型矩阵写成

```text
基因型 = 环境变量 × 效应量 + 潜在因子 × 载荷 + 噪声
```
潜在因子 **U** 是从数据本身估计出来的、个体层面的隐藏变量，充当群体结构与其它隐藏混杂的代理。LFMM 2 用**岭回归的解析解**同时估计效应量与潜在因子，比第一代的吉布斯抽样快几个数量级，且结果确定（Caye 等 2019）。关键参数是潜在因子数目 **K**：取得太少，群体结构没吸收干净，统计量膨胀；取得太多，真实的环境信号被潜在因子吸收，功效下降。

### 3. 整体流程

```text
环境信息总表 ──► 1-environment ──► Z 分数环境变量矩阵 + 环境主成分
                      │
剪枝基因型 ───────────┼──► 2-latent_factor ──► 交叉验证确定 K + 拟合潜在因子
                      │
区域基因型 ───────────┤
上游潜在因子 ─────────┴──► 3-association ──► 效应量、检验统计量、原始 p 值
                                   │              └─► 与 lfmm 官方实现核对
                                   │
上游膨胀因子与阈值 ────────────────┴──► 4-calibration ──► 校准 p 值 + 显著变异 + 候选区域
                                                  │
                                                  ├──► 5-visualization ──► 区域关联图
                                                  └──► 6-validation ─────► 与原始项目比对
```

---

## 二、软件依赖与安装

| 用途 | 软件 | 本案例使用的版本 |
| --- | --- | --- |
| 环境变量、关联检验、校准与比对 | Python | 3.10.19（conda 环境 `BigLin`） |
| | numpy | 2.2.6 |
| | pandas | 2.3.3 |
| | scipy | 1.15.2 |
| | openpyxl | 3.1.5 |
| 潜在因子与作图 | R | 4.6.0（系统 R） |
| | lfmm | 1.1 |
| | BEDMatrix | 2.0.4 |
| | RSpectra | 0.16.2 |
| | data.table | 1.18.6.1 |
| | optparse | 1.7.5 |
| | tidyplots | 0.3.1 |
| | ggplot2 | 4.0.3 |
| | patchwork | 1.3.2 |
| 准备输入（仅在更换数据时需要） | PLINK | 1.9.0-b.8 |

`lfmm` 与 `BEDMatrix` 已随案例装在 `lib/R/`，各步骤通过 `R_LIBS_USER` 加载，不污染系统库。
其余 R 包与 Python 包的安装：

```bash
conda create -n BigLin -c conda-forge python=3.10 numpy pandas scipy openpyxl plink
Rscript -e 'install.packages(c("data.table", "optparse", "RSpectra", "tidyplots",
                               "ggplot2", "patchwork"),
                             repos = "https://cloud.r-project.org")'
# 若需重装案例自带的两个包
Rscript -e 'install.packages(c("BEDMatrix", "lfmm"), lib = "lib/R",
                             repos = "https://cloud.r-project.org")'
```

换到别的机器后，只需修改 `conf/*.yaml` 中 `tools:` 一节的 `conda_sh`、`conda_env`、
`python_bin`、`rscript_bin`、`r_libs`，其余内容不用动。

---

## 四、运行

一键运行全部六步：

```bash
bash run_pipeline.sh
```

单独运行某一步（步骤之间有依赖，需按编号顺序）：

```bash
bash run_pipeline.sh 1-environment
bash run_pipeline.sh 2-latent_factor
bash run_pipeline.sh 3-association
bash run_pipeline.sh 4-calibration
bash run_pipeline.sh 5-visualization
bash run_pipeline.sh 6-validation
```

全流程约 110 秒，内存峰值约 1.2 GB（主要来自第 2 步把 1149 × 15,853 的剪枝基因型矩阵
整体读入内存）。其中第 2 步的交叉验证约占 80 秒，是唯一值得调整的开销：把
`conf/2-latent_factor.yaml` 的 `cross_validation_folds` 或 `cross_validation_variants`
调小即可加速。日志写入 `log/<步骤名>.log`。第 3 步与第 6 步在发现不一致时返回非零状态码，
可直接当作验收关卡。

## 五、软件与文献

| 软件 | 仓库 | 原始文献 |
| --- | --- | --- |
| lfmm | https://bcm-uga.github.io/lfmm/ | Caye K, Jumentier B, Lepeule J, François O. LFMM 2: fast and accurate inference of gene-environment associations in genome-wide studies. *Molecular Biology and Evolution*. 2019;36(4):852–860. doi:10.1093/molbev/msz008 |
| | | Frichot E, Schoville SD, Bouchard G, François O. Testing for associations between loci and environmental gradients using latent factor mixed models. *Molecular Biology and Evolution*. 2013;30(7):1687–1699. |
| BEDMatrix | https://github.com/QuantGen/BEDMatrix | — |
| RSpectra | https://github.com/yixuan/RSpectra | — |
| PLINK | https://github.com/chrchang/plink-ng | Chang CC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience*. 2015;4:7. |
| data.table | https://github.com/Rdatatable/data.table | — |
| tidyplots | https://github.com/jbengler/tidyplots | Engler JB. tidyplots empowers life scientists with easy code-based data visualization. *iMeta*. 2025;e70018. doi:10.1002/imt2.70018 |

多重检验校正：Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B*. 1995;57(1):289–300.

基因组膨胀因子：Devlin B, Roeder K. Genomic control for association studies.
*Biometrics*. 1999;55(4):997–1004.
