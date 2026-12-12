---
name: genome-atlas
description: "Turn one person's own genetic data into an audited, reproducible, bilingual (中文/English) single-file HTML report. Array route for WeGene / 23andMe-style SNP-array exports (GRCh37); whole-genome route for FASTQ / BAM / CRAM at about 30x. Covers QC, Y and mtDNA haplogroups, ancestry PCA, evidence-graded trait and pharmacogenomic sites, ClinVar, ROH, polygenic scores, and (whole genome) callable mask, local ancestry, ancient DNA, HLA, structural variants, archaic introgression. Use when a user gives their own raw genotype or sequencing file and asks to analyse, explore, interpret, or report on their genome, 芯片, or 全基因组. Never for diagnosis or dosing."
---

# Genome Atlas — 单文件 skill

> 本文件是 Genome Atlas 的完整入口。它**不内嵌代码**：脚本、位点面板、报告模板留在 GitHub 仓库
> `DayuGuo/genome-atlas-skill` 里，由下面第 1 步按**发布标签**下载。代码只有一份来源。
>
> `array/SKILL.md` 和 `wgs/SKILL.md` 只是指向本文件的说明，不要把它们注册成第二个 skill。

你（AI agent）的任务是：**取回与本文件匹配的流水线 → 运行它 → 诚实地写结论 → 自检后交付**。
脚本负责数字，你负责把数字写成有可信度分层、普通人能读懂的句子。不要为了让报告更有趣而绕过下面的规则，也不要自己重写脚本。

## 0. 先判断走哪条路线

| 用户给的文件 | 路线 | 代码目录 | 参考数据 | 耗时 |
|---|---|---|---|---|
| WeGene / 23andMe 风格文本（rsid、染色体、位置、基因型，GRCh37，约 50–100 万位点） | **芯片版 array** | `array/` | ≈45 GB | 数小时（审计与填补最久） |
| CRAM / BAM（已排序、已建索引）或一对 FASTQ，30× 左右，GRCh37 | **全基因组版 wgs** | `wgs/` | ≈60 GB | 半天到一天 |

- 两条路线**约定不通用**：芯片版的「没测到不等于没有」、子集评分误差修正，在全基因组上是错的；全基因组版的可调用掩膜、先填参考纯合再转坐标，在芯片上没有意义。选定后只读对应小节。
- 不适用：GRCh38 坐标的数据（先转到 GRCh37）；低于 10× 的测序（拷贝数、STR、体细胞几步不可靠）；医学诊断、用药剂量决定。
- 判断不了时问用户一句：文件是芯片导出的文本，还是测序的 FASTQ/BAM/CRAM？

开始前向用户说明并确认：需要联网下载几十 GB 参考数据；需要约 60–80 GB 磁盘；芯片版需要 Java、plink2、Python 包，全基因组版还需要 conda/mamba；全流程要跑数小时。

## 1. 取回流水线（固定版本）

版本针定发布标签 `v1.0.1`。需要别的快照时只允许用户显式设置 `GA_REF` 为完整的 40 位 SHA。下载失败就停下告诉用户，不要改用别的来源、别的标签，或仓库默认分支。

```bash
set -euo pipefail
GA_REPO=https://github.com/DayuGuo/genome-atlas-skill
GA_REF="${GA_REF:-v1.0.1}"
GA_HOME="${GA_HOME:-$PWD/genome-atlas-run}"
mkdir -p "$GA_HOME"
cd "$GA_HOME"
if [ ! -d src/array ] || [ ! -d src/wgs ]; then
  rm -rf src _ga_extract ga.tgz
  mkdir -p _ga_extract
  curl -fL --retry 3 -o ga.tgz "$GA_REPO/archive/refs/tags/${GA_REF}.tar.gz" \
    || curl -fL --retry 3 -o ga.tgz "$GA_REPO/archive/${GA_REF}.tar.gz"
  tar -xzf ga.tgz -C _ga_extract
  top=$(python3 -c 'import tarfile; t=tarfile.open("ga.tgz"); print(t.getmembers()[0].name.split("/")[0]); t.close()')
  test -n "$top"
  test -d "_ga_extract/$top"
  mv "_ga_extract/$top" src
  rm -rf _ga_extract ga.tgz
fi
test -f src/array/run_all.sh
test -f src/wgs/run_all.sh
```

- 之后所有相对路径都以 `src/array` 或 `src/wgs` 为根。**不要改动目录结构**：脚本用自身位置定位 `panel/`、`templates/`、`config.yaml`。
- 脚本、面板、模板一律用仓库里的版本，不要自己重写或「优化」。
- 若你是在本仓库的工作副本里读到本文件，旁边已经有 `array/` 和 `wgs/`，直接用那个副本，不要再下载一份不同版本。

## 2A. 芯片版 array：环境与配置

```bash
cd "$GA_HOME/src/array"
cp config.example.yaml config.yaml
```

`config.example.yaml` 在 `array/` 下，不在仓库根目录。编辑 `config.yaml`：`sample_id`、`name_zh`、`name_en`、`sex`、`input`（用户文件的路径，建议放 `work/data/input.txt`）、`threads`。
参考人群默认是东亚（EAS / CHB / CHS）；样本不是东亚人时，按 1000 Genomes / HGDP 的标签改 `ref_superpop`、`ref_subpops`、`axis_pops`、`hgdp_region`、`hgdp_focus`、`hgdp_second`。

```bash
python3 -m pip install -r requirements.txt
command -v java >/dev/null || echo "需要 Java（Beagle、haplogrep3）"
bash setup/download_references.sh
```

plink2：x86_64 从 https://www.cog-genomics.org/plink/2.0/ 下载 Linux 版，放到 `work/tools/plink2` 并 `chmod +x`。ARM64 没有预编译版，在 `array/` 下运行 `bash setup/build_plink2_arm64.sh`（需要 conda）。参考数据约 45 GB，脚本可重跑，已有的文件会跳过。

## 2B. 全基因组版 wgs：环境与配置

```bash
cd "$GA_HOME/src/wgs"
cp config.example.yaml config.yaml
```

编辑 `config.yaml`：`sample_id`、`name_zh`、`name_en`、`sex`、`reads`（CRAM 或 BAM；或 `fastq1` / `fastq2`）、可选 `vendor_vcf`、`threads`、`mem_gb`、参考人群（`ref_superpop`、`ref_subpops`、`axis_pops`、`local_ancestry_*`）。

```bash
bash setup/00_install_tools.sh
bash setup/02_download_references.sh
bash setup/03_build_prs_reference.sh
python3 setup/04_fetch_scores.py
```

- 需要 mamba、micromamba 或 conda。`00_install_tools.sh` 会建 `work/tools/env`，并安装 PharmCAT、Picard、Cyrius、FLARE 等。
- x86_64 上它会下载 plink2。ARM64 上它会停下并要求先运行 `bash setup/00b_build_plink2_arm64.sh`，然后再跑一次 `00_install_tools.sh`。不要改用芯片版目录里的同名脚本，两条路线的 `env.sh` 不同。
- 参考数据约 60 GB。古代 DNA 面板默认会下；只要参考基因组、不要 AADR 时用 `WITH_AADR=0`。不要古老人类片段时用 `WITH_SPRIME=0`。这两个变量只影响下载。
- 从 FASTQ 起步时：`bash setup/01_align.sh`，然后把 `reads` 指向生成的 CRAM。

## 3. 运行

在对应路线的目录里：

```bash
bash run_all.sh
```

`run_all.sh` 按顺序跑完全部分析，在写文案那一步停下（array 写 `work/report_text.yaml` 之前；wgs 在第 30 步之后、第 31 步之前），等你写 `work/report_text.yaml`。
**任何一步失败就停下来查原因，不要跳过、不要改脚本绕过、不要用示例报告里的数字填洞。** 需要逐步跑时，按下面对应的顺序。命令都在该路线目录下执行。

### 芯片版顺序

| # | 命令 | 做什么 | 关键输出 |
|---|---|---|---|
| 1 | `python3 scripts/01_convert.py` | 转 parquet/duckdb，基本 QC | `work/results/summary_basic.tsv` |
| 2 | `python3 scripts/02_y_haplogroup.py` | Y 单倍群（ISOGG 树下行） | `work/results/y_haplogroup.txt` |
| 3 | `python3 scripts/03_mt_haplogroup.py` | mtDNA 单倍群（haplogrep3） | `work/results/mt_haplogrep3/` |
| 4 | `python3 scripts/04_trait_panel.py` | 性状/PGx 位点 + Ensembl 链方向校验 | `work/results/trait_panel_report.tsv` |
| 5 | `bash scripts/05_ancestry_pca.sh` | 1000G PCA，样本投影 | `work/results/ancestry/` |
| 6 | `python3 scripts/06_clinvar_screen.py` | ClinVar 坐标 + 等位基因匹配 | `work/results/clinvar_screen.tsv` |
| 7 | `python3 scripts/07_ancestry_plot.py` | 参考超级人群内部 PCA | `work/results/ancestry_summary.txt` |
| 8 | `python3 scripts/08_roh.py` | 纯合片段 | `work/results/roh.tsv` |
| 9 | `python3 scripts/09_prs.py`；`PRS_GROUP=biomarker python3 scripts/09_prs.py` | 子集 PRS（**只作误差对照，不是结果**） | `work/results/prs_*.tsv` |
| 10 | `python3 scripts/10_hgdp_pca.py` | hg19→hg38 liftover，HGDP 区域 PCA | `work/results/hgdp_ancestry_summary.txt` |
| 11 | `python3 scripts/13_fun.py` | 染色体级轴指数、X 祖源、低频等位基因 | `work/results/fun_*.tsv` |
| 12 | `python3 scripts/audit_harmonization.py` | 对齐统计、PAR 检查、ClinVar 一致性 | `work/audit/qc_and_harmonization.json` |
| 13 | `python3 scripts/audit_traits_pgx.py` | 证据等级表、PGx 基因型表 | `work/audit/05_*.tsv`、`03_*.tsv` |
| 14 | `python3 scripts/audit_prs_validation.py` | 子集 vs 完整评分误差实测（约 1 小时） | `work/audit/04_prs_validation.tsv` |
| 15 | `bash scripts/dedup_ref.sh && bash scripts/14_impute.sh` | Beagle 填补 | `work/results_v2/imputed/` |
| 16 | `bash scripts/16_impute_accuracy.sh` | 遮蔽自检 | `work/results_v2/impute_check/summary.tsv` |
| 17 | `python3 scripts/15_prs_imputed.py` | 填补后 PRS（按参考 MAF 过滤） | `work/results_v2/prs_imputed.tsv` |
| 18 | `python3 scripts/17_build_v2_data.py` | 汇总报告数据 | `work/results_v2/report_data_v2.json` |
| 19 | **写 `work/report_text.yaml`** | 结论文案 | — |
| 20 | `python3 scripts/18_html_report_v2.py` | 渲染报告 | `work/report/report.html` |

芯片版的渲染脚本在 `work/report_text.yaml` 不存在时直接退出，不会用示例文案出报告。`run_all.sh` 发现文案缺失也会在渲染前停下。

### 全基因组版顺序

| # | 命令 | 做什么 |
|---|---|---|
| 01 | `bash scripts/01_normalize.sh` | 左对齐、拆多等位、取 PASS、建可调用掩膜 |
| 02 | `bash scripts/02_recall_x_mt.sh` | 按正确倍性重调 X，MT 全深度 pileup |
| 03 | `python3 scripts/03_complete_set.py` | **补全基因型集**（掩膜内参考纯合显式写出） |
| 04 | `bash scripts/04_ancestry_pca.sh`，`python3 scripts/04b_ancestry_summary.py`，`python3 scripts/04c_axis_index.py` | 全球与人群内 PCA、逐染色体轴指数 |
| 05 | `python3 scripts/05_y_haplogroup.py` | Y 单倍群（从 YFull 树根向下；女性或 Y 覆盖不足则记为未评估） |
| 06 | `python3 scripts/06_mtdna.py`，`python3 scripts/06b_mt_disease.py` | mtDNA 单倍群、异质性、疾病位点 |
| 07 | `bash scripts/07_annotate.sh`，`python3 scripts/07b_clinvar_tables.py`，`python3 scripts/07c_gnomad_lookup.py` | ClinVar、后果注释、频率、LoF 表 |
| 08–09 | `python3 scripts/08_aadr_extract.py`，`bash scripts/09_aadr_pca.sh`，`python3 scripts/09b_aadr_summary.py` | 古代 DNA 面板与投影 |
| 10a–11 | `bash scripts/10a_cyrius.sh`，`bash scripts/10b_t1k.sh`，`bash scripts/10_pharmcat.sh`，`python3 scripts/11_pgx_extra.py` | Cyrius（CYP2D6）、T1K（HLA 与 KIR）、PharmCAT、扩展 PGx 位点 |
| 12 | `python3 scripts/12_prs.py` | 多基因评分 |
| 13 | `python3 scripts/13_sv_filter.py`，`bash scripts/13b_smn.sh` | 结构变异（深度按本样本的全基因组平均归一）与 SMN1/SMN2 拷贝数 |
| 14–15 | `bash scripts/14_phase_reads.sh`，`python3 scripts/14b_phase_summary.py`，`bash scripts/15_phase_statistical.sh` | 读段相位、统计相位 |
| 16–17 | `bash scripts/16_local_ancestry.sh`，`bash scripts/16b_local_ancestry_calibration.sh`，`python3 scripts/17_local_ancestry_summary.py`，`python3 scripts/17b_local_ancestry_calibrated.py` | 局部祖源与**留出校准** |
| 18–19 | `python3 scripts/18_archaic.py`，`python3 scripts/19_archaic_genes.py` | 古老人类片段与所覆盖基因 |
| 20–22 | `python3 scripts/20_mutation_spectrum.py`，`python3 scripts/21_somatic.py`，`bash scripts/22_telomere.sh` | 96 类突变谱、克隆性造血、端粒读段 |
| 23–27 | `python3 scripts/23_bloodgroups.py`，`python3 scripts/24_kir.py`，`python3 scripts/25_hla_disease.py`，`python3 scripts/26_behaviour_prs.py`，`python3 scripts/27_candidate_genes.py` | 血型、KIR、HLA 疾病关联、行为评分、候选基因 |
| 30 | `python3 scripts/30_build_report_data.py` | 汇总报告数据 |
| — | **写 `work/report_text.yaml`** | 结论文案 |
| 31 | `python3 scripts/31_html_report.py` | 渲染报告到 `work/report/report.html` |

全基因组版的核心前提：**厂商 VCF 只列变异位点，「不在 VCF 里」不等于「参考纯合」，也可能根本没测到。** 所有与参考人群的比较都必须用 `03_complete_set.py` 的补全集；跳过它，PCA 会被拉向中心，PRS 会系统性偏低。

古代 DNA 三步**不会**因为把 `config.yaml` 里的 `aadr_modern` / `aadr_ancient_prefix` 留空就跳过。这两项会被读进配置，但 `08_aadr_extract.py` 用的是脚本里的人群名单。文件没下载时这一步会失败；失败就停。`WITH_AADR=0` 只跳过下载。

Cyrius、T1K、SMNCopyNumberCaller 由 10a、10b、13b 调用。工具或参考库没装上时，对应步骤写 `status.txt`，内容是 `not_assessed`，流水线继续。报告里这些位置要写「未评估」。不要补一个看起来像测出来的基因型。Cyrius 只有在自己的 Filter 为 PASS 时才作为 PharmCAT 的外部调用。T1K 不读 CRAM：10b 会先抽出 MHC、KIR 窗口和未比对读段，再做成 FASTQ。SMN 的拷贝数只用 SMNCopyNumberCaller，不用这两个基因上的原始深度。

Y 单倍群从 YFull 树根往下走，不限定在 O。进到 O 之后才把参考基因组等位基因当作祖先态，因为 GRCh37 的 Y 在 O 里面是祖先型，出了 O 就不是。女性、Y 覆盖太少、或没有任何分支有足够的衍生位点时，结果是「未评估」。

常见缺失基因的拷贝数来自 `panel/cnv_loci.tsv` 上的深度除以本样本的常染色体平均深度。血型 ABO 只在三个定义位点都有 `n_alt` 且两个 B 位点一致时给出常见等位基因模型，并写明以血清学为准。测序平台只在 `config.yaml` 的 `platform` 里有字时才出现。芯片与全基因组的对照计数只使用 `chip_vs_wgs_summary.tsv` 里实际存在的列；没有这份文件就写未评估。

`31_html_report.py` 在 `work/report_text.yaml` 不存在时会退回 `example/report_text.yaml`，只打印一行警告。那份文案属于示例样本。**不要交付这次渲染。**

## 4. 写结论（这是你的工作，脚本不替你写）

复制该路线的 `example/report_text.yaml` 到 `work/report_text.yaml`，**逐句重写**。示例是一位东亚样本的真实文案，只用来看格式和语气，不能沿用其结论。每个值是 `[中文, English]`。数字不要手打，用 `{占位符}`。

### 两条路线通用

1. **分三层写摘要**：很可靠 / 比较可靠 / 仅供参考。
2. **「没测到」≠「没有」**。凡写「未检出」，必须说明是在哪个范围内没检出。
3. **祖源只写参考面板内的相对位置**：「最近的参考人群中心是 X」；不写籍贯、民族、「证明是 X 人」。轴指数是坐标，不是百分比。
4. **多基因评分**：百分位写明「在参考人群的 N 个人中」，不写「在所有中国人中」。90 以上或 10 以下才值得提。百分位不是疾病概率。
5. **行为、认知、运动、长寿、睡眠位点**统一为「部分研究提过，效应小，个人看不出」；不写「你更擅长」「你的性格是」。删除智力、人格、政治倾向、性取向、犯罪相关的推断。
6. **APOE** 写基因型与「人群水平风险因素」，不写致病、不写固定倍数。**ROH** 写「未见提示近亲婚配的长片段」，不写「父母无亲缘」。
7. **每条读数标证据等级** A/B/C/D 和来源标签（见下一节）。
8. **通俗**：读者是没学过遗传学的人。先说这意味着什么，再说可信到什么程度，一到两句。
9. 报告末尾保留免责声明；涉及用药的每一句都带「用药前经临床级检测确认」。

### 芯片版专用

- 凡写「未检出」，必须带「在测过的位点里」；HLA、CYP2D6、G6PD、罕见变异、CNV 一律注明未覆盖。
- **PGx 只写等位基因，不写表型**，除非该基因所有主要等位基因都在芯片上（NUDT15、VKORC1、ALDH2 可以）。CYP2C19 缺 *17，不能写「代谢正常」。DPYD rs1801159 是 *5 正常功能，不是可操作变异。HLA 标签 SNP 不是 HLA 分型。
- **单 SNP 不推单倍型**：TAS2R38 要三位点；ABO 只能写「常见等位基因模型预测 X 型，以血清学为准」；ACE 优先用 rs1799752 插缺本身。
- **PRS 只用填补后结果**（`prs_imputed.tsv`），子集结果作附录并画实测误差。填补版、子集版、GP 敏感性三者方向不一致的评分不进正文。
- **MTHFR** 只写基因型与酶活性，不推同型半胱氨酸、不建议补叶酸。
- `trait_readings` 按 rsid 写；`pgx_readings` 按基因写；`y` 块填 YFull 交叉核对的路径；`mt.lines_*` 填定义位点与私有变异。

### 全基因组版专用

- 凡写「未检出」，注明可调用区的覆盖率。PharmCAT 在坐标转换中丢失的位点单独列出（看 `rejected.tsv`，不要套用别的样本的个数）。
- **PGx 写双倍型，但注明工具与限制**。CYP2D6 拷贝数来自 Cyrius，HLA 来自短读长分型，准确但不是临床级。工具没有实际跑过就不要写结果。
- **局部祖源百分比必须与留出校准一起出现**：「88%，而参考人群里的北京汉平均 70%」。同时给出欧洲/南亚对照面板的比例作为噪声底。
- **古代 DNA** 只写「与哪些古代人群最接近」，不写族群起源、不写「你是 X 人的后代」。
- **古老人类片段**：先说总量与随机期望的比较，再说落在哪些基因家族上。片段跨度不是祖源比例。
- **行为与精神类评分必须标注训练人群**；欧洲训练的评分用在非欧洲样本上时只作对照，并解释为什么不能直接用。
- 候选基因位点要同时写出流行说法和证据实际支持什么。
- **HLA 疾病关联**：阴性结论与阳性同等重要。阳性写比值比区间与「绝大多数携带者不发病」。
- **体细胞**写检出下限（30× 约对应 10% 变异等位基因比例）。
- 端粒：若含 ≥7 个 TTAGGG 重复的读段比例远低于 1e-4，写「无法估计」。

## 5. 证据等级

| 等级 | 芯片版 | 全基因组版 | 措辞 |
|---|---|---|---|
| A | 直接分型，解读明确（ALDH2 rs671、NUDT15、VKORC1） | 读段里直接看到且解读明确 | 可以用肯定句 |
| A(allele) | 等位基因直接分型，但其他等位基因未覆盖（CYP2C19 *2/*3 阴性） | — | 只写「未检出所测的 X」，加「其他版本未测，不能判断表型」 |
| B | 多位点、单倍型或经验证的标签推断（APOE、TAS2R38、ABO、单倍群） | 多位点或专用工具推断（PharmCAT、T1K、Cyrius） | 写「由 N 个位点推断」「预测为…」，给出确认途径或工具限制 |
| C | 人群统计推断（祖源 PCA、PRS 百分位、ROH） | 同左，加局部祖源百分比 | 写参考人群中的位置/百分位，注明人群与人数 |
| D | 探索性关联（行为、认知、运动、长寿、睡眠） | 同左 | 「部分研究提过，效应小，个人看不出差别」 |

来源标签——芯片版：`DIRECT` `INDEL` `TAG` `HAPLOTYPE` `IMPUTED` `PRS`。全基因组版：`DIRECT` `MASK` `DEPTH` `HAPLOTYPE` `PHASE-READ` `PHASE-STAT` `PRS` `PROJ` `EXTERNAL`。
等级是对**证据类型**的分类，不要因为结论有趣就升级。细则在该路线的 `docs/EVIDENCE_LEVELS.md`。

## 6. 已知陷阱

芯片版：

- 单样本 Beagle 输出的 DR2 / AF 是目标样本基因型的函数。**绝不能**按 DR2 过滤填补变异，只按参考人群 MAF 过滤。
- 1000G phase 3 VCF 含重复标记，Beagle 会中止；先 `dedup_ref.sh`。
- plink2 PCA 只接受常染色体（X 需改名）；`--pmerge` 不支持不同样本集合并（用投影）；带剂量的多等位 VCF 需 `--import-max-alleles 2`。
- 男性 X 在 WeGene 导出中被强制纯合（PAR 也是），X 零杂合不是独立的性别证据；看 Y 检出率。
- yhaplo 自身搜索可能停在树根附近；只用它生成位点表，单倍群由 `02_y_haplogroup.py` 判定，并用 YFull 当前树核对命名。
- 「最近群体」用特征值加权欧氏距离，不用按群体标准差标准化的距离。

全基因组版：

- X 常被整条按单倍体调用，`02_recall_x_mt.sh` 重新调用。X 上的杂合率用重调结果。
- PharmCAT 只接受 GRCh38：必须先在 GRCh37 上填好参考纯合再转坐标。参考等位基因在两个版本间相反的位点（CYP3A5 rs776746 是会把双倍型从 *3/*3 说成 *1/*1 的那一个）靠这一步。含插入缺失、无法双向转换的位点进 `rejected.tsv`，报告里列出这次实际拒绝的记录。`10_pharmcat.sh` 已经按「先填后转」做。
- 只用 PASS 变异下结论。NO_PASS 集合单独查一遍是为了确认过滤器没有丢掉真变异，不是结果。
- 单样本 Beagle 的 DR2/AF 同样不能用来过滤；1000G phase3 VCF 的重复标记会让 Beagle 中止，先去重。这些 VCF 是普通 gzip 不是 bgzip，`bcftools` 不能直接切片，但 Beagle 与 FLARE 可以直接读。
- plink2 `--pca allele-wts` 的列数随输入格式变化（bed 输入多一列），`--score` 的列号要跟着变，否则报 mismatching allele codes。
- Delly 不接受路径中的空格；T1K 不读 CRAM。
- ybrowse 对深层主干 SNP 的祖先/衍生标注不可靠。Y 下行从一个已知可靠的支系起算。
- AADR 是 TGENO 格式，解码后与 1000G 频率对照（相关系数应 > 0.98）。
- WhatsHap 需要单独的 conda 环境，只跑常染色体、逐条跑。
- 报告脚本里 `renderAll()` 必须在文件最末尾，否则在它之后注册的图不会绘制。

## 7. 自检后再交付

- 渲染 `work/report/report.html`（`node --check`、jsdom 或无头浏览器），中英两种语言都无报错。全基因组版还要确认没有 `Uncaught`。
- 页面里每个数字都能在结果目录找到来源（array：`work/results/` 与 `work/results_v2/`；wgs：`work/wgs/**`）。对不上的数字不进报告。
- 按 `docs/AUDIT_CHECKLIST.md` 逐条回答（array 26 问，wgs 36 问），写进 array 的 `work/audit/00_executive_summary.md` 或 wgs 的 `work/audit_summary.md`。答不上来的标 `REQUIRES_EXTERNAL_VERIFICATION`，不要猜；答不上来的那一节不交付。
- 方法学细节需要时读该路线的 `docs/METHODS.md`。
- 面板是制表符分隔的表，在 `panel/` 里。要改分析范围改表，不改脚本。全基因组版包括 `pgs_scores.tsv`、`hla_disease.tsv`、`pgx_extra.tsv`、`blood_groups.tsv`、`candidate_genes.tsv`、`chip_hotspots.tsv`、`chip_genes.tsv`、`mt_disease.tsv`、`str_thresholds.tsv`、`gene_families.tsv`、`chrom_grch37.tsv`。
- 报告版式沿用 Lieflat Charts：结论式标题、副标题图例、图、大写来源行，青瓷蓝单色相。改文案改 yaml，改数字改脚本，不要手改 HTML。
- 交付时告诉用户报告路径，并说明：仅供研究、教育与个人探索，不构成医学诊断或用药建议。

## 8. 隐私（基因组数据是敏感个人数据）

- 用户的原始数据和所有中间结果只放在工作目录的 `work/` 下。不要上传到任何第三方网站、网盘或在线工具，不要提交到 git，不要贴进 issue。
- 不要把基因型写进日志摘要或对话之外的地方；报告默认不写姓名以外的身份信息。
- 分析结束后问用户是否删除 `work/`，由用户决定。
- `config.yaml` 与 `work/` 已在 `.gitignore` 里。
- 报告模板改编自 Lieflat Charts，按 PolyForm Noncommercial 授权：商业用途需要原作者许可。参考数据各有引用要求，见仓库 `THIRD_PARTY_NOTICES.md`。代码本身是 MIT。
