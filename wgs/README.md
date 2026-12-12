# Genome Atlas · 全基因组

[English](README.en.md)

这是全基因组路线的手工说明。输入是 GRCh37 上大约 30× 的 FASTQ，或已经排序的 BAM / CRAM。跑完得到一份浏览器能打开的中英双语报告。安装助手、磁盘和时间见 [仓库首页](../README.md)。芯片路线在 [`array/`](../array)，两套约定不能混用。不要把本目录注册成第二个 skill。

示例报告：<https://dayuguo.github.io/genome-atlas-skill/wgs/example/report.html>（源文件 [`example/report.html`](example/report.html)）。

## 它做什么

质控与可调用掩膜 · Y 与 mtDNA 单倍群（含异质性与线粒体疾病位点）· 1000G 祖源 PCA ·
局部祖源与留出校准 · 古代 DNA 投影 · ClinVar 与 ACMG 筛查 · 星号等位基因药物基因组（含拷贝数）·
HLA 分型与疾病/药物关联 · 多基因评分 · 结构变异与拷贝数 · 重复扩增 · 古老人类渗入片段 ·
十四个血型系统 · KIR · 读段与统计相位 · 血液体细胞信号 · 96 类突变谱

## 它不做什么

不做医学诊断，不给用药剂量，不推断性格、智力或族群归属。报告里每条结论都带证据等级和限制说明。

## 快速开始

在**本目录**（`wgs/`）下操作。`config.example.yaml` 就在这里，不在仓库根目录。

```bash
cp config.example.yaml config.yaml     # 填 sample_id / sex / reads 路径 / 参考人群
bash setup/00_install_tools.sh         # 需要 mamba / micromamba / conda
bash setup/02_download_references.sh   # 约 60 GB
bash setup/03_build_prs_reference.sh
python3 setup/04_fetch_scores.py
bash run_all.sh                        # 半天到一天；写文案前停下
```

ARM64 上 `00_install_tools.sh` 没有 plink2 预编译包，会停下来要求先运行 `bash setup/00b_build_plink2_arm64.sh`，然后再跑一次安装脚本。

从 FASTQ 起步时先 `bash setup/01_align.sh`。然后按 [`../SKILL.md`](../SKILL.md) 写 `work/report_text.yaml`，再渲染：

```bash
python3 scripts/31_html_report.py
```

`config.yaml` 与 `work/` 都在 `.gitignore` 里。**个人数据只出现在 work/。**

## 给 AI agent 用

只安装根目录的 `SKILL.md`：

- Claude Code：`~/.claude/skills/genome-atlas/SKILL.md`
- Codex：`~/.agents/skills/genome-atlas/SKILL.md`

本目录的 `SKILL.md` 只是指向那一份文件。

## 目录

```
../SKILL.md           唯一的 agent 技能
config.example.yaml   配置模板
setup/                工具安装、参考数据下载、评分参照集、ARM64 上编译 plink2
scripts/              编号脚本，按顺序运行
panel/                可编辑的位点面板（改这里就能改分析范围）
templates/            报告模板
docs/                 方法学、审计清单、证据等级
example/              示例报告与文案（只作格式参考，不要沿用结论）
```

## 许可

代码 MIT。`templates/` 沿用 Lieflat Charts 的报告版式，按 PolyForm Noncommercial 授权。
参考数据各有各的引用要求，见仓库根目录的 [`THIRD_PARTY_NOTICES.md`](../THIRD_PARTY_NOTICES.md)。
