# Genome Atlas

把一个人自己的基因数据，变成一份**经过审计、可复现**的中英双语单文件 HTML 报告。
仓库里是流水线代码；给 AI 用的说明只有**一份**，在根目录的 [`SKILL.md`](SKILL.md)。

[English](README.en.md)

## 先选路线

| 你手里的文件 | 路线 | 代码 |
|---|---|---|
| WeGene / 23andMe 风格的文本（rsid、染色体、位置、基因型，GRCh37，大约 50–100 万个位点） | 芯片 | [`array/`](array) |
| 30× 左右的 FASTQ，或已排序的 BAM / CRAM（GRCh37） | 全基因组 | [`wgs/`](wgs) |

两条路线的约定不能混用。芯片上「没测到」不等于没有；全基因组必须先把可调用区域内的参考纯合写出来，再和参考人群比较。GRCh38 要先转到 GRCh37。这不是诊断工具，也不用来决定用药剂量。

示例报告（同一位东亚样本，本人同意公开，已去掉姓名）：[芯片](https://dayuguo.github.io/genome-atlas-skill/array/example/report.html) · [全基因组](https://dayuguo.github.io/genome-atlas-skill/wgs/example/report.html)。只看格式，不要沿用结论。

落地页：<https://dayuguo.github.io/genome-atlas-skill/>

## 安装

技能文件不内嵌代码。装好之后，agent 会按 `SKILL.md` 里的发布标签 `v1.0.0` 下载流水线再运行。个人数据和 `config.yaml` 只放在 `work/`，不会进 git。

**Claude Code**

```bash
mkdir -p ~/.claude/skills/genome-atlas
curl -fsSL -o ~/.claude/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.0/SKILL.md
```

然后说明文件是芯片导出还是 FASTQ/BAM/CRAM，并说「用 genome-atlas 分析这个文件」。

**Codex** — 目录不同，文件相同：

```bash
mkdir -p ~/.agents/skills/genome-atlas
curl -fsSL -o ~/.agents/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.0/SKILL.md
```

**已经克隆了本仓库**时，复制这一份即可，不必再下载：

```bash
mkdir -p ~/.claude/skills/genome-atlas
cp SKILL.md ~/.claude/skills/genome-atlas/SKILL.md
```

Codex 把上面的目录换成 `~/.agents/skills/genome-atlas`。

**不想装技能**：把 [`SKILL.md`](SKILL.md) 整份贴进对话。

自己跑、不经过 agent：进入 [`array/`](array/README.md) 或 [`wgs/`](wgs/README.md)，按该目录的 README 复制 `config.example.yaml`、安装工具，再执行 `bash run_all.sh`。参考数据大约 45 GB（芯片）或 60 GB（全基因组）。

## 它做什么、不做什么

两者都有：质控、Y 与 mtDNA 单倍群、1000 Genomes 祖源主成分、ClinVar、纯合片段、多基因评分、中英双语单文件报告。

只有全基因组：可调用掩膜、局部祖源与留出校准、古代 DNA 投影、星号等位基因与拷贝数、HLA、结构变异、相位、血型、KIR、体细胞信号、96 类突变谱。

不推断性格、智力或族群归属。每条读数带证据等级（A/B/C/D）。涉及用药的句子都要写「用药前经临床级检测确认」。

## 许可

代码 MIT。两个 `templates/` 沿用 [Lieflat Charts](https://github.com/larashero3-dotcom/lieflat-charts) 的报告版式，PolyForm Noncommercial。参考数据的引用要求见 [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)。
