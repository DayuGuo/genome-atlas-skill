# Genome Atlas

一份给你自己看的基因组报告。跑完之后，你得到一个可以用浏览器打开的网页，中文和英文都能切换。里面有数据质量、父系和母系、在参考人群里的位置、和药物相关的基因型，以及一些统计评分。每一条都标明证据有多硬。

它适合手里有自己的基因检测文件、想看懂这份文件的人。它不是诊断，也不用来决定吃多少药。

[English](README.en.md)

示例（同一位东亚样本，本人同意公开，已去掉姓名）：[芯片报告](https://dayuguo.github.io/genome-atlas-skill/array/example/report.html) · [全基因组报告](https://dayuguo.github.io/genome-atlas-skill/wgs/example/report.html)。只看版式，不要把里面的结论当成你的。

## 我该走哪条

看你手头的文件，不要看文件名好不好听。

| 你有的文件 | 走这条 | 大概要多久 | 参考数据 |
|---|---|---|---|
| 文本。里面是位点编号、染色体、位置、基因型。微基因、23andMe 一类的导出，坐标是 GRCh37，大约几十万到一百万行 | [芯片](array/README.md) | 几小时 | 约 45 GB |
| 测序文件：一对 FASTQ，或已经排序的 BAM / CRAM，深度大约 30×，坐标是 GRCh37 | [全基因组](wgs/README.md) | 半天到一天 | 约 60 GB |

坐标是 GRCh38 的文件要先转到 GRCh37。低于大约 10× 的测序，拷贝数和体细胞那几步不可靠。拿不准就看第一行：是文字表格，还是 FASTQ / BAM / CRAM。

## 安装

说明只有仓库根目录的一份 [`SKILL.md`](SKILL.md)。它不包含分析代码。装好之后，助手会按发布标签 `v1.0.1` 下载流水线再跑。

**Claude Code**

```bash
mkdir -p ~/.claude/skills/genome-atlas
curl -fsSL -o ~/.claude/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.1/SKILL.md
```

然后把文件交给它，并说这是芯片导出还是测序文件。

**Codex** 用同一个文件，目录不同：

```bash
mkdir -p ~/.agents/skills/genome-atlas
curl -fsSL -o ~/.agents/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.1/SKILL.md
```

**已经克隆了本仓库**，复制这一份即可：

```bash
mkdir -p ~/.claude/skills/genome-atlas
cp SKILL.md ~/.claude/skills/genome-atlas/SKILL.md
```

Codex 把目录换成 `~/.agents/skills/genome-atlas`。

**不想安装**：打开 [`SKILL.md`](SKILL.md)，整份贴进对话。

自己跑、不经过助手：进入上面表格里的目录，按那个目录的说明做。

## 你需要准备什么

- 你的数据文件，类型见上表。
- 能上网。参考数据要下载几十 GB。
- 磁盘：芯片大约 45 GB，全基因组大约 60 GB，再留出结果的空间。
- 时间：芯片几小时，全基因组半天到一天。中间不要关机。
- 芯片还需要 Java。全基因组还需要 conda、mamba 或 micromamba。苹果芯片或 ARM 服务器上，plink2 要在对应目录里编译，安装脚本会告诉你命令。

## 隐私

原始数据和所有中间文件只放在 `work/`。`config.yaml` 和 `work/` 不会进 git。不要把基因型贴到网页、网盘或 issue 里。跑完可以删掉 `work/`，由你决定。

## 常见问题

**报告是不是诊断？** 不是。涉及用药的句子都要求先做临床级检测。

**示例报告里的血型或单倍群是我的吗？** 不是。那是另一位同意公开的人。你的报告要重写文案。

**下载技能或代码失败。** 不要改用别的网址。标签是 `v1.0.1`。失败就停，把报错留住。

**ARM 上没有 plink2。** 芯片目录运行 `bash setup/build_plink2_arm64.sh`。全基因组目录运行 `bash setup/00b_build_plink2_arm64.sh`，然后再跑一次 `bash setup/00_install_tools.sh`。

**某一步停了。** 不要跳过。全基因组里 Cyrius、T1K 或 SMN 没装上时，那一项会写成「未评估」，其余继续。写成未评估的项目不要编一个结果。

**想看方法。** 证据等级和已知限制在各目录的 `docs/`。给助手的完整约定在根目录 `SKILL.md`。

## 许可

代码 MIT。两个 `templates/` 沿用 [Lieflat Charts](https://github.com/larashero3-dotcom/lieflat-charts) 的版式，PolyForm Noncommercial。参考数据的引用要求见 [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)。
