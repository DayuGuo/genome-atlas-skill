# Genome Atlas

A genome report you can read yourself. When the run finishes you get one web page, with a Chinese / English switch. It shows data quality, the paternal and maternal lines, where you sit among reference populations, medication-related genotypes, and some statistical scores. Each line says how strong the evidence is.

It is for someone who has their own genetic file and wants to understand it. It is not a diagnosis, and it does not choose a drug dose.

[中文](README.md)

Examples from one East Asian sample, published with consent and with the name removed: [array report](https://dayuguo.github.io/genome-atlas-skill/array/example/report.html) · [whole-genome report](https://dayuguo.github.io/genome-atlas-skill/wgs/example/report.html). Layout only. The conclusions belong to that person.

## Which route

Look at the file you have.

| What you have | Route | Time | Reference data |
|---|---|---|---|
| A text table of ids, chromosome, position and genotype. WeGene or 23andMe style, GRCh37, on the order of half a million to a million rows | [Array](array/README.en.md) | A few hours | About 45 GB |
| Sequencing: a FASTQ pair, or a coordinate-sorted BAM or CRAM, around 30×, GRCh37 | [Whole genome](wgs/README.en.md) | Half a day to a day | About 60 GB |

GRCh38 has to be converted to GRCh37 first. Below about 10×, copy number and somatic steps are not reliable. If you are unsure, look at the file: a text table, or FASTQ / BAM / CRAM.

## Install

The instructions are one file, [`SKILL.md`](SKILL.md), at the repository root. It does not contain the analysis code. After you install it, the assistant downloads the pipeline at release tag `v1.0.1` and runs that.

**Claude Code**

```bash
mkdir -p ~/.claude/skills/genome-atlas
curl -fsSL -o ~/.claude/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.1/SKILL.md
```

Hand it the file and say whether it is an array export or a sequencing file.

**Codex** uses the same file in a different directory:

```bash
mkdir -p ~/.agents/skills/genome-atlas
curl -fsSL -o ~/.agents/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.1/SKILL.md
```

**If you already cloned this repository:**

```bash
mkdir -p ~/.claude/skills/genome-atlas
cp SKILL.md ~/.claude/skills/genome-atlas/SKILL.md
```

For Codex, use `~/.agents/skills/genome-atlas`.

**To skip installing,** open [`SKILL.md`](SKILL.md) and paste the whole file into the chat.

To run it yourself, open the directory in the table above and follow that page.

## What you need

- Your data file, of the kind in the table.
- A network connection. Reference data is tens of gigabytes.
- Disk: about 45 GB for the array route, about 60 GB for whole genome, plus room for results.
- Time: a few hours, or half a day to a day. Leave the machine on.
- Java for the array route. conda, mamba, or micromamba for whole genome. On ARM, plink2 is compiled by a script the installer names.

## Privacy

Raw data and every intermediate file stay under `work/`. `config.yaml` and `work/` are git-ignored. Do not paste genotypes into a website, a drive, or an issue. You can delete `work/` when you are done.

## Questions that come up

**Is the report a diagnosis?** No. Anything about medication says to confirm it with a clinical test first.

**Are the blood group and haplogroup in the example mine?** No. That is a different person. Your report needs new sentences.

**The download failed.** Do not switch to another URL. The tag is `v1.0.1`. Stop and keep the error.

**There is no plink2 binary on ARM.** In `array/`, run `bash setup/build_plink2_arm64.sh`. In `wgs/`, run `bash setup/00b_build_plink2_arm64.sh`, then run `bash setup/00_install_tools.sh` again.

**A step stopped.** Do not skip it. If Cyrius, T1K, or the SMN caller is not installed, that item is marked not assessed and the rest continues. Do not fill in a genotype for an item marked not assessed.

**Methods.** Evidence grades and limits are in each directory's `docs/`. The full instructions for an assistant are the root `SKILL.md`.

## Licence

Code is MIT. Both `templates/` directories follow [Lieflat Charts](https://github.com/larashero3-dotcom/lieflat-charts) under PolyForm Noncommercial. Citation requirements for reference data are in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
