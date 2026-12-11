# Genome Atlas

Turn one person's own genetic data into an **audited, reproducible**, bilingual (中文/English)
single-file HTML report. The pipeline code lives in this repository. The instructions for an AI agent
are **one file**, [`SKILL.md`](SKILL.md) at the repository root.

[中文](README.md)

## Pick a route

| What you have | Route | Code |
|---|---|---|
| WeGene / 23andMe-style text (rsid, chromosome, position, genotype, GRCh37, about 0.5–1 million sites) | Array | [`array/`](array) |
| FASTQ, or a coordinate-sorted BAM / CRAM, around 30×, GRCh37 | Whole genome | [`wgs/`](wgs) |

The two routes do not share conventions. On an array, "not assayed" is not "absent". On a whole genome, reference-homozygous sites inside the callable mask have to be written out before any comparison with a reference panel. GRCh38 has to be converted to GRCh37 first. This is not a diagnostic tool and it does not choose a drug dose.

Example reports (one East Asian sample, published with consent, name removed): [array](https://dayuguo.github.io/genome-atlas-skill/array/example/report.html) · [whole genome](https://dayuguo.github.io/genome-atlas-skill/wgs/example/report.html). Format only; do not reuse the conclusions.

Landing page: <https://dayuguo.github.io/genome-atlas-skill/>

## Install

The skill file does not contain the code. After it is installed, the agent downloads the pipeline at the release tag named in `SKILL.md` (`v1.0.0`) and runs it. Personal data and `config.yaml` stay under `work/` and are git-ignored.

**Claude Code**

```bash
mkdir -p ~/.claude/skills/genome-atlas
curl -fsSL -o ~/.claude/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.0/SKILL.md
```

Say whether the file is an array export or FASTQ/BAM/CRAM, then ask it to analyse the file with genome-atlas.

**Codex** uses a different directory and the same file:

```bash
mkdir -p ~/.agents/skills/genome-atlas
curl -fsSL -o ~/.agents/skills/genome-atlas/SKILL.md \
  https://raw.githubusercontent.com/DayuGuo/genome-atlas-skill/v1.0.0/SKILL.md
```

**If you already cloned this repository**, copy the file you have:

```bash
mkdir -p ~/.claude/skills/genome-atlas
cp SKILL.md ~/.claude/skills/genome-atlas/SKILL.md
```

For Codex, use `~/.agents/skills/genome-atlas` instead.

**To paste it into a chat**, open [`SKILL.md`](SKILL.md) and paste the whole file.

To run it yourself, without an agent: follow [`array/README.md`](array/README.md) or [`wgs/README.md`](wgs/README.md). Copy that directory's `config.example.yaml`, install the tools, then `bash run_all.sh`. Reference data is about 45 GB (array) or 60 GB (whole genome).

## What it does, and what it does not do

Both routes: quality control, Y and mtDNA haplogroups, 1000 Genomes ancestry PCA, ClinVar, runs of homozygosity, polygenic scores, and a bilingual single-file report.

Whole genome only: a callable mask, local ancestry with held-out calibration, ancient-DNA projection, star alleles and copy number, HLA, structural variants, phasing, blood groups, KIR, somatic signals, and the 96-context mutation spectrum.

No inference about personality, intelligence, or ethnic origin. Every reading carries an evidence grade (A/B/C/D). Anything about medication says to confirm with clinical-grade testing first.

## Licence

Code is MIT. Both `templates/` directories follow the report layout of
[Lieflat Charts](https://github.com/larashero3-dotcom/lieflat-charts) under PolyForm Noncommercial.
Citation requirements for reference data are in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).
