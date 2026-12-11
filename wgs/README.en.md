# Genome Atlas · whole genome

[中文](README.md)

Turn a personal whole-genome sequencing delivery (FASTQ / BAM / CRAM, GRCh37) into an audited, bilingual single-file HTML report.

This is the whole-genome route of [Genome Atlas](../README.en.md). The array route is [`array/`](../array). **The two routes do not share conventions.** The only agent skill is [`../SKILL.md`](../SKILL.md) at the repository root. Do not register this directory as a second skill.

Example report: <https://dayuguo.github.io/genome-atlas-skill/wgs/example/report.html> (source [`example/report.html`](example/report.html)).

## What it does

Quality control and a callable mask · Y and mtDNA haplogroups (heteroplasmy and mitochondrial disease sites) · 1000 Genomes ancestry PCA · local ancestry with held-out calibration · ancient-DNA projection · ClinVar and ACMG screening · star-allele pharmacogenomics including copy number · HLA typing with disease and drug associations · polygenic scores · structural variants and copy number · repeat expansions · archaic introgressed segments · fourteen blood-group systems · KIR · read-backed and statistical phasing · somatic signals in blood · the 96-context mutation spectrum.

## What it does not do

No diagnosis, no dosing, no inference about personality, intelligence, or ethnic origin. Every conclusion carries an evidence grade and its limits.

## Quick start

Run these from **this directory** (`wgs/`). `config.example.yaml` is here, not at the repository root.

```bash
cp config.example.yaml config.yaml     # sample_id, sex, reads, reference populations
bash setup/00_install_tools.sh         # needs mamba, micromamba, or conda
bash setup/02_download_references.sh   # about 60 GB
bash setup/03_build_prs_reference.sh
python3 setup/04_fetch_scores.py
bash run_all.sh                        # half a day to a day; stops before the prose
```

On ARM64, `00_install_tools.sh` stops and tells you to run `bash setup/00b_build_plink2_arm64.sh`, then to run the installer again.

Starting from FASTQ: `bash setup/01_align.sh` first. Then write `work/report_text.yaml` under the rules in [`../SKILL.md`](../SKILL.md), and render:

```bash
python3 scripts/31_html_report.py
```

`config.yaml` and `work/` are git-ignored. **Personal data lives only under work/.**

## For an AI agent

Install only the root `SKILL.md`:

- Claude Code: `~/.claude/skills/genome-atlas/SKILL.md`
- Codex: `~/.agents/skills/genome-atlas/SKILL.md`

The `SKILL.md` in this directory only points at that file.

## Licence

Code is MIT. `templates/` follows the Lieflat Charts layout under PolyForm Noncommercial.
Citation requirements for reference data are in [`THIRD_PARTY_NOTICES.md`](../THIRD_PARTY_NOTICES.md) at the repository root.
