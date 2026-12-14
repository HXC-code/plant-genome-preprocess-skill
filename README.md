# plant-genome-wgdi-pipeline (v4.2.0)

An AI Agent Skill & reproducible Python CLI (`pgci-preprocess`) for **plant genome WGD analysis Steps 2–4**:

1. **Step 2 — Annotation & Sequence Preprocessing**: Normalize GFF/GFF3, GTF, GBFF/GenBank, or genome + GFF into validated WGDI four-file bundles (`{Code}.pep`, `{Code}.cds`, `{Code}.new.gff`, `{Code}.lens`).
2. **Step 3 — Homologous Sequence Alignment (DIAMOND)**: Build protein databases and run `very-sensitive` (`1e-5`) alignments for both **all-species self-comparison** and **human-selected inter-species (`A vs B`) comparison**.
3. **Step 4 — WGDI Collinearity, Ks & Peak Fitting**: Generate dotplots (`-d`), collinearity (`-icl`), sharded `NG86`/`YN00` Ks (`-ks`), block info (`-bi`), correspondence (`-c`), block-Ks (`-bk`), Ks peaks (`-kp`), and Gaussian peak fitting (`-pf`) with three-layer tandem repeat cleaning for self-comparisons (publishing both raw uncleaned `.icl.raw` and tandem-cleaned `.icl.tf` used for Ks & peak fitting).

## Interactive AI Behavior

When invoked as an Agent Skill (Claude Code, Cursor, Codex, Antigravity, WorkBuddy, etc.), the agent is instructed to:
1. **Ask first** where your input data and desired output folder live before running any compute step.
2. **Run read-only preflight checks** (`doctor --workflow full --env-only` and `inspect --path <dir>`) to check tools (`diamond`, `muscle`, `yn00`, `perl`, `pal2nal`, `pandas 2.x`) and detect whether your data is raw or already preprocessed.
3. **Require explicit human confirmation**:
   - **Self-comparison** runs across all discovered species by default after confirming the `--dry-run` list.
   - **Inter-species comparison (`A vs B`)** always prompts you to explicitly pick specific pairs (`--pair A:B` or `pairs.tsv`) and never auto-runs all $N(N-1)/2$ combinations.

## Quick Installation

```bash
git clone https://github.com/HXC-code/plant-genome-preprocess-skill.git
cd plant-genome-preprocess-skill

# 1. Install the CLI package (add [gbff] if converting GenBank/GBFF files)
pip install -e ".[gbff]"

# 2. Install locked WGDI runtime (wgdi==0.75 + pandas 2.x)
pip install -r requirements-wgdi-validated.txt

# 3. Install PAL2NAL v14 (from official source with SHA-256 verification)
python tools/install_pal2nal.py

# 4. Verify environment
python -m pgci_preprocess doctor --workflow full --env-only
```

External tools needed on `PATH` (or via `DIAMOND`, `WGDI_MUSCLE`, `WGDI_YN00`, `WGDI_PERL_BIN`): `diamond`, `muscle`, `yn00` (PAML), and `perl`.

## Quick CLI Usage

```bash
# Inspect an unfamiliar directory (read-only)
python -m pgci_preprocess inspect --path /path/to/my_data

# Step 2: Preprocess a single species into a validated WGDI 4-file bundle
python -m pgci_preprocess preprocess-species \
  --species "Arabidopsis thaliana" \
  --input-dir /path/to/raw_ath \
  --output-dir /path/to/processed

# Steps 3 & 4 (Self-comparison across all species in --data-root)
# Outputs both {Code}.icl.raw (uncleaned) and {Code}.icl.tf (tandem-cleaned) + dotplot/Ks/peaksfit
python -m pgci_preprocess wgdi-run \
  --data-root /path/to/processed \
  --output-dir /path/to/wgd_results \
  --stage all --workers 4 --threads 4 --shards 4

# Steps 3 & 4 (Inter-species comparison for human-selected pairs only)
python -m pgci_preprocess wgdi-run \
  --data-root /path/to/processed \
  --output-dir /path/to/wgd_results \
  --pair Ath:Osa \
  --stage all --workers 2 --threads 4 --shards 4
```

## Installing as an Agent Skill

Copy or symlink this repository into your agent's skills directory (for example `~/.cursor/skills/plant-genome-wgdi-pipeline/` or `~/.codex/skills/plant-genome-wgdi-pipeline/`).

## License & Third-Party Notices

- Code in this repository is licensed under the [MIT License](LICENSE).
- External tools (`DIAMOND`, `WGDI`, `MUSCLE`, `PAML/yn00`, `Perl`, `PAL2NAL`) are installed separately under their respective licenses; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
