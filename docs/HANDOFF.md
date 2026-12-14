# Handoff Guide

> **4.0.0 起执行链已重构**：shell 脚本链全部删除，比较层入口为
> `python -m pgci_preprocess wgdi-run`（scan → manifest → 自比对/Ks）。
> 下文涉及 `run_homology.sh`、编号脚本的段落为历史记录，现行入口以
> `pipeline/README.md` 与技能包 `plant-genome-wgd-pipeline/SKILL.md` 为准。

## Product boundary

The project contains two explicitly separated modes:

| Mode | Entry | Output |
| --- | --- | --- |
| Preprocess only | `python -m pgci_preprocess run` then `validate` | WGDI-ready pep/CDS/GFF/lens plus QC |
| Full comparison | `python -m pgci_preprocess scan` + `wgdi-run`（或 `dotplot`/`ks`） | Self-comparison dotplots, collinearity blocks and Ks evidence |

The name `plant-genome-preprocess` describes the authoring package. The
workflow root additionally provides an optional WGDI execution layer.

## Supported entry points

Use these commands for new work:

```powershell
cd code
python -m pgci_preprocess init-project --project-root D:\my_project
python -m pgci_preprocess run --project-root D:\my_project
python -m pgci_preprocess validate --project-root D:\my_project --refresh-links
python -m pgci_preprocess check-names --project-root D:\my_project
```

The files under `code/scripts/` are deprecated compatibility wrappers. They
forward to the canonical CLI and should not be used in new documentation.

For the optional comparison layer:

```bash
bash run_homology.sh                 # HOMOLOGY_ENGINE=diamond by default
bash 2run_pre_wgdi.sh
bash 3blast_to_wgdi.sh
python code/tools/generate_wgdi_configs.py --mode all
bash 6run_wgdi.sh
```

The homology runner gates on the preprocessing QC: species with
`wgdi_ready=no` (or no readable readiness record) are skipped and listed in
`skipped_species.txt`; `HOMOLOGY_ALLOW_NOT_READY=true` overrides explicitly.
`validate` applies the same gate (`--allow-not-ready` for archival checks).

The numbered wrappers remain supported:

- `1run_diamond.sh` and `1run_blast.sh` select the shared homology runner.
- `4run_wgdi_different.sh` and `5run_wgdi_same.sh` select the shared config
  generator.

## Runtime ownership

- Preprocessing uses the Python package in `code/src/pgci_preprocess`.
- WGDI comes from the pinned `wgdi==0.75` requirement.
- Compatibility patches are baked into the vendored source
  (`vendor/wgdi/base.py`: portable tool paths + `REMOVE_TANDEM` in `load_conf`;
  `vendor/wgdi/run.py`: `--remove-tandem` / trailing `-r` + PAL2NAL precheck;
  `vendor/wgdi/ks_peaks.py`: `tandem_length` int conversion).
  `bin/wgdi_entry.py` delegates to the vendor; it keeps a runtime fallback
  (`_release_fallback`) that activates only against unpatched pip `wgdi==0.75`,
  which is what the release archive ships (no WGDI source redistribution).
- `bin/wgdi` resolves the runtime from `WGDI_PYTHON`, `.wgdi-env`, `.wgdi_python`
  or an importable Python on `PATH`.
- PAL2NAL is installed separately with
  `python code/tools/install_pal2nal.py`; it is not included in release
  archives because the historical v14 distribution has no explicit license
  text. `bootstrap_wgdi` invokes the installer by default.

## Validation

Read `docs/data-validation.md` before publishing. A source tree with passing unit tests is
not automatically an end-to-end validated WGDI release. Release archives ship
LF shell scripts (`.gitattributes` plus builder-side normalization), so the
0–6 layer runs unchanged on Linux/WSL and Windows Git Bash.

The four-piece lab layout (`02_processed_data/<code>/<code>.*`) has no
`resources/wgdi_v2_index.tsv`. Validate it directly with:

```powershell
python -m pgci_preprocess validate-bundles --root D:\lab-task\02_processed_data
```

`readiness` accepts the same layout through `--data-root`; `run_homology.sh`
passes it automatically from `PREPARED_DATA_ROOT`.
