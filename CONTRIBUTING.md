# Contributing

## Setup

Python 3.11 or newer (3.12 recommended). Work from the repository root:

```bash
python -m venv .venv
# activate .venv
python -m pip install -e ".[test]" ruff mypy
```

## Before opening a pull request

```bash
python -m pytest -q
python -m ruff check src tests scripts tools
python -m mypy src --ignore-missing-imports
```

All three must pass. CI runs the same commands on push and pull requests. If the
default pytest temp root is unwritable or too deep, `conftest.py` redirects it
automatically; an explicit `--basetemp=<short-path>` is still accepted.

## Where things live

- Core package: `src/pgci_preprocess/`
- Compatibility scripts: `scripts/`
- Tooling & smoke fixtures: `tools/`
- Tests: `tests/`
- Published species table: `resources/species_abbreviations.tsv`
- Skill definition & user guides: `SKILL.md` and `references/`

## Rules of thumb

- Never commit raw genome data, generated results, personal notes, or local interpreter paths.
- Format and biological role are decided from content; suffixes are hints only.
  Ambiguous candidates must fail loudly, not be guessed.
- `show_id` is an internal key. Table rows keep their published abbreviation;
  new species derive a code from the Latin name without colliding with any
  existing code.
- Keep user-facing docs focused on the job. Installation details belong in `README.md` and `SKILL.md`.
- Use short, imperative commit messages; describe the user-visible effect.
