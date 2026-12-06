# GPUMDkit

GPUMDkit is a Bash + Python CLI toolkit for GPUMD and NEP package: data conversion/sampling, workflows, calculations, analysis, plotting, simulation, training, and post-processing. Docs: <https://gpumdkit.cn/htmls/index.html>.

## Architecture

```text
gpumdkit.sh -> src/fN_*.sh menu wrappers -> Scripts/<module>/ implementations
```

- `gpumdkit.sh`: interactive and CLI entry point (`-h` lists commands; `-skill` locates skills).
- `Scripts/`: conversion, sampling, workflow, calculator, analyzer, plot, and utility implementations.
- `docs/tutorials/{en,zh}/`: bilingual Markdown sources; `docs/manual-src/build.py` renders them to `docs/htmls/` and builds `docs/manual.html` (run it after editing tutorials; never hand-edit generated pages).
- `docs/updates.info`: records only the latest GPUMDkit user-visible features and code/CLI/script bug fixes.
- `skills/gpumdkit-skill/`: canonical agent skill; `gpumdkit-skill-zh/`: Chinese version.

## Agent Routing

For any GPUMDkit, GPUMD, NEP, atomistic-data, workflow, plotting, or post-processing task:

1. Read `skills/gpumdkit-skill/SKILL.md`.
2. Classify the request and load only its routed references; combine them for cross-module work.
3. Inspect local help/files, then prefer documented `gpumdkit.sh` commands over direct scripts.

Key references under `skills/gpumdkit-skill/references/`:

- Navigation: `overview.md`.
- Data/tools: `format-conversion.md`, `sampling.md`, `workflows.md`, `calculators.md`, `analyzers.md`.
- Plots: `visualization.md`, `plotting-style.md`.
- GPUMD: start with `gpumd.md`; it routes to `gpumd-{inputs,setup,ensembles,computes,outputs}.md`.
- NEP: start with `nep.md`; it routes to `nep-{data,parameters,outputs}.md`.
- Diffusion/conductivity fits: `arrhenius.md` plus relevant simulation, calculator, and plot references.
- Code, docs, CLI, scripts, or skills: `contributing.md` plus the affected module reference.

## Rules

- Before reviewing or auditing repository code, check whether a local `.agent/` directory exists and read its contents first so previously excluded items and confirmed maintainer decisions are not re-flagged.
- Never invent consequential scientific or execution choices; ask the user.
- Prioritize failures on supported inputs and silent scientific errors. Report external-version differences and user-side input or preprocessing issues, and ask the maintainer before adding compatibility or fallback behavior.
- Simulations, training, DFT, scheduler jobs, destructive operations, and expensive runs require explicit authorization.
- Preserve unrelated changes. Before repository edits, read `contributing.md`; keep changes minimal, update both documentation languages for user-visible features, and run its validation checklist.
- Run smoke tests in isolated temporary directories. Before handoff, remove every temporary file, directory, cache, and generated test output created by the work, including artifacts from failed commands; delete only verified explicit paths and finish with a read-only inventory confirming that nothing remains.
- Use `docs/updates.info` only for user-visible feature additions and code, script, or CLI bug fixes. Do not add documentation-only changes, including tutorials, README files, skills, references, wording corrections, or generated documentation.
- Keep at most the five newest entries in each of `NEW_FEATURES` and `BUG_FIXES`; remove older entries when adding a new one. If a change includes both code and documentation, record only the code/behavior change, not the documentation synchronization.
- Keep the other list as `"None"` only when it has no entries.
- If `gpumdkit.sh` is modified, update the date in its `VERSION="..."` declaration to the current date in `YYYY-MM-DD` format. Preserve the existing version string; do not change any version number in `gpumdkit.sh` or `docs/updates.info` unless the user explicitly requests a version update.
