# relate1Kgenomes

Relate on the 1000 Genomes high-coverage data, and notebooks analysing the
results. A gwf parent project in the munch-group-tool layout:

- `analyses.yml`: the workflow's configuration, two modules: `onekg`
  (`path: .`, i.e. `onekg_workflow.py` here: downloads, poplabels and
  related samples from the sequence indexes, deCODE map in Relate's format;
  output `steps/data/`) and `relate` (git submodule `modules/relate`,
  munch-group/relate; output `steps/relate/<chrom>/<pop>/`, because the
  module's `output_dir` is `steps` and the analysis is named `relate`).
  The two connect through file paths, not `@` references, because the
  relate module takes per-chromosome paths with `{chrom}`.
- `workflow.py`, `_gwfmodule.py`, `.gwfconf.json`: copies of the
  munch-group-tool template's files (take them from modules/relate after
  a template update; do not edit them here).
- `onekg_workflow.py` and `scripts/sequence_index_samples.py` follow the
  template's module rules (stdlib/PyYAML/gwf only, `m.run`, stamped specs,
  tmp-then-mv). Its programs are in the pixi `tool` environment.
- `test/test_project.py` (`pixi run test`): the workflow is defined as
  intended and relate's inputs are onekg's outputs; nothing downloads.
- `notebooks/`, `reports/`, `slides/`, `results/`: the analysis, a Quarto
  book (`_quarto.yml`). `results/*.h5` are in git-lfs.

Never `git push` branches or tags: Kasper does that. Give the commands
instead.
