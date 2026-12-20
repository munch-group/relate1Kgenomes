# relate1Kgenomes

Relate on the 1000 Genomes high-coverage data, and the notebooks analysing
the results. README.md describes the project for people; this file adds
what an agent needs to work on it.

Never `git push` branches or tags, and never create releases: Kasper does
that. Give the commands instead.

## Layout

A gwf parent project in the munch-group-tool layout (template:
github.com/munch-group/munch-group-tool):

- `analyses.yml`: the workflow's configuration. Two modules:
  - `onekg` (`path: .`): `onekg_workflow.py` at the root, this project's
    own module (downloads, poplabels and related samples from the sequence
    indexes, deCODE map in Relate's format). Output `steps/data/`.
  - `relate` (`path: modules/relate`): git submodule, munch-group/relate.
    Its `output_dir` is `steps` and its analysis is named `relate`, so
    results land in `steps/relate/<chrom>/<pop>/`, the paths the notebooks
    already used; its records go to `steps/` (config.yml,
    provenance.json) and Relate itself to `steps/software/relate/`.
  - The modules connect through file paths, not `@module:step` references:
    the relate module takes per-chromosome paths with `{chrom}`, and an `@`
    reference gives one fixed path. gwf links the targets by those paths.
    `test_relate_reads_what_onekg_writes` checks that every input under
    `steps/` has a producer.
- `workflow.py`, `_gwfmodule.py`, `.gwfconf.json`: the template's files,
  identical to the copies in `modules/relate`. Do not edit them here.
  `load_module(".")` finds `onekg_workflow.py` because the root
  `workflow.py` does not match `*_workflow.py`; keep exactly one
  `*_workflow.py` at the root.
- `pixi.toml`: the default environment (gwf, PyYAML, pytest and the
  notebook packages) defines the workflow and runs the tests; the `tool`
  environment (python, curl) runs onekg's jobs. The relate module has its
  own `pixi.toml`/`pixi.lock` and `tool` environment.
- `test/test_project.py` (`pixi run test`): defines the workflow from
  analyses.yml in a temporary folder, with the paths pointed back at the
  repository; runs the map conversion for chr21 and the sequence-index
  script on small inputs. Nothing downloads, no jobs run.
- `notebooks/`, `reports/`, `slides/`, `index.qmd`, `workflow.qmd`,
  `_quarto.yml`: the Quarto book, published by
  `.github/workflows/quarto-publish.yml` on pushes to main. `results/*.h5`
  are in git-lfs.

## Rules for onekg_workflow.py

The template's module rules: import only the standard library, PyYAML and
gwf; run programs through `m.run` (the `tool` environment); every spec
starts with `m.stamp(...)` of the scripts it runs; write to `.tmp` and `mv`
into place; no absolute paths in specs; every configuration key in
`SCHEMA`. Downloads are https (or file:// for tests) and write
`<file>.sha256`; a URL with an entry in `sha256:` is checked.

## Facts worth knowing

- The settings reproduce the earlier workflow (the old `workflow.py` and
  `config.yaml`, removed in December 2026, still in git history): every
  chromosome is split into haploid samples (`haploid_chromosomes` lists
  all), the 698 related samples are excluded, each of the 26 populations
  runs separately, Relate's parameters are the module's defaults.
- Relate reads the poplabels sex column as ploidy (1 = haploid); the
  relate module writes it, so onekg's poplabels.txt has NA there.
- Males on chrX are recognised by haploid calls in the chrX VCF. Not yet
  checked on the real file: after the first run, males should appear once
  (no `_1`/`_2`) in `steps/relate/chrX/poplabels.txt`.
- The deCODE conversion pairs each interval's start position with the cM
  at its end, as the earlier workflow did.
- The Relate archive: `downloads/relate_v1.2.4_x86_64_static.tgz`
  (git-ignored) is used when present; otherwise the module downloads the
  URL in its `RELATE_RELEASE`, which was not confirmed when it was written.
- In a walls box: EBI and Ensembl are not reachable (no downloads), and
  git-lfs is not configured (no ~/.gitconfig), so `results/*.h5` show as
  modified in a checkout where they were smudged outside. Do not commit
  them from the box.

## Checks

    pixi run test                 # workflow definition
    pixi run gwf status           # needs a clean tree, or GWF_ALLOW_DIRTY=1
