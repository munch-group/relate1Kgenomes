# relate1Kgenomes

[Relate](https://myersgroup.github.io/relate/) on the 1000 Genomes
high-coverage data (3,202 phased genomes, GRCh38): genealogies, population
size histories and tests for selection for each of the 26 populations and
23 chromosomes, and the notebooks, reports and slides that analyse them.

![example event parameter](https://github.com/munch-group/relate1Kgenomes/actions/workflows/quarto-publish.yml/badge.svg?event=push)

## Contents

| Path | What |
|:---|:---|
| `analyses.yml` | configuration of the gwf workflow |
| `onekg_workflow.py`, `scripts/sequence_index_samples.py` | this project's own workflow module: the 1000 Genomes input |
| `modules/relate/` | the [relate](https://github.com/munch-group/relate) module, a git submodule: the Relate steps |
| `workflow.py`, `_gwfmodule.py`, `.gwfconf.json` | the workflow's entry point and helpers, from the [munch-group-tool](https://github.com/munch-group/munch-group-tool) template |
| `test/test_project.py` | checks of the workflow definition (`pixi run test`) |
| `data/` | the deCODE genetic map (`decode_hg38_sexavg_per_gen.tsv`) and small tables |
| `steps/` | workflow output (not in git) |
| `results/` | result tables shared through git (`*.h5` in git-lfs, parquet) |
| `notebooks/`, `reports/`, `slides/`, `index.qmd`, `workflow.qmd` | the analysis: a Quarto book (`_quarto.yml`), published to GitHub Pages |
| `scripts/add_gene_list_to_notion.py`, `gwfinfo.py`, `global_params.*` | helpers for the analysis |

## Setting up

```bash
git clone --recurse-submodules https://github.com/munch-group/relate1Kgenomes.git
cd relate1Kgenomes
git lfs install && git lfs pull      # the results/*.h5 files
pixi install --frozen                # the project's environments, as pixi.lock records them
pixi run install-envs                # the environments the jobs run in (also the relate module's)
```

In an existing clone without the submodule: `git submodule update --init`.

Relate is not on conda, and its website asks you to accept its licence
before downloading, so the workflow cannot fetch it. Download the Linux
static build of v1.2.4 from <https://myersgroup.github.io/relate/> and save it
as `downloads/relate_v1.2.4_x86_64_static.tgz` (git-ignored) in this folder.
The relate module's `install` target unpacks it after checking its sha256,
and fails with these instructions if it is missing.

## Running the workflow

```bash
pixi run gwf config set backend slurm   # once
pixi run gwf status
pixi run gwf run
```

Jobs use the Slurm account `xy-drive` (`account:` in `analyses.yml`). The
workflow has two modules:

1. **onekg** (`onekg_workflow.py`) writes to `steps/data/`:
   - `vcf/<chrom>.vcf.gz`: the phased VCFs (shapeit2-duohmm for the
     autosomes, eagle2 for chrX), downloaded from EBI;
   - `mask/<chrom>.mask.fa.gz`: the 1000 Genomes strict accessibility masks;
   - `ancestor/<chrom>.fa`: the Ensembl (release 109) ancestral genome;
   - `poplabels.txt` and `related.txt`: the samples with their populations,
     and the 698 related samples, from the two sequence indexes;
   - `maps/<chrom>.map`: the deCODE sex-averaged map in Relate's format.

   Every download writes `<file>.sha256`. Copy the checksums into
   `sha256:` in `analyses.yml` to have later downloads checked against them.
2. **relate** (`modules/relate`) writes to `steps/relate/`: per chromosome,
   the VCF split into haploid samples (`<id>_1`, `<id>_2`; a male on chrX
   becomes one sample) and converted to Relate's format; then per
   population, with the related samples and all other populations removed,
   in `steps/relate/<chrom>/<population>/`:

   | File | Content |
   |:---|:---|
   | `haplotypes.anc`, `.mut` | genealogies from `Relate --mode All` |
   | `haplotypes_demog.anc.gz`, `.mut.gz` | genealogies with branch lengths re-estimated under the inferred population sizes |
   | `haplotypes_demog.coal`, `.pairwise.coal`, `.pairwise.bin`, `_avg.rate` | coalescence rates (population sizes) and mutation rate through time |
   | `haplotypes_demog_sele.freq`, `.lin`, `.sele` | `DetectSelection.sh`: allele frequencies, lineages and log10 p-values for selection |
   | `haplotypes_demog.trees` | tskit tree sequence |

   Relate's parameters (mutation rate 1.25e-8, N 20,000, 29 years per
   generation, 5 iterations, threshold 0) are the relate module's defaults
   and can be set in `analyses.yml`; see the module's
   [configuration page](https://munch-group.github.io/relate/configuration.html).

The selection p-values of all runs, collected into one table (run in
`steps/relate`):

```bash
echo chrom,pop,pos,p_half_freq,p_two_alleles > ../../results/relate_snps_p_vals.csv
for CHROM in chr* ; do for POP in $CHROM/* ; do pop=$(basename $POP)
  cut -f '1,34,35' -d ' ' $CHROM/$pop/haplotypes_demog_sele.sele \
    | awk "{print \"$CHROM \" \"$pop \" \$0}" | tail -n +2 \
    | awk '$4 < -2 || $5 < -2' | tr ' ' ','
done ; done >> ../../results/relate_snps_p_vals.csv
csv2parquet ../../results/relate_snps_p_vals.csv ../../results/relate_snps_p_vals.parquet
```

## Reproducibility

- The environments are locked (`pixi.lock` here and in the module), and jobs
  run with `pixi run --frozen`.
- The project's commit pins the relate module's commit.
- Spec hashes are on (`.gwfconf.json`), and specs carry the hashes of the
  lock files and scripts, so targets rerun when their commands, scripts or
  environments change.
- The workflow refuses to run while the project or the submodule has
  uncommitted changes (override with `GWF_ALLOW_DIRTY=1`, which is then
  recorded). Each definition of the workflow writes the commits and
  configuration it used to `steps/provenance.json` (relate) and
  `steps/data/provenance.json` (onekg).
- Downloads are https, with their sha256 recorded (and checked once listed
  in `analyses.yml`); Relate's archive is checked against a fixed sha256.

## Changing the workflow

- **Settings** (populations, chromosomes, Relate parameters, resources):
  edit `analyses.yml`, commit, and run `pixi run gwf status` to see what
  reruns.
- **The 1000 Genomes input**: `onekg_workflow.py`. Keep the paths it writes
  in step with the relate analysis in `analyses.yml`, which names them.
- **The Relate steps**: change the [relate](https://github.com/munch-group/relate)
  repository and release it there (`pixi run release minor`, then push
  `main`: its CI makes the release vX.Y.Z). Then move the submodule here to
  the release:

  ```bash
  cd modules/relate && git fetch --tags && git checkout vX.Y.Z && cd ../..
  pixi run install-envs
  pixi run gwf status        # what the update makes rerun
  git commit -am "Use relate vX.Y.Z"
  ```

  In a walls box git cannot fetch from GitHub: fetch the release commit
  from the local relate checkout instead, with the command `pixi run
  release` printed there:
  `cd modules/relate && git fetch ../../../relate main && git checkout <commit> && cd ../..`
- `workflow.py`, `_gwfmodule.py` and `.gwfconf.json` belong to the template:
  replace them with the copies in `modules/relate` after it has a template
  update, rather than editing them.

Check after changes: `pixi run test` (the workflow definition; nothing
runs).

## History

Until December 2026 the Relate workflow was `workflow.py` here, configured
by `config.yaml`, running Relate from a copy on the cluster. It moved to
the relate module, which runs the same commands with the same settings.
Differences: the tree sequences are now `haplotypes_demog.trees` (some
notebooks read `haplotypes_demog_trees.trees`, or the older
`steps/relate/<population>/` layout), downloads use https, and results from
the old workflow are not reused (every job command changed).
