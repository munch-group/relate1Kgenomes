# relate1Kgenomes

Relate on the 1000 Genomes high-coverage data: genealogies, population
sizes and selection per chromosome and population, and the notebooks that
analyse them.

![example event parameter](https://github.com/munch-group/relate1Kgenomes/actions/workflows/quarto-publish.yml/badge.svg?event=push)

## Workflow

`analyses.yml` configures a gwf workflow of two modules: `onekg`
(`onekg_workflow.py`, the 1000 Genomes downloads, poplabels and genetic
maps) and [relate](https://github.com/munch-group/relate) (a git submodule
in `modules/relate`). See [workflow.qmd](workflow.qmd).

```bash
git clone --recurse-submodules https://github.com/munch-group/relate1Kgenomes.git
cd relate1Kgenomes
pixi install --frozen
pixi run install-envs
pixi run gwf run
pixi run test        # checks the workflow definition (nothing runs)
```

Results land in `steps/relate/<chrom>/<population>/`. The selection
p-values of all runs, collected (from steps/relate):

echo chrom,pos,p_half_freq,p_two_alleles > ../../results/relate_snps_p_vals.csv ; for CHROM in chr* ; do for POP in $CHROM/* ; do pop=$(basename $POP) ; pop=$(basename $POP) && cut -f '1,34,35' -d ' ' $CHROM/$pop/haplotypes_demog_sele.sele | awk "{print \"$CHROM \" \"$pop \" \$0}" | tail -n +2 | awk '$4 < -2 || $5 < -2' | tr ' ' ',' ; done ; done >> ../../results/relate_snps_p_vals.csv


