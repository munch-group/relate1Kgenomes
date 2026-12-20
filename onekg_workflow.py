"""
onekg: the 1000 Genomes input for the relate module

This project's own module, listed in analyses.yml with `path: .` beside the
relate submodule. It downloads the 1000 Genomes high-coverage phased VCFs,
the strict accessibility masks and the Ensembl ancestral genome, makes
Relate poplabels and the list of related individuals from the sequence
indexes, and converts the deCODE genetic map to Relate's format. All files
go to fixed paths under the module's output folder, with {chrom} in their
names, which the relate module's configuration names in the same way.

It follows the munch-group-tool template's rules for module files: only
the standard library, PyYAML and gwf here; the programs run in this
project's pixi `tool` environment; every spec is stamped.

Steps and outputs (under output_dir):

- `vcf` (per chromosome): vcf/{chrom}.vcf.gz
- `mask` (per chromosome): mask/{chrom}.mask.fa.gz
- `ancestor`: ancestor/{chrom}.fa for every chromosome
- `samples`: poplabels.txt (every sample of both sequence indexes) and
  related.txt (the samples of the related index)
- `map` (per chromosome): maps/{chrom}.map, from the deCODE map

Every download also writes <file>.sha256, the checksum of what was
downloaded, and checks it against `sha256` in the configuration when that
gives one for the URL.
"""

import hashlib
import importlib.util
import shlex
import sys
from collections import defaultdict
from pathlib import Path

from gwf import AnonymousTarget

COMPONENT_DIR = Path(__file__).parent.resolve()


def _helpers():
    """This project's copy of _gwfmodule.py, under a name unique to it."""
    path = COMPONENT_DIR / "_gwfmodule.py"
    name = "_gwfmodule_" + hashlib.sha256(str(path).encode()).hexdigest()[:12]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        sys.modules[name] = module
    return sys.modules[name]


gm = _helpers()

DEFAULT_PREFIX = "onekg"
DEFAULT_OUTPUT_DIR = "steps/data"
STEPS = ("vcf", "mask", "ancestor", "samples", "map")

DEFAULT_RESOURCES = {
    "vcf": dict(cores=1, memory="2g", walltime="10:00:00"),
    "mask": dict(cores=1, memory="1g", walltime="02:00:00"),
    "ancestor": dict(cores=1, memory="2g", walltime="04:00:00"),
    "samples": dict(cores=1, memory="1g", walltime="01:00:00"),
    "map": dict(cores=1, memory="1g", walltime="00:30:00"),
}

_URL = {"type": "string", "pattern": r"^(https|file)://"}
_PER_CHROM_URL = {
    "type": ["string", "object"],
    "additionalProperties": _URL,
    "description": "URL with {chrom} in it, or a mapping from chromosome to URL",
}

SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["chromosomes", "vcf_url", "mask_url", "ancestor_url",
                 "sequence_index_url", "related_index_url", "decode_map"],
    "properties": {
        "chromosomes": {
            "type": "array", "minItems": 1,
            "items": {"type": "string", "pattern": r"^chr[0-9XY]+$"},
            "description": "chromosomes to get (chr1 ... chrX)",
        },
        "vcf_url": {**_PER_CHROM_URL, "description": "phased VCF per chromosome: "
                    + _PER_CHROM_URL["description"]},
        "mask_url": {**_PER_CHROM_URL, "description": "accessibility mask (gzipped "
                     "FASTA) per chromosome: " + _PER_CHROM_URL["description"]},
        "ancestor_url": {**_URL, "description": "Ensembl tarball of the ancestral "
                         "genome (homo_sapiens_ancestor_GRCh38.tar.gz)"},
        "sequence_index_url": {**_URL, "description": "sequence index of the "
                               "unrelated samples (sample and population in "
                               "columns 10 and 11)"},
        "related_index_url": {**_URL, "description": "sequence index of the "
                              "related samples"},
        "decode_map": {"type": "string", "description": "deCODE sex-averaged "
                       "genetic map (decode_hg38_sexavg_per_gen.tsv)"},
        "sha256": {
            "type": "object", "additionalProperties": {
                "type": "string", "pattern": r"^[0-9a-f]{64}$"},
            "default": {},
            "description": "expected sha256 per URL; downloads of the URLs "
                           "listed are checked",
        },
        "resources": {
            "type": "object", "additionalProperties": False,
            "properties": {step: gm.RESOURCES_SCHEMA for step in STEPS},
            "description": "gwf options per step",
        },
    },
}


# ---------------------------------------------------------------------------
# Target templates
# ---------------------------------------------------------------------------

def _fetch(url, path, sha256):
    """Shell lines: download `url` to `path`, write and check its sha256."""
    check = (f'\necho "{sha256}  {path}" | sha256sum -c -' if sha256 else "")
    return (f"curl -fsSL --retry 3 -o {path} {shlex.quote(url)}{check}\n"
            f"sha256sum {path} | cut -d' ' -f1 > {path}.sha256")


def download(m, url, output, sha256, options):
    """One file -> `output` (and `output`.sha256)."""
    spec = f"""
{m.stamp()}
# {url}
set -euo pipefail
mkdir -p $(dirname {output})
{m.run} bash -euo pipefail -c {shlex.quote(_fetch(url, output + '.tmp', sha256))}
mv {output}.tmp.sha256 {output}.sha256
mv {output}.tmp {output}
"""
    return AnonymousTarget(inputs=[], outputs={"file": output, "sha256": output + ".sha256"},
                           options=options, spec=spec, working_dir=m.workdir)


def ancestor(m, url, chromosomes, folder, sha256, options):
    """Ensembl ancestral genome -> {folder}/{chrom}.fa per chromosome."""
    archive = f"{folder}.tmp/{url.rsplit('/', 1)[-1]}"
    moves = "\n".join(
        f"mv {folder}.tmp/x/*/homo_sapiens_ancestor_{c[3:]}.fa {folder}/{c}.fa"
        for c in chromosomes)
    spec = f"""
{m.stamp()}
# {url}
set -euo pipefail
rm -rf {folder}.tmp && mkdir -p {folder}.tmp/x {folder}
{m.run} bash -euo pipefail -c {shlex.quote(_fetch(url, archive, sha256))}
tar -xzf {archive} -C {folder}.tmp/x
{moves}
mv {archive}.sha256 {folder}/ancestor.tar.gz.sha256
rm -rf {folder}.tmp
"""
    outputs = {c: f"{folder}/{c}.fa" for c in chromosomes}
    outputs["sha256"] = f"{folder}/ancestor.tar.gz.sha256"
    return AnonymousTarget(inputs=[], outputs=outputs, options=options, spec=spec,
                           working_dir=m.workdir)


def samples(m, index_url, related_url, poplabels, related, sha256, options):
    """Sequence indexes -> Relate poplabels and the related samples."""
    script = m.script("sequence_index_samples.py")
    d = poplabels.rsplit("/", 1)[0]
    fetch = "\n".join([_fetch(index_url, f"{d}/unrelated.index.tmp", sha256.get(index_url)),
                       _fetch(related_url, f"{d}/related.index.tmp", sha256.get(related_url))])
    spec = f"""
{m.stamp(script)}
# {index_url}
# {related_url}
set -euo pipefail
mkdir -p {d}
{m.run} bash -euo pipefail -c {shlex.quote(fetch)}
{m.run} python {script} {d}/unrelated.index.tmp {d}/related.index.tmp \\
    {poplabels}.tmp {related}.tmp
mv {d}/unrelated.index.tmp {d}/unrelated.index
mv {d}/related.index.tmp {d}/related.index
mv {d}/unrelated.index.tmp.sha256 {d}/unrelated.index.sha256
mv {d}/related.index.tmp.sha256 {d}/related.index.sha256
mv {related}.tmp {related}
mv {poplabels}.tmp {poplabels}
"""
    return AnonymousTarget(
        inputs=[], outputs={"poplabels": poplabels, "related": related,
                            "unrelated_index": f"{d}/unrelated.index",
                            "related_index": f"{d}/related.index"},
        options=options, spec=spec, working_dir=m.workdir)


def genetic_map(m, decode_map, chrom, output, options):
    """deCODE map -> Relate's format (position, cM/Mb, cM) for one chromosome."""
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p $(dirname {output})
{{ echo "pos COMBINED_rate Genetic_Map"
   grep -v '^#' {decode_map} | awk -F'\\t' '$1 == "{chrom}" {{print $2, $4, $5}}'
}} > {output}.tmp
[ $(wc -l < {output}.tmp) -gt 1 ] || {{ echo "no {chrom} in {decode_map}" >&2; exit 1; }}
mv {output}.tmp {output}
"""
    return AnonymousTarget(inputs={"decode_map": decode_map}, outputs={"map": output},
                           options=options, spec=spec, working_dir=m.workdir)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def _url(value, chrom):
    if isinstance(value, dict):
        if chrom not in value:
            raise gm.ConfigError(f"no URL for {chrom} in {sorted(value)}")
        return value[chrom]
    return value.replace("{chrom}", chrom)


def build(gwf, config, *, prefix=DEFAULT_PREFIX, output_dir=DEFAULT_OUTPUT_DIR,
          run_prefix=None):
    """Add the targets to `gwf`; return them as {step: [targets]}."""
    m = gm.Module(COMPONENT_DIR, gwf, config, SCHEMA, prefix=prefix,
                  output_dir=output_dir, run_prefix=run_prefix)
    c = m.config
    sha = c["sha256"]
    targets = defaultdict(list)

    def resources(step):
        return m.resources(step, None, **DEFAULT_RESOURCES[step])

    for chrom in c["chromosomes"]:
        url = _url(c["vcf_url"], chrom)
        targets["vcf"].append(gwf.target_from_template(
            m.target_name("vcf", chrom),
            download(m, url, m.path("vcf", f"{chrom}.vcf.gz"), sha.get(url),
                     resources("vcf"))))
        url = _url(c["mask_url"], chrom)
        targets["mask"].append(gwf.target_from_template(
            m.target_name("mask", chrom),
            download(m, url, m.path("mask", f"{chrom}.mask.fa.gz"), sha.get(url),
                     resources("mask"))))
        targets["map"].append(gwf.target_from_template(
            m.target_name("map", chrom),
            genetic_map(m, c["decode_map"], chrom, m.path("maps", f"{chrom}.map"),
                        resources("map"))))

    targets["ancestor"].append(gwf.target_from_template(
        m.target_name("ancestor"),
        ancestor(m, c["ancestor_url"], c["chromosomes"], m.path("ancestor"),
                 sha.get(c["ancestor_url"]), resources("ancestor"))))
    targets["samples"].append(gwf.target_from_template(
        m.target_name("samples"),
        samples(m, c["sequence_index_url"], c["related_index_url"],
                m.path("poplabels.txt"), m.path("related.txt"), sha,
                resources("samples"))))
    return dict(targets)
