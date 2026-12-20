"""
Checks of the project's workflow: that analyses.yml defines it as intended,
that the relate module's inputs are the onekg module's outputs, and that
onekg's own steps work on small inputs. Nothing is downloaded and no job
runs. Run with `pixi run test`.
"""

import subprocess
import sys
import warnings
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).parent.parent.resolve()
sys.path.insert(0, str(ROOT))


def _helpers():
    import importlib.util
    spec = importlib.util.spec_from_file_location("_test_gwfmodule", ROOT / "_gwfmodule.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


gm = _helpers()


@pytest.fixture(scope="module")
def workflow(tmp_path_factory):
    """The project's workflow, defined in a temporary folder."""
    if not (ROOT / "modules/relate/relate_workflow.py").exists():
        pytest.skip("modules/relate is not checked out: git submodule update --init")
    tmp = tmp_path_factory.mktemp("project")
    config = yaml.safe_load((ROOT / "analyses.yml").read_text())
    config["modules"]["onekg"]["path"] = str(ROOT)
    config["modules"]["onekg"]["decode_map"] = str(ROOT / "data/decode_hg38_sexavg_per_gen.tsv")
    config["modules"]["relate"]["path"] = str(ROOT / "modules/relate")
    (tmp / "analyses.yml").write_text(yaml.safe_dump(config))
    with warnings.catch_warnings(), pytest.MonkeyPatch.context() as mp:
        warnings.simplefilter("ignore")
        mp.setenv(gm.ALLOW_DIRTY_VAR, "1")  # tests run on uncommitted work
        gwf, targets = gm.workflow_from_yaml(tmp / "analyses.yml")
    return tmp, gwf, targets


def test_targets(workflow):
    tmp, gwf, targets = workflow
    chromosomes, populations = 23, 26
    assert len(targets["onekg"]["vcf"]) == chromosomes
    assert len(targets["relate"]["haploid"]) == chromosomes
    for step in ("prepare", "relate", "popsize", "selection", "trees"):
        assert len(targets["relate"][step]) == chromosomes * populations
    assert gwf.targets["relate_samples_relate_chr1_YRI"].options["account"] == "xy-drive"


def test_results_keep_their_earlier_paths(workflow):
    tmp, gwf, targets = workflow
    t = gwf.targets
    assert t["relate_selection_relate_chr3_CEU"].outputs["sele"] == \
        "steps/relate/chr3/CEU/haplotypes_demog_sele.sele"
    assert t["relate_trees_relate_chrX_YRI"].outputs["trees"] == \
        "steps/relate/chrX/YRI/haplotypes_demog.trees"


def test_relate_reads_what_onekg_writes(workflow):
    tmp, gwf, targets = workflow
    produced = {p for t in gwf.targets.values() for p in t.flattened_outputs()}
    for target in gwf.targets.values():
        for path in target.flattened_inputs():
            if path.startswith("steps/"):
                assert path in produced, f"{target.name}: nothing makes {path}"
    labels = gwf.targets["relate_labels_relate_chr1"]
    assert labels.inputs["poplabels"] == "steps/data/poplabels.txt"
    assert gwf.targets["relate_haploid_relate_chr1"].inputs["vcf"] == "steps/data/vcf/chr1.vcf.gz"
    assert gwf.targets["relate_samples_relate_chr1_YRI"].inputs["exclude"] == "steps/data/related.txt"
    prepare = gwf.targets["relate_prepare_relate_chrX_GBR"].inputs
    assert prepare["ancestor"] == "steps/data/ancestor/chrX.fa"
    assert prepare["mask"] == "steps/data/mask/chrX.mask.fa.gz"


def test_downloads_use_https_and_record_checksums(workflow):
    tmp, gwf, targets = workflow
    for step in ("vcf", "mask", "ancestor", "samples"):
        for target in targets["onekg"][step]:
            assert "http://" not in target.spec
            assert "sha256sum" in target.spec


def test_genetic_map_conversion(workflow):
    tmp, gwf, targets = workflow
    spec = gwf.targets["onekg_map_chr21"].spec
    subprocess.run(["bash", "-c", spec], cwd=tmp, check=True)
    lines = (tmp / "steps/data/maps/chr21.map").read_text().splitlines()
    assert lines[0] == "pos COMBINED_rate Genetic_Map"
    pos, rate, cm = lines[1].split()
    assert int(pos) > 0 and float(rate) >= 0 and float(cm) >= 0
    positions = [int(line.split()[0]) for line in lines[1:]]
    assert positions == sorted(positions)


def test_sequence_index_samples(tmp_path):
    def index(path, rows):
        path.write_text("#header\n" + "".join(
            "\t".join(["x"] * 9 + [s, p, "y"]) + "\n" for s, p in rows))
    index(tmp_path / "u.index", [("HG1", "YRI"), ("HG1", "YRI"), ("HG2", "CEU")])
    index(tmp_path / "r.index", [("HG3", "YRI")])
    subprocess.run([sys.executable, ROOT / "scripts/sequence_index_samples.py",
                    tmp_path / "u.index", tmp_path / "r.index",
                    tmp_path / "pl.txt", tmp_path / "rel.txt"], check=True)
    assert (tmp_path / "pl.txt").read_text().splitlines() == [
        "sample population group sex", "HG1 YRI YRI NA", "HG2 CEU CEU NA", "HG3 YRI YRI NA"]
    assert (tmp_path / "rel.txt").read_text() == "HG3\n"
