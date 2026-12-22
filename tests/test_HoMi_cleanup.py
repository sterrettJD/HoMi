import os
from pathlib import Path

import pytest
import yaml

import homi_pipeline.HoMi_cleanup as hmc

CONFIG_PATH = "tests/test_data/test_cleanup_config.yaml"
# trim_fwd 5, trunc_fwd 0, trim_rev 10, trunc_rev 0 in the test config
TRIM_TRUNC_SUFFIX = "f5.0.r10.0"


def touch(path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).touch()


@pytest.fixture
def config(tmp_path):
    # PROJ is an absolute path in tmp_path, so the paths do not depend on the working directory
    config = hmc.read_config(CONFIG_PATH)
    config["PROJ"] = str(tmp_path / "test")
    touch(os.path.join(config["PROJ"], "sample_1.R1.fq.gz"))
    touch(os.path.join(config["PROJ"], "sample_2.R1.fq.gz"))
    return config


@pytest.fixture
def tt(config):
    # the trim and trunc path prefix, for example /tmp/.../test.f5.0.r10.0
    return f"{config['PROJ']}.{TRIM_TRUNC_SUFFIX}"


def test_config_read_correctly():
    config = hmc.read_config("tests/test_data/test_cleanup_config.yaml")
    assert config == {
        "PROJ": "test",
        "METADATA": "tests/example_metadata.csv",
        "fwd_reads_path": "forward_reads",
        "rev_reads_path": "reverse_reads",
        "min_readlen": 50,
        "readstart_qual_min": 20,
        "readend_qual_min": 20,
        "trim_fwd": 5,
        "trim_rev": 10,
        "trunc_fwd": 0,
        "trunc_rev": 0
        }


def test_get_trim_trunc_path(config, tt):
    assert hmc.get_trim_trunc_path(config) == tt


def test_get_samples(config):
    assert sorted(hmc.get_samples(config)) == ["sample_1", "sample_2"]


def test_trimmed_reads_kept_until_host_removal_and_multiqc_done(config, tt):
    touch(os.path.join(f"{tt}.nonhost", "sample_1.report"))
    touch(os.path.join(f"{config['PROJ']}.noadpt.fastqc", "multiqc_report"))
    touch(os.path.join(f"{tt}.fastqc", "multiqc_report"))
    # sample_2 has no host removal report
    assert hmc.get_trimmed_reads_paths(config) == []

    touch(os.path.join(f"{tt}.nonhost", "sample_2.report"))
    assert hmc.get_trimmed_reads_paths(config) == [f"{config['PROJ']}.noadpt", tt]


def test_kraken_paths_for_each_confidence(config, tt):
    to_delete = [os.path.join(f"{tt}.nonhost.kraken", "sample_1.kraken.txt"),
                 os.path.join(f"{tt}.nonhost.kraken", "sample_1_classified_1.fq"),
                 os.path.join(f"{tt}.nonhost.kraken", "sample_1_unclassified_1.fq"),
                 os.path.join(f"{tt}.nonhost.kraken_conf0.05", "sample_1.kraken.txt"),
                 os.path.join(f"{tt}.nonhost.kraken_conf0.05", "sample_1_classified_2.fq")]
    to_keep = [os.path.join(f"{tt}.nonhost.kraken", "Combined-taxonomy.tsv"),
               os.path.join(f"{tt}.nonhost.kraken_conf0.05", "sample_1.kreport")]
    for path in to_delete + to_keep:
        touch(path)
    assert sorted(hmc.get_kraken_paths(config)) == sorted(to_delete)


def test_humann_temps_kept_until_aggregated(config, tt):
    temp_dir = os.path.join(f"{tt}.nonhost.humann", "sample_1", "sample_1_humann_temp")
    diamond = os.path.join(temp_dir, "sample_1_diamond_aligned.tsv")
    tmp_folder = os.path.join(temp_dir, "tmp1283748")
    bugs_list = os.path.join(temp_dir, "sample_1_metaphlan_bugs_list.tsv")
    bugs_list_v3 = os.path.join(temp_dir, "sample_1_metaphlan_bugs_list_v3.tsv")
    log = os.path.join(temp_dir, "sample_1.log")
    for path in (diamond, bugs_list, bugs_list_v3, log):
        touch(path)
    os.mkdir(tmp_folder)
    assert hmc.get_humann_temp_paths(config) == []

    touch(os.path.join(f"{tt}.nonhost.humann", "all_genefamilies.tsv"))
    assert sorted(hmc.get_humann_temp_paths(config)) == sorted([diamond, tmp_folder])


def test_nonhost_reads_kept_until_all_outputs_exist(config, tt):
    reads = os.path.join(f"{tt}.nonhost", "sample_1.R1.fq.gz")
    concat_reads = os.path.join(f"{tt}.nonhost.concat", "sample_1.fq.gz")
    report = os.path.join(f"{tt}.nonhost", "sample_1.report")
    for path in (reads, concat_reads, report):
        touch(path)
    touch(f"{config['PROJ']}_reads_breakdown.csv")
    touch(os.path.join(f"{tt}.nonhost.kraken", "Combined-taxonomy.tsv"))
    # HUMAnN did not run
    assert hmc.get_nonhost_reads_paths(config) == []

    touch(os.path.join(f"{tt}.nonhost.humann", "all_genefamilies.tsv"))
    assert sorted(hmc.get_nonhost_reads_paths(config)) == sorted([reads, concat_reads])


def test_delete_path(tmp_path):
    file_path = tmp_path / "file.txt"
    folder = tmp_path / "folder"
    file_path.touch()
    touch(folder / "inner.txt")
    hmc.delete_path(str(file_path))
    hmc.delete_path(str(folder))
    assert list(tmp_path.iterdir()) == []


def test_delete_path_deletes_symlinked_folder_and_target(tmp_path):
    target = tmp_path / "other_disk" / "reads"
    touch(target / "reads.fq.gz")
    link = tmp_path / "reads"
    link.symlink_to(target)
    hmc.delete_path(str(link))
    assert not os.path.lexists(link)
    assert not target.exists()


def test_main_lists_without_delete(config, tt, tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text(yaml.safe_dump(config))
    kraken_txt = os.path.join(f"{tt}.nonhost.kraken", "sample_1.kraken.txt")
    touch(kraken_txt)

    hmc.main([str(config_path)])
    assert os.path.exists(kraken_txt)

    hmc.main([str(config_path), "--delete"])
    assert not os.path.exists(kraken_txt)
