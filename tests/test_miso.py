"""Tests for the Python 3 MISO port.

The end-to-end test compares against .miso files produced by the ORIGINAL
MISO 0.5.4 (Python 2.7) with per-event seeding (bench/baseline/seedhook),
paired-end mode, insert length 201.9 +/- 21.1, read length 100.
"""
import os
import random
import subprocess
import sys

import pytest

import pysplicing
from misopy import py2compat
from misopy.cli import common
from misopy.credible_intervals import compute_credible_intervals
from misopy.miso_sampler import event_seed

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


# ---------------------------------------------------------------- py2 behaviours

def test_py2_str_hash_matches_python2():
    # hash() printed by CPython 2.7 x86_64
    h = py2compat.py2_str_hash("HWI-ST0787:100:C02F9ACXX:1:1103:13567:41175")
    assert h - (1 << 64) == -4018170412819895990


def test_py2_dict_order_small_and_python_fallback_agree():
    keys = ["a", "bb", "HWI-1", "x" * 30]
    assert py2compat.py2_dict_order(keys) == ["a", "x" * 30, "bb", "HWI-1"]
    many = ["read%d/%d" % (i, i % 3) for i in range(5000)]
    assert py2compat.py2_dict_order(many) == py2compat.py2_dict_order_python(many)


def test_py2_round_halves_away_from_zero():
    assert py2compat.py2_round(2.5) == 3.0
    assert py2compat.py2_round(-2.5) == -3.0
    assert py2compat.py2_round(67.5) == 68.0
    assert py2compat.py2_round(1.4) == 1.0


def test_py2_str_float():
    assert py2compat.py2_str_float(0.1 + 0.2) == "0.3"
    assert py2compat.py2_str_float(2.0) == "2.0"


# ------------------------------------------------------------------------- RNG

@pytest.mark.parametrize("seed", [0, 1, 12345, 2 ** 32 + 7, 2 ** 70 + 5])
def test_native_rng_matches_cpython_random(seed):
    random.seed(seed)
    pysplicing.seed_like_python(seed)
    assert [random.random() for _ in range(2000)] == \
        [pysplicing.random() for _ in range(2000)]


def test_native_gauss_matches_python2_reference():
    # First values of random.seed(1); random.gauss(0, 1) in CPython 2.7.
    pysplicing.seed_like_python(1)
    assert pysplicing.gauss() == 1.2881847531554629


def test_event_seed():
    assert event_seed(0, "a") == 0xE8B7BE43
    assert event_seed(1, "a") == 2 ** 32 + 0xE8B7BE43


# ------------------------------------------------------------ credible intervals

def test_credible_interval_indices():
    import numpy as np
    samples = np.arange(100, dtype=float)[::-1].copy()
    lo, hi = compute_credible_intervals(samples)
    # py2 rounding: round(2.5)=3 -> index 2; round(97.5)=98 -> index 97 (py3 round: 1, 97)
    assert (lo, hi) == (2.0, 97.0)


# ---------------------------------------------------------------------- CLI bits

def test_genome_aliases():
    assert common.normalize_genome("GRCh37") == "hg19"
    assert common.normalize_genome("t2t") == "chm13v2"
    with pytest.raises(SystemExit):
        common.normalize_genome("hg17")


def test_expand_inputs_directory(tmp_path):
    (tmp_path / "a.bam").write_text("x")
    (tmp_path / "b.txt").write_text("x")
    assert common.expand_inputs([str(tmp_path)], (".bam",)) == [str(tmp_path / "a.bam")]


# ------------------------------------------------------------------- end to end

def test_run_matches_original_miso(tmp_path):
    out = tmp_path / "out"
    cmd = [sys.executable, "-m", "misopy.cli.main", "run",
           os.path.join(DATA, "mb_3events.bam"), "-e", os.path.join(DATA, "events.gff3"),
           "-r", "100", "-p", "201.9", "21.1", "-s", "1", "-o", str(out)]
    subprocess.run(cmd, check=True, capture_output=True)
    expected = sorted(os.listdir(os.path.join(DATA, "expected")))
    produced = sorted(os.listdir(out / "chr19"))
    assert produced == expected
    for name in expected:
        with open(os.path.join(DATA, "expected", name), "rb") as a, \
                open(out / "chr19" / name, "rb") as b:
            assert a.read() == b.read(), name
    assert (out / "MISO_METADATA.txt").exists()


def test_cli_without_args_prints_usage():
    r = subprocess.run([sys.executable, "-m", "misopy.cli.main"], capture_output=True, text=True)
    assert r.returncode == 1
    assert "run" in r.stderr and "compare" in r.stderr
