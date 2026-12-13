"""End-to-end smoke test on synthetic traces (no real data needed).

Three traces are generated from the bundled 3D7 PfK13 reference:
  wildtype   - identical to the reference
  pure_C580Y - codon 580 TGT -> TAT
  mixed      - codon 539 AGA with a secondary C peak (ratio 0.5) = mixed R539T
plus a trace that is too short and must be reported as FAILED.
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import pfk13_sanger_qc as qc  # noqa: E402
from synthetic_ab1 import make_trace, write_ab1  # noqa: E402

REF = str(next(SeqIO.parse(qc.DEFAULT_REF, "fasta")).seq).upper()
START = (453 - 1) * 3 - 90        # read begins 90 nt before codon 453
END = 714 * 3 + 60


def _qual(n, edge=25):
    q = np.full(n, 45)
    q[:edge] = 8
    q[-edge:] = 8
    return q


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    d = tmp_path_factory.mktemp("ab1")
    out = tmp_path_factory.mktemp("out")
    base = REF[START:END]
    n = len(base)

    write_ab1(str(d / "wildtype.ab1"), *make_trace(base, _qual(n), seed=1))

    s = list(base)
    s[(580 - 1) * 3 + 1 - START] = "A"          # TGT -> TAT  (C580Y)
    write_ab1(str(d / "pure_C580Y.ab1"), *make_trace("".join(s), _qual(n), seed=2))

    i = (539 - 1) * 3 + 1 - START              # AGA -> ACA  (R539T), minor allele
    write_ab1(str(d / "mixed_R539T.ab1"),
              *make_trace(base, _qual(n), mixed={i: ("C", 0.5)}, seed=3))

    short = REF[START:START + 200]
    write_ab1(str(d / "too_short.ab1"), *make_trace(short, _qual(200), seed=4))

    qc.main(["--ab1-dir", str(d), "--out", str(out)])
    t = out / "tables"
    return dict(
        out=out,
        S=pd.read_csv(t / "per_sample_qc.tsv", sep="\t").set_index("sample"),
        E=pd.read_csv(t / "variant_and_mixed_events.tsv", sep="\t"),
        P=pd.read_csv(t / "mutation_prevalence.tsv", sep="\t"),
    )


def test_mott_trim():
    q = np.array([5] * 10 + [40] * 50 + [5] * 10)
    assert qc.mott_trim(q, 0.01) == (10, 60)


def test_sample_qc_status(results):
    S = results["S"]
    assert S.loc["wildtype", "status"] == "PASS"
    assert S.loc["pure_C580Y", "status"] == "PASS"
    assert S.loc["mixed_R539T", "status"] == "PASS"
    assert S.loc["too_short", "status"].startswith("FAILED")
    assert S.loc["wildtype", "trim_start"] == 26     # low-Q ends trimmed


def test_variant_calls(results):
    E = results["E"]
    assert not (E["sample"] == "wildtype").any()
    pure = E[E["sample"] == "pure_C580Y"]
    assert list(pure.mutation) == ["C580Y"]
    assert pure.final_call.iloc[0] == "pure mutant"
    mixed = E[E["sample"] == "mixed_R539T"]
    assert list(mixed.mutation) == ["R539T"]
    assert mixed.final_call.iloc[0] == "mixed WT/mutant"


def test_prevalence(results):
    P = results["P"].set_index("mutation")
    assert P.loc["C580Y", "n_scored"] == 3
    assert P.loc["C580Y", "n_pure_mutant"] == 1
    assert P.loc["R539T", "n_mixed_wt_mutant"] == 1
    assert P.loc["R539T", "prevalence_pct_pure_only"] == 0


def test_outputs_written(results):
    out = results["out"]
    assert (out / "tables" / "run_parameters.json").exists()
    assert (out / "figures" / "codon_quality_heatmap.png").exists()
    assert len(list((out / "figures" / "chromatograms").glob("*.png"))) == 2


def test_cli_override_and_config(tmp_path):
    cfg = tmp_path / "c.toml"
    cfg.write_text("[mixed_peaks]\nmixed_ratio = 0.6\n")
    a, P = qc.parse_args(["--ab1-dir", "x", "--out", "y", "--config", str(cfg),
                          "--min-q", "30"])
    assert P["mixed_ratio"] == 0.6 and P["min_q"] == 30
    assert P["error_limit"] == 0.01


def test_cli_help():
    r = subprocess.run([sys.executable, os.path.join(ROOT, "pfk13_sanger_qc.py"), "--help"],
                       capture_output=True, text=True)
    assert r.returncode == 0 and "--ab1-dir" in r.stdout
