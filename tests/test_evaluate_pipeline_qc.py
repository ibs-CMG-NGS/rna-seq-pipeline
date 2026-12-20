#!/usr/bin/env python3
"""
evaluate_pipeline_qc.py — duplication 참고 지표 (Picard MarkDuplicates · FastQC) 테스트

실행: python3 -m pytest tests/test_evaluate_pipeline_qc.py
      (pytest 가 없으면 python3 tests/test_evaluate_pipeline_qc.py)
"""
import importlib.util
import json
import os
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "evaluate_pipeline_qc", ROOT / "src" / "qc" / "evaluate_pipeline_qc.py")
qc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(qc)          # import 만으로는 CLI 가 돌지 않아야 한다

_HEADER = ("LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\t"
           "UNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\t"
           "READ_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE")


def _picard_text(*rows):
    return ("## htsjdk.samtools.metrics.StringHeader\n"
            "# MarkDuplicates --INPUT aligned.sorted.bam --METRICS_FILE S1.markdup_metrics.txt\n"
            "## htsjdk.samtools.metrics.StringHeader\n"
            "# Started on: Thu Dec 11 10:00:00 KST 2026\n\n"
            "## METRICS CLASS\tpicard.sam.DuplicationMetrics\n"
            + _HEADER + "\n" + "\n".join(rows) + "\n\n"
            "## HISTOGRAM\tjava.lang.Double\nBIN\tCoverageMult\tall_sets\tnon_optical_sets\n"
            "1.0\t1.0\t1\t1\n")


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


def _fastqc_zip(path, dedup_pct):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("S1_S1_L001_R1_001_fastqc/fastqc_data.txt",
                    "##FastQC\t0.12.1\n>>Sequence Duplication Levels\tfail\n"
                    f"#Total Deduplicated Percentage\t{dedup_pct}\n"
                    "#Duplication Level\tPercentage of deduplicated\tPercentage of total\n"
                    ">>END_MODULE\n")
    return path


def test_picard_paired_end():
    with tempfile.TemporaryDirectory() as d:
        p = _write(f"{d}/S1.markdup_metrics.txt", _picard_text(
            "Unknown Library\t1000\t20000000\t500000\t0\t400\t6000000\t100000\t0.30001\t25000000"))
        got = qc.parse_picard_dup_metrics(p)
    # (400 + 2·6,000,000) / (1,000 + 2·20,000,000) — Picard 의 PERCENT_DUPLICATION 과 같은 식
    assert abs(got["dup_pct"] - 12000400 / 40001000 * 100) < 1e-9
    assert got["estimated_library_size"] == 25000000


def test_picard_single_end_has_no_library_size():
    with tempfile.TemporaryDirectory() as d:
        p = _write(f"{d}/S1.markdup_metrics.txt", _picard_text(
            "Unknown Library\t5000000\t0\t0\t0\t1500000\t0\t0\t0.3\t"))
        got = qc.parse_picard_dup_metrics(p)
    assert abs(got["dup_pct"] - 30.0) < 1e-9
    assert got["estimated_library_size"] is None


def test_picard_several_libraries_are_pooled():
    with tempfile.TemporaryDirectory() as d:
        p = _write(f"{d}/S1.markdup_metrics.txt", _picard_text(
            "LibA\t0\t1000\t0\t0\t0\t100\t0\t0.1\t5000",
            "LibB\t0\t3000\t0\t0\t0\t900\t0\t0.3\t7000"))
        got = qc.parse_picard_dup_metrics(p)
    assert abs(got["dup_pct"] - 25.0) < 1e-9           # (200 + 1800) / (2000 + 6000)
    assert got["estimated_library_size"] == 12000


def test_picard_missing_or_empty():
    assert qc.parse_picard_dup_metrics(None) is None
    assert qc.parse_picard_dup_metrics("/no/such/file.txt") is None
    with tempfile.TemporaryDirectory() as d:
        p = _write(f"{d}/empty.txt", "## htsjdk.samtools.metrics.StringHeader\n")
        assert qc.parse_picard_dup_metrics(p) is None


def test_fastqc_dup_is_mean_of_reads():
    with tempfile.TemporaryDirectory() as d:
        r1 = _fastqc_zip(f"{d}/S1_1_fastqc.zip", 62.5)
        r2 = _fastqc_zip(f"{d}/S1_2_fastqc.zip", 60.0)
        assert abs(qc.parse_fastqc_dup_pct([r1, r2]) - 38.75) < 1e-9
        assert abs(qc.parse_fastqc_dup_pct([r1, f"{d}/missing.zip"]) - 37.5) < 1e-9
        assert qc.parse_fastqc_dup_pct([f"{d}/missing.zip"]) is None


_STAR_LOG = """                          Number of input reads |\t1000000
                      Uniquely mapped reads number |\t920000
                           Uniquely mapped reads % |\t92.00%
                       Mismatch rate per base, % |\t0.40%
          % of reads mapped to multiple loci |\t5.00%
              % of reads unmapped: too short |\t2.50%
"""
_CUTADAPT_LOG = """Total read pairs processed:          1,000,000
Pairs that were too short:                 1,000 (0.1%)
Pairs written (passing filters):       999,000 (99.9%)
"""


def _pipeline_dirs(d, with_dup=True):
    logs, aligned, qcdir, picard = (f"{d}/logs", f"{d}/aligned", f"{d}/qc", f"{d}/qc/picard")
    _write(f"{logs}/cutadapt/S1.log", _CUTADAPT_LOG)
    _write(f"{aligned}/S1/Log.final.out", _STAR_LOG)
    summary = _write(f"{d}/counts/counts_matrix.txt.summary",
                     f"Status\t{aligned}/S1/Aligned.sortedByCoord.out.bam\n"
                     "Assigned\t800000\nUnassigned_NoFeatures\t50000\n"
                     "Unassigned_MultiMapping\t150000\n")
    if with_dup:
        _fastqc_zip(f"{qcdir}/S1_1_fastqc.zip", 62.5)
        _fastqc_zip(f"{qcdir}/S1_2_fastqc.zip", 60.0)
        _write(f"{picard}/S1.markdup_metrics.txt", _picard_text(
            "Unknown Library\t0\t1000000\t0\t0\t0\t250000\t1000\t0.25\t3200000"))
    return logs, aligned, summary, qcdir, picard


def test_json_gets_dup_metrics_without_changing_status():
    with tempfile.TemporaryDirectory() as d:
        logs, aligned, summary, qcdir, picard = _pipeline_dirs(d)
        out_json = f"{d}/out/pipeline_qc_evaluation.json"
        qc._run(["S1"], logs, aligned, summary, dict(qc.DEFAULT_THRESHOLDS),
                f"{d}/out/pipeline_qc_evaluation.txt", out_json, qc_dir=qcdir, picard_dir=picard)
        sample = json.load(open(out_json, encoding="utf-8"))["samples"][0]
        report = open(f"{d}/out/pipeline_qc_evaluation.txt", encoding="utf-8").read()
    m = sample["metrics"]
    assert sample["status"] == "PASS"                   # 참고 지표 — 판정에 안 씀
    assert m["picard_dup_pct"] == 25.0
    assert m["picard_estimated_library_size"] == 3200000
    assert m["fastqc_dup_pct"] == 38.75
    assert m["star_unique_mapped_pct"] == 92.0          # 기존 지표는 그대로
    assert "Duplication (Picard)" in report and "3,200,000" in report


def test_json_without_dup_inputs_keeps_old_shape():
    with tempfile.TemporaryDirectory() as d:
        logs, aligned, summary, _q, _p = _pipeline_dirs(d, with_dup=False)
        out_json = f"{d}/out/pipeline_qc_evaluation.json"
        qc._run(["S1"], logs, aligned, summary, dict(qc.DEFAULT_THRESHOLDS),
                f"{d}/out/pipeline_qc_evaluation.txt", out_json)
        m = json.load(open(out_json, encoding="utf-8"))["samples"][0]["metrics"]
    assert not {"picard_dup_pct", "picard_estimated_library_size", "fastqc_dup_pct"} & set(m)


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok  {t.__name__}")
    print(f"{len(tests)} passed")
