#!/usr/bin/env python3
"""
scripts/geo/export_drylab_bundle.py 테스트

합성 mini 프로젝트(2 samples, paired-end)로 20_drylab bundle 을 생성하고
GEO 계약(docs/developer/GEO_submission_upstream_data_request.md §6)의 핵심 규칙을 확인한다.

실행: pytest tests/test_export_geo_drylab_bundle.py
"""

import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "geo" / "export_drylab_bundle.py"
sys.path.insert(0, str(SCRIPT.parent))
from export_drylab_bundle import scan_fastq  # noqa: E402

SAMPLES = ["Ctrl_1", "Treat_1"]


def fastq_bytes(n, length=50):
    return b"".join(b"@r%d\n%s\n+\n%s\n" % (i, b"A" * length, b"F" * length) for i in range(n))


def make_project(tmp: Path) -> Path:
    raw = tmp / "raw"
    res = tmp / "results"
    summary = res / "project_summary"
    (summary / "counts").mkdir(parents=True)
    (summary / "qc").mkdir()
    (res / "logs" / "cutadapt").mkdir(parents=True)

    sheet = []
    bam_cols = []
    for s in SAMPLES:
        (raw / s).mkdir(parents=True)
        for r in (1, 2):
            (raw / s / f"{s}_S1_R{r}_001.fastq.gz").write_bytes(gzip.compress(fastq_bytes(100)))
        sheet.append({"sample_id": s, "condition": s.split("_")[0], "replicate": 1,
                      "fastq_r1": str(raw / s / f"{s}_S1_R1_001.fastq.gz"),
                      "fastq_r2": str(raw / s / f"{s}_S1_R2_001.fastq.gz")})
        bam = res / "intermediate" / "aligned" / s / "Aligned.sortedByCoord.out.bam"
        bam.parent.mkdir(parents=True)
        (bam.parent / "Log.final.out").write_text(
            "                        Uniquely mapped reads % |\t90.00%\n"
            "             % of reads mapped to multiple loci |\t5.00%\n")
        (bam.parent / "Log.out").write_text("STAR version=2.7.10b\n##### Command Line:\nSTAR --runThreadN 8\n")
        (res / "logs" / "cutadapt" / f"{s}.log").write_text(
            "This is cutadapt 4.4 with Python 3.10\nCommand line parameters: -a AAA -A CCC\n"
            "Total read pairs processed:                100\n")
        bam_cols.append(str(bam))
    pd.DataFrame(sheet).to_csv(tmp / "samples.tsv", sep="\t", index=False)

    header = ('# Program:featureCounts v2.0.6; Command:"featureCounts" "-T" "8" "-p"\n')
    rows = ["Geneid\tChr\tStart\tEnd\tStrand\tLength\t" + "\t".join(bam_cols),
            "ENSMUSG00000000001.4\tchr3\t100\t200\t-\t1000\t10\t20",
            "ENSMUSG00000000002.1\tchrM\t1\t50\t+\t500\t5\t0"]
    (summary / "counts" / "counts_matrix.txt").write_text(header + "\n".join(rows) + "\n")
    (summary / "counts" / "counts_matrix.txt.summary").write_text(
        "Status\t" + "\t".join(bam_cols) + "\nAssigned\t15\t20\nUnassigned_NoFeatures\t1\t1\n")
    (summary / "pipeline_qc_evaluation.json").write_text(json.dumps({"samples": [
        {"sample": "Ctrl_1", "status": "PASS", "issues": [], "warnings": []},
        {"sample": "Treat_1", "status": "FAIL", "issues": ["low mapping"], "warnings": []}]}))

    gtf = tmp / "genes.gtf"
    gtf.write_text(
        'chr3\tHAVANA\tgene\t100\t200\t.\t-\t.\tgene_id "ENSMUSG00000000001.4"; gene_type "protein_coding"; gene_name "Gnai3";\n'
        'chrM\tHAVANA\tgene\t1\t50\t.\t+\t.\tgene_id "ENSMUSG00000000002.1"; gene_type "Mt_tRNA"; gene_name "mt-Tf";\n')

    cfg = {"project_id": "test-geo", "species": "mouse", "genome_build": "GRCm39",
           "annotation_source": "GENCODE", "annotation_release": "vM34",
           "data_dir": str(raw), "use_sample_sheet": True, "sample_sheet": str(tmp / "samples.tsv"),
           "use_standard_structure": True, "results_dir": str(res), "logs_dir": str(res / "logs"),
           "annotation_gtf": str(gtf), "layout": "paired", "strandedness": 2,
           "feature_type": "exon", "attribute_type": "gene_id", "quality_cutoff": 20,
           "min_read_length": 20, "star_params": "--outFilterMultimapNmax 20"}
    cfg_path = tmp / "test-geo.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    return cfg_path


def run(cfg, out, *extra):
    return subprocess.run([sys.executable, str(SCRIPT), "--config", str(cfg), "--out-dir", str(out),
                           "--threads", "1", *extra], capture_output=True, text=True)


def test_scan_fastq_detects_truncation(tmp_path):
    data = gzip.compress(fastq_bytes(10))
    ok, trunc, multi = tmp_path / "ok.fq.gz", tmp_path / "t.fq.gz", tmp_path / "m.fq.gz"
    ok.write_bytes(data)
    trunc.write_bytes(data[:-8])
    multi.write_bytes(data + data)
    r = scan_fastq(str(ok))
    assert r["gzip_ok"] and r["read_count"] == 10 and r["read_length"] == 50
    assert r["md5"] == hashlib.md5(data).hexdigest()
    assert not scan_fastq(str(trunc))["gzip_ok"]
    assert scan_fastq(str(multi))["read_count"] == 20


def test_bundle_contract(tmp_path):
    cfg = make_project(tmp_path)
    out = tmp_path / "geo"
    proc = run(cfg, out, "--sample-id-prefix", "TST_")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    b = out / "geo_bundle_test-geo_v1"
    d = b / "20_drylab"

    fq = pd.read_csv(d / "fastq_manifest.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert len(fq) == 4 and set(fq["read"]) == {"R1", "R2"}
    assert fq["relative_path"].iloc[0] == "Ctrl_1/Ctrl_1_S1_R1_001.fastq.gz"
    assert (fq["sample_id"].str.startswith("TST_")).all()
    assert (fq["library_name"].isin(SAMPLES)).all()
    assert (fq.groupby("pair_group").size() == 2).all()

    counts = pd.read_csv(d / "processed" / "counts.tsv", sep="\t")
    assert list(counts.columns) == ["feature_id", "gene_id", "gene_name", "gene_biotype"] + SAMPLES
    assert counts.loc[0, "gene_id"] == "ENSMUSG00000000001" and counts.loc[0, "gene_name"] == "Gnai3"

    tpm = pd.read_csv(d / "processed" / "tpm.tsv", sep="\t")
    assert abs(tpm["Ctrl_1"].sum() - 1e6) < 1

    qc = pd.read_csv(d / "qc" / "sample_qc.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert qc.set_index("library_id").loc["TST_Treat_1", "outlier_flag"] == "true"
    assert float(qc.loc[0, "mapping_rate"]) == 95.0

    am = yaml.safe_load((d / "analysis_manifest.yaml").read_text())
    assert am["reference"]["annotation_version"] == "GENCODE vM34"
    assert am["alignment"]["aligner_version"] == "2.7.10b"
    assert am["quantification"]["quantifier_version"] == "2.0.6"
    assert am["quantification"]["strandedness"] == "reverse"

    pf = pd.read_csv(d / "processed" / "processed_files.tsv", sep="\t")
    for _, r in pf.iterrows():
        assert hashlib.md5((d / "processed" / r["file_name"]).read_bytes()).hexdigest() == r["md5"]

    sums = subprocess.run(["sha256sum", "-c", "SHA256SUMS"], cwd=b, capture_output=True, text=True)
    assert sums.returncode == 0, sums.stdout
    manifest = json.loads((b / "bundle_manifest.json").read_text())
    assert manifest["record_counts"] == {"samples": 2, "libraries": 2, "fastq_files": 4, "processed_files": 3}

    # immutable: 같은 버전 재실행은 거부
    assert run(cfg, out).returncode != 0


def test_exclude_and_crosswalk(tmp_path):
    cfg = make_project(tmp_path)
    cw = tmp_path / "cw.tsv"
    pd.DataFrame([{"pipeline_sample_id": "Ctrl_1", "sample_id": "S_C1", "library_id": "L_C1",
                   "library_name": "Control_rep1"}]).to_csv(cw, sep="\t", index=False)
    proc = run(cfg, tmp_path / "geo", "--crosswalk", str(cw), "--exclude", "Treat_1:failed QC")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    d = tmp_path / "geo" / "geo_bundle_test-geo_v1" / "20_drylab"
    fq = pd.read_csv(d / "fastq_manifest.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert set(fq.loc[fq["include"] == "false", "exclusion_reason"]) == {"failed QC"}
    counts = pd.read_csv(d / "processed" / "counts.tsv", sep="\t")
    assert list(counts.columns[4:]) == ["Control_rep1"]
    assert len((d / "raw_files.md5").read_text().splitlines()) == 2
