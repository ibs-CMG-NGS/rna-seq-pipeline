#!/usr/bin/env python3
"""
GEO 데이터셋 RNA-seq 메타 분석 표준화 준비 스크립트

SRA 메타데이터 조회 → 파일명 파싱 → sample sheet + config 자동 생성
→ (선택) strandedness 검증까지 한 번에 처리.

사용법:
  python prepare_geo_dataset.py \\
    --gse GSE104036 \\
    --fastq-dir /media/ngs/MainStorage/.../fastq/GSE104036 \\
    --outdir /media/ngs/MainStorage/.../rna_pipeline_ready/GSE104036-stroke-mouse \\
    --project-name "stroke-mouse" \\
    --species mouse \\
    --genome-build GRCm39 \\
    --star-index /media/ngs/MainStorage/genome/mouse_GRCm39/Star_Index \\
    --annotation-gtf /media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf \\
    --annotation-source GENCODE \\
    --annotation-release vM34 \\
    --bed /media/ngs/MainStorage/reference/GRCm38/genes.bed \\
    --check-strandedness \\
    --results-dir /data_3tb/shared/output
"""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

QUEUE_INCOMING = Path("/home/ngs/queue/incoming")
QUEUE_CHECK    = Path("/home/ngs/queue/queue_check.py")
QUEUE_PYTHON   = Path("/home/ngs/program/anaconda3/bin/python3")

# ──────────────────────────────────────────────────────────────────────────────
# 서버 기본 경로 (환경에 맞게 수정)
# ──────────────────────────────────────────────────────────────────────────────
DEFAULTS = {
    "mouse_GRCm39": {
        "star_index":       "/media/ngs/MainStorage/genome/mouse_GRCm39/Star_Index",
        "annotation_gtf":   "/media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf",
        "annotation_source": "GENCODE",
        "annotation_release": "vM34",
        "genome_build":     "GRCm39",
        "bed":              "/media/ngs/MainStorage/reference/GRCm38/genes.bed",  # strandedness용 (GRCm38 BED 재사용)
    },
    "mouse_GRCm38": {
        "star_index":       "/media/ngs/MainStorage/reference/GRCm38/Star_Index",
        "annotation_gtf":   "/media/ngs/MainStorage/reference/GRCm38/genes.gtf",
        "annotation_source": "",
        "annotation_release": "",
        "genome_build":     "GRCm38",
        "bed":              "/media/ngs/MainStorage/reference/GRCm38/genes.bed",
    },
    "human_GRCh38": {
        "star_index":       "/data_3tb/shared/rna-seq-pipeline/genome/human_GRCh38/Star_index",
        "annotation_gtf":   "/data_3tb/shared/rna-seq-pipeline/genome/human_GRCh38/genes.gtf",
        "annotation_source": "",
        "annotation_release": "",
        "genome_build":     "GRCh38",
        "bed":              "",
    },
    "rat_mRatBN7.2": {
        "star_index":       "/media/ngs/MainStorage/genome/rat_mRatBN7.2/Star_Index",
        "annotation_gtf":   "/media/ngs/MainStorage/genome/rat_mRatBN7.2/Rattus_norvegicus.mRatBN7.2.112.gtf",
        "annotation_source": "Ensembl",
        "annotation_release": "112",
        "genome_build":     "mRatBN7.2",
        "bed":              "",
    },
    "marmoset_mCalJac1": {
        "star_index":       "/media/ngs/MainStorage/genome/marmoset_mCalJac1/Star_Index",
        "annotation_gtf":   "/media/ngs/MainStorage/genome/marmoset_mCalJac1/Callithrix_jacchus.mCalJac1.pat.X.112.gtf",
        "annotation_source": "Ensembl",
        "annotation_release": "112",
        "genome_build":     "mCalJac1",
        "bed":              "",
    },
}

STAR_BIN   = "/home/ngs/program/anaconda3/envs/rna-seq-pipeline/bin/STAR"
CONDA_ENV  = "rna-seq-pipeline"
SUBSET_READS = 2_000_000   # strandedness 검증용 서브셋 크기


# ──────────────────────────────────────────────────────────────────────────────
# 1. FASTQ 파일 탐색
# ──────────────────────────────────────────────────────────────────────────────
def find_fastq_pairs(fastq_dir: Path) -> list[tuple[Path, Path]]:
    """R1/R2 쌍을 찾아 정렬된 리스트로 반환."""
    patterns = [
        (r"(.+)_1\.fastq\.gz$",  r"(.+)_2\.fastq\.gz$"),
        (r"(.+)_R1\.fastq\.gz$", r"(.+)_R2\.fastq\.gz$"),
        (r"(.+)_R1_001\.fastq\.gz$", r"(.+)_R2_001\.fastq\.gz$"),
    ]
    files = sorted(fastq_dir.glob("*.fastq.gz"))
    pairs = []
    used = set()

    for f in files:
        if f in used:
            continue
        for p1, p2 in patterns:
            m = re.match(p1, f.name)
            if m:
                partner_name = re.sub(p1, lambda _: f.name.replace("_1.", "_2.").replace("_R1.", "_R2.").replace("_R1_001.", "_R2_001."), f.name)
                partner = fastq_dir / re.sub(r"_[12]\.fastq\.gz$|_R[12]\.fastq\.gz$|_R[12]_001\.fastq\.gz$",
                                              lambda x: x.group(0).replace("1", "2"), f.name)
                # 더 직접적인 방식
                for suffix_r1, suffix_r2 in [("_1.fastq.gz", "_2.fastq.gz"),
                                              ("_R1.fastq.gz", "_R2.fastq.gz"),
                                              ("_R1_001.fastq.gz", "_R2_001.fastq.gz")]:
                    if f.name.endswith(suffix_r1):
                        partner = fastq_dir / (f.name[:-len(suffix_r1)] + suffix_r2)
                        if partner.exists():
                            pairs.append((f, partner))
                            used.add(f)
                            used.add(partner)
                            break
                break

    if not pairs:
        raise RuntimeError(f"R1/R2 FASTQ 쌍을 찾지 못했습니다: {fastq_dir}")
    return pairs


def extract_srr(filename: str) -> str | None:
    """파일명에서 SRR/ERR/DRR accession 추출."""
    m = re.search(r"(SRR|ERR|DRR)\d+", filename)
    return m.group(0) if m else None


# ──────────────────────────────────────────────────────────────────────────────
# 2. SRA 메타데이터 조회
# ──────────────────────────────────────────────────────────────────────────────
def fetch_ncbi_xml(url: str, retries: int = 3) -> ET.Element | None:
    for attempt in range(retries):
        try:
            with urlopen(url, timeout=15) as r:
                return ET.fromstring(r.read())
        except (URLError, ET.ParseError) as e:
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
            else:
                print(f"  [경고] NCBI 조회 실패: {e}", file=sys.stderr)
    return None


def fetch_sra_metadata(srr: str) -> dict:
    """SRR accession으로 SRA 메타데이터 조회."""
    meta = {
        "srr": srr,
        "instrument_model": "",
        "library_prep": "",
        "library_selection": "",
        "read_length": "",
        "total_spots": "",
        "protocol_text": "",
    }

    # esearch
    search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term={srr}&retmode=xml"
    root = fetch_ncbi_xml(search_url)
    if root is None:
        return meta
    ids = [e.text for e in root.findall(".//Id")]
    if not ids:
        return meta

    # efetch
    fetch_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={ids[0]}&rettype=xml&retmode=xml"
    root = fetch_ncbi_xml(fetch_url)
    if root is None:
        return meta

    # instrument
    for inst in root.iter("INSTRUMENT_MODEL"):
        meta["instrument_model"] = inst.text or ""
        break

    # library
    ld = root.find(".//LIBRARY_DESCRIPTOR")
    if ld is not None:
        meta["library_selection"] = (ld.findtext("LIBRARY_SELECTION") or "").strip()
        protocol = (ld.findtext("LIBRARY_CONSTRUCTION_PROTOCOL") or "").strip()
        meta["protocol_text"] = protocol

        # library_prep 판별
        proto_lower = protocol.lower()
        if any(k in proto_lower for k in ["ribo-zero", "ribozero", "rrna deplet", "ribo deplet"]):
            meta["library_prep"] = "ribo-depletion"
        elif any(k in proto_lower for k in ["poly-a", "polya", "poly a", "mrna select", "oligo dt"]):
            meta["library_prep"] = "poly-A"
        else:
            meta["library_prep"] = ""  # 확인 필요

    # spots (read length 추정)
    for run in root.iter("RUN"):
        spots = run.get("total_spots", "")
        bases = run.get("total_bases", "")
        if spots and bases and int(spots) > 0:
            meta["total_spots"] = spots
            # paired-end 기준 read length = bases / (spots * 2)
            rl = int(bases) // (int(spots) * 2)
            if rl > 0:
                meta["read_length"] = str(rl)
        break

    time.sleep(0.35)  # NCBI rate limit (3 req/s)
    return meta


# ──────────────────────────────────────────────────────────────────────────────
# 3. 파일명에서 condition/replicate 파싱
# ──────────────────────────────────────────────────────────────────────────────
FILENAME_PATTERNS = [
    # SRR6053414_GSM2788034_sham_RNAseq_replicate_1_Mus_musculus_RNA-Seq_1.fastq.gz
    re.compile(r"GSM\d+_(?P<condition>.+?)_RNAseq_replicate_(?P<rep>\d+)_", re.IGNORECASE),
    # sample_condition_rep1_R1.fastq.gz
    re.compile(r"(?P<condition>.+?)_rep(?P<rep>\d+)_R?[12]\.fastq", re.IGNORECASE),
    # SRR1234567_condition_rep_1_R1.fastq.gz
    re.compile(r"SRR\d+_(?P<condition>.+?)_(?:rep|replicate)_?(?P<rep>\d+)", re.IGNORECASE),
]

# GSM과 종명 사이의 설명 문자열 추출
_RAW_DESC_PATTERN = re.compile(
    r"GSM\d+_(?P<desc>.+?)_(?:Mus_musculus|Homo_sapiens|Rattus_norvegicus|Callithrix_jacchus)[_.]",
    re.IGNORECASE,
)


def extract_raw_desc(filename: str) -> str:
    """파일명에서 GSM과 종명 사이의 raw 설명 문자열 추출. 실패 시 빈 문자열."""
    m = _RAW_DESC_PATTERN.search(filename)
    return m.group("desc") if m else ""


def parse_condition(filename: str) -> dict:
    """파일명에서 condition / replicate 파싱. 실패 시 raw_desc만 반환."""
    for pat in FILENAME_PATTERNS:
        m = pat.search(filename)
        if m:
            cond = m.group("condition").strip("_").replace("__", "_")
            rep  = m.group("rep")
            return {"condition": cond, "replicate": rep, "raw_desc": cond, "parsed": True}
    raw = extract_raw_desc(filename)
    return {"condition": "", "replicate": "", "raw_desc": raw, "parsed": False}


def make_sample_name(condition: str, replicate: str, raw_desc: str = "") -> str:
    """짧고 읽기 쉬운 sample_name 생성. 파싱 실패 시 raw_desc 사용."""
    if condition:
        cond = condition[:40]
        return f"{cond}_Rep{replicate}" if replicate else cond
    return raw_desc[:60] if raw_desc else "unknown"


# ──────────────────────────────────────────────────────────────────────────────
# 4. Strandedness 검증
# ──────────────────────────────────────────────────────────────────────────────
def check_strandedness(r1: Path, r2: Path, star_index: str, bed: str,
                       threads: int = 8, subset: int = SUBSET_READS) -> dict:
    """
    서브셋 reads를 STAR로 정렬 후 RSeQC infer_experiment.py 실행.
    Returns: {"result": "unstranded"|"forward"|"reverse"|"unknown",
              "featurecounts": 0|1|2, "forward": float, "reverse": float}
    """
    print(f"\n[strandedness] {r1.name} 서브셋 {subset:,} reads 추출 중...")

    with tempfile.TemporaryDirectory(prefix="strand_check_") as tmp:
        tmp = Path(tmp)
        sub_r1 = tmp / "sub_R1.fastq.gz"
        sub_r2 = tmp / "sub_R2.fastq.gz"

        # 서브셋 추출
        lines = subset * 4
        for src, dst in [(r1, sub_r1), (r2, sub_r2)]:
            with open(dst, "wb") as fout:
                p1 = subprocess.Popen(["zcat", str(src)], stdout=subprocess.PIPE)
                p2 = subprocess.Popen(["head", f"-{lines}"], stdin=p1.stdout, stdout=subprocess.PIPE)
                p3 = subprocess.Popen(["gzip"], stdin=p2.stdout, stdout=fout)
                p1.stdout.close()
                p2.stdout.close()  # p3가 이 파이프를 읽으므로 부모는 참조를 놓아야 함 (안 그러면 p3와 읽기 경합 -> 서브셋 파일 잘림)
                p3.communicate()
                p2.wait()
                p1.wait()

        # STAR 정렬
        print(f"[strandedness] STAR 정렬 중 (index: {star_index}) ...")
        star_prefix = str(tmp / "aln_")
        star_cmd = [
            STAR_BIN,
            "--runThreadN", str(threads),
            "--genomeDir", star_index,
            "--readFilesIn", str(sub_r1), str(sub_r2),
            "--readFilesCommand", "zcat",
            "--outSAMtype", "BAM", "SortedByCoordinate",
            "--outSAMattributes", "NH", "HI", "AS", "NM",
            "--outFileNamePrefix", star_prefix,
            "--outSAMmultNmax", "1",
        ]
        ret = subprocess.run(star_cmd, capture_output=True, text=True)
        if ret.returncode != 0:
            print(f"  [오류] STAR 실패:\n{ret.stderr[-500:]}", file=sys.stderr)
            return {"result": "unknown", "featurecounts": 0, "forward": 0.0, "reverse": 0.0}

        bam = tmp / "aln_Aligned.sortedByCoord.out.bam"

        # BAM index
        subprocess.run(
            ["conda", "run", "-n", CONDA_ENV, "samtools", "index", str(bam)],
            capture_output=True
        )

        # infer_experiment.py
        print(f"[strandedness] infer_experiment.py 실행 중...")
        ie_ret = subprocess.run(
            ["conda", "run", "-n", CONDA_ENV, "infer_experiment.py",
             "-i", str(bam), "-r", bed],
            capture_output=True, text=True
        )

        output = ie_ret.stdout
        fwd = rev = 0.0
        for line in output.splitlines():
            if '"1++,1--,2+-,2-+"' in line or "1++,1--" in line:
                m = re.search(r":\s*([\d.]+)", line)
                if m:
                    fwd = float(m.group(1))
            if '"1+-,1-+,2++,2--"' in line or "1+-,1-+" in line:
                m = re.search(r":\s*([\d.]+)", line)
                if m:
                    rev = float(m.group(1))

        if fwd == 0.0 and rev == 0.0:
            return {"result": "unknown", "featurecounts": 0, "forward": 0.0, "reverse": 0.0, "raw": output}

        if fwd >= 0.75:
            result, fc = "forward", 1
        elif rev >= 0.75:
            result, fc = "reverse", 2
        elif max(fwd, rev) < 0.60:
            result, fc = "unstranded", 0
        else:
            result, fc = "ambiguous", 0

        return {"result": result, "featurecounts": fc, "forward": fwd, "reverse": rev, "raw": output}


# ──────────────────────────────────────────────────────────────────────────────
# 5. 출력 파일 생성
# ──────────────────────────────────────────────────────────────────────────────
SAMPLE_SHEET_FIELDS = [
    "project_id", "sample_id", "sample_name", "condition", "replicate",
    "sequencing_platform", "instrument_model", "library_type", "library_prep",
    "read_type", "read_length", "fastq_1", "fastq_2",
    "species", "genome_build", "annotation_source", "annotation_release",
    "batch", "tissue", "treatment", "time_point", "side", "RIN", "notes",
]


def write_sample_sheet(rows: list[dict], outfile: Path):
    with open(outfile, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=SAMPLE_SHEET_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"  -> sample sheet: {outfile}")


def write_config(args, rows: list[dict], strandedness: int, outfile: Path):
    read_lengths = [r["read_length"] for r in rows if r.get("read_length")]
    rl = read_lengths[0] if read_lengths else str(args.read_length or 150)

    lib_preps = list({r["library_prep"] for r in rows if r.get("library_prep")})
    if not lib_preps:
        lp = ""
    elif len(lib_preps) == 1:
        lp = lib_preps[0]
    else:
        lp = "mixed: " + ",".join(lib_preps)

    instruments = list({r["instrument_model"] for r in rows if r.get("instrument_model")})
    inst = instruments[0] if instruments else ""

    strand_comment = {
        0: "unstranded (RSeQC 검증 완료)" if args.check_strandedness else "unstranded (기본값 — RSeQC 검증 권장)",
        1: "forward stranded (RSeQC 검증 완료)",
        2: "reverse stranded (RSeQC 검증 완료)",
    }.get(strandedness, "미검증")

    config = f"""\
# RNA-seq Pipeline Config — {args.gse} / {args.project_name}
# Generated by prepare_geo_dataset.py

data_dir: {args.fastq_dir}
raw_data_subdir: ''
use_sample_sheet: true
sample_sheet: {outfile.parent / (args.gse + '-' + args.project_name + '_samples.csv')}
use_standard_structure: true
project_id: {args.gse}-{args.project_name}
pipeline_type: rna-seq
base_results_dir: {args.results_dir}
results_dir: {args.results_dir}/{args.gse}-{args.project_name}

# === Species & Reference Metadata ===
species: {args.species}
genome_build: {args.genome_build}
annotation_source: {args.annotation_source}
annotation_release: {args.annotation_release}

genome_dir: {Path(args.star_index).parent}
star_index: {args.star_index}
annotation_gtf: {args.annotation_gtf}

# === Library & Sequencing Metadata ===
library_prep: {lp}
instrument_model: {inst}
read_length: {rl}
layout: paired

# === Adapter Sequences ===
adapter_r1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCA
adapter_r2: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT

# === Quality Control Parameters ===
quality_cutoff: 20
min_read_length: 20
fastqc_threads: 4
cutadapt_threads: 8

# === Alignment Parameters ===
star_threads: 16
star_memory_gb: 50
star_sort_memory_bytes: 40000000000
gzipped_fastq: true

# === Quantification Parameters ===
featurecounts_threads: 12
feature_type: exon
attribute_type: gene_id
strandedness: {strandedness}  # {strand_comment}

# === QC Report Parameters ===
generate_qc_report: true
generate_multiqc: true
qc_report_filename: {args.gse}-{args.project_name}_qc_report.html
qc_top_genes: 10

fastqc_evaluation:
  enabled: true
  min_total_sequences: 5000000
  min_gc_content: {40 if args.species == "mouse" else 35}
  max_gc_content: {55 if args.species == "mouse" else 65}
  min_median_quality: 28
  min_lower_quartile: 20
  min_q30_percentage: 75
  max_n_content: 5.0
  critical_n_content: 10.0
  max_adapter_trimmed: 1.0
  warn_adapter_raw: 10.0
  evaluation_report: fastqc_evaluation.txt
  evaluation_json: fastqc_evaluation.json
"""
    with open(outfile, "w") as f:
        f.write(config)
    print(f"  -> config:       {outfile}")


# ──────────────────────────────────────────────────────────────────────────────
# 6. 요약 출력
# ──────────────────────────────────────────────────────────────────────────────
def print_summary(args, rows: list[dict], strand_result: dict | None, warnings: list[str]):
    sep = "=" * 70
    print(f"\n{sep}")
    print(f"  준비 완료: {args.gse} / {args.project_name}")
    print(sep)
    print(f"  총 샘플 수   : {len(rows)}")

    conditions = sorted({r['condition'] for r in rows if r['condition']})
    print(f"  조건 ({len(conditions)}개)  : {', '.join(conditions)}")

    lib_preps = list({r['library_prep'] for r in rows if r['library_prep']})
    print(f"  library_prep : {', '.join(lib_preps) or '미확인 — 수동 입력 필요'}")

    instruments = list({r['instrument_model'] for r in rows if r['instrument_model']})
    print(f"  instrument   : {', '.join(instruments) or '미확인'}")

    read_lengths = list({r['read_length'] for r in rows if r['read_length']})
    print(f"  read_length  : {', '.join(read_lengths) or '미확인'}bp")

    if strand_result:
        print(f"  strandedness : {strand_result['result']} (featureCounts: {strand_result['featurecounts']})")
        print(f"                 forward={strand_result['forward']:.3f} / reverse={strand_result['reverse']:.3f}")
    else:
        print(f"  strandedness : 미검증 (--check-strandedness 옵션으로 확인 권장)")

    if warnings:
        print(f"\n  [주의사항]")
        for w in warnings:
            print(f"    ! {w}")

    # 남은 TODO
    todos = []
    if not all(r['condition'] for r in rows):
        todos.append("condition/replicate 파싱 실패 샘플 수동 확인")
    if not all(r['library_prep'] for r in rows):
        todos.append("library_prep 미확인 — GEO 페이지 또는 SRA 프로토콜 확인")
    if not strand_result:
        todos.append("strandedness 검증 필요 (--check-strandedness 재실행)")
    if args.genome_build == "GRCm38":
        todos.append("GRCm39 전환 검토 (메타 분석 표준: GRCm39 + GENCODE vM34)")
    if not args.annotation_source:
        todos.append("annotation_source 확인 및 기록 필요")

    if todos:
        print(f"\n  [남은 TODO]")
        for t in todos:
            print(f"    □ {t}")
    print(sep)


# ──────────────────────────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────────────────────────
def parse_args():
    ap = argparse.ArgumentParser(
        description="GEO 데이터셋 RNA-seq 메타 분석 표준화 준비",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    ap.add_argument("--gse",          required=True,  help="GEO accession (예: GSE104036)")
    ap.add_argument("--fastq-dir",    required=True,  type=Path, help="FASTQ 파일 디렉토리")
    ap.add_argument("--outdir",       required=True,  type=Path, help="출력 디렉토리")
    ap.add_argument("--project-name", default="",     help="프로젝트 이름 suffix (예: stroke-mouse)")
    ap.add_argument("--species",      default="mouse", choices=["mouse","human","rat","marmoset","other"])
    ap.add_argument("--genome-build", default="",     help="GRCm39 / GRCh38 등")
    ap.add_argument("--star-index",   default="",     help="STAR index 경로")
    ap.add_argument("--annotation-gtf", default="",  help="GTF 파일 경로")
    ap.add_argument("--annotation-source", default="", help="GENCODE / Ensembl / RefSeq")
    ap.add_argument("--annotation-release", default="", help="vM34 / v47 / 113 등")
    ap.add_argument("--bed",          default="",     help="RSeQC용 BED 파일 (strandedness 검증)")
    ap.add_argument("--results-dir",  default="/media/ngs/MainStorage/ygkim/2026/01_RESULTS", help="파이프라인 결과 저장 위치")
    ap.add_argument("--batch",        default="1",    help="batch 번호")
    ap.add_argument("--tissue",       default="",     help="조직/세포 유형")
    ap.add_argument("--read-length",  type=int,       help="read length (SRA 조회로 자동 감지)")
    ap.add_argument("--check-strandedness", action="store_true", help="strandedness 자동 검증")
    ap.add_argument("--strand-threads", type=int, default=8, help="STAR 정렬 스레드 수")
    ap.add_argument("--no-sra-fetch", action="store_true", help="SRA 메타데이터 조회 건너뜀")
    ap.add_argument("--queue", action="store_true",
                    help=f"생성된 config를 {QUEUE_INCOMING}에 복사해 파이프라인 자동 실행 대기")
    ap.add_argument("--run-now", action="store_true",
                    help="--queue와 함께: queue_check.py를 즉시 실행 (cron 5분 대기 없이)")
    return ap.parse_args()


def apply_genome_defaults(args):
    """species + genome_build 조합으로 기본값 자동 적용."""
    key = f"{args.species}_{args.genome_build}" if args.genome_build else None
    defaults = DEFAULTS.get(key, {})
    for field in ["star_index", "annotation_gtf", "annotation_source", "annotation_release", "bed"]:
        attr = field.replace("-", "_")
        if not getattr(args, attr, "") and defaults.get(field):
            setattr(args, attr, defaults[field])
    if not args.genome_build and defaults.get("genome_build"):
        args.genome_build = defaults["genome_build"]


def main():
    args = parse_args()

    # genome 기본값 적용
    if not args.genome_build:
        args.genome_build = {
            "mouse": "GRCm39",
            "human": "GRCh38",
            "rat": "mRatBN7.2",
            "marmoset": "mCalJac1",
        }.get(args.species, "GRCh38")
    apply_genome_defaults(args)

    if not args.project_name:
        args.project_name = args.gse.lower()

    args.outdir.mkdir(parents=True, exist_ok=True)

    print(f"\n{'='*60}")
    print(f"  GEO 데이터셋 준비: {args.gse}")
    print(f"  species={args.species}  genome={args.genome_build}")
    print(f"{'='*60}")

    # ── FASTQ 탐색 ──────────────────────────────────────────────
    print(f"\n[1/5] FASTQ 파일 탐색: {args.fastq_dir}")
    pairs = find_fastq_pairs(args.fastq_dir)
    print(f"  {len(pairs)}개 R1/R2 쌍 발견")

    # ── SRA 메타데이터 조회 ──────────────────────────────────────
    print(f"\n[2/5] SRA 메타데이터 조회 {'(건너뜀)' if args.no_sra_fetch else '...'}")
    sra_meta = {}
    if not args.no_sra_fetch:
        srrs = [extract_srr(r1.name) for r1, _ in pairs]
        unique_srrs = [s for s in srrs if s]
        if unique_srrs:
            # 첫 번째 SRR만 상세 조회 (나머지는 동일 실험 가정)
            print(f"  {unique_srrs[0]} 조회 중 (대표 샘플)...")
            rep_meta = fetch_sra_metadata(unique_srrs[0])
            print(f"  instrument : {rep_meta['instrument_model']}")
            print(f"  library_prep: {rep_meta['library_prep'] or '자동 감지 실패 — 수동 확인 필요'}")
            print(f"  read_length: {rep_meta['read_length']}bp")
            if rep_meta.get("protocol_text"):
                print(f"  protocol   : {rep_meta['protocol_text'][:120]}...")
            # 나머지 SRR은 동일 메타데이터 복사 (실험 내 동일 프로토콜 가정)
            for srr in unique_srrs:
                sra_meta[srr] = rep_meta.copy()
                sra_meta[srr]["srr"] = srr

    # ── 파일명 파싱 ─────────────────────────────────────────────
    print(f"\n[3/5] 파일명 파싱 (condition / replicate)...")
    warnings = []
    rows = []
    parse_failures = []

    for r1, r2 in pairs:
        srr = extract_srr(r1.name) or r1.name
        meta = sra_meta.get(srr, {})
        parsed = parse_condition(r1.name)

        if not parsed["parsed"]:
            parse_failures.append(r1.name)

        row = {
            "project_id":         f"{args.gse}-{args.project_name}",
            "sample_id":          srr,
            "sample_name":        make_sample_name(parsed["condition"], parsed["replicate"], parsed["raw_desc"]),
            "condition":          parsed["condition"],
            "replicate":          parsed["replicate"],
            "sequencing_platform": "ILLUMINA",
            "instrument_model":   meta.get("instrument_model", ""),
            "library_type":       "RNA-seq",
            "library_prep":       meta.get("library_prep", ""),
            "read_type":          "paired-end",
            "read_length":        meta.get("read_length", str(args.read_length or "")),
            "fastq_1":            str(r1),
            "fastq_2":            str(r2),
            "species":            args.species,
            "genome_build":       args.genome_build,
            "annotation_source":  args.annotation_source,
            "annotation_release": args.annotation_release,
            "batch":              args.batch,
            "tissue":             args.tissue,
            "treatment":          "",
            "time_point":         "",
            "side":               "",
            "RIN":                "",
            "notes":              f"{args.gse}",
        }
        rows.append(row)
        if parsed["parsed"]:
            print(f"  {srr:<14} condition={parsed['condition']:<30} rep={parsed['replicate']}")
        else:
            hint = parsed["raw_desc"] or "파싱 실패"
            print(f"  {srr:<14} condition=? (raw: {hint})")

    if parse_failures:
        warnings.append(f"파일명 파싱 실패 {len(parse_failures)}개 — condition/replicate 수동 입력 필요")

    # ── Strandedness 검증 ────────────────────────────────────────
    strand_result = None
    strandedness = 0  # 기본값

    if args.check_strandedness:
        if not args.star_index:
            warnings.append("--star-index 미지정 — strandedness 검증 건너뜀")
        elif not args.bed:
            warnings.append("--bed 미지정 — strandedness 검증 건너뜀")
        elif not Path(args.star_index).exists():
            warnings.append(f"STAR index 없음: {args.star_index} — 건너뜀")
        else:
            print(f"\n[4/5] Strandedness 검증...")
            r1, r2 = pairs[0]
            strand_result = check_strandedness(
                r1, r2, args.star_index, args.bed, threads=args.strand_threads
            )
            strandedness = strand_result["featurecounts"]
            label = {"unstranded": "0 (unstranded)", "forward": "1 (forward)",
                     "reverse": "2 (reverse)", "ambiguous": "0 (ambiguous — 수동 확인 필요)"
                     }.get(strand_result["result"], "0")
            print(f"  결과: {strand_result['result']}  →  featureCounts strandedness={label}")
            print(f"        forward={strand_result['forward']:.3f} / reverse={strand_result['reverse']:.3f}")
    else:
        print(f"\n[4/5] Strandedness 검증 건너뜀 (--check-strandedness 옵션 추가 시 자동 실행)")

    # ── 출력 파일 생성 ───────────────────────────────────────────
    print(f"\n[5/5] 출력 파일 생성...")
    prefix = f"{args.gse}-{args.project_name}"
    sheet_path  = args.outdir / f"{prefix}_samples.csv"
    config_path = args.outdir / f"config_{prefix}.yaml"

    write_sample_sheet(rows, sheet_path)
    write_config(args, rows, strandedness, config_path)

    # ── Queue 제출 ───────────────────────────────────────────────
    if args.queue or args.run_now:
        QUEUE_INCOMING.mkdir(parents=True, exist_ok=True)
        queue_dest = QUEUE_INCOMING / f"{prefix}.yaml"
        shutil.copy2(config_path, queue_dest)
        print(f"\n  -> queue 제출: {queue_dest}")
        if args.run_now:
            print(f"  -> queue_check.py 즉시 실행...")
            ret = subprocess.run(
                [str(QUEUE_PYTHON), str(QUEUE_CHECK)],
                capture_output=True, text=True
            )
            if ret.stdout:
                print(ret.stdout.rstrip())
            if ret.returncode != 0 and ret.stderr:
                print(f"  [오류] {ret.stderr[-300:]}", file=sys.stderr)

    # ── 요약 ────────────────────────────────────────────────────
    print_summary(args, rows, strand_result, warnings)


if __name__ == "__main__":
    main()
