#!/usr/bin/env python3
"""
merge_lanes.py — GEO 멀티-lane FASTQ 병합 스크립트

동일 GSM에 여러 SRR이 lane split으로 저장된 경우 cat으로 병합.
병합된 파일은 output_dir에 저장, 파이프라인용 sample sheet CSV도 생성.

파일명 패턴 (GEO 표준):
  SRR{num}_{GSM}_{desc}_{species}_{assay}_{read}.fastq.gz
  예: SRR14355675_GSM5269475_WT_infarct_rep1_Mus_musculus_RNA-Seq_1.fastq.gz

사용법:
  # dry-run (그룹핑만 확인)
  python3 merge_lanes.py /path/to/fastq /path/to/output --dry-run

  # 병합 실행 + sample sheet 생성
  python3 merge_lanes.py /path/to/fastq /path/to/output \\
      --gse GSE173544 --project-name stroke-mouse

  # Single-end 데이터 병합
  python3 merge_lanes.py /path/to/fastq /path/to/output \\
      --gse GSE234052 --project-name spinalcord-mouse \\
      --layout single --config --queue

  # 병합 + config yaml 생성 + queue 투입
  python3 merge_lanes.py /path/to/fastq /path/to/output \\
      --gse GSE173544 --project-name stroke-mouse \\
      --species mouse --genome-build GRCm39 \\
      --config --queue

옵션:
  --gse           GEO 시리즈 ID (예: GSE173544)
  --project-name  프로젝트 이름 (예: stroke-mouse)
  --layout        시퀀싱 레이아웃: paired (기본) / single
  --species       종 (mouse / human / rat)
  --genome-build  genome build (GRCm39 / GRCh38 / Rn7)
  --config        pipeline config yaml 추가 생성
  --queue         config yaml을 queue/incoming/ 에 자동 투입
  --force         이미 있는 병합 파일도 덮어쓰기
  --dry-run       실제 파일 생성 없이 그룹핑 결과만 출력
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

# ── Queue 경로 ──────────────────────────────────────────────────────────────────
QUEUE_INCOMING = Path("/home/ngs/queue/incoming")
QUEUE_PYTHON   = Path("/home/ngs/program/anaconda3/bin/python3")
QUEUE_CHECK    = Path("/home/ngs/queue/queue_check.py")

# ── Species 기본 설정 ───────────────────────────────────────────────────────────
SPECIES_DEFAULTS = {
    "mouse": {
        "genome_build": "GRCm39",
        "annotation_source": "GENCODE",
        "annotation_release": "vM34",
        "genome_dir": "/media/ngs/MainStorage/genome/mouse_GRCm39",
        "star_index": "/media/ngs/MainStorage/genome/mouse_GRCm39/Star_Index",
        "annotation_gtf": "/media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf",
    },
    "human": {
        "genome_build": "GRCh38",
        "annotation_source": "GENCODE",
        "annotation_release": "v46",
        "genome_dir": "/media/ngs/MainStorage/genome/human_GRCh38",
        "star_index": "/media/ngs/MainStorage/genome/human_GRCh38/Star_Index",
        "annotation_gtf": "/media/ngs/MainStorage/genome/human_GRCh38/gencode.v46.primary_assembly.annotation.gtf",
    },
    "rat": {
        "genome_build": "mRatBN7.2",
        "annotation_source": "Ensembl",
        "annotation_release": "112",
        "genome_dir": "/media/ngs/MainStorage/genome/rat_mRatBN7.2",
        "star_index": "/media/ngs/MainStorage/genome/rat_mRatBN7.2/Star_Index",
        "annotation_gtf": "/media/ngs/MainStorage/genome/rat_mRatBN7.2/Rattus_norvegicus.mRatBN7.2.112.gtf",
    },
    "marmoset": {
        "genome_build": "mCalJac1",
        "annotation_source": "Ensembl",
        "annotation_release": "112",
        "genome_dir": "/media/ngs/MainStorage/genome/marmoset_mCalJac1",
        "star_index": "/media/ngs/MainStorage/genome/marmoset_mCalJac1/Star_Index",
        "annotation_gtf": "/media/ngs/MainStorage/genome/marmoset_mCalJac1/Callithrix_jacchus.mCalJac1.pat.X.112.gtf",
    },
}

RESULTS_BASE = "/media/ngs/MainStorage/ygkim/2026/01_RESULTS"


# ── 인수 파싱 ───────────────────────────────────────────────────────────────────
def parse_args():
    p = argparse.ArgumentParser(
        description="GEO 멀티-lane FASTQ 병합",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    p.add_argument("fastq_dir",  help="원본 SRR FASTQ 디렉토리")
    p.add_argument("output_dir", help="병합 파일 및 샘플시트 출력 디렉토리")
    p.add_argument("--gse",           default=None, help="GEO 시리즈 ID (예: GSE173544)")
    p.add_argument("--project-name",  default=None, help="프로젝트 이름 (예: stroke-mouse)")
    p.add_argument("--species",       default="mouse", choices=["mouse","human","rat","marmoset"],
                   help="종 (기본: mouse)")
    p.add_argument("--genome-build",  default=None, help="genome build 오버라이드")
    p.add_argument("--layout",         default="paired", choices=["paired", "single"],
                   help="시퀀싱 레이아웃 (기본: paired)")
    p.add_argument("--read-length",   type=int, default=150, help="read length (기본: 150)")
    p.add_argument("--config",        action="store_true", help="pipeline config yaml 생성")
    p.add_argument("--queue",         action="store_true", help="queue/incoming/ 에 자동 투입 (--config 필요)")
    p.add_argument("--force",         action="store_true", help="기존 병합 파일 덮어쓰기")
    p.add_argument("--dry-run",       action="store_true", help="그룹핑 확인만, 파일 생성 안 함")
    return p.parse_args()


# ── GEO FASTQ 파일명 파싱 ───────────────────────────────────────────────────────
# SRR14355675_GSM5269475_WT_infarct_rep1_Mus_musculus_RNA-Seq_1.fastq.gz
_PATTERN = re.compile(
    r'^(SRR\d+)_(GSM\d+)_(.+)_([12])\.fastq(?:\.gz)?$'
)
# 종 suffix 제거용 (description에서 _Mus_musculus_RNA-Seq 등 제거)
_SPECIES_SUFFIX = re.compile(
    r'_(Mus_musculus|Homo_sapiens|Rattus_norvegicus|Mus_Musculus)_.*$',
    re.IGNORECASE,
)


def parse_filename(fname):
    """
    파일명을 파싱하여 (srr_id, gsm_id, sample_name, read) 반환.
    매칭 실패 시 None.
    """
    m = _PATTERN.match(fname)
    if not m:
        return None
    srr, gsm, desc, read = m.groups()
    # 종 suffix 제거 → 깔끔한 sample_name
    sample_name = _SPECIES_SUFFIX.sub('', desc)
    return srr, gsm, sample_name, int(read)


# ── FASTQ 그룹핑 ───────────────────────────────────────────────────────────────
def group_by_gsm(fastq_dir, paired=True):
    """
    fastq_dir 내 *_1.fastq.gz 파일을 스캔하여 GSM 기준으로 그룹핑.
    반환: {gsm: {"sample_name": str, "srrs": [srr1, srr2, ...], "r1": [...], "r2": [...]}}
    SE 모드(paired=False)에서는 R2 파일 체크를 건너뜀.
    """
    fastq_dir = Path(fastq_dir)
    r1_files = sorted(fastq_dir.glob("*_1.fastq.gz"))
    if not r1_files:
        sys.exit(f"ERROR: *_1.fastq.gz 파일 없음: {fastq_dir}")

    groups = defaultdict(lambda: {"sample_name": "", "srrs": [], "r1": [], "r2": []})
    skipped = []

    for r1 in r1_files:
        parsed = parse_filename(r1.name)
        if not parsed:
            skipped.append(r1.name)
            continue
        srr, gsm, sample_name, _ = parsed

        if paired:
            r2 = Path(str(r1).replace("_1.fastq.gz", "_2.fastq.gz"))
            if not r2.exists():
                print(f"  [WARNING] R2 없음, 건너뜀: {r1.name}")
                continue
            groups[gsm]["r2"].append(str(r2))

        g = groups[gsm]
        g["sample_name"] = sample_name
        g["srrs"].append(srr)
        g["r1"].append(str(r1))

    if skipped:
        print(f"  [INFO] 패턴 불일치로 건너뜀 {len(skipped)}개: {skipped[:3]}{'...' if len(skipped)>3 else ''}")

    # SRR 번호 순으로 정렬 (lane 순서 보장)
    for gsm, g in groups.items():
        order = sorted(range(len(g["srrs"])), key=lambda i: g["srrs"][i])
        g["srrs"] = [g["srrs"][i] for i in order]
        g["r1"]   = [g["r1"][i]   for i in order]
        if paired:
            g["r2"] = [g["r2"][i] for i in order]

    return dict(groups)


# ── 파일 크기 포맷 ──────────────────────────────────────────────────────────────
def fmt_size(path):
    try:
        sz = Path(path).stat().st_size
        for unit in ("B","KB","MB","GB"):
            if sz < 1024:
                return f"{sz:.1f} {unit}"
            sz /= 1024
        return f"{sz:.1f} TB"
    except Exception:
        return "?"


# ── cat 병합 실행 ───────────────────────────────────────────────────────────────
def merge_files(input_files, output_path, dry_run=False, force=False):
    """
    input_files → output_path 로 cat 병합.
    이미 존재하고 force 아니면 skip.
    """
    out = Path(output_path)
    if out.exists() and not force:
        print(f"    [SKIP] 이미 존재: {out.name} ({fmt_size(out)})")
        return False

    if dry_run:
        print(f"    [DRY] cat {len(input_files)}개 → {out.name}")
        return True

    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["cat"] + input_files
    with open(out, "wb") as fout:
        result = subprocess.run(cmd, stdout=fout, stderr=subprocess.PIPE)
    if result.returncode != 0:
        sys.exit(f"ERROR: cat 실패\n{result.stderr.decode()}")
    print(f"    -> {out.name}  ({fmt_size(out)})")
    return True


# ── sample sheet 생성 ──────────────────────────────────────────────────────────
def write_sample_sheet(groups, output_dir, prefix, paired=True, dry_run=False):
    """
    병합된 파일 기준 sample sheet CSV 생성.
    반환: sample sheet 경로
    """
    output_dir = Path(output_dir)
    sheet_path = output_dir / f"{prefix}_samples.csv"

    header = [
        "project_id","sample_id","sample_name","condition","replicate",
        "sequencing_platform","library_type",
        "fastq_1","fastq_2","species","genome_build","notes",
    ]

    rows = []
    for gsm, g in sorted(groups.items()):
        sample_name = g["sample_name"]
        # condition: sample_name 에서 _repN 제거
        condition = re.sub(r'_rep\d+$', '', sample_name, flags=re.IGNORECASE)
        # replicate: sample_name 끝의 숫자
        rep_m = re.search(r'rep(\d+)$', sample_name, re.IGNORECASE)
        replicate = rep_m.group(1) if rep_m else "1"

        r1_merged = str(output_dir / f"{gsm}_{sample_name}_1.fastq.gz")
        r2_merged = str(output_dir / f"{gsm}_{sample_name}_2.fastq.gz") if paired else ""

        rows.append([
            prefix, gsm, sample_name, condition, replicate,
            "ILLUMINA", "RNA-seq",
            r1_merged, r2_merged,
            "", "",  # species, genome_build (config에서 지정)
            f"merged from {len(g['srrs'])} SRRs: {'|'.join(g['srrs'])}",
        ])

    if dry_run:
        print(f"\n  [DRY] sample sheet → {sheet_path}")
        print(f"  {'sample_id':<20} {'condition':<20} {'rep':>3}  {'SRRs'}")
        print(f"  {'-'*70}")
        for r in rows:
            print(f"  {r[1]:<20} {r[3]:<20} {r[4]:>3}  {r[-1]}")
        return sheet_path

    with open(sheet_path, "w") as f:
        f.write(",".join(header) + "\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")
    print(f"\n  sample sheet → {sheet_path}")
    return sheet_path


# ── config yaml 생성 ───────────────────────────────────────────────────────────
def write_config(args, output_dir, prefix, sheet_path, dry_run=False):
    sp = SPECIES_DEFAULTS.get(args.species, SPECIES_DEFAULTS["mouse"])
    genome_build = args.genome_build or sp["genome_build"]

    results_dir = f"{RESULTS_BASE}/{prefix}"

    content = f"""\
# RNA-seq Pipeline Config — {args.gse or 'unknown'} / {args.project_name or 'project'}
# Generated by merge_lanes.py

data_dir: {output_dir}
raw_data_subdir: ''
use_sample_sheet: true
sample_sheet: {sheet_path}
use_standard_structure: true
project_id: {prefix}
pipeline_type: rna-seq
base_results_dir: {RESULTS_BASE}
results_dir: {results_dir}

# === Species & Reference Metadata ===
species: {args.species}
genome_build: {genome_build}
annotation_source: {sp['annotation_source']}
annotation_release: {sp['annotation_release']}

genome_dir: {sp['genome_dir']}
star_index: {sp['star_index']}
annotation_gtf: {sp['annotation_gtf']}

# === Library & Sequencing Metadata ===
library_prep:
instrument_model:
read_length: {args.read_length}
layout: {args.layout}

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
strandedness: 0  # unstranded (기본값 — RSeQC 검증 권장)

# === QC Report Parameters ===
generate_qc_report: true
generate_multiqc: true
qc_report_filename: {prefix}_qc_report.html
qc_top_genes: 10

fastqc_evaluation:
  enabled: true
  min_total_sequences: 5000000
  min_gc_content: 40
  max_gc_content: 55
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

    config_path = Path(output_dir) / f"config_{prefix}.yaml"

    if dry_run:
        print(f"  [DRY] config yaml → {config_path}")
        return config_path

    with open(config_path, "w") as f:
        f.write(content)
    print(f"  config yaml → {config_path}")
    return config_path


# ── 메인 ──────────────────────────────────────────────────────────────────────
def main():
    args = parse_args()

    fastq_dir  = Path(args.fastq_dir)
    output_dir = Path(args.output_dir)

    if not fastq_dir.is_dir():
        sys.exit(f"ERROR: fastq_dir 없음: {fastq_dir}")

    # prefix: GSE + project-name 조합
    gse  = args.gse  or fastq_dir.name
    name = args.project_name or ""
    prefix = f"{gse}-{name}" if name else gse

    print(f"\n{'='*65}")
    print(f"  merge_lanes.py  /  {prefix}")
    print(f"  입력: {fastq_dir}")
    print(f"  출력: {output_dir}")
    if args.dry_run:
        print(f"  [DRY-RUN 모드]")
    print(f"{'='*65}\n")

    paired = args.layout == "paired"

    # 1. 그룹핑
    groups = group_by_gsm(fastq_dir, paired=paired)
    if not groups:
        sys.exit("ERROR: 그룹핑 결과 없음 — 파일명 패턴을 확인하세요")

    # 2. 그룹핑 요약 출력
    total_srrs = sum(len(g["srrs"]) for g in groups.values())
    layout_label = "paired-end" if paired else "single-end"
    print(f"  GSM 그룹: {len(groups)}개  /  SRR 파일: {total_srrs}개 ({layout_label})\n")
    print(f"  {'GSM':<14} {'sample_name':<28} {'SRR 목록'}")
    print(f"  {'-'*72}")
    for gsm, g in sorted(groups.items()):
        srr_str = ", ".join(g["srrs"])
        print(f"  {gsm:<14} {g['sample_name']:<28} {srr_str}")
    print()

    if not args.dry_run:
        output_dir.mkdir(parents=True, exist_ok=True)

    # 3. 병합 실행
    print(f"  병합 중...")
    for gsm, g in sorted(groups.items()):
        sample_name = g["sample_name"]
        r1_out = output_dir / f"{gsm}_{sample_name}_1.fastq.gz"
        print(f"\n  [{gsm}] {sample_name}  ({len(g['srrs'])} SRR → 1 sample)")
        merge_files(g["r1"], r1_out, dry_run=args.dry_run, force=args.force)
        if paired:
            r2_out = output_dir / f"{gsm}_{sample_name}_2.fastq.gz"
            merge_files(g["r2"], r2_out, dry_run=args.dry_run, force=args.force)

    # 4. sample sheet
    sheet_path = write_sample_sheet(groups, output_dir, prefix, paired=paired, dry_run=args.dry_run)

    # 5. config yaml
    config_path = None
    if args.config or args.queue:
        config_path = write_config(args, output_dir, prefix, sheet_path, dry_run=args.dry_run)

    # 6. queue 투입
    if args.queue:
        if config_path is None:
            sys.exit("ERROR: --queue 는 --config 가 필요합니다")
        if args.dry_run:
            print(f"\n  [DRY] queue 투입 → {QUEUE_INCOMING / config_path.name}")
        else:
            QUEUE_INCOMING.mkdir(parents=True, exist_ok=True)
            dest = QUEUE_INCOMING / config_path.name
            shutil.copy2(config_path, dest)
            print(f"\n  queue 투입 → {dest}")

    print(f"\n{'='*65}")
    if args.dry_run:
        print(f"  DRY-RUN 완료. 실제 실행하려면 --dry-run 옵션을 제거하세요.")
    else:
        print(f"  완료.")
    print(f"{'='*65}\n")


if __name__ == "__main__":
    main()
