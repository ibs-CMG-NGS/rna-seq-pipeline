#!/usr/bin/env python3
"""
GEO 제출용 Dry-lab bundle (20_drylab) exporter.

docs/developer/GEO_submission_upstream_data_request.md 의 6장(2차-3차 분석 파이프라인
요구사항) 계약에 맞춰, 분석이 끝난 프로젝트의 결과물로부터 아래 파일을 생성한다.

  geo_bundle_<project_id>_v<N>/
  ├─ README.md                    # bundle 루트 (없을 때만 생성)
  ├─ bundle_manifest.json         # 존재하는 모든 파일 기준으로 재생성
  ├─ SHA256SUMS                   # 존재하는 모든 파일 기준으로 재생성
  └─ 20_drylab/
     ├─ fastq_manifest.tsv        # P0
     ├─ analysis_manifest.yaml    # P0
     ├─ raw_files.md5             # P0
     ├─ processed_files.md5       # P0
     ├─ README.md                 # P0
     ├─ software_versions.tsv     # P1
     ├─ id_crosswalk.tsv          # pipeline sample_id ↔ GEO ID 대응표
     ├─ validation_report.txt     # 6.6 acceptance criteria 자동 검증 결과
     ├─ parameters/pipeline_config.yaml
     ├─ qc/sample_qc.tsv          # P1
     ├─ qc/multiqc.html           # P1
     └─ processed/
        ├─ counts.tsv             # P0
        ├─ tpm.tsv                # P1
        ├─ features.tsv           # P1
        └─ processed_files.tsv    # P0

Raw FASTQ는 복사하지 않고 원래 저장소에 둔 채 manifest에 relative_path를 기록한다.
10_wetlab/ 은 NGS QC LIMS 담당이므로 생성하지 않지만, 이미 bundle에 들어 있으면
bundle_manifest.json / SHA256SUMS 에 함께 포함한다.

Usage:
  python3 scripts/geo/export_drylab_bundle.py \\
      --config config/projects/2026-04-pym-mouse-rna.yaml \\
      [--out-dir DIR]   # 기본: <results_dir>/geo_submission \\
      [--crosswalk crosswalk.tsv] [--sample-id-prefix PYM_] \\
      [--instrument-model "Illumina NovaSeq 6000"] [--operator NAME] [--contact EMAIL] \\
      [--exclude SAMPLE:REASON ...] [--bundle-version 1] [--threads 4]

crosswalk.tsv (선택, TSV, header 필수):
  pipeline_sample_id  sample_id  library_id  library_name  [fastq_r1  fastq_r2  run_id  lane]
  - pipeline_sample_id 는 sample sheet 의 sample_id
  - fastq_r1/fastq_r2 는 sample sheet 가 trimmed FASTQ 등을 가리킬 때 raw FASTQ 로 덮어쓰기용
"""

import argparse
import datetime as dt
import getpass
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import zipfile
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd
import yaml

SCHEMA_VERSION = "1.0"
PIPELINE_NAME = "rna-seq-pipeline"
PIPELINE_ROOT = Path(__file__).resolve().parents[2]
NAME_RE = re.compile(r"^[A-Za-z0-9._-]+$")
FORBIDDEN_VALUES = {"", "TBD", "TBA", "UNKNOWN", "NAN", "NA", "NONE"}
CHUNK = 8 * 1024 * 1024


# ---------------------------------------------------------------------------
# 경로 해석 (Snakefile 의 get_project_results_dir / 디렉토리 규칙과 동일)
# ---------------------------------------------------------------------------
def resolve_result_dirs(config: dict) -> dict:
    if config.get("use_standard_structure", False):
        if "results_dir" in config:
            project_dir = config["results_dir"]
        else:
            base = config.get("base_results_dir", "/home/ngs/data/results")
            project_dir = f"{base}/{config.get('project_id', 'default_project')}"
        summary = f"{project_dir}/project_summary"
        return {
            "project_dir": project_dir,
            "summary_dir": summary,
            "counts_dir": f"{summary}/counts",
            "qc_dir": f"{summary}/qc",
            "logs_dir": config.get("logs_dir") or f"{project_dir}/logs",
            "aligned_dir": f"{project_dir}/intermediate/aligned",
        }
    results = config.get("results_dir", "results")
    return {
        "project_dir": results,
        "summary_dir": results,
        "counts_dir": f"{results}/{config.get('counts_subdir', 'counts')}",
        "qc_dir": f"{results}/{config.get('qc_subdir', 'qc')}",
        "logs_dir": config.get("logs_dir", "logs"),
        "aligned_dir": f"{results}/{config.get('aligned_subdir', 'aligned')}",
    }


# ---------------------------------------------------------------------------
# Sample / ID 해석
# ---------------------------------------------------------------------------
def load_samples(config: dict, project_id: str) -> pd.DataFrame:
    sheet = config.get("sample_sheet")
    if not sheet:
        sys.exit("ERROR: project config 에 sample_sheet 가 없습니다. "
                 "GEO export 는 FASTQ 경로가 기록된 sample sheet 가 필요합니다.")
    sheet_path = Path(sheet)
    if not sheet_path.is_absolute():
        sheet_path = PIPELINE_ROOT / sheet_path
    sep = "\t" if sheet_path.suffix == ".tsv" else ","
    df = pd.read_csv(sheet_path, sep=sep, dtype=str, keep_default_na=False)
    if "project_id" in df.columns:
        df = df[df["project_id"] == project_id]
    col_r1 = next((c for c in df.columns if c.lower() in ("fastq_r1", "fastq_1", "r1", "read1")), None)
    col_r2 = next((c for c in df.columns if c.lower() in ("fastq_r2", "fastq_2", "r2", "read2")), None)
    if col_r1 is None:
        sys.exit(f"ERROR: {sheet_path} 에 fastq_r1/fastq_1 column 이 없습니다.")
    df = df.rename(columns={col_r1: "fastq_r1"})
    if col_r2:
        df = df.rename(columns={col_r2: "fastq_r2"})
    else:
        df["fastq_r2"] = ""
    return df.reset_index(drop=True)


def build_id_table(samples: pd.DataFrame, crosswalk_path, prefix: str) -> pd.DataFrame:
    """pipeline sample_id → (GEO sample_id, library_id, library_name, raw FASTQ) 대응표."""
    rows = []
    for _, s in samples.iterrows():
        sid = s["sample_id"]
        rows.append({
            "pipeline_sample_id": sid,
            "sample_id": f"{prefix}{sid}",
            "library_id": f"{prefix}{sid}",
            "library_name": sid,               # = counts matrix column (pipeline 이 sample_id 로 생성)
            "condition": s.get("condition", ""),
            "replicate": s.get("replicate", ""),
            "fastq_r1": s["fastq_r1"],
            "fastq_r2": s.get("fastq_r2", ""),
            "run_id": "",
            "lane": "",
        })
    ids = pd.DataFrame(rows)
    if crosswalk_path:
        cw = pd.read_csv(crosswalk_path, sep="\t", dtype=str, keep_default_na=False)
        if "pipeline_sample_id" not in cw.columns:
            sys.exit("ERROR: crosswalk 에 pipeline_sample_id column 이 필요합니다.")
        unknown = set(cw["pipeline_sample_id"]) - set(ids["pipeline_sample_id"])
        if unknown:
            sys.exit(f"ERROR: crosswalk 의 pipeline_sample_id 가 sample sheet 에 없습니다: {sorted(unknown)}")
        cw = cw.set_index("pipeline_sample_id")
        for col in ("sample_id", "library_id", "library_name", "fastq_r1", "fastq_r2", "run_id", "lane"):
            if col not in cw.columns:
                continue
            for i, pid in ids["pipeline_sample_id"].items():
                if pid in cw.index and cw.at[pid, col]:
                    ids.at[i, col] = cw.at[pid, col]
    return ids


# ---------------------------------------------------------------------------
# FASTQ 무결성 / checksum / read count (1회 streaming)
# ---------------------------------------------------------------------------
def scan_fastq(path: str) -> dict:
    """압축 파일 MD5/SHA256 + gzip CRC 검증(multi-member 지원) + read count/length."""
    md5, sha = hashlib.md5(), hashlib.sha256()
    newlines = 0
    gzip_ok = True
    error = ""
    head = bytearray()
    d = zlib.decompressobj(31)
    pending = False  # 현재 member 에 입력을 넣었지만 아직 eof(CRC/ISIZE 검증 완료)에 도달하지 않음
    try:
        with open(path, "rb") as fh:
            while True:
                buf = fh.read(CHUNK)
                if not buf:
                    break
                md5.update(buf)
                sha.update(buf)
                data = buf
                while data:
                    pending = True
                    out = d.decompress(data)
                    newlines += out.count(b"\n")
                    if len(head) < 4 * 1024 * 1024:
                        head += out[: 4 * 1024 * 1024 - len(head)]
                    if d.eof:
                        pending = False
                        data = d.unused_data
                        d = zlib.decompressobj(31)
                        if data and not data.strip(b"\x00"):  # trailer 뒤 zero padding 허용
                            data = b""
                    else:
                        data = b""
        if pending:
            gzip_ok = False
            error = "truncated gzip stream (missing trailer)"
    except (zlib.error, OSError) as e:
        gzip_ok = False
        error = str(e)

    lines = head.split(b"\n")
    lengths = [len(lines[i]) for i in range(1, len(lines) - 1, 4)][:10000]
    return {
        "md5": md5.hexdigest(),
        "sha256": sha.hexdigest(),
        "gzip_ok": gzip_ok,
        "error": error,
        "read_count": newlines // 4,
        "line_remainder": newlines % 4,
        "read_length": max(lengths) if lengths else 0,
        "first_header": lines[0].decode(errors="replace") if lines else "",
    }


def scan_with_cache(paths, cache_file: Path, threads: int) -> dict:
    cache = {}
    if cache_file.exists():
        try:
            cache = json.loads(cache_file.read_text())
        except json.JSONDecodeError:
            cache = {}

    def key(p):
        st = os.stat(p)
        return f"{os.path.realpath(p)}|{st.st_size}|{st.st_mtime_ns}"

    todo = [p for p in paths if key(p) not in cache]
    if todo:
        print(f"  Scanning {len(todo)} FASTQ file(s) (md5/sha256/gzip/read count, threads={threads}) ...")
        with ProcessPoolExecutor(max_workers=threads) as ex:
            for p, res in zip(todo, ex.map(scan_fastq, todo)):
                cache[key(p)] = res
                print(f"    {Path(p).name}: reads={res['read_count']:,} gzip_ok={res['gzip_ok']}")
                cache_file.write_text(json.dumps(cache, indent=1))
    else:
        print(f"  All {len(paths)} FASTQ scans reused from cache ({cache_file})")
    return {p: cache[key(p)] for p in paths}


# ---------------------------------------------------------------------------
# GTF / counts / QC 파싱
# ---------------------------------------------------------------------------
GTF_ATTR_RE = re.compile(r'(\S+) "([^"]*)"')


def parse_gtf_genes(gtf_path: str) -> pd.DataFrame:
    rows = []
    opener = gzip.open if gtf_path.endswith(".gz") else open
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(GTF_ATTR_RE.findall(f[8]))
            rows.append({
                "feature_id": attrs.get("gene_id", ""),
                "gene_name": attrs.get("gene_name", ""),
                "gene_biotype": attrs.get("gene_type", attrs.get("gene_biotype", "")),
                "chromosome": f[0],
                "start": int(f[3]),
                "end": int(f[4]),
                "strand": f[6],
            })
    return pd.DataFrame(rows).drop_duplicates("feature_id").set_index("feature_id")


def load_featurecounts(counts_txt: Path, aligned_names: list) -> tuple:
    """featureCounts 원본 출력 → (count DataFrame[feature × sample], length Series, chr Series, header)."""
    with open(counts_txt) as fh:
        header = fh.readline().strip()
    fc = pd.read_csv(counts_txt, sep="\t", comment="#", dtype={"Geneid": str})
    fc = fc.set_index("Geneid")
    sample_cols = fc.columns[5:]
    rename = {}
    for col in sample_cols:
        # .../aligned/<sample>/Aligned.sortedByCoord.out.bam → <sample>
        p = Path(col)
        rename[col] = p.parent.name if p.name.endswith(".bam") and p.parent.name else p.stem
    counts = fc[sample_cols].rename(columns=rename)
    missing = [s for s in aligned_names if s not in counts.columns]
    if missing:
        sys.exit(f"ERROR: counts_matrix.txt 에 sample column 이 없습니다: {missing}")
    chrom = fc["Chr"].astype(str).str.split(";").str[0]
    return counts[aligned_names], fc["Length"], chrom, header


def strip_version(gene_id: str) -> str:
    # ENSMUSG00000102693.2 → ENSMUSG00000102693 (PAR_Y suffix 는 유지)
    m = re.match(r"^(ENS[A-Z]*G\d+)\.\d+(_PAR_Y)?$", gene_id)
    return f"{m.group(1)}{m.group(2) or ''}" if m else gene_id


def parse_cutadapt_log(path: Path) -> dict:
    res = {}
    if not path.exists():
        return res
    text = path.read_text(errors="replace")
    m = re.search(r"This is cutadapt (\S+)", text)
    if m:
        res["version"] = m.group(1)
    m = re.search(r"Total read pairs processed:\s+([\d,]+)", text) or \
        re.search(r"Total reads processed:\s+([\d,]+)", text)
    if m:
        res["raw_reads"] = int(m.group(1).replace(",", ""))
    m = re.search(r"Command line parameters: (.*)", text)
    if m:
        res["command"] = "cutadapt " + m.group(1).strip()
    return res


def parse_star_final(path: Path) -> dict:
    res = {}
    if not path.exists():
        return res
    for line in path.read_text(errors="replace").splitlines():
        if "|" not in line:
            continue
        k, v = (x.strip() for x in line.split("|", 1))
        res[k] = v
    return res


def pct(v):
    try:
        return float(str(v).rstrip("%"))
    except (TypeError, ValueError):
        return None


def parse_star_logout(path: Path) -> dict:
    res = {}
    if not path.exists():
        return res
    lines = path.read_text(errors="replace").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("STAR version="):
            res["version"] = line.split("=", 1)[1].strip()
        if line.startswith("##### Command Line:") and i + 1 < len(lines):
            res["command"] = lines[i + 1].strip()
    return res


def parse_fastqc_zip(path: Path) -> dict:
    """FastQC zip → total sequences, Q30(mean per-read quality ≥30) %, duplication %, version."""
    res = {}
    if not path.exists():
        return res
    with zipfile.ZipFile(path) as z:
        name = next((n for n in z.namelist() if n.endswith("fastqc_data.txt")), None)
        if not name:
            return res
        text = z.read(name).decode(errors="replace")
    m = re.search(r"##FastQC\t(\S+)", text)
    if m:
        res["version"] = m.group(1)
    m = re.search(r"Total Sequences\t(\d+)", text)
    if m:
        res["total_sequences"] = int(m.group(1))
    m = re.search(r"#Total Deduplicated Percentage\t([\d.]+)", text)
    if m:
        res["duplication_pct"] = 100.0 - float(m.group(1))
    m = re.search(r">>Per sequence quality scores.*?\n(.*?)>>END_MODULE", text, re.S)
    if m:
        total = hi = 0.0
        for line in m.group(1).splitlines():
            if line.startswith("#") or not line.strip():
                continue
            q, c = line.split("\t")[:2]
            total += float(c)
            if float(q) >= 30:
                hi += float(c)
        if total:
            res["q30_pct"] = hi / total * 100
    return res


# ---------------------------------------------------------------------------
# Version / provenance
# ---------------------------------------------------------------------------
def git(*args) -> str:
    try:
        return subprocess.check_output(["git", "-C", str(PIPELINE_ROOT), *args],
                                       stderr=subprocess.DEVNULL, text=True).strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return ""


def env_versions() -> dict:
    env_file = PIPELINE_ROOT / "environment.yaml"
    versions = {}
    if env_file.exists():
        for dep in (yaml.safe_load(env_file.read_text()) or {}).get("dependencies", []):
            if isinstance(dep, str):
                name, _, ver = dep.partition("=")
                versions[name.strip()] = ver.strip()
    return versions


def multiqc_version(summary_dir: Path) -> str:
    data = summary_dir / "multiqc_report_data" / "multiqc_data.json"
    if data.exists():
        try:
            return json.loads(data.read_text()).get("config_version", "")
        except json.JSONDecodeError:
            pass
    return ""


def annotation_version(config: dict) -> str:
    src, rel = config.get("annotation_source"), config.get("annotation_release")
    if src and rel:
        return f"{src} {rel}"
    gtf = Path(config.get("annotation_gtf", "")).name
    m = re.search(r"gencode\.(v?M?\d+)", gtf, re.I)
    if m:
        return f"GENCODE {m.group(1)}"
    m = re.search(r"\.(\d+)\.gtf", gtf)
    if m:
        return f"Ensembl release {m.group(1)}"
    return gtf


STRAND_LABEL = {0: "unstranded", 1: "forward", 2: "reverse"}


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------
def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


def write_tsv(df: pd.DataFrame, path: Path, **kw):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", **kw)


def bool_str(v: bool) -> str:
    return "true" if v else "false"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(description="Export GEO dry-lab bundle (20_drylab) for an analysed project.")
    p.add_argument("--config", required=True, help="project config YAML (config/projects/<id>.yaml)")
    p.add_argument("--out-dir", help="bundle 상위 디렉토리; geo_bundle_<id>_v<N>/ 가 생성됨 "
                                      "(기본: <프로젝트 결과 디렉토리>/geo_submission)")
    p.add_argument("--bundle-version", type=int, default=1)
    p.add_argument("--changelog", default="", help="v2 이상일 때 CHANGELOG 에 기록할 변경 사유")
    p.add_argument("--crosswalk", help="pipeline_sample_id → sample_id/library_id/library_name TSV")
    p.add_argument("--sample-id-prefix", default="", help="crosswalk 미사용 시 sample_id/library_id prefix (예: PYM_)")
    p.add_argument("--raw-root", help="relative_path 기준 디렉토리 (기본: config data_dir)")
    p.add_argument("--instrument-model", default="", help='예: "Illumina NovaSeq 6000"')
    p.add_argument("--run-id", default="", help="모든 FASTQ 에 공통인 sequencing run ID (crosswalk 가 우선)")
    p.add_argument("--operator", default=getpass.getuser())
    p.add_argument("--contact", default="")
    p.add_argument("--exclude", action="append", default=[], metavar="SAMPLE:REASON",
                   help="GEO 제출에서 제외할 pipeline sample (include=false). 반복 가능")
    p.add_argument("--no-tpm", action="store_true", help="processed/tpm.tsv 생성 생략")
    p.add_argument("--threads", type=int, default=4, help="FASTQ 스캔 병렬 프로세스 수")
    p.add_argument("--force", action="store_true", help="기존 20_drylab 을 덮어씀 (immutable 원칙상 비권장)")
    return p.parse_args()


def main():
    args = parse_args()
    config = yaml.safe_load(Path(args.config).read_text())
    project_id = config["project_id"]
    dirs = resolve_result_dirs(config)
    if not args.out_dir:
        args.out_dir = f"{dirs['project_dir']}/geo_submission"
    summary_dir = Path(dirs["summary_dir"])
    counts_txt = Path(dirs["counts_dir"]) / "counts_matrix.txt"
    if not counts_txt.exists():
        sys.exit(f"ERROR: {counts_txt} 가 없습니다. 파이프라인 분석이 완료된 프로젝트인지 확인하세요.")

    is_paired = config.get("layout", "paired") != "single"
    bundle_id = f"geo_bundle_{project_id}_v{args.bundle_version}"
    bundle = Path(args.out_dir) / bundle_id
    drylab = bundle / "20_drylab"
    if drylab.exists():
        if not args.force:
            sys.exit(f"ERROR: {drylab} 가 이미 있습니다. Bundle 은 immutable 입니다 — "
                     f"--bundle-version {args.bundle_version + 1} 로 새 버전을 만들거나 --force 를 사용하세요.")
        shutil.rmtree(drylab)
    (drylab / "processed").mkdir(parents=True)
    (drylab / "qc").mkdir()
    (drylab / "parameters").mkdir()

    print(f"[{project_id}] → {bundle}")

    # --- IDs -------------------------------------------------------------
    samples = load_samples(config, project_id)
    ids = build_id_table(samples, args.crosswalk, args.sample_id_prefix)
    excluded = {}
    for e in args.exclude:
        sid, _, reason = e.partition(":")
        if sid not in set(ids["pipeline_sample_id"]):
            sys.exit(f"ERROR: --exclude {sid}: sample sheet 에 없는 sample 입니다.")
        if not reason.strip():
            sys.exit(f"ERROR: --exclude {sid}: 제외 사유(exclusion_reason)가 필요합니다. 형식 SAMPLE:REASON")
        excluded[sid] = reason.strip()
    if args.run_id:
        ids.loc[ids["run_id"] == "", "run_id"] = args.run_id
    write_tsv(ids[["pipeline_sample_id", "sample_id", "library_id", "library_name",
                   "condition", "replicate"]], drylab / "id_crosswalk.tsv")

    # --- FASTQ manifest ------------------------------------------------------
    raw_root = Path(args.raw_root or config.get("data_dir", "/"))
    fq_rows = []
    for _, r in ids.iterrows():
        reads = [("R1", r["fastq_r1"])] + ([("R2", r["fastq_r2"])] if is_paired else [])
        pair_group = "_".join(x for x in (r["library_id"], r["run_id"], r["lane"]) if x)
        for read, path in reads:
            if not path:
                sys.exit(f"ERROR: {r['pipeline_sample_id']} {read} FASTQ 경로가 비어 있습니다.")
            fq_rows.append({"_path": path, "_pid": r["pipeline_sample_id"], "project_id": project_id,
                            "sample_id": r["sample_id"], "library_id": r["library_id"],
                            "library_name": r["library_name"], "run_id": r["run_id"], "lane": r["lane"],
                            "read": read, "pair_group": pair_group})
    missing = [f["_path"] for f in fq_rows if not Path(f["_path"]).is_file()]
    if missing:
        sys.exit("ERROR: FASTQ 파일이 없습니다:\n  " + "\n  ".join(missing))

    cache_file = Path(args.out_dir) / f".geo_fastq_scan_cache_{project_id}.json"
    scans = scan_with_cache([f["_path"] for f in fq_rows], cache_file, args.threads)

    manifest_rows = []
    for f in fq_rows:
        p = Path(f["_path"])
        sc = scans[f["_path"]]
        try:
            rel = os.path.relpath(p.resolve(), raw_root.resolve())
        except ValueError:
            rel = str(p.resolve())
        if rel.startswith(".."):
            rel = str(p.resolve())
        notes = []
        if "trimmed" in str(p):
            notes.append("WARNING: path looks like trimmed FASTQ, not raw")
        if sc["line_remainder"]:
            notes.append(f"line count not divisible by 4 (remainder {sc['line_remainder']})")
        if sc["error"]:
            notes.append(sc["error"])
        inc = f["_pid"] not in excluded
        manifest_rows.append({
            "project_id": f["project_id"], "sample_id": f["sample_id"], "library_id": f["library_id"],
            "library_name": f["library_name"], "run_id": f["run_id"], "lane": f["lane"], "read": f["read"],
            "file_name": p.name, "relative_path": rel, "size_bytes": p.stat().st_size,
            "md5": sc["md5"], "sha256": sc["sha256"], "gzip_ok": bool_str(sc["gzip_ok"]),
            "read_count": sc["read_count"], "read_length": sc["read_length"],
            "instrument_model": args.instrument_model, "pair_group": f["pair_group"],
            "include": bool_str(inc), "exclusion_reason": excluded.get(f["_pid"], ""),
            "notes": "; ".join(notes),
        })
    fastq_manifest = pd.DataFrame(manifest_rows)
    write_tsv(fastq_manifest, drylab / "fastq_manifest.tsv")
    with open(drylab / "raw_files.md5", "w") as fh:
        for _, r in fastq_manifest[fastq_manifest["include"] == "true"].iterrows():
            fh.write(f"{r['md5']}  {r['file_name']}\n")

    # --- Processed data ----------------------------------------------------
    included_ids = ids[~ids["pipeline_sample_id"].isin(excluded)]
    counts, lengths, chrom, fc_header = load_featurecounts(counts_txt, list(included_ids["pipeline_sample_id"]))
    counts.columns = list(included_ids["library_name"])

    gtf = config.get("annotation_gtf") or config.get("genes_gtf") or ""
    genes = parse_gtf_genes(gtf) if gtf and Path(gtf).exists() else pd.DataFrame()
    if genes.empty:
        print(f"  [WARNING] GTF 를 읽지 못했습니다 ({gtf}); gene_name/gene_biotype 이 비게 됩니다.")
    ann = pd.DataFrame(index=counts.index)
    ann["gene_id"] = [strip_version(g) for g in counts.index]
    ann["gene_name"] = genes["gene_name"].reindex(counts.index).fillna("") if not genes.empty else ""
    ann["gene_biotype"] = genes["gene_biotype"].reindex(counts.index).fillna("") if not genes.empty else ""
    ann.index.name = "feature_id"

    counts_out = pd.concat([ann, counts.astype("int64")], axis=1).reset_index()
    write_tsv(counts_out, drylab / "processed" / "counts.tsv")

    processed = [{"file_name": "counts.tsv", "data_type": "raw_counts",
                  "content": "Gene-level raw integer read counts (featureCounts), all genes x all libraries; "
                             "first columns feature_id/gene_id/gene_name/gene_biotype, then one column per library_name",
                  "library_scope": "all_samples",
                  "notes": ("fragment (read-pair) counts" if is_paired else "read counts")}]

    if not args.no_tpm:
        rpk = counts.div(lengths.reindex(counts.index) / 1000.0, axis=0)
        tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
        tpm_out = pd.concat([ann, tpm.round(4)], axis=1).reset_index()
        write_tsv(tpm_out, drylab / "processed" / "tpm.tsv")
        processed.append({"file_name": "tpm.tsv", "data_type": "tpm",
                          "content": "Gene-level TPM, same feature/column layout as counts.tsv",
                          "library_scope": "all_samples",
                          "notes": "TPM computed from counts.tsv using featureCounts gene length "
                                   "(union of exon lengths); rounded to 4 decimals"})

    if not genes.empty:
        feat = genes.reindex(counts.index)
        feat.index.name = "feature_id"
        feat = feat.reset_index()
        feat.insert(1, "gene_id", [strip_version(g) for g in feat["feature_id"]])
        feat["chromosome"] = feat["chromosome"].fillna(pd.Series(chrom.reindex(counts.index).values))
        feat["start"] = feat["start"].astype("Int64")
        feat["end"] = feat["end"].astype("Int64")
        feat = feat[["feature_id", "gene_id", "gene_name", "gene_biotype", "chromosome", "start", "end", "strand"]]
        write_tsv(feat, drylab / "processed" / "features.tsv")
        processed.append({"file_name": "features.tsv", "data_type": "features",
                          "content": "Feature annotation for counts.tsv/tpm.tsv rows (gene coordinates from GTF)",
                          "library_scope": "all_samples",
                          "notes": f"{config.get('genome_build', '')}, {annotation_version(config)}; 1-based inclusive"})

    for item in processed:
        item["md5"] = md5_file(drylab / "processed" / item["file_name"])
    processed_df = pd.DataFrame(processed)[["file_name", "data_type", "content", "library_scope", "md5", "notes"]]
    write_tsv(processed_df, drylab / "processed" / "processed_files.tsv")
    with open(drylab / "processed_files.md5", "w") as fh:
        for _, r in processed_df.iterrows():
            fh.write(f"{r['md5']}  {r['file_name']}\n")

    # --- QC -------------------------------------------------------------------
    logs_dir = Path(dirs["logs_dir"])
    aligned_dir = Path(dirs["aligned_dir"])
    qc_dir = Path(dirs["qc_dir"])
    pqc_path = summary_dir / "pipeline_qc_evaluation.json"
    pqc = {}
    if pqc_path.exists():
        pqc = {s["sample"]: s for s in json.loads(pqc_path.read_text()).get("samples", [])}
    fc_summary = pd.read_csv(f"{counts_txt}.summary", sep="\t", index_col=0)
    fc_summary.columns = [Path(c).parent.name if c.endswith(".bam") else c for c in fc_summary.columns]
    chr_m = chrom.reindex(counts.index).isin(["chrM", "MT", "M", "chrMT"])

    fastqc_version = cutadapt_version = ""
    qc_rows = []
    for _, r in ids.iterrows():
        pid = r["pipeline_sample_id"]
        cut = parse_cutadapt_log(logs_dir / "cutadapt" / f"{pid}.log")
        cutadapt_version = cutadapt_version or cut.get("version", "")
        star = parse_star_final(aligned_dir / pid / "Log.final.out")
        fq = [parse_fastqc_zip(qc_dir / f"{pid}_{n}_fastqc.zip") for n in ([1, 2] if is_paired else [1])]
        fastqc_version = fastqc_version or next((x["version"] for x in fq if "version" in x), "")
        q30 = [x["q30_pct"] for x in fq if "q30_pct" in x]
        dup = [x["duplication_pct"] for x in fq if "duplication_pct" in x]
        raw_reads = cut.get("raw_reads") or next((x["total_sequences"] for x in fq if "total_sequences" in x), "")
        uniq, multi = pct(star.get("Uniquely mapped reads %")), pct(star.get("% of reads mapped to multiple loci"))
        assigned = int(fc_summary.at["Assigned", pid]) if pid in fc_summary.columns else ""
        mito = ""
        if r["library_name"] in counts.columns:
            col = counts[r["library_name"]]
            mito = round(col[chr_m].sum() / col.sum() * 100, 3) if col.sum() else ""
        ev = pqc.get(pid, {})
        notes = ev.get("issues", []) + ev.get("warnings", [])
        if pid in excluded:
            notes.append(f"excluded from GEO: {excluded[pid]}")
        qc_rows.append({
            "sample_id": r["sample_id"], "library_id": r["library_id"],
            "raw_reads": raw_reads,
            "q30_percent": round(sum(q30) / len(q30), 2) if q30 else "",
            "mapping_rate": round(uniq + multi, 2) if uniq is not None and multi is not None else "",
            "unique_mapping_rate": uniq if uniq is not None else "",
            "duplication_rate": round(sum(dup) / len(dup), 2) if dup else "",
            "rrna_rate": "",
            "assigned_reads": assigned,
            "mitochondrial_rate": mito,
            "outlier_flag": bool_str(ev.get("status") == "FAIL") if ev else "",
            "notes": " | ".join(notes),
        })
    write_tsv(pd.DataFrame(qc_rows), drylab / "qc" / "sample_qc.tsv")
    multiqc_html = summary_dir / "multiqc_report.html"
    if multiqc_html.exists():
        shutil.copy2(multiqc_html, drylab / "qc" / "multiqc.html")

    # --- Versions / parameters -------------------------------------------------
    first = ids.iloc[0]["pipeline_sample_id"]
    star_info = parse_star_logout(aligned_dir / first / "Log.out")
    cut_info = parse_cutadapt_log(logs_dir / "cutadapt" / f"{first}.log")
    envv = env_versions()
    m = re.search(r"featureCounts v(\S+?);", fc_header)
    fc_version = m.group(1) if m else envv.get("subread", "")
    m = re.search(r'Command:(.*)$', fc_header)
    fc_command = m.group(1).replace('"', "").strip() if m else ""
    star_version = star_info.get("version", envv.get("star", ""))
    versions = [
        ("FastQC", fastqc_version or envv.get("fastqc", ""), "fastqc <raw_fastq> -o <qc_dir>"),
        ("Cutadapt", cutadapt_version or envv.get("cutadapt", ""), cut_info.get("command", "")),
        ("STAR", star_version, star_info.get("command", "")),
        ("SAMtools", envv.get("samtools", ""), "samtools index <bam>"),
        ("featureCounts (Subread)", fc_version, fc_command),
        ("MultiQC", multiqc_version(summary_dir) or envv.get("multiqc", ""), "multiqc <qc,logs,aligned,counts>"),
        ("Snakemake", envv.get("snakemake-minimal", envv.get("snakemake", "")), "snakemake --configfile <project config>"),
        (PIPELINE_NAME, git("describe", "--tags", "--always", "--dirty"), "git rev-parse HEAD"),
    ]
    write_tsv(pd.DataFrame(versions, columns=["tool", "version", "command"]), drylab / "software_versions.tsv")
    shutil.copy2(args.config, drylab / "parameters" / "pipeline_config.yaml")

    strand = STRAND_LABEL.get(int(config.get("strandedness", 0)), str(config.get("strandedness")))
    genome_build = config.get("genome_build", "")
    ann_ver = annotation_version(config)
    species = {"mouse": "Mus musculus", "human": "Homo sapiens", "rat": "Rattus norvegicus",
               "marmoset": "Callithrix jacchus"}.get(str(config.get("species", "")).lower(),
                                                     config.get("species", ""))
    layout_txt = "paired-end" if is_paired else "single-end"
    steps = [
        f"Raw read quality was assessed with FastQC v{fastqc_version or envv.get('fastqc', '')}.",
        f"Adapter sequences and low-quality bases (Phred < {config.get('quality_cutoff')}) were trimmed with "
        f"Cutadapt v{cutadapt_version or envv.get('cutadapt', '')}; reads shorter than "
        f"{config.get('min_read_length')} nt were discarded"
        + (" (read pairs were processed together)." if is_paired else "."),
        f"Trimmed {layout_txt} reads were aligned to the {species} reference genome {genome_build} "
        f"({ann_ver} annotation) using STAR v{star_version} with parameters: "
        f"{config.get('star_params', '').strip() or 'default'}.",
        f"Gene-level counts were generated with featureCounts (Subread v{fc_version}) using "
        f"-t {config.get('feature_type')} -g {config.get('attribute_type')} -s {config.get('strandedness')} "
        f"({strand}-stranded)"
        + (f" {config.get('featurecounts_params') or '--countReadPairs -B -C'}" if is_paired
           else (f" {config['featurecounts_params']}" if config.get("featurecounts_params") else ""))
        + " against the " + ann_ver + " GTF.",
    ]
    if not args.no_tpm:
        steps.append("TPM values were calculated from the raw counts using featureCounts gene lengths "
                     "(union of exon lengths per gene).")
    steps.append(f"Genome_build: {genome_build}")
    steps.append("Supplementary_files_format_and_content: tab-delimited text; counts.tsv contains raw gene-level "
                 "integer counts for all genes and all samples (columns = library name)"
                 + ("; tpm.tsv contains TPM values with the same layout" if not args.no_tpm else "")
                 + "; features.tsv contains gene annotation.")

    run_date = dt.datetime.fromtimestamp(counts_txt.stat().st_mtime).date().isoformat()
    commit = git("rev-parse", "HEAD")
    dirty = bool(git("status", "--porcelain", "--untracked-files=no"))
    analysis = {
        "pipeline": {
            "name": PIPELINE_NAME,
            "version": git("describe", "--tags", "--always", "--dirty") or "NOT_APPLICABLE",
            "git_commit": commit or "NOT_APPLICABLE",
            "git_worktree_dirty_at_export": dirty,
            "container_image": "NOT_APPLICABLE (conda environment: rna-seq-pipeline, see software_versions.tsv)",
            "container_digest": "NOT_APPLICABLE",
            "run_date": run_date,
            "export_date": dt.date.today().isoformat(),
            "operator": args.operator,
        },
        "reference": {
            "genome": species,
            "genome_build": genome_build,
            "fasta": config.get("genome_fasta", ""),
            "annotation_gtf": gtf,
            "annotation_version": ann_ver,
        },
        "alignment": {
            "aligner": "STAR",
            "aligner_version": star_version,
            "parameters_file": "parameters/pipeline_config.yaml",
            "command": star_info.get("command", ""),
        },
        "quantification": {
            "quantifier": "featureCounts",
            "quantifier_version": fc_version,
            "parameters_file": "parameters/pipeline_config.yaml",
            "strandedness": strand,
            "command": fc_command,
        },
        "data_processing_steps": steps,
        "outputs": [{"file": f"processed/{p['file_name']}", "description": p["content"]} for p in processed],
        "known_issues": [f"{q['sample_id']}: {q['notes']}" for q in qc_rows if q["outlier_flag"] == "true"]
                        + [f"{k}: excluded from GEO ({v})" for k, v in excluded.items()],
        "contact": args.contact or "NOT_APPLICABLE",
    }
    with open(drylab / "analysis_manifest.yaml", "w") as fh:
        yaml.safe_dump(analysis, fh, sort_keys=False, allow_unicode=True, width=1000)

    # --- Validation (6.6 acceptance criteria) -----------------------------------
    checks = validate(fastq_manifest, counts_out, ids, excluded, analysis, processed_df, is_paired,
                      included_ids, drylab)
    report = [f"{'PASS' if ok else 'FAIL'}\t{name}\t{detail}" for name, ok, detail in checks]
    (drylab / "validation_report.txt").write_text("status\tcheck\tdetail\n" + "\n".join(report) + "\n")

    write_drylab_readme(drylab, project_id, config, analysis, processed_df, raw_root, fastq_manifest,
                        excluded, checks, ids)
    finalize_bundle(bundle, bundle_id, project_id, args, fastq_manifest, processed_df, ids)

    n_fail = sum(1 for _, ok, _ in checks if not ok)
    print("\n".join("  " + line for line in report))
    print(f"\nDone: {bundle}  ({n_fail} validation failure(s))")
    sys.exit(1 if n_fail else 0)


def validate(fq, counts_out, ids, excluded, analysis, processed_df, is_paired, included_ids, drylab):
    checks = []
    inc = fq[fq["include"] == "true"]
    expected = len(included_ids) * (2 if is_paired else 1)
    checks.append(("all FASTQ listed", len(inc) == expected, f"{len(inc)} included / expected {expected}"))
    if is_paired:
        pairs = inc.groupby("pair_group")["read"].apply(lambda s: sorted(s) == ["R1", "R2"])
        checks.append(("R1/R2 pairing complete", bool(pairs.all()),
                       ", ".join(pairs[~pairs].index) or f"{len(pairs)} pairs"))
        rc = inc.groupby("pair_group")["read_count"].nunique()
        checks.append(("R1/R2 read count equal", bool((rc == 1).all()), ", ".join(rc[rc != 1].index) or "ok"))
    checks.append(("gzip integrity", bool((inc["gzip_ok"] == "true").all()),
                   ", ".join(inc.loc[inc["gzip_ok"] != "true", "file_name"]) or "ok"))
    checks.append(("read count > 0", bool((inc["read_count"] > 0).all()), "ok"))
    checks.append(("md5 present", bool(inc["md5"].str.fullmatch(r"[0-9a-f]{32}").all()), "ok"))
    for col in ("sample_id", "library_id", "library_name"):
        dup = ids[col][ids[col].duplicated()].tolist()
        checks.append((f"{col} unique", not dup, ", ".join(dup) or "ok"))
        bad = [x for x in ids[col] if not NAME_RE.match(str(x))]
        checks.append((f"{col} ASCII naming rule", not bad, ", ".join(bad) or "ok"))
    dupf = fq["file_name"][fq["file_name"].duplicated()].tolist()
    checks.append(("raw file_name unique", not dupf, ", ".join(dupf) or "ok"))
    badf = [x for x in list(fq["file_name"]) + list(processed_df["file_name"]) if not NAME_RE.match(x)]
    checks.append(("file name ASCII naming rule", not badf, ", ".join(badf) or "ok"))
    exts = [x for x in fq["file_name"] if not re.search(r"\.(fastq|fq)\.gz$", x)]
    checks.append(("raw FASTQ extension .fastq.gz/.fq.gz", not exts, ", ".join(exts) or "ok"))
    big = fq.loc[fq["size_bytes"] > 100 * 1024 ** 3, "file_name"].tolist()
    checks.append(("file size <= 100 GiB", not big, ", ".join(big) or "ok"))

    lib_cols = list(counts_out.columns[4:])
    want = list(included_ids["library_name"])
    checks.append(("counts columns == library_name", lib_cols == want,
                   f"missing={sorted(set(want) - set(lib_cols))} extra={sorted(set(lib_cols) - set(want))}"))
    checks.append(("no duplicate columns", len(set(counts_out.columns)) == len(counts_out.columns), "ok"))
    dupfeat = counts_out["feature_id"].duplicated().sum()
    checks.append(("no duplicate feature_id", dupfeat == 0, f"{dupfeat} duplicated"))
    vals = counts_out[lib_cols]
    checks.append(("counts integer, no NA", bool(vals.notna().all().all() and (vals >= 0).all().all()),
                   f"{len(counts_out)} features"))

    req = [analysis["pipeline"]["name"], analysis["pipeline"]["version"], analysis["pipeline"]["run_date"],
           analysis["reference"]["genome_build"], analysis["reference"]["annotation_version"],
           analysis["alignment"]["aligner_version"], analysis["quantification"]["quantifier_version"]]
    blank = [v for v in req if str(v).strip().upper() in FORBIDDEN_VALUES]
    checks.append(("analysis_manifest required keys filled", not blank and bool(analysis["data_processing_steps"]),
                   f"blank={blank}" if blank else "ok"))
    if analysis["pipeline"]["git_worktree_dirty_at_export"]:
        checks.append(("pipeline worktree clean (informational)", True,
                       "WARNING: tracked files modified at export time"))

    req_fq = ["project_id", "sample_id", "library_id", "library_name", "read", "file_name", "relative_path",
              "size_bytes", "md5", "gzip_ok", "read_count", "pair_group", "include"]
    bad_req = [c for c in req_fq if fq[c].astype(str).str.strip().str.upper().isin(FORBIDDEN_VALUES).any()]
    checks.append(("fastq_manifest required fields filled", not bad_req, ", ".join(bad_req) or "ok"))
    exc_bad = fq[(fq["include"] == "false") & (fq["exclusion_reason"].str.strip() == "")]
    checks.append(("exclusion_reason for include=false", exc_bad.empty, "ok"))

    forbidden = [p.name for p in (drylab / "processed").iterdir()
                 if p.suffix.lower() in (".bam", ".sam", ".bed", ".cram")]
    checks.append(("no BAM/SAM/BED in processed", not forbidden, ", ".join(forbidden) or "ok"))

    for name in ("counts.tsv", "processed_files.tsv"):
        checks.append((f"processed/{name} exists", (drylab / "processed" / name).exists(), ""))
    for _, r in processed_df.iterrows():
        ok = md5_file(drylab / "processed" / r["file_name"]) == r["md5"]
        checks.append((f"md5 matches processed/{r['file_name']}", ok, ""))
    return checks


def write_drylab_readme(drylab, project_id, config, analysis, processed_df, raw_root, fq, excluded, checks, ids):
    inc = fq[fq["include"] == "true"]
    total_gb = inc["size_bytes"].sum() / 1e9
    lines = [
        f"# {project_id} — Dry-lab bundle (20_drylab)",
        "",
        f"- Generated: {dt.datetime.now().astimezone().isoformat(timespec='seconds')} by {analysis['pipeline']['operator']}",
        f"- Pipeline: {analysis['pipeline']['name']} {analysis['pipeline']['version']} "
        f"(commit {analysis['pipeline']['git_commit']})",
        f"- Analysis run date: {analysis['pipeline']['run_date']}",
        f"- Organism: {analysis['reference']['genome']}",
        f"- Genome build: {analysis['reference']['genome_build']}",
        f"- Annotation: {analysis['reference']['annotation_version']} (`{Path(analysis['reference']['annotation_gtf']).name}`)",
        f"- Layout: {'paired-end' if config.get('layout', 'paired') != 'single' else 'single-end'}, "
        f"strandedness: {analysis['quantification']['strandedness']}",
        f"- Libraries: {len(ids)} ({len(ids) - len(excluded)} included), FASTQ files included: {len(inc)} "
        f"({total_gb:.1f} GB)",
        "",
        "## Raw FASTQ location",
        "",
        "Raw FASTQ files are NOT copied into this bundle. `fastq_manifest.tsv:relative_path` is relative to:",
        "",
        f"    {raw_root.resolve()}",
        "",
        "## Files",
        "",
        "| File | Content |",
        "|---|---|",
        "| `fastq_manifest.tsv` | One row per FASTQ: pairing, size, MD5/SHA256, gzip integrity, read count |",
        "| `raw_files.md5` | MD5 of included raw FASTQ (md5sum format, basename) |",
        "| `analysis_manifest.yaml` | Pipeline version, reference, tool versions, GEO data processing steps |",
        "| `software_versions.tsv` | Tool, version, command line |",
        "| `parameters/pipeline_config.yaml` | Full project configuration used for the run |",
        "| `id_crosswalk.tsv` | pipeline sample ID ↔ sample_id / library_id / library_name |",
        "| `qc/sample_qc.tsv` | Per-library QC metrics |",
        "| `qc/multiqc.html` | MultiQC report |",
        "| `processed_files.md5` | MD5 of processed files |",
        "| `validation_report.txt` | Automated acceptance checks (contract §6.6) |",
    ]
    for _, r in processed_df.iterrows():
        lines.append(f"| `processed/{r['file_name']}` | {r['content']}. {r['notes']} |")
    lines.append("| `processed/processed_files.tsv` | Processed file list with data type and MD5 |")
    lines += [
        "",
        "## Units",
        "",
        "- `counts.tsv`: raw integer counts per gene"
        + (" (read pairs / fragments)" if config.get("layout", "paired") != "single" else " (reads)"),
        "- `tpm.tsv`: transcripts per million (gene length = union of exon lengths from featureCounts)",
        "- `feature_id` is the versioned annotation gene ID; `gene_id` has the version suffix removed.",
        "",
        "## QC metric definitions (`qc/sample_qc.tsv`)",
        "",
        "- `raw_reads`: read pairs (paired-end) or reads processed by Cutadapt",
        "- `q30_percent`: % of reads with mean Phred quality ≥ 30 (FastQC per-sequence quality; mean of R1/R2)",
        "- `mapping_rate` / `unique_mapping_rate`: STAR unique + multi-mapped % / uniquely mapped %",
        "- `duplication_rate`: 100 − FastQC total deduplicated percentage (mean of R1/R2)",
        "- `mitochondrial_rate`: % of assigned counts on the mitochondrial chromosome",
        "- `rrna_rate`: not computed by this pipeline (blank)",
        "- `outlier_flag`: `true` if the pipeline QC evaluation status is FAIL (see `notes`)",
        "",
        "## Data processing steps",
        "",
    ]
    lines += [f"{i}. {s}" for i, s in enumerate(analysis["data_processing_steps"], 1)]
    lines += ["", "## Known issues", ""]
    lines += [f"- {k}" for k in analysis["known_issues"]] or ["- None"]
    n_fail = sum(1 for _, ok, _ in checks if not ok)
    lines += ["", "## Validation", "",
              f"{len(checks) - n_fail}/{len(checks)} checks passed — see `validation_report.txt`.", ""]
    (drylab / "README.md").write_text("\n".join(lines))


def finalize_bundle(bundle, bundle_id, project_id, args, fq, processed_df, ids):
    roles = {
        "20_drylab/fastq_manifest.tsv": "raw_file_manifest",
        "20_drylab/analysis_manifest.yaml": "analysis_metadata",
        "20_drylab/software_versions.tsv": "software_versions",
        "20_drylab/raw_files.md5": "raw_checksums",
        "20_drylab/processed_files.md5": "processed_checksums",
        "20_drylab/README.md": "drylab_readme",
        "20_drylab/id_crosswalk.tsv": "id_crosswalk",
        "20_drylab/validation_report.txt": "validation_report",
        "20_drylab/parameters/pipeline_config.yaml": "pipeline_parameters",
        "20_drylab/qc/sample_qc.tsv": "sample_qc",
        "20_drylab/qc/multiqc.html": "qc_report",
        "20_drylab/processed/processed_files.tsv": "processed_file_manifest",
        "20_drylab/processed/counts.tsv": "processed_raw_counts",
        "20_drylab/processed/tpm.tsv": "processed_tpm",
        "20_drylab/processed/features.tsv": "processed_features",
        "10_wetlab/samples.tsv": "sample_metadata",
        "10_wetlab/libraries.tsv": "library_metadata",
        "10_wetlab/sequencing_runs.tsv": "sequencing_runs",
        "10_wetlab/protocols.yaml": "protocols",
        "10_wetlab/ethics.yaml": "ethics",
        "10_wetlab/batches.tsv": "batches",
        "10_wetlab/library_qc.tsv": "library_qc",
    }
    readme = bundle / "README.md"
    if not readme.exists():
        readme.write_text(
            f"# {bundle_id}\n\n"
            f"GEO submission upstream data bundle for `{project_id}` "
            f"(contract: GEO_submission_upstream_data_request.md, schema {SCHEMA_VERSION}).\n\n"
            "- `10_wetlab/`: NGS QC LIMS deliverables (sample/library/run/protocol/ethics)\n"
            "- `20_drylab/`: secondary/tertiary analysis deliverables — see `20_drylab/README.md`\n"
            "- `bundle_manifest.json`: file inventory with SHA-256\n"
            "- `SHA256SUMS`: verify with `sha256sum -c SHA256SUMS`\n\n"
            "This bundle is an immutable snapshot. Any change is delivered as a new version with a CHANGELOG entry.\n")
    if args.bundle_version > 1:
        with open(bundle / "CHANGELOG.md", "a") as fh:
            fh.write(f"## v{args.bundle_version} — {dt.date.today().isoformat()}\n\n"
                     f"- 20_drylab regenerated. {args.changelog or 'Reason not given.'}\n\n")

    files = sorted(p for p in bundle.rglob("*")
                   if p.is_file() and p.name not in ("SHA256SUMS", "bundle_manifest.json"))
    entries = []
    for p in files:
        rel = p.relative_to(bundle).as_posix()
        entries.append({"path": rel, "role": roles.get(rel, "other"), "sha256": sha256_file(p),
                        "size_bytes": p.stat().st_size})
    has_wetlab = (bundle / "10_wetlab").is_dir()
    inc = fq[fq["include"] == "true"]
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "bundle_id": bundle_id,
        "project_id": project_id,
        "created_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "source_systems": (["ngs_qc_lims"] if has_wetlab else []) + ["rnaseq_drylab"],
        "record_counts": {
            "samples": int(inc["sample_id"].nunique()),
            "libraries": int(inc["library_id"].nunique()),
            "fastq_files": int(len(inc)),
            "processed_files": int(len(processed_df)),
        },
        "files": entries,
        "contacts": {
            "wetlab_owner": "",
            "drylab_owner": args.contact or args.operator,
            "geo_submission_lead": "",
        },
    }
    (bundle / "bundle_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    with open(bundle / "SHA256SUMS", "w") as fh:
        for e in entries:
            fh.write(f"{e['sha256']}  {e['path']}\n")
        fh.write(f"{sha256_file(bundle / 'bundle_manifest.json')}  bundle_manifest.json\n")


if __name__ == "__main__":
    main()
