#!/usr/bin/env python3
"""
RNA-seq 파이프라인 종합 QC 평가 스크립트

각 샘플에 대해 cutadapt → STAR → featureCounts 순서로 지표를 수집하고
임계값 기반으로 PASS / WARN / FAIL 판정을 내립니다.

판정 기준:
  cutadapt too-short     : WARN ≥ 2%,  FAIL ≥ 5%
  STAR unique mapping    : WARN < 75%, FAIL < 70%   (config: min_uniquely_mapped_pct)
  STAR unmapped too-short: WARN > 10%, FAIL > 15%
  STAR mismatch rate     : WARN > 1.5%, FAIL > 2%   (config: max_mismatch_rate)
  featureCounts assigned : WARN < 50%, FAIL < 30%   (config: min_assignment_rate)

참고 지표 (판정에 쓰지 않음, JSON metrics 에만 넣음):
  picard_dup_pct                : Picard MarkDuplicates 중복 read %
  picard_estimated_library_size : Picard 추정 라이브러리 크기 (고유 분자 수, paired-end 만)
  fastqc_dup_pct                : FastQC 중복 % (100 − Total Deduplicated Percentage, R1·R2 평균)
RNA-seq 은 고발현 유전자 때문에 중복률이 원래 높아 절대 기준을 두지 않는다.
같은 배치 샘플끼리 비교해 라이브러리 복잡도가 낮은 샘플을 찾는 데 쓴다.
"""

import os
import re
import sys
import json
import argparse
import zipfile
from pathlib import Path
from typing import Dict, List, Optional


# ──────────────────────────────────────────────────────────────
# 기본 임계값 (config로 덮어씌울 수 있음)
# ──────────────────────────────────────────────────────────────
DEFAULT_THRESHOLDS = {
    "cutadapt_too_short_warn": 2.0,
    "cutadapt_too_short_fail": 5.0,
    "min_uniquely_mapped_pct_warn": 75.0,
    "min_uniquely_mapped_pct_fail": 70.0,
    "max_unmapped_short_warn": 13.0,   # mouse unstranded RNA-seq 기준
    "max_unmapped_short_fail": 17.0,
    "max_mismatch_rate_warn": 1.5,
    "max_mismatch_rate_fail": 2.0,
    "min_assignment_rate_warn": 50.0,  # config의 min_assignment_rate → WARN 기준으로 사용
    "min_assignment_rate_fail": 30.0,
}


# ──────────────────────────────────────────────────────────────
# 파싱 함수
# ──────────────────────────────────────────────────────────────

def parse_cutadapt_log(log_path: str) -> Optional[Dict]:
    if not os.path.exists(log_path):
        return None
    data = {}
    with open(log_path) as f:
        content = f.read()
    for line in content.splitlines():
        if "Total read pairs processed" in line:
            m = re.search(r"([\d,]+)", line)
            if m:
                data["total_pairs"] = int(m.group(1).replace(",", ""))
        elif "Pairs that were too short" in line:
            m = re.search(r"([\d,]+)\s*\(([\d.]+)%\)", line)
            if m:
                data["too_short"] = int(m.group(1).replace(",", ""))
                data["too_short_pct"] = float(m.group(2))
        elif "Pairs written (passing filters)" in line:
            m = re.search(r"([\d,]+)", line)
            if m:
                data["passed"] = int(m.group(1).replace(",", ""))
    return data


def parse_star_log(log_path: str) -> Optional[Dict]:
    if not os.path.exists(log_path):
        return None
    data = {}
    with open(log_path) as f:
        for line in f:
            line = line.strip()
            if "Number of input reads" in line:
                m = re.search(r"(\d[\d,]*)", line)
                if m:
                    data["input_reads"] = int(m.group(1).replace(",", ""))
            elif "Uniquely mapped reads number" in line:
                m = re.search(r"(\d[\d,]*)", line)
                if m:
                    data["unique_mapped"] = int(m.group(1).replace(",", ""))
            elif "Uniquely mapped reads %" in line:
                m = re.search(r"([\d.]+)%", line)
                if m:
                    data["unique_mapped_pct"] = float(m.group(1))
            elif "Number of reads mapped to multiple loci" in line:
                m = re.search(r"(\d[\d,]*)", line)
                if m:
                    data["multi_mapped"] = int(m.group(1).replace(",", ""))
            elif "% of reads mapped to multiple loci" in line:
                m = re.search(r"([\d.]+)%", line)
                if m:
                    data["multi_mapped_pct"] = float(m.group(1))
            elif "Number of reads unmapped: too short" in line:
                m = re.search(r"(\d[\d,]*)", line)
                if m:
                    data["unmapped_short"] = int(m.group(1).replace(",", ""))
            elif "% of reads unmapped: too short" in line:
                m = re.search(r"([\d.]+)%", line)
                if m:
                    data["unmapped_short_pct"] = float(m.group(1))
            elif "Mismatch rate per base, %" in line:
                m = re.search(r"([\d.]+)%", line)
                if m:
                    data["mismatch_rate"] = float(m.group(1))
    return data


def parse_featurecounts_summary(summary_path: str) -> Optional[Dict]:
    """샘플별 featureCounts 할당률 파싱. {sample: {status: count}} 반환"""
    if not os.path.exists(summary_path):
        return None
    result = {}
    with open(summary_path) as f:
        lines = f.readlines()
    header = lines[0].strip().split("\t")
    samples = [h.split("/")[-2] for h in header[1:]]
    for line in lines[1:]:
        parts = line.strip().split("\t")
        status = parts[0]
        for i, sample in enumerate(samples):
            result.setdefault(sample, {})[status] = int(parts[i + 1])
    return result


def parse_picard_dup_metrics(metrics_path: Optional[str]) -> Optional[Dict]:
    """Picard MarkDuplicates METRICS_FILE → {"dup_pct", "estimated_library_size"}.

    library (read group) 가 여럿이면 read 수를 합쳐 중복률을 다시 계산하고 크기는 더한다
    (Picard 와 같은 식: (UNPAIRED_DUP + 2·PAIR_DUP) / (UNPAIRED_EXAMINED + 2·PAIRS_EXAMINED)).
    추정 라이브러리 크기는 paired-end 에서만 나오며, 없으면 None.
    """
    if not metrics_path or not os.path.exists(metrics_path):
        return None
    with open(metrics_path) as f:
        lines = f.read().splitlines()
    rows = []
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t") if i + 1 < len(lines) else []
            for row in lines[i + 2:]:
                if not row.strip() or row.startswith("#"):
                    break
                rows.append(dict(zip(header, row.split("\t"))))
            break
    if not rows:
        return None

    def num(row, key):
        try:
            return float(row.get(key, ""))
        except ValueError:
            return None

    examined = dups = 0.0
    for r in rows:
        examined += (num(r, "UNPAIRED_READS_EXAMINED") or 0) + 2 * (num(r, "READ_PAIRS_EXAMINED") or 0)
        dups += (num(r, "UNPAIRED_READ_DUPLICATES") or 0) + 2 * (num(r, "READ_PAIR_DUPLICATES") or 0)
    if examined > 0:
        dup_pct = dups / examined * 100
    else:
        frac = num(rows[0], "PERCENT_DUPLICATION")
        if frac is None:
            return None
        dup_pct = frac * 100
    sizes = [s for s in (num(r, "ESTIMATED_LIBRARY_SIZE") for r in rows) if s is not None]
    return {"dup_pct": dup_pct,
            "estimated_library_size": int(sum(sizes)) if sizes else None}


def parse_fastqc_dup_pct(zip_paths: List[str]) -> Optional[float]:
    """FastQC zip 의 'Total Deduplicated Percentage' → 중복 % (100 − 값). 여러 read 면 평균.

    FastQC 는 앞쪽 일부 서열로 추정한 read 서열 기준 값이라 Picard 보다 거칠다 (참고용).
    """
    vals = []
    for zp in zip_paths:
        if not zp or not os.path.exists(zp):
            continue
        try:
            with zipfile.ZipFile(zp) as zf:
                name = next((n for n in zf.namelist() if n.endswith("fastqc_data.txt")), None)
                if name is None:
                    continue
                text = zf.read(name).decode("utf-8", errors="replace")
        except zipfile.BadZipFile:
            continue
        for line in text.splitlines():
            if line.startswith("#Total Deduplicated Percentage"):
                try:
                    vals.append(100.0 - float(line.split("\t")[1]))
                except (IndexError, ValueError):
                    pass
                break
    return sum(vals) / len(vals) if vals else None


# ──────────────────────────────────────────────────────────────
# 판정 함수
# ──────────────────────────────────────────────────────────────

def _judge(value, warn_thresh, fail_thresh, higher_is_bad=True):
    """higher_is_bad=True → 값이 클수록 나쁨 (too-short, mismatch 등)
       higher_is_bad=False → 값이 작을수록 나쁨 (mapping rate, assignment rate)"""
    if higher_is_bad:
        if value >= fail_thresh:
            return "FAIL"
        elif value >= warn_thresh:
            return "WARN"
    else:
        if value <= fail_thresh:
            return "FAIL"
        elif value <= warn_thresh:
            return "WARN"
    return "PASS"


def evaluate_sample(
    sample: str,
    cutadapt_data: Optional[Dict],
    star_data: Optional[Dict],
    fc_data: Optional[Dict],
    thresholds: Dict,
    dup_data: Optional[Dict] = None,
    fastqc_dup_pct: Optional[float] = None,
) -> Dict:
    issues = []
    warnings = []
    metrics = {}

    # ── 1. Cutadapt ────────────────────────────────────────────
    if cutadapt_data:
        pct = cutadapt_data.get("too_short_pct", 0.0)
        metrics["cutadapt_too_short_pct"] = pct
        j = _judge(pct,
                   thresholds["cutadapt_too_short_warn"],
                   thresholds["cutadapt_too_short_fail"])
        if j == "FAIL":
            issues.append(
                f"Cutadapt too-short {pct:.1f}% "
                f"(≥{thresholds['cutadapt_too_short_fail']}%) "
                "→ 짧은 insert 또는 RNA 분해 가능성"
            )
        elif j == "WARN":
            warnings.append(
                f"Cutadapt too-short {pct:.1f}% "
                f"(≥{thresholds['cutadapt_too_short_warn']}%)"
            )
    else:
        warnings.append("Cutadapt 로그 없음")

    # ── 2. STAR ────────────────────────────────────────────────
    if star_data:
        uniq_pct = star_data.get("unique_mapped_pct", 0.0)
        short_pct = star_data.get("unmapped_short_pct", 0.0)
        mismatch = star_data.get("mismatch_rate", 0.0)
        metrics["star_unique_mapped_pct"] = uniq_pct
        metrics["star_unmapped_short_pct"] = short_pct
        metrics["star_mismatch_rate"] = mismatch

        j = _judge(uniq_pct,
                   thresholds["min_uniquely_mapped_pct_warn"],
                   thresholds["min_uniquely_mapped_pct_fail"],
                   higher_is_bad=False)
        if j == "FAIL":
            issues.append(
                f"STAR 고유 매핑률 {uniq_pct:.2f}% "
                f"(< {thresholds['min_uniquely_mapped_pct_fail']}%)"
            )
        elif j == "WARN":
            warnings.append(
                f"STAR 고유 매핑률 {uniq_pct:.2f}% "
                f"(< {thresholds['min_uniquely_mapped_pct_warn']}%)"
            )

        j = _judge(short_pct,
                   thresholds["max_unmapped_short_warn"],
                   thresholds["max_unmapped_short_fail"])
        if j == "FAIL":
            issues.append(
                f"STAR 미매핑(too short) {short_pct:.2f}% "
                f"(≥ {thresholds['max_unmapped_short_fail']}%) "
                "→ 품질 저하 또는 오염 가능성"
            )
        elif j == "WARN":
            warnings.append(
                f"STAR 미매핑(too short) {short_pct:.2f}% "
                f"(≥ {thresholds['max_unmapped_short_warn']}%)"
            )

        j = _judge(mismatch,
                   thresholds["max_mismatch_rate_warn"],
                   thresholds["max_mismatch_rate_fail"])
        if j == "FAIL":
            issues.append(
                f"STAR mismatch rate {mismatch:.2f}% "
                f"(≥ {thresholds['max_mismatch_rate_fail']}%)"
            )
        elif j == "WARN":
            warnings.append(
                f"STAR mismatch rate {mismatch:.2f}% "
                f"(≥ {thresholds['max_mismatch_rate_warn']}%)"
            )
    else:
        warnings.append("STAR 로그 없음")

    # ── 3. featureCounts ───────────────────────────────────────
    if fc_data and sample in fc_data:
        counts = fc_data[sample]
        total = sum(counts.values())
        assigned = counts.get("Assigned", 0)
        assign_pct = assigned / total * 100 if total > 0 else 0.0
        no_feat_pct = counts.get("Unassigned_NoFeatures", 0) / total * 100 if total > 0 else 0.0
        multi_pct = counts.get("Unassigned_MultiMapping", 0) / total * 100 if total > 0 else 0.0
        metrics["featurecounts_assignment_pct"] = assign_pct
        metrics["featurecounts_no_features_pct"] = no_feat_pct
        metrics["featurecounts_multimapping_pct"] = multi_pct

        j = _judge(assign_pct,
                   thresholds["min_assignment_rate_warn"],
                   thresholds["min_assignment_rate_fail"],
                   higher_is_bad=False)
        if j == "FAIL":
            # 원인 진단
            cause = []
            if no_feat_pct > 30:
                cause.append(f"NoFeatures {no_feat_pct:.1f}% 높음 (인트론/인터제닉 read 다수)")
            if multi_pct > 20:
                cause.append(f"MultiMapping {multi_pct:.1f}% 높음 (반복 서열 또는 rRNA 오염 가능)")
            cause_str = "; ".join(cause) if cause else "원인 불명"
            issues.append(
                f"featureCounts 할당률 {assign_pct:.1f}% "
                f"(< {thresholds['min_assignment_rate_fail']}%) "
                f"→ {cause_str}"
            )
        elif j == "WARN":
            warnings.append(
                f"featureCounts 할당률 {assign_pct:.1f}% "
                f"(< {thresholds['min_assignment_rate_warn']}%)"
            )
    else:
        warnings.append("featureCounts 요약 없음")

    # ── 4. Duplication (참고 지표 — 판정에 쓰지 않음) ─────────────
    # RNA-seq 은 고발현 유전자 때문에 중복률이 원래 높아 절대 기준을 두지 않는다.
    if dup_data:
        metrics["picard_dup_pct"] = round(dup_data["dup_pct"], 2)
        if dup_data.get("estimated_library_size") is not None:
            metrics["picard_estimated_library_size"] = dup_data["estimated_library_size"]
    if fastqc_dup_pct is not None:
        metrics["fastqc_dup_pct"] = round(fastqc_dup_pct, 2)

    # ── 최종 판정 ──────────────────────────────────────────────
    if issues:
        status = "FAIL"
        recommendation = "재시퀀싱 또는 분석 제외 검토 필요"
    elif warnings:
        status = "WARN"
        recommendation = "주의 필요 — 결과 해석 시 참고"
    else:
        status = "PASS"
        recommendation = "DE 분석 진행 가능"

    return {
        "sample": sample,
        "status": status,
        "recommendation": recommendation,
        "metrics": metrics,
        "issues": issues,
        "warnings": warnings,
    }


# ──────────────────────────────────────────────────────────────
# 리포트 생성
# ──────────────────────────────────────────────────────────────

STATUS_ICON = {"PASS": "✅", "WARN": "⚠️ ", "FAIL": "❌"}


def generate_text_report(results: List[Dict], thresholds: Dict, output_path: str):
    groups = {"FAIL": [], "WARN": [], "PASS": []}
    for r in results:
        groups[r["status"]].append(r)

    lines = []
    lines.append("=" * 72)
    lines.append("  RNA-seq Pipeline QC 종합 평가 리포트")
    lines.append("=" * 72)
    lines.append("")
    lines.append("■ 요약")
    lines.append(f"  총 샘플: {len(results)}")
    lines.append(f"  ✅ PASS : {len(groups['PASS'])}")
    lines.append(f"  ⚠️  WARN : {len(groups['WARN'])}")
    lines.append(f"  ❌ FAIL : {len(groups['FAIL'])}")
    lines.append("")
    lines.append("■ 적용 임계값")
    lines.append(f"  Cutadapt too-short    WARN ≥ {thresholds['cutadapt_too_short_warn']}%  FAIL ≥ {thresholds['cutadapt_too_short_fail']}%")
    lines.append(f"  STAR 고유 매핑률      WARN < {thresholds['min_uniquely_mapped_pct_warn']}%  FAIL < {thresholds['min_uniquely_mapped_pct_fail']}%")
    lines.append(f"  STAR 미매핑(short)    WARN > {thresholds['max_unmapped_short_warn']}%  FAIL > {thresholds['max_unmapped_short_fail']}%")
    lines.append(f"  STAR mismatch rate    WARN > {thresholds['max_mismatch_rate_warn']}%  FAIL > {thresholds['max_mismatch_rate_fail']}%")
    lines.append(f"  featureCounts 할당    WARN < {thresholds['min_assignment_rate_warn']}%  FAIL < {thresholds['min_assignment_rate_fail']}%")
    if any("picard_dup_pct" in r["metrics"] or "fastqc_dup_pct" in r["metrics"] for r in results):
        lines.append("  Duplication           참고 지표 (판정에 쓰지 않음 — 같은 배치 샘플끼리 비교)")
    lines.append("")
    lines.append("─" * 72)

    # 샘플별 상세
    for status in ("FAIL", "WARN", "PASS"):
        for r in sorted(groups[status], key=lambda x: x["sample"]):
            icon = STATUS_ICON[status]
            lines.append(f"{icon} {r['sample']}  [{status}]  {r['recommendation']}")
            m = r["metrics"]
            lines.append(
                f"     Cutadapt too-short    : {m.get('cutadapt_too_short_pct', 'N/A'):>6.1f}%"
                if isinstance(m.get('cutadapt_too_short_pct'), float)
                else "     Cutadapt too-short    :    N/A"
            )
            lines.append(
                f"     STAR 고유 매핑률      : {m.get('star_unique_mapped_pct', 'N/A'):>6.2f}%"
                if isinstance(m.get('star_unique_mapped_pct'), float)
                else "     STAR 고유 매핑률      :    N/A"
            )
            lines.append(
                f"     STAR 미매핑(too short): {m.get('star_unmapped_short_pct', 'N/A'):>6.2f}%"
                if isinstance(m.get('star_unmapped_short_pct'), float)
                else "     STAR 미매핑(too short):    N/A"
            )
            lines.append(
                f"     STAR mismatch rate    : {m.get('star_mismatch_rate', 'N/A'):>6.2f}%"
                if isinstance(m.get('star_mismatch_rate'), float)
                else "     STAR mismatch rate    :    N/A"
            )
            lines.append(
                f"     featureCounts 할당률  : {m.get('featurecounts_assignment_pct', 'N/A'):>6.1f}%"
                if isinstance(m.get('featurecounts_assignment_pct'), float)
                else "     featureCounts 할당률  :    N/A"
            )
            if isinstance(m.get("picard_dup_pct"), float):
                size = m.get("picard_estimated_library_size")
                lines.append(
                    f"     Duplication (Picard)  : {m['picard_dup_pct']:>6.1f}%"
                    + (f"  (추정 라이브러리 크기 {size:,})" if size else "")
                )
            if isinstance(m.get("fastqc_dup_pct"), float):
                lines.append(f"     Duplication (FastQC)  : {m['fastqc_dup_pct']:>6.1f}%")
            if r["issues"]:
                lines.append("     [문제]")
                for iss in r["issues"]:
                    lines.append(f"       - {iss}")
            if r["warnings"]:
                lines.append("     [경고]")
                for w in r["warnings"]:
                    lines.append(f"       - {w}")
            lines.append("")

    lines.append("─" * 72)

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def print_summary(results: List[Dict]):
    print()
    print("=" * 72)
    header = f"{'Sample':<20} {'Status':<6} {'Cutadapt%':>10} {'STAR_uniq%':>11} {'STAR_short%':>12} {'FC_assign%':>11} {'Dup%':>7}"
    print(header)
    print("-" * 72)
    for r in sorted(results, key=lambda x: (x["status"] != "FAIL", x["status"] != "WARN", x["sample"])):
        m = r["metrics"]
        icon = STATUS_ICON[r["status"]]
        ca   = f"{m['cutadapt_too_short_pct']:>9.1f}%" if "cutadapt_too_short_pct" in m else "       N/A"
        su   = f"{m['star_unique_mapped_pct']:>10.2f}%" if "star_unique_mapped_pct" in m else "        N/A"
        ss   = f"{m['star_unmapped_short_pct']:>11.2f}%" if "star_unmapped_short_pct" in m else "         N/A"
        fc   = f"{m['featurecounts_assignment_pct']:>10.1f}%" if "featurecounts_assignment_pct" in m else "        N/A"
        dup  = f"{m['picard_dup_pct']:>6.1f}%" if "picard_dup_pct" in m else "    N/A"
        print(f"{icon} {r['sample']:<18} {r['status']:<6} {ca} {su} {ss} {fc} {dup}")
    print("=" * 72)
    print()


# ──────────────────────────────────────────────────────────────
# Snakemake / CLI 진입점
# ──────────────────────────────────────────────────────────────

def _run(samples, logs_dir, aligned_dir, counts_summary_path, thresholds, output_txt, output_json,
         qc_dir=None, picard_dir=None):
    """qc_dir: FastQC zip 위치 ({sample}_{1,2}_fastqc.zip), picard_dir: MarkDuplicates 지표 위치.
    둘 다 없으면 duplication 참고 지표를 넣지 않는다."""
    fc_data = parse_featurecounts_summary(counts_summary_path)

    results = []
    for sample in samples:
        cutadapt = parse_cutadapt_log(os.path.join(logs_dir, "cutadapt", f"{sample}.log"))
        star     = parse_star_log(os.path.join(aligned_dir, sample, "Log.final.out"))
        dup      = (parse_picard_dup_metrics(os.path.join(picard_dir, f"{sample}.markdup_metrics.txt"))
                    if picard_dir else None)
        fq_dup   = (parse_fastqc_dup_pct([os.path.join(qc_dir, f"{sample}_{r}_fastqc.zip") for r in (1, 2)])
                    if qc_dir else None)
        result   = evaluate_sample(sample, cutadapt, star, fc_data, thresholds,
                                   dup_data=dup, fastqc_dup_pct=fq_dup)
        results.append(result)
        icon = STATUS_ICON[result["status"]]
        print(f"  {icon} {sample:<20} [{result['status']}]")

    print_summary(results)
    generate_text_report(results, thresholds, output_txt)
    print(f"리포트 저장: {output_txt}")

    if output_json:
        os.makedirs(os.path.dirname(output_json), exist_ok=True)
        with open(output_json, "w", encoding="utf-8") as f:
            json.dump({"thresholds": thresholds, "samples": results}, f, indent=2, ensure_ascii=False)
        print(f"JSON 저장 : {output_json}")

    fail_count = sum(1 for r in results if r["status"] == "FAIL")
    return fail_count


# ─── Snakemake script mode ────────────────────────────────────
# (snakemake 가 script: 로 실행하면 전역에 snakemake 객체가 있다. import 만 하면 아무것도 안 함)
if "snakemake" in globals():
    _samples   = list(snakemake.params.get("samples", []))
    _logs_dir  = snakemake.params.get("logs_dir")
    _aligned   = snakemake.params.get("aligned_dir")
    _summary   = str(snakemake.input.counts_summary)
    _out_txt   = str(snakemake.output.report)
    _out_json  = str(snakemake.output.json)
    _qc_dir    = snakemake.params.get("qc_dir") or None
    _picard    = snakemake.params.get("picard_dir") or None

    _cfg = snakemake.params.get("qc_thresholds", {})
    _thresholds = {**DEFAULT_THRESHOLDS}
    # config의 qc_thresholds 값으로 덮어쓰기
    # min_uniquely_mapped_pct → FAIL 기준
    if "min_uniquely_mapped_pct" in _cfg:
        _thresholds["min_uniquely_mapped_pct_fail"] = float(_cfg["min_uniquely_mapped_pct"])
        _thresholds["min_uniquely_mapped_pct_warn"] = float(_cfg["min_uniquely_mapped_pct"]) + 5.0
    # min_assignment_rate → WARN 기준 (FAIL은 -20pp)
    if "min_assignment_rate" in _cfg:
        _thresholds["min_assignment_rate_warn"] = float(_cfg["min_assignment_rate"])
        _thresholds["min_assignment_rate_fail"] = max(float(_cfg["min_assignment_rate"]) - 20.0, 10.0)
    if "max_mismatch_rate" in _cfg:
        _thresholds["max_mismatch_rate_fail"] = float(_cfg["max_mismatch_rate"])

    print("🔬 Pipeline QC 종합 평가 시작")
    _run(_samples, _logs_dir, _aligned, _summary, _thresholds, _out_txt, _out_json,
         qc_dir=_qc_dir, picard_dir=_picard)

elif __name__ == "__main__":
    # ─── CLI mode ────────────────────────────────────────────
    def main():
        parser = argparse.ArgumentParser(description="RNA-seq Pipeline 종합 QC 평가")
        parser.add_argument("--samples",          nargs="+", required=True)
        parser.add_argument("--logs-dir",         required=True)
        parser.add_argument("--aligned-dir",      required=True)
        parser.add_argument("--counts-summary",   required=True)
        parser.add_argument("-o", "--output",     default="pipeline_qc_evaluation.txt")
        parser.add_argument("--json",             default=None)
        parser.add_argument("--config",           help="qc_thresholds JSON 파일 (선택)")
        parser.add_argument("--qc-dir",           help="FastQC zip 폴더 (duplication 참고 지표, 선택)")
        parser.add_argument("--picard-dir",       help="Picard MarkDuplicates 지표 폴더 (선택)")
        args = parser.parse_args()

        thresholds = {**DEFAULT_THRESHOLDS}
        if args.config and os.path.exists(args.config):
            with open(args.config) as f:
                thresholds.update(json.load(f))

        print("🔬 Pipeline QC 종합 평가 시작")
        fail_count = _run(
            args.samples,
            args.logs_dir,
            args.aligned_dir,
            args.counts_summary,
            thresholds,
            args.output,
            args.json,
            qc_dir=args.qc_dir,
            picard_dir=args.picard_dir,
        )
        sys.exit(1 if fail_count > 0 else 0)

    main()
