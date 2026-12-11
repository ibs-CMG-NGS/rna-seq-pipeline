#!/usr/bin/env python3
"""
generate_methods.py — RNA-seq pipeline methods section generator

Reads project config, environment.yaml (tool versions), and
pipeline_qc_evaluation.json (actual run metrics) to produce a
Markdown methods section document.

Usage:
    python3 scripts/utils/generate_methods.py \
        --config config/projects/PROJECT.yaml \
        --output /path/to/output/project_summary/methods_section.md \
        [--pipeline-root /data_3tb/shared/rna-seq-pipeline]
"""

import argparse
import json
import os
import sys
import statistics
from datetime import date
from pathlib import Path

import yaml


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Generate RNA-seq methods section (Markdown)")
    p.add_argument("--config",        required=True,  help="Project config YAML path")
    p.add_argument("--output",        required=True,  help="Output Markdown file path")
    p.add_argument("--pipeline-root", default=None,
                   help="Pipeline root directory (to locate environment.yaml). "
                        "Defaults to the directory two levels above this script.")
    p.add_argument("--qc-json",       default=None,
                   help="Path to pipeline_qc_evaluation.json. "
                        "Auto-resolved from results_dir if omitted.")
    return p.parse_args()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_yaml(path):
    with open(path) as f:
        return yaml.safe_load(f)


def load_json(path):
    with open(path) as f:
        return json.load(f)


def get_tool_versions(pipeline_root: Path) -> dict:
    """Extract pinned tool versions from environment.yaml."""
    env_file = pipeline_root / "environment.yaml"
    if not env_file.exists():
        return {}

    env = load_yaml(env_file)
    versions = {}
    for dep in env.get("dependencies", []):
        if not isinstance(dep, str):
            continue
        name, _, ver = dep.partition("=")
        name = name.strip()
        ver  = ver.strip()
        versions[name] = ver

    # featureCounts is provided by the subread package
    if "subread" in versions:
        versions["featureCounts"] = versions["subread"]

    return versions


def get_sample_info(config: dict) -> dict:
    """Extract sample / condition info from the sample sheet."""
    sheet_path = config.get("sample_sheet", "")
    if not sheet_path or not Path(sheet_path).exists():
        return {}

    import csv
    conditions: dict = {}
    with open(sheet_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            cond = row.get("condition", row.get("group", "unknown"))
            conditions.setdefault(cond, []).append(row.get("sample_id", "?"))

    return conditions


def summarise_qc_metrics(qc_json: dict) -> dict:
    """Compute mean ± SD and range for each numeric QC metric."""
    samples = qc_json.get("samples", [])
    if not samples:
        return {}

    # Collect all metric values across samples
    metric_values: dict = {}
    for s in samples:
        for k, v in s.get("metrics", {}).items():
            if isinstance(v, (int, float)):
                metric_values.setdefault(k, []).append(float(v))

    summary = {}
    for metric, values in metric_values.items():
        if not values:
            continue
        mn  = statistics.mean(values)
        rng = (min(values), max(values))
        sd  = statistics.stdev(values) if len(values) > 1 else 0.0
        summary[metric] = {"mean": mn, "sd": sd, "min": rng[0], "max": rng[1],
                           "n": len(values)}

    # Overall status counts
    status_counts = {}
    for s in samples:
        st = s.get("status", "UNKNOWN")
        status_counts[st] = status_counts.get(st, 0) + 1
    summary["_status_counts"] = status_counts
    summary["_n_samples"]     = len(samples)

    return summary


def fmt_pct(v, decimals=1):
    return f"{v:.{decimals}f}%"

def fmt_range(mn, mx, decimals=1):
    return f"{mn:.{decimals}f}–{mx:.{decimals}f}%"

def fmt_mean_sd(mean, sd, decimals=1):
    return f"{mean:.{decimals}f} ± {sd:.{decimals}f}%"


# ---------------------------------------------------------------------------
# Markdown builder
# ---------------------------------------------------------------------------

REFERENCES = {
    "fastqc":       "Andrews S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data. https://www.bioinformatics.babraham.ac.uk/projects/fastqc/",
    "multiqc":      "Ewels P, et al. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19):3047–3048.",
    "cutadapt":     "Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal, 17(1):10–12.",
    "star":         "Dobin A, et al. (2013). STAR: ultrafast universal RNA-seq aligner. Bioinformatics, 29(1):15–21.",
    "featurecounts":"Liao Y, et al. (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics, 30(7):923–930.",
    "samtools":     "Li H, et al. (2009). The Sequence Alignment/Map format and SAMtools. Bioinformatics, 25(16):2078–2079.",
    "picard":       "Broad Institute. (2019). Picard Toolkit. GitHub repository. https://broadinstitute.github.io/picard/",
}


def build_methods_md(config: dict, versions: dict, qc_summary: dict,
                     sample_conditions: dict, pipeline_root: Path,
                     qc_json_path: str) -> str:
    """Assemble the full Markdown document."""

    lines = []
    def h(level, text): lines.append(f"{'#' * level} {text}"); lines.append("")
    def p(text=""): lines.append(text)
    def li(text): lines.append(f"- {text}")
    def blank(): lines.append("")

    # Table builder: adds all rows as a contiguous block (no blank lines inside)
    def table(header_row: list, rows: list):
        """Emit a properly formatted Markdown table without inter-row blank lines."""
        widths = [max(len(str(c)), 3) for c in header_row]
        for row in rows:
            for i, cell in enumerate(row):
                if i < len(widths):
                    widths[i] = max(widths[i], len(str(cell)))
        def fmt_row(cells):
            return "| " + " | ".join(str(c).ljust(widths[i]) for i, c in enumerate(cells)) + " |"
        sep = "| " + " | ".join("-" * w for w in widths) + " |"
        lines.append(fmt_row(header_row))
        lines.append(sep)
        for row in rows:
            lines.append(fmt_row(row))
        lines.append("")

    project_id   = config.get("project_id",    "PROJECT")
    project_name = config.get("project_name",  project_id)
    species      = config.get("species",        "unknown")
    genome_build = config.get("genome_build",   config.get("genome", "unknown"))
    annotation   = Path(config.get("annotation_gtf", "")).name or "unknown"
    n_samples    = qc_summary.get("_n_samples") or sum(len(v) for v in sample_conditions.values())
    n_conditions = len(sample_conditions)
    today        = date.today().isoformat()

    v = versions  # shorthand

    # ── Title ──────────────────────────────────────────────────────────────
    h(1, "RNA-seq Analysis Methods")
    p(f"**Project:** {project_name} (`{project_id}`)  ")
    p(f"**Generated:** {today}  ")
    p(f"**Species:** *{species.capitalize()}* ({genome_build})  ")
    if n_samples:
        cond_str = ", ".join(f"{c} (n={len(s)})" for c, s in sorted(sample_conditions.items())) \
                   if sample_conditions else f"n={n_samples}"
        p(f"**Samples:** {n_samples} ({cond_str})  ")
    blank()
    p("> **Note to researcher:** This document describes all tools, versions, and "
      "parameter settings used in the analysis pipeline. Please review each section "
      "and retain only the information relevant to your manuscript or report. "
      "Suggested citation keys are provided in the References section.")
    blank()

    # ── 1. Raw Data QC ─────────────────────────────────────────────────────
    h(2, "1. Raw Data Quality Control")
    fqc_ver = v.get("fastqc", "N/A")
    mqc_ver = v.get("multiqc", "N/A")
    p(f"Raw sequencing reads were assessed for quality using **FastQC** (v{fqc_ver}) "
      f"[Andrews 2010]. Per-sample reports were aggregated into a single interactive "
      f"summary using **MultiQC** (v{mqc_ver}) [Ewels 2016].")
    blank()

    fqc_cfg = config.get("fastqc_evaluation", {})
    if fqc_cfg.get("enabled", True):
        p("The following quality thresholds were applied for automated QC evaluation:")
        blank()
        table(["Parameter", "Threshold"], [
            ["Minimum total reads",               f"{fqc_cfg.get('min_total_sequences', 5_000_000):,}"],
            ["Minimum Q30 rate",                  f"{fqc_cfg.get('min_q30_percentage', 75)}%"],
            ["Minimum median quality",            f"Q{fqc_cfg.get('min_median_quality', 28)}"],
            ["Maximum adapter content (post-trim)",f"{fqc_cfg.get('max_adapter_trimmed', 1.0)}%"],
            ["Maximum N content",                 f"{fqc_cfg.get('max_n_content', 5.0)}%"],
            ["GC content range",                  f"{fqc_cfg.get('min_gc_content', 35)}–{fqc_cfg.get('max_gc_content', 65)}%"],
        ])

    # ── 2. Adapter Trimming ────────────────────────────────────────────────
    h(2, "2. Adapter Trimming")
    ca_ver = v.get("cutadapt", "N/A")
    adapter_r1 = config.get("adapter_r1", "N/A")
    adapter_r2 = config.get("adapter_r2", "N/A")
    q_cut      = config.get("quality_cutoff", 20)
    min_len    = config.get("min_read_length", 20)
    threads_ca = config.get("cutadapt_threads", 4)
    p(f"Adapter sequences and low-quality bases were removed from raw reads using "
      f"**Cutadapt** (v{ca_ver}) [Martin 2011]. Paired-end reads were processed "
      f"simultaneously to preserve read pairing.")
    blank()
    table(["Parameter", "Value"], [
        ["Adapter sequence (R1)", f"`{adapter_r1}`"],
        ["Adapter sequence (R2)", f"`{adapter_r2}`"],
        ["3′ quality cutoff",     f"Q{q_cut}"],
        ["Minimum read length",   f"{min_len} bp"],
        ["Threads",               str(threads_ca)],
    ])

    # ── 3. Read Alignment ──────────────────────────────────────────────────
    h(2, "3. Read Alignment")
    star_ver    = v.get("star", "N/A")
    threads_st  = config.get("star_threads", 8)
    mem_gb      = config.get("star_memory_gb", 35)
    star_params = config.get("star_params", "")
    sort_mem    = config.get("star_sort_memory_bytes", 30_000_000_000)
    sort_mem_gb = sort_mem // 1_000_000_000

    p(f"Trimmed reads were aligned to the *{species.capitalize()}* reference genome "
      f"({genome_build}, annotation: `{annotation}`) using **STAR** (v{star_ver}) "
      f"[Dobin 2013]. Alignments were output as coordinate-sorted BAM files "
      f"using SAMtools (v{v.get('samtools', 'N/A')}) [Li 2009].")
    blank()
    p("**Key STAR parameters:**")
    blank()
    star_rows = [
        ["`--runThreadN`",       str(threads_st),      "Alignment threads"],
        ["`--limitBAMsortRAM`",  f"{sort_mem_gb} GB",  "BAM sort memory"],
    ]
    param_desc = {
        "--outFilterMultimapNmax": "Max loci for multi-mapping reads",
        "--alignSJoverhangMin":    "Min overhang for unannotated junctions",
        "--alignSJDBoverhangMin":  "Min overhang for annotated junctions",
    }
    if star_params:
        tokens = star_params.strip().split()
        i = 0
        while i < len(tokens):
            key = tokens[i]
            if i + 1 < len(tokens) and not tokens[i+1].startswith("--"):
                val  = tokens[i+1]
                desc = param_desc.get(key, "")
                star_rows.append([f"`{key}`", val, desc])
                i += 2
            else:
                i += 1
    table(["Parameter", "Value", "Description"], star_rows)
    p(f"The genome index was generated from the {genome_build} genome FASTA and "
      f"GTF annotation prior to alignment. Chimeric read detection was disabled "
      f"(not applicable for standard poly-A RNA-seq).")
    blank()

    # ── 4. Gene Expression Quantification ─────────────────────────────────
    h(2, "4. Gene Expression Quantification")
    fc_ver    = v.get("featureCounts", v.get("subread", "N/A"))
    feat_type = config.get("feature_type", "exon")
    attr_type = config.get("attribute_type", "gene_id")
    strand    = config.get("strandedness", 0)
    strand_labels = {0: "unstranded (0)", 1: "forward-stranded (1)", 2: "reverse-stranded (2)"}
    strand_str = strand_labels.get(strand, str(strand))
    is_paired = config.get("layout", "paired") != "single"
    fc_params = config.get("featurecounts_params") or ("--countReadPairs -B -C" if is_paired else "")
    threads_fc = config.get("featurecounts_threads", 8)

    p(f"Gene-level read counts were quantified from aligned BAM files using "
      f"**featureCounts** (v{fc_ver}, part of the Subread package) [Liao 2014]. "
      f"Reads were assigned to genomic features defined in the GTF annotation file "
      f"(`{annotation}`).")
    blank()
    flag_desc = {
        "-p":  "Paired-end input (does not by itself count fragments — see --countReadPairs)",
        "--countReadPairs": "Count fragments (read pairs), not individual reads",
        "-B":  "Only count read pairs with both ends aligned",
        "-C":  "Exclude chimeric fragments",
        "--fracOverlap": "Minimum fractional overlap required",
        "-M":  "Include multi-mapping reads",
        "-O":  "Allow reads to overlap multiple features",
    }
    fc_rows = [
        ["Feature type (`-t`)",  f"`{feat_type}`",  "Genomic feature for counting"],
        ["Attribute type (`-g`)", f"`{attr_type}`", "Gene identifier attribute"],
        ["Strandedness (`-s`)",   strand_str,       "Library strand protocol"],
        [f"Threads (`-T`)",       str(threads_fc),  ""],
    ]
    if is_paired:
        fc_rows.append(["`-p`", "—", flag_desc["-p"]])
    for flag in fc_params.strip().split():
        fc_rows.append([f"`{flag}`", "—", flag_desc.get(flag, "")])
    table(["Parameter", "Value", "Description"], fc_rows)

    # ── 5. QC Metrics Summary ──────────────────────────────────────────────
    if qc_summary and "_n_samples" in qc_summary:
        h(2, "5. Quality Control Metrics Summary")
        status_counts = qc_summary.get("_status_counts", {})
        n_pass = status_counts.get("PASS", 0)
        n_warn = status_counts.get("WARN", 0)
        n_fail = status_counts.get("FAIL", 0)
        n_tot  = qc_summary["_n_samples"]

        p(f"Quality metrics were evaluated for all {n_tot} samples. "
          f"{n_pass} samples passed all thresholds"
          + (f", {n_warn} raised warnings" if n_warn else "")
          + (f", {n_fail} failed" if n_fail else "")
          + ".")
        blank()

        thresholds = {
            "cutadapt_too_short_pct":        ("Too-short reads after trimming",    "%",  "≤ fail threshold"),
            "star_unique_mapped_pct":         ("Uniquely mapped reads",             "%",  f"≥ {config.get('qc_thresholds', {}).get('min_uniquely_mapped_pct', 70)}%"),
            "star_unmapped_short_pct":        ("Reads unmapped (too short)",        "%",  ""),
            "star_mismatch_rate":             ("Mismatch rate per base",            "%",  f"≤ {config.get('qc_thresholds', {}).get('max_mismatch_rate', 2.0)}%"),
            "featurecounts_assignment_pct":   ("featureCounts assignment rate",     "%",  f"≥ {config.get('qc_thresholds', {}).get('min_assignment_rate', 60)}%"),
            "featurecounts_no_features_pct":  ("Reads with no feature overlap",     "%",  ""),
            "featurecounts_multimapping_pct": ("Multi-mapping reads",               "%",  ""),
            "picard_dup_pct":                 ("Duplicate reads (Picard)",          "%",  "reference only"),
            "fastqc_dup_pct":                 ("Duplicate sequences (FastQC)",      "%",  "reference only"),
        }

        qc_rows = []
        for metric, (label, unit, threshold) in thresholds.items():
            if metric not in qc_summary:
                continue
            m = qc_summary[metric]
            qc_rows.append([label, fmt_mean_sd(m["mean"], m["sd"]),
                            fmt_range(m["min"], m["max"]), threshold])
        table(["QC Metric", "Mean ± SD", "Range", "Threshold"], qc_rows)
        p(f"*Metrics computed across {n_tot} samples. "
          f"Thresholds are defined in the project configuration file.*")
        blank()
        if "picard_dup_pct" in qc_summary:
            p(f"Duplicate reads were flagged (not removed) in the aligned BAM files with "
              f"**Picard MarkDuplicates** (v{v.get('picard', 'N/A')}) to assess library complexity. "
              f"Duplication rates are reported as a reference metric and were not used for "
              f"sample pass/fail decisions.")
            blank()

    # ── 6. Software Versions ───────────────────────────────────────────────
    h(2, "6. Software Versions")
    table(["Tool", "Version", "Purpose"], [
        ["FastQC",        versions.get("fastqc",        "N/A"), "Raw read quality control"],
        ["MultiQC",       versions.get("multiqc",       "N/A"), "QC report aggregation"],
        ["Cutadapt",      versions.get("cutadapt",      "N/A"), "Adapter trimming"],
        ["STAR",          versions.get("star",          "N/A"), "Read alignment"],
        ["featureCounts", versions.get("featureCounts", versions.get("subread", "N/A")), "Gene expression quantification"],
        ["SAMtools",      versions.get("samtools",      "N/A"), "BAM file processing"],
    ] + ([
        ["Picard",        versions.get("picard",        "N/A"), "Duplicate read metrics (QC only)"],
    ] if qc_summary and "picard_dup_pct" in qc_summary else []) + [
        ["Snakemake",     versions.get("snakemake-minimal", versions.get("snakemake", "N/A")), "Workflow management"],
    ])
    p(f"All tools were managed via conda (environment: `rna-seq-pipeline`). "
      f"The full environment specification is available at "
      f"`{pipeline_root}/environment.yaml`.")
    blank()

    # ── 7. References ──────────────────────────────────────────────────────
    h(2, "7. References")
    for key, ref in REFERENCES.items():
        if key == "picard" and not (qc_summary and "picard_dup_pct" in qc_summary):
            continue
        li(ref)
    blank()

    # ── Appendix: Full Parameter List ─────────────────────────────────────
    h(2, "Appendix: Full Configuration Parameters")
    p("The following parameters were specified in the project configuration file "
      f"(`{config.get('project_id', 'PROJECT')}.yaml`). "
      "This appendix provides a complete record for reproducibility.")
    blank()

    skip_keys = {"fastqc_evaluation", "qc_thresholds"}  # covered in sections above
    app_rows = []
    for k, v_val in sorted(config.items()):
        if k in skip_keys or isinstance(v_val, dict):
            continue
        display = str(v_val)
        if len(display) > 80:
            display = display[:77] + "..."
        app_rows.append([f"`{k}`", f"`{display}`"])
    table(["Parameter", "Value"], app_rows)

    # FastQC evaluation thresholds (sub-dict)
    fqc_cfg2 = config.get("fastqc_evaluation", {})
    if fqc_cfg2:
        h(3, "FastQC Evaluation Thresholds")
        table(["Parameter", "Value"],
              [[f"`{k}`", f"`{v_val}`"] for k, v_val in sorted(fqc_cfg2.items())])

    qc_thr = config.get("qc_thresholds", {})
    if qc_thr:
        h(3, "Pipeline QC Thresholds")
        table(["Parameter", "Value"],
              [[f"`{k}`", f"`{v_val}`"] for k, v_val in sorted(qc_thr.items())])

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()

    config_path   = Path(args.config).resolve()
    output_path   = Path(args.output)
    pipeline_root = Path(args.pipeline_root).resolve() if args.pipeline_root \
                    else Path(__file__).resolve().parent.parent.parent

    if not config_path.exists():
        sys.exit(f"ERROR: config not found: {config_path}")

    config = load_yaml(config_path)

    # Tool versions
    versions = get_tool_versions(pipeline_root)
    if not versions:
        print(f"[WARN] environment.yaml not found at {pipeline_root}/environment.yaml — "
              "tool versions will show as N/A", file=sys.stderr)

    # Sample info
    sample_conditions = get_sample_info(config)

    # QC metrics
    qc_summary = {}
    qc_json_path = args.qc_json
    if not qc_json_path:
        results_dir = config.get("results_dir", "")
        if results_dir:
            candidate = Path(results_dir) / "project_summary" / "pipeline_qc_evaluation.json"
            # Also check legacy location
            candidate2 = Path(results_dir) / "pipeline_qc_evaluation.json"
            if candidate.exists():
                qc_json_path = str(candidate)
            elif candidate2.exists():
                qc_json_path = str(candidate2)

    if qc_json_path and Path(qc_json_path).exists():
        try:
            qc_data    = load_json(qc_json_path)
            qc_summary = summarise_qc_metrics(qc_data)
            print(f"[INFO] Loaded QC metrics from: {qc_json_path}")
        except Exception as e:
            print(f"[WARN] Could not parse QC JSON: {e}", file=sys.stderr)
    else:
        print("[WARN] pipeline_qc_evaluation.json not found — QC metrics section will be omitted.",
              file=sys.stderr)

    # Build document
    md = build_methods_md(
        config           = config,
        versions         = versions,
        qc_summary       = qc_summary,
        sample_conditions= sample_conditions,
        pipeline_root    = pipeline_root,
        qc_json_path     = qc_json_path or "",
    )

    # Write output
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(md, encoding="utf-8")
    print(f"[INFO] Methods section written to: {output_path}")


if __name__ == "__main__":
    main()
