# Snakefile

# --- 설정 파일 로드 ---
# 기본값: config/config.yaml, 실행 시 --configfile 옵션으로 오버라이드 가능
# 예: snakemake --configfile config/projects/config_H2O2_human.yaml --cores 8
configfile: "config/config.yaml"

# --- 1. 전역 변수 설정 ---
import os
import json

# 입력 데이터 경로
DATA_DIR = config.get("data_dir", "data")
RAW_DATA_SUBDIR = config.get("raw_data_subdir", "raw")
RAW_DATA_DIR = f"{DATA_DIR}/{RAW_DATA_SUBDIR}" if RAW_DATA_SUBDIR else DATA_DIR

# 표준 디렉토리 구조 사용 여부
USE_STANDARD = config.get("use_standard_structure", False)
PROJECT_ID = config.get("project_id", "default_project")
PIPELINE_TYPE = config.get("pipeline_type", "rna-seq")

# 디렉토리 경로 함수
def get_project_results_dir():
    """프로젝트 결과 루트 디렉토리 반환.
    우선순위:
      1. results_dir 가 명시적으로 지정된 경우 → 그대로 사용 (project_id 붙이지 않음)
      2. base_results_dir 만 있는 경우 → base_results_dir / project_id
      3. 둘 다 없으면 fallback
    """
    if "results_dir" in config:
        return config["results_dir"]
    base = config.get("base_results_dir", "/home/ngs/data/results")
    return f"{base}/{PROJECT_ID}"

def get_sample_dir(sample_id):
    """샘플별 디렉토리 경로 반환"""
    if USE_STANDARD:
        return f"{get_project_results_dir()}/{sample_id}/{PIPELINE_TYPE}"
    else:
        return config.get("results_dir", "results")

def get_final_outputs_dir(sample_id):
    """Final outputs 디렉토리 경로"""
    if USE_STANDARD:
        return f"{get_sample_dir(sample_id)}/final_outputs"
    else:
        return config.get("results_dir", "results")

def get_intermediate_dir(sample_id):
    """Intermediate 디렉토리 경로"""
    if USE_STANDARD:
        return f"{get_sample_dir(sample_id)}/intermediate"
    else:
        return config.get("results_dir", "results")

def get_metadata_dir(sample_id):
    """Metadata 디렉토리 경로"""
    if USE_STANDARD:
        return f"{get_sample_dir(sample_id)}/metadata"
    else:
        return config.get("results_dir", "results")

# FASTQ 파일 경로 헬퍼 함수 (다양한 파일명 패턴 지원)
def get_raw_fastq_r1(wildcards):
    """원본 FASTQ Read 1 경로 반환"""
    sample = wildcards.sample
    # DETECTED_PATTERN에 따라 적절한 파일명 생성
    return f"{RAW_DATA_DIR}/" + DETECTED_PATTERN.replace("{sample}", sample).replace("_1.", "_1.").replace("_R1", "_R1").replace(".1.", ".1.")

def get_raw_fastq_r2(wildcards):
    """원본 FASTQ Read 2 경로 반환"""
    sample = wildcards.sample
    r1_path = f"{RAW_DATA_DIR}/" + DETECTED_PATTERN.replace("{sample}", sample)
    # R1을 R2로 변환
    r2_path = r1_path.replace("_1.fastq", "_2.fastq").replace("_R1.", "_R2.").replace("_R1_001.", "_R2_001.").replace(".1.fastq", ".2.fastq").replace("_1.fq", "_2.fq").replace("_R1.fq", "_R2.fq")
    return r2_path

def get_raw_fastq_by_read(wildcards):
    """FastQC용: read 번호에 따라 R1 또는 R2 경로 반환"""
    sample = wildcards.sample
    read = wildcards.read
    r1_path = f"{RAW_DATA_DIR}/" + DETECTED_PATTERN.replace("{sample}", sample)
    
    if read == "1":
        return r1_path
    else:  # read == "2"
        r2_path = r1_path.replace("_1.fastq", "_2.fastq").replace("_R1.", "_R2.").replace("_R1_001.", "_R2_001.").replace(".1.fastq", ".2.fastq").replace("_1.fq", "_2.fq").replace("_R1.fq", "_R2.fq")
        return r2_path

# Legacy 구조 경로 (USE_STANDARD=False인 경우)
if not USE_STANDARD:
    RESULTS_DIR = config.get("results_dir", "results")
    TRIMMED_DIR = f"{RESULTS_DIR}/{config.get('trimmed_subdir', 'trimmed')}"
    ALIGNED_DIR = f"{RESULTS_DIR}/{config.get('aligned_subdir', 'aligned')}"
    COUNTS_DIR = f"{RESULTS_DIR}/{config.get('counts_subdir', 'counts')}"
    QC_DIR = f"{RESULTS_DIR}/{config.get('qc_subdir', 'qc')}"
    LOGS_DIR = config.get("logs_dir", "logs")
else:
    # 표준 구조 경로
    # 우선순위: results_dir 명시 → 그대로 사용 (project_id 붙이지 않음)
    #           results_dir 없음 → base_results_dir / project_id
    PROJECT_DIR = get_project_results_dir()
    PROJECT_SUMMARY_DIR = f"{PROJECT_DIR}/project_summary"
    METADATA_DIR = f"{PROJECT_DIR}/metadata"
    
    # 프로젝트 레벨 디렉토리는 샘플과 무관하게 생성
    RESULTS_DIR = PROJECT_SUMMARY_DIR  # 프로젝트 전체 요약
    COUNTS_DIR = f"{PROJECT_SUMMARY_DIR}/counts"
    QC_DIR = f"{PROJECT_SUMMARY_DIR}/qc"
    LOGS_DIR = f"{PROJECT_DIR}/logs"
    
    # 표준 구조에서도 legacy 규칙 호환성을 위한 임시 경로
    # (실제로는 샘플별 디렉토리를 사용하지만, expand 등에서 필요)
    TRIMMED_DIR = f"{PROJECT_DIR}/intermediate/trimmed"  # 사용하지 않음
    ALIGNED_DIR = f"{PROJECT_DIR}/intermediate/aligned"  # 사용하지 않음

# Duplication QC (Picard MarkDuplicates) — 참고 지표, PASS/WARN/FAIL 판정에는 쓰지 않음
DUP_QC_CFG = config.get("duplication_qc", {}) or {}
DUP_QC_ENABLED = bool(DUP_QC_CFG.get("enabled", True))
PICARD_DIR = f"{QC_DIR}/picard"

# 샘플 이름 정의 - 두 가지 방식 지원
# 1. 샘플 시트 사용 (use_sample_sheet: true)
# 2. FASTQ 파일 자동 감지 (use_sample_sheet: false, 기본값)

USE_SAMPLE_SHEET = config.get("use_sample_sheet", False)
IS_PAIRED = config.get("layout", "paired") != "single"
IS_GZIP = True  # default; overridden below once FASTQ format is detected
SAMPLE_SHEET_PATH = config.get("sample_sheet", "config/samples/master.csv")
SAMPLE_METADATA = {}  # 샘플 메타데이터 딕셔너리

if USE_SAMPLE_SHEET:
    # 방식 1: 샘플 시트에서 읽기
    import pandas as pd
    from pathlib import Path
    
    sample_sheet_file = Path(SAMPLE_SHEET_PATH)
    if not sample_sheet_file.exists():
        raise ValueError(f"Sample sheet not found: {SAMPLE_SHEET_PATH}")
    
    # 샘플 시트 읽기 (TSV 또는 CSV 자동 감지)
    sep = '\t' if str(sample_sheet_file).endswith('.tsv') else ','
    samples_df = pd.read_csv(sample_sheet_file, sep=sep)
    
    # 현재 프로젝트의 샘플만 필터링
    if 'project_id' in samples_df.columns:
        samples_df = samples_df[samples_df['project_id'] == PROJECT_ID]
        if len(samples_df) == 0:
            raise ValueError(f"No samples found for project_id: {PROJECT_ID} in {SAMPLE_SHEET_PATH}")
    
    # 샘플 리스트 추출
    SAMPLES = samples_df['sample_id'].tolist()
    
    # 메타데이터 딕셔너리로 변환
    SAMPLE_METADATA = samples_df.set_index('sample_id').to_dict('index')
    
    # FASTQ 경로가 샘플 시트에 있으면 사용
    # 컬럼명 정규화: fastq_r1/fastq_r2 → fastq_1/fastq_2 (내부적으로 통일)
    col_r1 = next((c for c in samples_df.columns if c.lower() in ('fastq_r1', 'fastq_1', 'r1', 'read1')), None)
    col_r2 = next((c for c in samples_df.columns if c.lower() in ('fastq_r2', 'fastq_2', 'r2', 'read2')), None)
    
    if col_r1 and col_r2:
        # 내부 참조용으로 fastq_1/fastq_2 컬럼 추가
        for sid in SAMPLE_METADATA:
            SAMPLE_METADATA[sid]['fastq_1'] = SAMPLE_METADATA[sid][col_r1]
            SAMPLE_METADATA[sid]['fastq_2'] = SAMPLE_METADATA[sid][col_r2]
    
    if 'fastq_1' in (SAMPLE_METADATA[SAMPLES[0]] if SAMPLES else {}):
        # 샘플 시트의 FASTQ 경로를 사용하는 헬퍼 함수
        def get_raw_fastq_r1(wildcards):
            return SAMPLE_METADATA[wildcards.sample]['fastq_1']

        def get_raw_fastq_r2(wildcards):
            return SAMPLE_METADATA[wildcards.sample]['fastq_2']

        def get_raw_fastq_by_read(wildcards):
            if wildcards.read == "1":
                return SAMPLE_METADATA[wildcards.sample]['fastq_1']
            else:
                return SAMPLE_METADATA[wildcards.sample]['fastq_2']

        # Detect compression from first sample; warn if mixed formats exist
        _first_r1 = str(SAMPLE_METADATA[SAMPLES[0]].get('fastq_1', '')) if SAMPLES else ''
        IS_GZIP = _first_r1.endswith('.gz')

        _gz_count  = sum(1 for s in SAMPLES if str(SAMPLE_METADATA[s].get('fastq_1', '')).endswith('.gz'))
        _raw_count = len(SAMPLES) - _gz_count
        if _gz_count > 0 and _raw_count > 0:
            print(f"  [WARNING] Mixed FASTQ formats in sample sheet!")
            print(f"  {_gz_count} sample(s) use .gz, {_raw_count} sample(s) are uncompressed.")
            print(f"  cutadapt handles both; STAR reads trimmed output (always .gz) — OK.")
        else:
            print(f"  Compression: {'gzip (.gz)' if IS_GZIP else 'uncompressed'}")

        print(f"  Sample Sheet Mode: Using FASTQ paths from {SAMPLE_SHEET_PATH}")
    else:
        # FASTQ 경로가 없으면 data_dir에서 자동 감지로 폴백
        print(f"  Sample Sheet Mode: FASTQ paths not in sheet, using auto-detection")
        USE_SAMPLE_SHEET = False  # 아래 자동 감지 로직 사용

else:
    # 방식 2: FASTQ 파일 자동 감지 (기존 방식)
    SAMPLES = []
    FASTQ_PATTERNS = [
        # gzip 압축 (우선 탐색)
        "*_1.fastq.gz",      # sample_1.fastq.gz
        "*_R1.fastq.gz",     # sample_R1.fastq.gz
        "*_R1_001.fastq.gz", # sample_R1_001.fastq.gz (Illumina)
        "*.1.fastq.gz",      # sample.1.fastq.gz
        "*_1.fq.gz",         # sample_1.fq.gz
        "*_R1.fq.gz",        # sample_R1.fq.gz
        # 비압축 (gzip 없으면 탐색)
        "*_1.fastq",         # sample_1.fastq
        "*_R1.fastq",        # sample_R1.fastq
        "*_1.fq",            # sample_1.fq
        "*_R1.fq",           # sample_R1.fq
    ]

    import glob

    for pattern in FASTQ_PATTERNS:
        # 1단계: flat 검색 (최상위 폴더)
        files = glob.glob(f"{RAW_DATA_DIR}/{pattern}")

        # 2단계: flat에서 없으면 하위 폴더까지 재귀 검색
        if not files:
            files = glob.glob(f"{RAW_DATA_DIR}/**/{pattern}", recursive=True)
            if files:
                print(f"  [INFO] FASTQ files found in subdirectories of {RAW_DATA_DIR}")
                print(f"  [RECOMMEND] Use sample_sheet mode for subdirectory layouts:")
                print(f"    use_sample_sheet: true  (in project config)")
                print(f"    Run: agent → '샘플 시트 만들어줘' to auto-generate TSV with absolute paths")

        if files:
            # 첫 번째 매칭되는 패턴 사용
            # 하위 폴더 포함 여부에 따라 glob_wildcards 패턴 분기
            _has_subdir = any(os.sep in os.path.relpath(f, RAW_DATA_DIR) for f in files
                              if os.sep in os.path.relpath(f, RAW_DATA_DIR))
            _wc_prefix = f"{RAW_DATA_DIR}/**/" if _has_subdir else f"{RAW_DATA_DIR}/"

            if "_1.fastq.gz" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_1.fastq.gz")
            elif "_R1.fastq.gz" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_R1.fastq.gz")
            elif "_R1_001.fastq.gz" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_R1_001.fastq.gz")
            elif ".1.fastq.gz" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}.1.fastq.gz")
            elif "_1.fq.gz" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_1.fq.gz")
            elif "_R1.fq.gz" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_R1.fq.gz")
            elif "_1.fastq" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_1.fastq")
            elif "_R1.fastq" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_R1.fastq")
            elif "_1.fq" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_1.fq")
            elif "_R1.fq" in pattern:
                SAMPLES, = glob_wildcards(f"{_wc_prefix}{{sample}}_R1.fq")

            # 사용된 패턴 저장 + 압축 여부
            DETECTED_PATTERN = pattern.replace("*", "{sample}")
            IS_GZIP = DETECTED_PATTERN.endswith('.gz')

            # 혼재 파일 경고: 선택된 패턴과 반대 압축 형식의 R1 파일이 있으면 알림
            if IS_GZIP:
                _other = (
                    glob.glob(f"{RAW_DATA_DIR}/*_1.fastq") +
                    glob.glob(f"{RAW_DATA_DIR}/*_R1.fastq") +
                    glob.glob(f"{RAW_DATA_DIR}/*_1.fq") +
                    glob.glob(f"{RAW_DATA_DIR}/*_R1.fq")
                )
            else:
                _other = (
                    glob.glob(f"{RAW_DATA_DIR}/*_1.fastq.gz") +
                    glob.glob(f"{RAW_DATA_DIR}/*_R1.fastq.gz") +
                    glob.glob(f"{RAW_DATA_DIR}/*_1.fq.gz") +
                    glob.glob(f"{RAW_DATA_DIR}/*_R1.fq.gz")
                )
            if _other:
                print(f"  [WARNING] Mixed FASTQ formats in {RAW_DATA_DIR}!")
                print(f"  Auto-detect picked '{DETECTED_PATTERN}' ({len(SAMPLES)} samples).")
                print(f"  {len(_other)} file(s) with a different extension will be IGNORED.")
                print(f"  To include all samples, use: use_sample_sheet: true")
            break

    if not SAMPLES:
        raise ValueError(
            f"No FASTQ files found in {RAW_DATA_DIR}\n"
            f"Supported patterns: {', '.join(FASTQ_PATTERNS)}\n"
            f"Please check:\n"
            f"  1. data_dir path in config file\n"
            f"  2. FASTQ file naming convention\n"
            f"  3. File extensions (.fastq.gz, .fq.gz, .fastq, or .fq)\n"
            f"  OR use sample sheet: set use_sample_sheet: true in config"
        )

# 로그 디렉토리 자동 생성 (권한 오류는 경고로 처리 — dry-run에서는 실패해도 무방)
try:
    os.makedirs(f"{LOGS_DIR}/fastqc", exist_ok=True)
    os.makedirs(f"{LOGS_DIR}/cutadapt", exist_ok=True)
    os.makedirs(f"{LOGS_DIR}/star", exist_ok=True)
except PermissionError as _e:
    print(f"  [WARNING] Could not create log dirs: {_e} (OK for dry-run)")

# 디버깅: 경로 및 샘플 정보 출력
print(f"=" * 80)
print(f"PIPELINE CONFIGURATION:")
print(f"  Standard Structure: {USE_STANDARD}")
if USE_STANDARD:
    print(f"  Project ID: {PROJECT_ID}")
    print(f"  Pipeline Type: {PIPELINE_TYPE}")
    print(f"  Project Dir: {PROJECT_DIR}")
else:
    print(f"  Legacy Mode - Results Dir: {RESULTS_DIR}")
print(f"  Data Dir: {RAW_DATA_DIR}")
print(f"  Logs Dir: {LOGS_DIR}")
print(f"  Sample Loading: {'Sample Sheet' if USE_SAMPLE_SHEET else 'Auto-detect (glob)'}")
if USE_SAMPLE_SHEET:
    print(f"  Sample Sheet: {SAMPLE_SHEET_PATH}")
else:
    print(f"  Detected FASTQ Pattern: {DETECTED_PATTERN}")
print(f"  Found {len(SAMPLES)} samples")
if SAMPLES:
    print(f"  Sample list: {SAMPLES[:5]}{'...' if len(SAMPLES) > 5 else ''}")
    # 메타데이터가 있으면 조건 정보도 표시
    if SAMPLE_METADATA and 'condition' in list(SAMPLE_METADATA.values())[0]:
        conditions = set(meta.get('condition', 'unknown') for meta in SAMPLE_METADATA.values())
        print(f"  Conditions: {', '.join(sorted(conditions))}")
else:
    print(f"  WARNING: No samples found in {RAW_DATA_DIR}")
print(f"=" * 80)

# 경로 변수 (config.yaml에서 로드) — 두 가지 키명 모두 지원
STAR_INDEX = config.get("star_index", config.get("STAR_INDEX", ""))
ANNOTATION_GTF = config.get("annotation_gtf", config.get("genes_gtf", config.get("ANNOTATION_GTF", "")))


# GEO 제출용 bundle 설정 (docs/user/GEO_DRYLAB_BUNDLE_GUIDE.md)
GEO_BUNDLE_CFG = config.get("geo_bundle") or {}
if USE_STANDARD:
    GEO_BUNDLE_DIR = f"{PROJECT_DIR}/geo_submission"
    GEO_BUNDLE_FLAG = f"{GEO_BUNDLE_DIR}/.geo_bundle_v{int(GEO_BUNDLE_CFG.get('version', 1))}.done"


# --- 2. 파이프라인의 최종 목표 정의 (Rule all) ---
# QC 리포트 생성 여부에 따라 최종 목표 설정
def get_all_targets():
    """파이프라인 최종 목표 파일 목록 반환"""
    if USE_STANDARD:
        # 표준 구조: 샘플별 manifest + 프로젝트 요약
        targets = []
        for sample in SAMPLES:
            # 각 샘플의 manifest
            targets.append(f"{PROJECT_DIR}/{sample}/rna-seq/final_outputs/manifest.json")
        
        # 프로젝트 전체 요약
        targets.append(f"{COUNTS_DIR}/counts_matrix.txt")
        targets.append(f"{COUNTS_DIR}/counts_matrix_clean.csv")
        
        if config.get("generate_multiqc", True):
            targets.append(f"{RESULTS_DIR}/multiqc_report.html")

        if config.get("generate_qc_report", True):
            targets.append(f"{RESULTS_DIR}/{config.get('qc_report_filename', 'qc_report.html')}")

        targets.append(f"{RESULTS_DIR}/pipeline_qc_evaluation.txt")

        if config.get('fastqc_evaluation', {}).get('enabled', True):
            targets.append(f"{QC_DIR}/{config.get('fastqc_evaluation', {}).get('evaluation_report', 'fastqc_evaluation.txt')}")

        # Methods section (always generated)
        targets.append(f"{RESULTS_DIR}/methods_section.md")

        # GEO 제출용 dry-lab bundle (opt-in: geo_bundle.enabled: true)
        # 미설정 프로젝트도 `snakemake ... geo_bundle` 로 단독 실행 가능
        if GEO_BUNDLE_CFG.get("enabled", False):
            targets.append(GEO_BUNDLE_FLAG)

        # Google Drive 업로드 (project_summary만 rclone copy — 기존 파일 삭제 없음)
        # upload.gdrive: false로 프로젝트별로 끌 수 있음 (기본값 true)
        if config.get("upload", {}).get("gdrive", True):
            targets.append(f"{PROJECT_DIR}/.gdrive_upload_done.flag")

        return targets
    else:
        # Legacy 구조
        targets = []
        # Raw FastQC
        targets.extend(expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.html", sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1]))

        # FastQC auto-evaluation
        if config.get('fastqc_evaluation', {}).get('enabled', True):
            targets.append(f"{QC_DIR}/{config.get('fastqc_evaluation', {}).get('evaluation_report', 'fastqc_evaluation.txt')}")

        # Trimmed reads
        targets.extend(expand(f"{TRIMMED_DIR}/{{sample}}_{{read}}.fastq.gz", sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1]))

        # Aligned BAM files
        targets.extend(expand(f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam", sample=SAMPLES))

        # Count matrices
        targets.append(f"{COUNTS_DIR}/counts_matrix.txt")
        targets.append(f"{COUNTS_DIR}/counts_matrix_clean.csv")

        # MultiQC report
        if config.get("generate_multiqc", True):
            targets.append(f"{RESULTS_DIR}/multiqc_report.html")

        # QC report
        if config.get("generate_qc_report", True):
            targets.append(f"{RESULTS_DIR}/{config.get('qc_report_filename', 'qc_report.html')}")

        # Methods section (always generated)
        targets.append(f"{RESULTS_DIR}/methods_section.md")

        return targets

rule all:
    input:
        get_all_targets()


rule fastqc_raw:
    input:
        get_raw_fastq_by_read
    output:
        html=f"{QC_DIR}/{{sample}}_{{read}}_fastqc.html",
        zip=f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip"
    log:
        f"{LOGS_DIR}/fastqc/{{sample}}_{{read}}_raw.log"
    threads: config.get("fastqc_threads", 2)
    shell:
        f"""
        fastqc {{input}} -o {QC_DIR}/ > {{log}} 2>&1
        stem=$(basename {{input}} .fastq.gz); stem=$(basename $stem .fastq); stem=$(basename $stem .fq.gz); stem=$(basename $stem .fq)
        [ "{QC_DIR}/${{{{stem}}}}_fastqc.html" != "{{output.html}}" ] && mv {QC_DIR}/${{{{stem}}}}_fastqc.html {{output.html}} || true
        [ "{QC_DIR}/${{{{stem}}}}_fastqc.zip"  != "{{output.zip}}"  ] && mv {QC_DIR}/${{{{stem}}}}_fastqc.zip  {{output.zip}}  || true
        """


# --- 3-1. FastQC 결과 자동 평가 (Raw 데이터) ---
rule evaluate_fastqc_raw:
    input:
        fastqc_zips=expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1])
    output:
        report=f"{QC_DIR}/{config.get('fastqc_evaluation', {}).get('evaluation_report', 'fastqc_evaluation.txt')}",
        json=f"{QC_DIR}/{config.get('fastqc_evaluation', {}).get('evaluation_json', 'fastqc_evaluation.json')}"
    params:
        qc_dir=QC_DIR,
        config_params=config.get('fastqc_evaluation', {})
    log:
        f"{LOGS_DIR}/fastqc/evaluate_raw.log"
    run:
        import json, tempfile, os
        config_file = tempfile.NamedTemporaryFile(
            mode='w', suffix='.json', delete=False
        )
        json.dump(params.config_params, config_file)
        config_file.close()
        shell(
            f"python3 src/qc/evaluate_fastqc.py "
            f"{params.qc_dir} "
            f"-o {{output.report}} "
            f"--json {{output.json}} "
            f"--config {config_file.name} "
            f"> {{log}} 2>&1"
        )
        os.unlink(config_file.name)


# --- 4. 어댑터 제거 (cutadapt) 규칙 ---
if IS_PAIRED:
    rule cutadapt:
        input:
            r1=get_raw_fastq_r1,
            r2=get_raw_fastq_r2
        output:
            r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz",
            r2=f"{TRIMMED_DIR}/{{sample}}_2.fastq.gz"
        log:
            f"{LOGS_DIR}/cutadapt/{{sample}}.log"
        threads: config.get("cutadapt_threads", 4)
        shell:
            """
            cutadapt -a {config[adapter_r1]} \
                     -A {config[adapter_r2]} \
                     --minimum-length {config[min_read_length]} \
                     --quality-cutoff {config[quality_cutoff]} \
                     --cores={threads} \
                     -o {output.r1} -p {output.r2} \
                     {input.r1} {input.r2} > {log} 2>&1
            """
else:
    rule cutadapt:
        input:
            r1=get_raw_fastq_r1
        output:
            r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz"
        log:
            f"{LOGS_DIR}/cutadapt/{{sample}}.log"
        threads: config.get("cutadapt_threads", 4)
        shell:
            """
            cutadapt -a {config[adapter_r1]} \
                     --minimum-length {config[min_read_length]} \
                     --quality-cutoff {config[quality_cutoff]} \
                     --cores={threads} \
                     -o {output.r1} \
                     {input.r1} > {log} 2>&1
            """

# --- 5. STAR 정렬 규칙 ---
if IS_PAIRED:
    rule star_align:
        input:
            r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz",
            r2=f"{TRIMMED_DIR}/{{sample}}_2.fastq.gz"
        output:
            bam=f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam",
            log_final=f"{ALIGNED_DIR}/{{sample}}/Log.final.out"
        log:
            f"{LOGS_DIR}/star/{{sample}}.log"
        threads: config["star_threads"]
        resources:
            mem_gb=config.get("star_memory_gb", 35)  # Memory limit per STAR job (GB)
        params:
            out_prefix=lambda wildcards: f"{ALIGNED_DIR}/{wildcards.sample}/",
            extra=config.get("star_params", ""),
        shell:
            """
            STAR --runThreadN {threads} \
                 --genomeDir {STAR_INDEX} \
                 --readFilesIn {input.r1} {input.r2} \
                 --readFilesCommand zcat \
                 --outFileNamePrefix {params.out_prefix} \
                 --outSAMtype BAM SortedByCoordinate \
                 --limitBAMsortRAM {config[star_sort_memory_bytes]} \
                 --outBAMsortingThreadN {threads} \
                 {params.extra} > {log} 2>&1
            """
else:
    rule star_align:
        input:
            r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz"
        output:
            bam=f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam",
            log_final=f"{ALIGNED_DIR}/{{sample}}/Log.final.out"
        log:
            f"{LOGS_DIR}/star/{{sample}}.log"
        threads: config["star_threads"]
        resources:
            mem_gb=config.get("star_memory_gb", 35)  # Memory limit per STAR job (GB)
        params:
            out_prefix=lambda wildcards: f"{ALIGNED_DIR}/{wildcards.sample}/",
            extra=config.get("star_params", ""),
        shell:
            """
            STAR --runThreadN {threads} \
                 --genomeDir {STAR_INDEX} \
                 --readFilesIn {input.r1} \
                 --readFilesCommand zcat \
                 --outFileNamePrefix {params.out_prefix} \
                 --outSAMtype BAM SortedByCoordinate \
                 --limitBAMsortRAM {config[star_sort_memory_bytes]} \
                 --outBAMsortingThreadN {threads} \
                 {params.extra} > {log} 2>&1
            """

# --- 5-1. 중복 read 지표 (Picard MarkDuplicates) ---
# 라이브러리 복잡도 확인용 참고 지표. 중복을 표시한 BAM 은 바로 지우고 (temp) 지표 파일만 남긴다.
# 표준 구조는 final_outputs 의 BAM 을 읽는다 (intermediate BAM 을 지운 과거 프로젝트도 다시 계산 가능).
rule picard_markdup:
    input:
        bam=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam" if USE_STANDARD else f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam"
    output:
        metrics=f"{PICARD_DIR}/{{sample}}.markdup_metrics.txt",
        bam=temp(f"{PICARD_DIR}/{{sample}}.markdup.tmp.bam")
    log:
        f"{LOGS_DIR}/picard/{{sample}}_markdup.log"
    threads: 2
    resources:
        mem_gb=int(DUP_QC_CFG.get("java_mem_gb", 8)) + 2
    params:
        java_mem=int(DUP_QC_CFG.get("java_mem_gb", 8)),
        pixel=int(DUP_QC_CFG.get("optical_pixel_distance", 2500)),
        tmp_dir=f"{PICARD_DIR}/tmp_{{sample}}"
    shell:
        """
        mkdir -p {params.tmp_dir}
        picard -Xmx{params.java_mem}g MarkDuplicates \
            -I {input.bam} \
            -O {output.bam} \
            -M {output.metrics} \
            --ASSUME_SORT_ORDER coordinate \
            --REMOVE_DUPLICATES false \
            --OPTICAL_DUPLICATE_PIXEL_DISTANCE {params.pixel} \
            --VALIDATION_STRINGENCY SILENT \
            --TMP_DIR {params.tmp_dir} > {log} 2>&1
        rm -rf {params.tmp_dir}
        """

# --- 6. 유전자 발현량 계산 (featureCounts) 규칙 ---
rule featurecounts_quant:
    input:
        bams=expand(f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam", sample=SAMPLES)
    output:
        counts=f"{COUNTS_DIR}/counts_matrix.txt",
        summary=f"{COUNTS_DIR}/counts_matrix.txt.summary"
    params:
        paired_flag="-p" if IS_PAIRED else "",
        extra=config.get("featurecounts_params") or ("--countReadPairs -B -C" if IS_PAIRED else "")
    log:
        f"{LOGS_DIR}/featurecounts.log"
    threads: config["featurecounts_threads"]
    shell:
        f"""
        featureCounts -T {{threads}} {{params.paired_flag}} {{params.extra}} \
                      -t {{config[feature_type]}} \
                      -g {{config[attribute_type]}} \
                      -s {{config[strandedness]}} \
                      -a {ANNOTATION_GTF} \
                      -o {{output.counts}} \
                      {{input.bams}} > {{log}} 2>&1
        """

# --- 6-1. Count matrix 변환 (DE 분석용) ---
rule convert_counts_matrix:
    input:
        f"{COUNTS_DIR}/counts_matrix.txt"
    output:
        f"{COUNTS_DIR}/counts_matrix_clean.csv"
    log:
        f"{LOGS_DIR}/convert_counts.log"
    shell:
        """
        python3 src/quantification/convert_counts_matrix.py {input} {output} > {log} 2>&1
        """

# --- 7. MultiQC 리포트 생성 규칙 ---
rule multiqc:
    input:
        # FastQC results
        fastqc_raw=expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1]),
        # Cutadapt logs
        cutadapt_logs=expand(f"{LOGS_DIR}/cutadapt/{{sample}}.log", sample=SAMPLES),
        # STAR logs
        star_logs=expand(f"{ALIGNED_DIR}/{{sample}}/Log.final.out", sample=SAMPLES),
        # featureCounts summary
        fc_summary=f"{COUNTS_DIR}/counts_matrix.txt.summary",
        # Picard MarkDuplicates metrics (QC_DIR/picard — MultiQC 가 함께 읽는다)
        dup_metrics=expand(f"{PICARD_DIR}/{{sample}}.markdup_metrics.txt", sample=SAMPLES) if DUP_QC_ENABLED else []
    output:
        f"{RESULTS_DIR}/multiqc_report.html"
    params:
        results_dir=RESULTS_DIR,
        qc_dir=QC_DIR,
        logs_dir=LOGS_DIR,
        aligned_dir=ALIGNED_DIR,
        counts_dir=COUNTS_DIR
    log:
        f"{LOGS_DIR}/multiqc.log"
    shell:
        """
        multiqc {params.qc_dir} {params.logs_dir} {params.aligned_dir} {params.counts_dir} \
            -o {params.results_dir} \
            -n multiqc_report.html \
            --force \
            --title "RNA-seq QC Report" \
            --comment "Comprehensive quality control report for RNA-seq analysis" \
            > {log} 2>&1
        """

# --- 8. QC 리포트 생성 규칙 ---
rule generate_qc_report:
    input:
        counts=f"{COUNTS_DIR}/counts_matrix.txt",
        counts_summary=f"{COUNTS_DIR}/counts_matrix.txt.summary",
        cutadapt_logs=expand(f"{LOGS_DIR}/cutadapt/{{sample}}.log", sample=SAMPLES),
        star_logs=expand(f"{ALIGNED_DIR}/{{sample}}/Log.final.out", sample=SAMPLES),
        pipeline_qc_json=f"{RESULTS_DIR}/pipeline_qc_evaluation.json"
    output:
        f"{RESULTS_DIR}/{config.get('qc_report_filename', 'qc_report.html')}"
    params:
        top_genes=config.get("qc_top_genes", 10),
        logs_dir=LOGS_DIR,
        results_dir=RESULTS_DIR,
        data_dir=DATA_DIR,
        trimmed_dir=TRIMMED_DIR,
        aligned_dir=ALIGNED_DIR,
        counts_dir=COUNTS_DIR,
        raw_files={s: {"r1": SAMPLE_METADATA[s].get("fastq_1", ""), "r2": SAMPLE_METADATA[s].get("fastq_2", "")} for s in SAMPLES} if SAMPLE_METADATA else {}
    log:
        f"{LOGS_DIR}/qc_report.log"
    script:
        "src/qc/generate_qc_report.py"


# --- 8-1. 파이프라인 종합 QC 평가 ---
rule evaluate_pipeline_qc:
    input:
        counts_summary=f"{COUNTS_DIR}/counts_matrix.txt.summary",
        cutadapt_logs=expand(f"{LOGS_DIR}/cutadapt/{{sample}}.log", sample=SAMPLES),
        star_logs=expand(f"{ALIGNED_DIR}/{{sample}}/Log.final.out", sample=SAMPLES),
        # duplication 참고 지표: FastQC (raw read) · Picard MarkDuplicates (BAM)
        fastqc_zips=expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1]),
        dup_metrics=expand(f"{PICARD_DIR}/{{sample}}.markdup_metrics.txt", sample=SAMPLES) if DUP_QC_ENABLED else []
    output:
        report=f"{RESULTS_DIR}/pipeline_qc_evaluation.txt",
        json=f"{RESULTS_DIR}/pipeline_qc_evaluation.json"
    params:
        samples=SAMPLES,
        logs_dir=LOGS_DIR,
        aligned_dir=ALIGNED_DIR,
        qc_dir=QC_DIR,
        picard_dir=PICARD_DIR if DUP_QC_ENABLED else "",
        qc_thresholds=config.get("qc_thresholds", {})
    log:
        f"{LOGS_DIR}/pipeline_qc_evaluation.log"
    script:
        "src/qc/evaluate_pipeline_qc.py"


# ========================================================================
# Phase 3: Standard Structure Rules
# ========================================================================

# --- 9. BAM Index 생성 (samtools index) ---
rule index_bam:
    input:
        bam=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam" if USE_STANDARD else f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam"
    output:
        bai=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam.bai" if USE_STANDARD else f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam.bai"
    log:
        f"{PROJECT_DIR}/{{sample}}/rna-seq/intermediate/logs/samtools_index.log" if USE_STANDARD else f"{LOGS_DIR}/samtools/{{sample}}_index.log"
    conda:
        "environment.yaml"
    shell:
        """
        samtools index {input.bam} > {log} 2>&1
        """


# --- 10. QC Summary 생성 (표준 구조 전용) ---
rule generate_qc_summary:
    input:
        star_log=f"{PROJECT_DIR}/{{sample}}/rna-seq/intermediate/logs/star_final.log" if USE_STANDARD else f"{ALIGNED_DIR}/{{sample}}/Log.final.out",
        fc_summary=f"{COUNTS_DIR}/counts_matrix.txt.summary",
        # 표준 구조에서는 BAM 복사를 기다림
        bam=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam" if USE_STANDARD else []
    output:
        qc_json=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/qc/qc_summary.json" if USE_STANDARD else f"{QC_DIR}/{{sample}}_qc_summary.json"
    params:
        sample_id="{sample}"
    log:
        f"{PROJECT_DIR}/{{sample}}/rna-seq/intermediate/logs/qc_summary.log" if USE_STANDARD else f"{LOGS_DIR}/qc/{{sample}}_summary.log"
    conda:
        "environment.yaml"
    shell:
        """
        mkdir -p $(dirname {output.qc_json})
        mkdir -p $(dirname {log})
        python3 scripts/standardization/generate_qc_summary.py \
            --sample-id {params.sample_id} \
            --star-log {input.star_log} \
            --featurecounts {input.fc_summary} \
            -o {output.qc_json} > {log} 2>&1
        """


# --- 11. Manifest 생성 (표준 구조 전용) ---
rule generate_manifest:
    input:
        bam=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam" if USE_STANDARD else f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam",
        bai=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam.bai" if USE_STANDARD else f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam.bai",
        qc_summary=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/qc/qc_summary.json" if USE_STANDARD else f"{QC_DIR}/{{sample}}_qc_summary.json"
    output:
        manifest=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/manifest.json" if USE_STANDARD else f"{RESULTS_DIR}/{{sample}}_manifest.json"
    params:
        sample_id="{sample}",
        sample_dir=f"{PROJECT_DIR}/{{sample}}/rna-seq" if USE_STANDARD else RESULTS_DIR,
        project_id=PROJECT_ID,
        pipeline_type=PIPELINE_TYPE,
        sample_metadata=lambda wildcards: json.dumps(SAMPLE_METADATA.get(wildcards.sample, {})) if USE_SAMPLE_SHEET else "{}"
    log:
        f"{PROJECT_DIR}/{{sample}}/rna-seq/intermediate/logs/manifest.log" if USE_STANDARD else f"{LOGS_DIR}/manifest/{{sample}}.log"
    conda:
        "environment.yaml"
    shell:
        """
        mkdir -p $(dirname {output.manifest})
        mkdir -p $(dirname {log})
        python3 scripts/standardization/generate_manifest.py \
            --sample-dir {params.sample_dir} \
            --sample-id {params.sample_id} \
            --project-id {params.project_id} \
            --pipeline-type {params.pipeline_type} \
            --sample-metadata '{params.sample_metadata}' > {log} 2>&1
        """


# --- 13. Methods Section (Markdown) ---
# Runs after QC evaluation and quantification complete.
# Output: {RESULTS_DIR}/methods_section.md
rule generate_methods_section:
    input:
        config_file = workflow.configfiles[0],
        qc_json     = f"{RESULTS_DIR}/pipeline_qc_evaluation.json",
        counts_done = f"{COUNTS_DIR}/counts_matrix_clean.csv",
    output:
        md = f"{RESULTS_DIR}/methods_section.md"
    params:
        pipeline_root = workflow.basedir,
    log:
        f"{LOGS_DIR}/generate_methods_section.log"
    conda:
        "environment.yaml"
    shell:
        """
        python3 scripts/utils/generate_methods.py \
            --config {input.config_file} \
            --output {output.md} \
            --pipeline-root {params.pipeline_root} \
            --qc-json {input.qc_json} \
            > {log} 2>&1
        """


# --- 13-b. GEO 제출용 dry-lab bundle (표준 구조 전용) ---
# Output: {PROJECT_DIR}/geo_submission/geo_bundle_<project_id>_v<N>/
# 완료 표시는 flag 파일로 한다: bundle 디렉토리를 output 으로 잡으면 재실행 시 Snakemake 가
# 디렉토리를 지우므로, LIMS 가 넣은 10_wetlab/ 까지 삭제될 수 있다.
# Raw FASTQ 전체를 스캔(MD5/SHA256/gzip/read count)하므로 수십 분 소요.
if USE_STANDARD:
    rule geo_bundle:
        input:
            counts  = f"{COUNTS_DIR}/counts_matrix.txt",
            summary = f"{COUNTS_DIR}/counts_matrix.txt.summary",
            qc_json = f"{RESULTS_DIR}/pipeline_qc_evaluation.json",
            multiqc = ([f"{RESULTS_DIR}/multiqc_report.html"] if config.get("generate_multiqc", True) else []),
        output:
            flag = touch(GEO_BUNDLE_FLAG)
        params:
            out_dir   = GEO_BUNDLE_DIR,
            version   = int(GEO_BUNDLE_CFG.get("version", 1)),
            prefix    = GEO_BUNDLE_CFG.get("sample_id_prefix", ""),
            crosswalk = GEO_BUNDLE_CFG.get("crosswalk", ""),
            extra     = GEO_BUNDLE_CFG.get("extra_args", ""),
            snapshot  = f"{GEO_BUNDLE_DIR}/.config_snapshot.yaml",
        threads: int(GEO_BUNDLE_CFG.get("threads", 4))  # --config 로 넘기면 str
        log:
            f"{LOGS_DIR}/geo_bundle.log"
        run:
            import shlex
            import yaml as _yaml
            # --configfile 병합 결과(실제 사용된 파라미터)를 snapshot 으로 넘긴다
            os.makedirs(params.out_dir, exist_ok=True)
            with open(params.snapshot, "w") as fh:
                _yaml.safe_dump(dict(config), fh, sort_keys=False, allow_unicode=True)
            opts = [f"--bundle-version {params.version}", f"--threads {threads}"]
            if params.prefix:
                opts.append(f"--sample-id-prefix {shlex.quote(params.prefix)}")
            if params.crosswalk:
                opts.append(f"--crosswalk {shlex.quote(params.crosswalk)}")
            for key, flag in (("instrument_model", "--instrument-model"), ("run_id", "--run-id"),
                              ("operator", "--operator"), ("contact", "--contact")):
                if GEO_BUNDLE_CFG.get(key):
                    opts.append(f"{flag} {shlex.quote(str(GEO_BUNDLE_CFG[key]))}")
            for item in GEO_BUNDLE_CFG.get("exclude", []) or []:
                opts.append(f"--exclude {shlex.quote(item)}")
            shell(
                f"python3 scripts/geo/export_drylab_bundle.py "
                f"--config {params.snapshot} --out-dir {params.out_dir} "
                f"{' '.join(opts)} {params.extra} > {log} 2>&1"
            )


# --- 11-b. Google Drive 업로드 (project_summary만) ---
# rclone copy 사용: 목적지 폴더의 기존 파일(예: DE_GO 3차 분석 결과)을 지우지 않고
# project_summary/ 서브폴더로 격리해서 올린다 (파일명 충돌 방지).
if USE_STANDARD:
    rule upload_to_gdrive:
        input:
            counts_matrix = f"{COUNTS_DIR}/counts_matrix_clean.csv",
            multiqc       = ([f"{RESULTS_DIR}/multiqc_report.html"] if config.get("generate_multiqc", True) else []),
            qc_report     = ([f"{RESULTS_DIR}/{config.get('qc_report_filename', 'qc_report.html')}"] if config.get("generate_qc_report", True) else []),
            methods       = f"{RESULTS_DIR}/methods_section.md",
        output:
            flag = touch(f"{PROJECT_DIR}/.gdrive_upload_done.flag")
        params:
            remote      = config.get("upload", {}).get("remote", "gd_pargilbong:"),
            dest_folder = config.get("upload", {}).get("dest_folder", "CMG_folder/Data/01_RNA-SEQ"),
            src_dir     = PROJECT_SUMMARY_DIR,
            project_id  = PROJECT_ID,
        log:
            f"{LOGS_DIR}/upload_to_gdrive.log"
        shell:
            """
            rclone copy {params.src_dir} {params.remote}{params.dest_folder}/{params.project_id}/project_summary \
                --log-level INFO > {log} 2>&1
            """


# --- 12. 표준 구조로 BAM 복사 (star_align 후처리) ---
if USE_STANDARD:
    rule copy_bam_to_standard:
        input:
            bam=f"{ALIGNED_DIR}/{{sample}}/Aligned.sortedByCoord.out.bam",
            log_final=f"{ALIGNED_DIR}/{{sample}}/Log.final.out"
        output:
            bam=f"{PROJECT_DIR}/{{sample}}/rna-seq/final_outputs/bam/aligned.sorted.bam",
            log_final=f"{PROJECT_DIR}/{{sample}}/rna-seq/intermediate/logs/star_final.log"
        log:
            f"{PROJECT_DIR}/{{sample}}/rna-seq/intermediate/logs/copy_bam.log"
        shell:
            """
            mkdir -p $(dirname {output.bam})
            mkdir -p $(dirname {output.log_final})
            mkdir -p $(dirname {log})
            cp {input.bam} {output.bam} > {log} 2>&1
            cp {input.log_final} {output.log_final} >> {log} 2>&1
            """
