# Single-end RNA-seq 지원 계획

## 배경

GSE234052 (mouse bulk RNA-seq, 16개 SRR)는 single-end 데이터셋이며 추가로 lane-split 구조
(GSM당 2~4 SRR)를 가짐. 현재 파이프라인은 paired-end 전용이라 처리 불가.

## 수정이 필요한 rule 목록

파이프라인 상단에 `IS_PAIRED = config.get("layout", "paired") != "single"` 플래그를 추가하고,
아래 각 rule을 조건 분기로 수정.

### 1. Snakefile 상단 — 플래그 추가

`/home/ngs/ngs-pipeline/rna-seq-pipeline/Snakefile` 약 120번째 줄 (`USE_SAMPLE_SHEET` 선언 위)에 추가:

```python
IS_PAIRED = config.get("layout", "paired") != "single"
```

### 2. `fastqc_raw` rule (약 400번째 줄)

현재:
```python
expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=[1, 2])
```

변경 후:
```python
expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip", sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1])
```

### 3. `evaluate_fastqc_raw` rule

현재 `read=[1, 2]` → SE 시 `read=[1]` (위와 동일)

### 4. `cutadapt` rule (약 451번째 줄)

현재:
```python
rule cutadapt:
    input:
        r1=get_raw_fastq_r1,
        r2=get_raw_fastq_r2
    output:
        r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz",
        r2=f"{TRIMMED_DIR}/{{sample}}_2.fastq.gz"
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
```

변경 후: PE/SE 분리 rule 선언 (Snakemake는 rule 내 조건 분기 불가)

```python
if IS_PAIRED:
    rule cutadapt:
        input:  r1=get_raw_fastq_r1, r2=get_raw_fastq_r2
        output: r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz",
                r2=f"{TRIMMED_DIR}/{{sample}}_2.fastq.gz"
        shell:
            """
            cutadapt -a {config[adapter_r1]} -A {config[adapter_r2]} \
                     --minimum-length {config[min_read_length]} \
                     --quality-cutoff {config[quality_cutoff]} \
                     --cores={threads} \
                     -o {output.r1} -p {output.r2} \
                     {input.r1} {input.r2} > {log} 2>&1
            """
else:
    rule cutadapt:
        input:  r1=get_raw_fastq_r1
        output: r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz"
        shell:
            """
            cutadapt -a {config[adapter_r1]} \
                     --minimum-length {config[min_read_length]} \
                     --quality-cutoff {config[quality_cutoff]} \
                     --cores={threads} \
                     -o {output.r1} \
                     {input.r1} > {log} 2>&1
            """
```

### 5. `star_align` rule (약 473번째 줄)

```python
if IS_PAIRED:
    rule star_align:
        input: r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz",
               r2=f"{TRIMMED_DIR}/{{sample}}_2.fastq.gz"
        shell: "STAR ... --readFilesIn {input.r1} {input.r2} ..."
else:
    rule star_align:
        input: r1=f"{TRIMMED_DIR}/{{sample}}_1.fastq.gz"
        shell: "STAR ... --readFilesIn {input.r1} ..."
```

### 6. `featurecounts_quant` rule (약 499번째 줄)

SE에서는 `-p` flag 제거:

```python
featureCounts -T {threads} {"" if IS_PAIRED else ""} \   # -p 제거
```

현재 shell 커맨드의 `-p` 를:
```python
f"-p" if IS_PAIRED else ""
```

### 7. `multiqc` rule

```python
fastqc_raw=expand(f"{QC_DIR}/{{sample}}_{{read}}_fastqc.zip",
                  sample=SAMPLES, read=[1, 2] if IS_PAIRED else [1]),
```

## 작업 순서

1. **실행 중인 파이프라인 모두 완료 후** 작업 (DAG 재계산 방지)
2. 변경사항 적용 후 GSE234052를 dry-run으로 검증
3. 기존 PE 데이터셋(GSE104036 등)에도 `layout: paired` 가 config에 명시되어 있으므로 하위 호환 유지
4. GSE234052는 lane-split도 있으므로 `merge_lanes.py`로 사전 병합 후 파이프라인 투입

## GSE234052 lane-split 현황

| GSM | 조건 | SRR 수 |
|---|---|---|
| GSM7442829 | IPSI_24h | 4 |
| GSM7442828 | Contra_24h | 4 |
| GSM7442827 | IPSI_12h | 2 |
| GSM7442826 | Contra_12h | 2 |
| GSM7442825 | IPSI_1h | 2 |
| GSM7442823 | Contra_1h | 2 |

`merge_lanes.py`는 SE도 지원 (`--layout single` 추가 예정), 단 파일명 패턴에서 `_2.fastq.gz`가 없을 경우 R2 검색을 건너뛰는 로직 추가 필요.

## 주의사항

- 파이프라인 실행 중 Snakefile 수정 금지
- if/else 블록으로 rule을 분리하는 방식은 Snakemake 공식 지원 패턴
- SE 데이터 strandedness는 RSeQC로 별도 확인 필요 (PE보다 추론이 더 중요함)
