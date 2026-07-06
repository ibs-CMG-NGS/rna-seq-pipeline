# STAR 파라미터 config 키 추가 계획

## 배경

현재 `star_align` rule은 `--runThreadN`, `--limitBAMsortRAM` 외의 alignment 필터 파라미터를
STAR 기본값으로 실행한다. `star_params` config 키가 정의되어 있지 않아 조절 불가능한 상태.

## 작업 내용

### 1. Snakefile — `star_align` rule 수정

`/home/ngs/ngs-pipeline/rna-seq-pipeline/Snakefile` 약 488~498줄

현재:
```python
    shell:
        """
        STAR --runThreadN {threads} \
             --genomeDir {STAR_INDEX} \
             --readFilesIn {input.r1} {input.r2} \
             --readFilesCommand zcat \
             --outFileNamePrefix {params.out_prefix} \
             --outSAMtype BAM SortedByCoordinate \
             --limitBAMsortRAM {config[star_sort_memory_bytes]} \
             --outBAMsortingThreadN {threads} > {log} 2>&1
        """
```

변경 후:
```python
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
```

- `star_params` 키가 없으면 `""` (빈 문자열) → STAR 기본값으로 실행
- 기존 config 파일 수정 불필요 (하위 호환)

### 2. config/config.yaml 템플릿 추가

`/home/ngs/ngs-pipeline/rna-seq-pipeline/config/config.yaml` `star_sort_memory_bytes` 아래에 추가:

```yaml
# STAR alignment filter parameters (optional)
# 미설정 시 STAR 기본값으로 실행 (하위 호환)
# 기본값: --outFilterMultimapNmax 10, --outFilterMismatchNmax 10
# cross-species 메타 분석 시 데이터셋 간 통일 권장
# star_params: "--outFilterMultimapNmax 20 --outFilterMismatchNmax 10 --outFilterMismatchNoverReadLmax 0.04"
star_params: ""
```

## 주의사항

- 파이프라인 실행 중 Snakefile 수정 시 DAG 재계산 위험 → **실행 중인 잡 없을 때 작업**
- 이미 alignment 완료된 샘플은 checkpoint로 skip되므로 재실행 불필요
- `prepare_geo_dataset.py`의 `write_config`에도 `star_params: ""` 추가 고려
