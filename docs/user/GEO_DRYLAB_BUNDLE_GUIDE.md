# GEO 제출용 Dry-lab Bundle 생성 가이드

분석이 끝난 프로젝트에서 GEO 제출 담당자에게 넘길 `20_drylab/` bundle을 생성합니다.
계약(필드 정의, 인수 기준)은 [`docs/developer/GEO_submission_upstream_data_request.md`](../developer/GEO_submission_upstream_data_request.md) 6장을 따릅니다.

> `10_wetlab/` (samples/libraries/protocols/ethics)은 NGS QC LIMS 담당이므로 이 스크립트가 만들지 않습니다.
> LIMS 파일을 같은 bundle의 `10_wetlab/`에 넣은 뒤 스크립트를 다시 실행하면 `bundle_manifest.json` / `SHA256SUMS`에 함께 포함됩니다
> (이미 `20_drylab/`이 있으므로 `--force` 필요 — FASTQ 스캔 결과는 캐시를 재사용).

## 실행

결과는 2차 분석 결과 디렉토리 안에 생성됩니다:

    <results_dir>/geo_submission/geo_bundle_<project_id>_v<N>/
    예) /media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-04-pym-mouse-rna/geo_submission/geo_bundle_2026-04-pym-mouse-rna_v1/

### 방법 1: Snakemake (권장)

`geo_bundle` rule 은 기본 `all` 에 포함되지 않으므로 target 이름으로 실행합니다. 분석 완료 프로젝트는 upstream 재실행 없이 이 job 만 돕니다 (먼저 `-n` 으로 확인).

```bash
snakemake -n --configfile config/projects/2026-04-pym-mouse-rna.yaml --cores 8 geo_bundle   # dry-run
snakemake    --configfile config/projects/2026-04-pym-mouse-rna.yaml --cores 8 geo_bundle \
    --config 'geo_bundle={"sample_id_prefix":"PYM_","threads":6}'
```

신규 프로젝트에서 분석 완료 시 자동 생성하려면 project config 에 추가합니다 (모든 key 선택):

```yaml
geo_bundle:
  enabled: true                 # rule all 에 포함
  version: 1                    # 수정 납품 시 증가 (immutable)
  sample_id_prefix: "PYM_"
  crosswalk: config/geo/<id>_crosswalk.tsv
  instrument_model: "Illumina NovaSeq 6000"
  run_id: ""
  operator: ""
  contact: ""
  exclude: ["Vehicle_3:failed QC"]
  threads: 4
  extra_args: ""                # 예: "--no-tpm"
```

- 완료 표시: `geo_submission/.geo_bundle_v<N>.done`, 로그: `<logs_dir>/geo_bundle.log`
- Bundle 디렉토리 자체는 Snakemake output 이 아니므로 재실행해도 LIMS 가 넣은 `10_wetlab/` 이 지워지지 않습니다.
- 병합된 config(`--configfile` + `--config`)가 `geo_submission/.config_snapshot.yaml` 로 저장되어 스크립트에 전달되고, `20_drylab/parameters/pipeline_config.yaml` 로 복사됩니다.

### 방법 2: 스크립트 직접 실행

```bash
python3 scripts/geo/export_drylab_bundle.py \
  --config config/projects/2026-04-pym-mouse-rna.yaml \
  --sample-id-prefix PYM_ \
  --threads 6            # --out-dir 생략 시 <results_dir>/geo_submission
```

### 공통

- Raw FASTQ는 복사하지 않습니다. `fastq_manifest.tsv:relative_path`는 config의 `data_dir` 기준(`--raw-root`로 변경 가능)
- FASTQ 전체를 1회 streaming하며 MD5/SHA256, gzip CRC 검증, read count를 계산합니다 (PYM 52 GB, 6 threads 기준 약 20분).
  결과는 `geo_submission/.geo_fastq_scan_cache_<project_id>.json`에 캐시되어 재실행 시 재사용됩니다 (파일 크기/mtime이 같을 때).
- 종료 코드: 자동 검증 실패가 하나라도 있으면 `1` (Snakemake job 도 실패). 결과는 `20_drylab/validation_report.txt`
- export 전에 파이프라인 변경사항을 commit 하세요. 아니면 `analysis_manifest.yaml` 의 version 이 `<commit>-dirty` 로 기록됩니다.

## 주요 옵션

| 옵션 | 설명 |
|---|---|
| `--sample-id-prefix PYM_` | `sample_id`/`library_id` = prefix + pipeline sample ID. `library_name`은 pipeline sample ID 그대로 (= counts matrix column) |
| `--crosswalk FILE.tsv` | ID를 직접 지정. columns: `pipeline_sample_id`, `sample_id`, `library_id`, `library_name` (+ 선택 `fastq_r1`, `fastq_r2`, `run_id`, `lane`) |
| `--instrument-model "Illumina NovaSeq 6000"` | `fastq_manifest.tsv:instrument_model` |
| `--run-id RUN` | 공통 run ID (`pair_group`에 포함됨) |
| `--exclude SAMPLE:REASON` | 제출 제외 (`include=false`, 사유 필수). matrix에서도 제외됨. 반복 가능 |
| `--operator`, `--contact` | `analysis_manifest.yaml` / `bundle_manifest.json`에 기록 |
| `--bundle-version N --changelog "..."` | 수정 납품 시 새 버전 + `CHANGELOG.md` 기록 (bundle은 immutable) |
| `--no-tpm` | `processed/tpm.tsv` 생략 |

LIMS가 다른 `library_name`을 쓰는 경우 crosswalk의 `library_name`을 LIMS 값과 맞추면 counts/TPM matrix column도 그 이름으로 생성됩니다.
Sample sheet가 trimmed FASTQ를 가리키는 프로젝트(예: `2025-12-hiy-mouse-rna`)는 crosswalk의 `fastq_r1`/`fastq_r2`로 raw FASTQ 경로를 지정하세요 (manifest `notes`에 경고가 남습니다).

## 생성 파일과 출처

| 파일 | 계약 | 출처 |
|---|---|---|
| `fastq_manifest.tsv`, `raw_files.md5` | P0 | sample sheet FASTQ 경로 + 실제 파일 스캔 |
| `analysis_manifest.yaml` | P0 | project config, git commit, STAR `Log.out`, featureCounts header, cutadapt log (실제 실행 버전) |
| `processed/counts.tsv` | P0 | `project_summary/counts/counts_matrix.txt` (column → `library_name`), gene_name/biotype는 GTF |
| `processed/processed_files.tsv`, `processed_files.md5` | P0 | 생성된 processed 파일 |
| `README.md`, `bundle_manifest.json`, `SHA256SUMS` | P0 | 자동 생성 |
| `qc/sample_qc.tsv` | P1 | cutadapt log, STAR `Log.final.out`, FastQC zip, featureCounts summary, `pipeline_qc_evaluation.json` |
| `qc/multiqc.html` | P1 | `project_summary/multiqc_report.html` |
| `processed/tpm.tsv` | P1 | counts + featureCounts gene length |
| `processed/features.tsv` | P1 | GTF gene records |
| `software_versions.tsv` | P1 | 로그에서 추출, 없으면 `environment.yaml` |
| `id_crosswalk.tsv`, `parameters/pipeline_config.yaml`, `validation_report.txt` | 부가 | — |

## 파이프라인이 채울 수 없는 항목

- `rrna_rate`: 파이프라인에서 계산하지 않음 (빈 값, optional)
- `instrument_model`, `run_id`, `lane`: LIMS 정보 — 옵션/crosswalk로 입력하지 않으면 빈 값 (optional)
- `container_image`/`container_digest`: conda 환경 사용 → `NOT_APPLICABLE`
- QC FAIL sample은 자동 제외하지 않고 `outlier_flag=true` + `known_issues`에 기록합니다. 제외 여부는 PI가 결정 후 `--exclude`로 반영하세요.
