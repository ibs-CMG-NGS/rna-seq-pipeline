# 기존 프로젝트 featureCounts 재계산 롤아웃 계획

## 배경

`docs/dev/plan_featurecounts_countreadpairs.md`에서 수정한 `--countReadPairs` 버그
(read 단위로 집계되어 카운트가 ~2배 부풀려지던 문제)는 이 파이프라인으로 생성된 **모든 과거
RNA-seq 프로젝트**의 `counts_matrix.txt`에 동일하게 적용된다. 이 문서는 이미 분석 완료된
프로젝트들을 어떻게, 어떤 순서로 재계산할지 정리한 실행 계획이다.

## 재분석 필요성 검증 (완료)

`2026-06-hiy-human-rna` 프로젝트의 `Acute_1D_vs_Cont` 비교(Cont_1, Cont_2 vs D1_1, D1_3;
Cont_1은 rRNA 오염 FAIL 샘플)로 원본 카운트 vs `--countReadPairs` 보정 카운트를 각각
DESeq2(`~ group`)로 돌려 비교했다.

| 지표 | 결과 |
|---|---|
| Size factor 차이 | 거의 없음 (예: Cont_1 0.6283 → 0.6242) |
| log2FoldChange 상관계수 | Pearson 0.995 / Spearman 0.993 |
| 유의 유전자(padj<0.05, \|log2FC\|>1) 겹침 | Jaccard 0.858 (원본 1264개 중 1110개 유지) |

**결론**: DESeq2의 size-factor normalization이 read-vs-fragment 부풀림(샘플별 대략 균일한
배율)을 대부분 흡수한다. 강한 신호를 가진 유전자의 fold-change/방향성은 사실상 보존되고,
padj≈0.05 경계 근처의 유전자만 이쪽저쪽으로 넘나든다(원본에서만 유의했던 154개는
padj 중앙값 0.026→0.072로 경계를 살짝 넘어감, 그 반대도 30개).

**따라서**:
- STAR 재정렬은 불필요 — 버그는 featureCounts 단계에만 있음, 기존 BAM 재사용
- 상위 유의 유전자·핵심 결론은 재분석 없이 신뢰 가능
- 그러나 GO/GSEA에 들어가는 최종 유의 유전자 목록은 경계 근처 유전자가 바뀔 수 있으므로,
  **모든 완료 프로젝트의 featureCounts를 `--countReadPairs`로 재계산**하는 쪽을 원칙으로 한다

## 재계산 방법 — Snakemake 재사용 (ad-hoc 스크립트 아님)

기존 BAM(`star_align`, `cutadapt` 출력)을 그대로 두고, `featurecounts_quant` 룰과 그
하위(카운트 변환, QC 재평가, methods_section, MultiQC)만 다시 실행한다. Snakemake가 이미
있는 출력을 재사용할지 여부는 로컬 `.snakemake/metadata`에 실행 이력이 있는지에 따라
두 가지로 갈린다.

### Case A — 이 서버에서 이 Snakemake 레포로 직접 실행된 이력이 있음

`.snakemake/metadata`에 해당 프로젝트의 `counts_matrix.txt` 등 output 경로가 기록되어
있으면, Snakefile 코드가 바뀐 것을 Snakemake가 스스로 감지해서 다음 실행 시
`featurecounts_quant`부터 자동으로 재생성한다. `star_align`/`cutadapt`는 코드도 안 바뀌고
출력도 있으니 건드리지 않는다.

```bash
snakemake --configfile <project_config.yaml> --cores N --forcerun featurecounts_quant
# (자동 감지가 되면 --forcerun 없이도 동일하게 동작하지만, 확실히 하려면 붙여도 무해함)
```

### Case B — 로컬 실행 이력 없음 (다른 서버에서 이관되었거나, 이 파이프라인 밖에서 실행됨)

이 레포에 project config가 없는 경우가 대부분이므로, 아래 순서로 재구성 후 동일하게
`--forcerun featurecounts_quant`로 실행한다.

1. `project_summary/methods_section.md`(있는 경우)에서 원래 사용된 파라미터
   (feature_type, attribute_type, strandedness, adapter 등) 확인
2. `genome_dir`/`annotation_gtf`/`star_index`를 **이 서버에서 실제로 접근 가능한 경로**로
   치환 (원본이 다른 서버 경로를 가리키고 있으므로) — STAR는 재실행되지 않으므로 이 경로는
   featureCounts의 `-a` GTF 인자에만 실질적으로 영향을 준다
3. `results_dir`을 기존 산출물 경로로 직접 지정 (`base_results_dir`+`project_id` 조합이
   아니라 `results_dir`을 명시해서 기존 디렉토리를 그대로 가리키게 함)
4. `config/projects/<project>.yaml`로 저장 후 `--forcerun featurecounts_quant`

## 프로젝트 인벤토리 (ATAC-seq, `*_rescue_test` 워크스페이스, 미실행 프로젝트 제외)

### Case A (8건) — config 위치 확인됨, 자동 감지 가능

| 프로젝트 | Config 위치 |
|---|---|
| GSE104036-stroke-mouse | `00_RAWDATA/geo_downloads/rna_pipeline_ready/GSE104036-stroke-mouse/config_GSE104036-stroke-mouse.yaml` |
| GSE142445-stroke-timecourse-mouse | `00_RAWDATA/geo_downloads/rna_pipeline_ready/{GSE}/config_{GSE}.yaml` (동일 패턴) |
| GSE155610-spinalcord-stim-rat | 〃 |
| GSE173544-stroke-mouse | 〃 |
| GSE205486-spinalcord-mouse | 〃 |
| GSE234052-stroke-pericyte-mouse | 〃 |
| GSE286075-astrocyte-ribotag | 〃 |
| GSE326470-motorcortex-sci-rat | 〃 |

### Case B (10건) — config 재구성 필요

| 프로젝트 | 근거 (genome path 등) | 비고 |
|---|---|---|
| 2026-06-hiy-human-rna | `/data_3tb/shared/...` (다른 서버) | **15개 샘플 fragment 재계산 이미 완료** (`2026-06-hiy-human-rna_rescue_test/case0_baseline_recount/`) — Snakemake로 정식 반영만 남음 |
| 2026-03-hiy-human-rna | `/data_3tb/shared/...` (같은 다른 서버) | |
| mouse-h2o2-astrocyte-2026-GRCm39 | `/data_3tb/shared/...` (같은 다른 서버) | |
| 2026-03-jjh-mouse-rna | `/home/user/.../jinhyeong/...` (제3의 서버/계정) | |
| 2026-03-kkj-mouse-rna | 위와 동일 제3서버 | |
| 2026-06-jjh-mouse-rna-results | 로컬 genome 경로인데 metadata 없음 | Snakemake 밖에서 실행되었거나 다른 작업 디렉토리에서 실행된 것으로 추정 |
| 2026-02-kyg-mouse-rna | methods_section.md 없음 (구버전 산출물, legacy 디렉토리 구조) | |
| 2026-03-mridula-mouse-rna | 〃 | |
| 2026-03-pym-mouse-rna | 〃 | |
| mouse-h2o2-astrocyte-2026 | 〃 | |

## 실행 순서

1. **Case A 8건** — config가 이미 있으므로 먼저 처리. 프로젝트별로 `--forcerun featurecounts_quant` 실행 → 결과 검증(카운트 총합, QC 재평가 상태) → 완료
2. **Case B 10건** — 프로젝트별 config 재구성 후 동일하게 처리. `2026-06-hiy-human-rna`는 이미 재계산된 카운트가 있으니 Snakemake 반영만 하면 되어 가장 빠름
3. 각 프로젝트 처리 후: `counts_matrix.txt`/`counts_matrix_clean.csv` 갱신 여부, `methods_section.md`의 featureCounts 파라미터 표(“Count read pairs” 반영 여부) 확인
4. DE_GO 분석까지 이미 진행된 프로젝트(`hiy-human-rna` 등)는 재계산된 카운트로 DESeq2/GO/GSEA
   재실행 여부를 프로젝트 단위로 별도 판단 (본 문서 상단 검증 결과 참고 — 핵심 결론은 대체로
   보존되므로 전수 재실행이 필수는 아님)

## 주의사항

- 원본 산출물(특히 다른 서버에서 이관된 프로젝트)의 `results_dir`은 절대 덮어쓰지 않고,
  Snakemake가 `featurecounts_quant` 이후 파일만 갱신하도록 함 — BAM/trimmed fastq는 그대로 유지
- Case B에서 genome_dir/annotation_gtf를 로컬 경로로 치환할 때, 원본과 동일한 annotation
  release가 아니면(예: GENCODE 버전 차이) featureCounts 결과의 유전자 ID 체계가 달라질 수
  있으므로 가능하면 원본과 동일한 GTF를 우선 확보
- 진행 중인 Snakemake 잡이 없는 시간에 작업 (DAG 재계산 위험, 기존 STAR/star_params 계획
  문서와 동일한 주의사항)
