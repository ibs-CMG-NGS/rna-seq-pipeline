# 2026-04-pym-rna GEO 제출 데이터 요청서

- 문서 버전: v1.0
- 요청일: 2026-10-20
- 대상 프로젝트: `2026-04-pym-rna` (bulk RNA-seq)
- 요청 대상: NGS QC LIMS, 2차-3차 분석 파이프라인
- 상위 계약 문서: [`GEO_submission_upstream_data_request.md`](./GEO_submission_upstream_data_request.md)
- Dry-lab 생산자 가이드: [`../user/GEO_DRYLAB_BUNDLE_GUIDE.md`](../user/GEO_DRYLAB_BUNDLE_GUIDE.md)

---

## 1. 요청 요약

`2026-04-pym-rna`의 GEO 제출을 위해 아래 두 bundle을 P0/P1로 납품해 주세요.

| 구분 | 담당 | P0 필수 | P1 권장 |
|---|---|---|---|
| Wet-lab | NGS QC LIMS | `samples.tsv`, `libraries.tsv`, `protocols.yaml`(extraction/library), `ethics.yaml` | `sequencing_runs.tsv`, `library_qc.tsv`, `batches.tsv` |
| Dry-lab | 2차-3차 분석 | `fastq_manifest.tsv`, `analysis_manifest.yaml`, `processed/counts.tsv`, `processed/processed_files.tsv`, checksums | `qc/sample_qc.tsv`, `multiqc.html`, `tpm.tsv`, `features.tsv`, `software_versions.tsv` |

- P0 희망 납품일: **2026-10-23 (요청일 + 3영업일)**
- P1 희망 납품일: **2026-10-27 (요청일 + 5영업일)**
- 전달 방법: 승인된 공유 저장소/SFTP/S3. 이메일 첨부 금지
- Bundle 구조와 field 정의는 상위 계약 문서를 따름

---

## 2. 현재 확인된 프로젝트 정보

`seq_template_pym.xlsx`의 STUDY/PROTOCOL 항목에서 확인된 내용입니다.

| 항목 | 값 |
|---|---|
| Study title | Reactive astrogliosis promotes neurodegeneration-associated neuronal hypometabolism and tau hyperphosphorylation in glioblastoma |
| Experimental design | Bulk mRNA-seq on primary cortical neurons treated with 100 μM GABA, 1 or 10 μM H2O2 for 24h |
| Organism | Mus musculus |
| Tissue (제안) | cerebral cortex |
| Cell type (제안) | primary cortical neuron |
| Conditions | Vehicle, 100 μM GABA, 1 μM H2O2, 10 μM H2O2 |
| Replicates | 조건별 biological replicate 3개 |
| Libraries | 12 |
| FASTQ files | 24 (paired-end R1/R2) |
| Total FASTQ size | 약 52.3 GB |
| Library strategy | RNA-seq |
| Contributors | Yongmin Mason Park, Hee Jung Park, Dongwoo Kim, Wongu Youn, Justin C. Lee, Mijin Yun |

### 이미 작성된 protocol

- Growth protocol: primary mouse neuron isolation (E14-E15), Accumax dissociation, PDL-coated plate, Neurobasal/B27
- Treatment protocol: vehicle, 100 μM GABA, 1 μM H2O2, 10 μM H2O2, 24 h

전체 문장은 `seq_template_pym.xlsx`의 PROTOCOLS 탭에 있습니다. GEO 제출 담당자가 spreadsheet로 옮깁니다.

### 아직 확인되지 않은 정보

- Library prep kit 및 library selection 방식
- Molecule: polyA RNA인지 total RNA인지
- Extraction protocol 원문
- Library construction protocol 원문
- Sequencing instrument model, run/lane, index sequence
- Genotype, sex, age
- IACUC/ethics approval ID
- Batch 정보
- Genome build 및 annotation version
- Raw data의 기존 SRA 제출 여부
- Release date/private 정책

---

## 3. Sample / Library / FASTQ mapping

아래 `sample_id`, `library_name`은 GEO 제출 담당자가 제안한 값입니다. LIMS/dry-lab에서 다른 ID를 사용하면 **crosswalk를 제공하고, `library_name`은 matrix column과 동일하게 유지**해 주세요.

`S18`-`S29`는 demultiplexing index이지 sample ID가 아닙니다.

| # | Condition | Bio rep | Proposed `sample_id` | Proposed `library_name` | R1 file | R2 file |
|---:|---|---:|---|---|---|---|
| 1 | Vehicle | 1 | `PYM_Vehicle_1` | `Vehicle_1` | `Vehicle_1_S18_R1_001.fastq.gz` | `Vehicle_1_S18_R2_001.fastq.gz` |
| 2 | Vehicle | 2 | `PYM_Vehicle_2` | `Vehicle_2` | `Vehicle_2_S19_R1_001.fastq.gz` | `Vehicle_2_S19_R2_001.fastq.gz` |
| 3 | Vehicle | 3 | `PYM_Vehicle_3` | `Vehicle_3` | `Vehicle_3_S20_R1_001.fastq.gz` | `Vehicle_3_S20_R2_001.fastq.gz` |
| 4 | GABA | 1 | `PYM_GABA_1` | `GABA_1` | `GABA_1_S21_R1_001.fastq.gz` | `GABA_1_S21_R2_001.fastq.gz` |
| 5 | GABA | 2 | `PYM_GABA_2` | `GABA_2` | `GABA_2_S22_R1_001.fastq.gz` | `GABA_2_S22_R2_001.fastq.gz` |
| 6 | GABA | 3 | `PYM_GABA_3` | `GABA_3` | `GABA_3_S23_R1_001.fastq.gz` | `GABA_3_S23_R2_001.fastq.gz` |
| 7 | 1 μM H2O2 | 1 | `PYM_1uM_H2O2_1` | `1uM_H2O2_1` | `1uM_H2O2_1_S24_R1_001.fastq.gz` | `1uM_H2O2_1_S24_R2_001.fastq.gz` |
| 8 | 1 μM H2O2 | 2 | `PYM_1uM_H2O2_2` | `1uM_H2O2_2` | `1uM_H2O2_2_S25_R1_001.fastq.gz` | `1uM_H2O2_2_S25_R2_001.fastq.gz` |
| 9 | 1 μM H2O2 | 3 | `PYM_1uM_H2O2_3` | `1uM_H2O2_3` | `1uM_H2O2_3_S26_R1_001.fastq.gz` | `1uM_H2O2_3_S26_R2_001.fastq.gz` |
| 10 | 10 μM H2O2 | 1 | `PYM_10uM_H2O2_1` | `10uM_H2O2_1` | `10uM_H2O2_1_S27_R1_001.fastq.gz` | `10uM_H2O2_1_S27_R2_001.fastq.gz` |
| 11 | 10 μM H2O2 | 2 | `PYM_10uM_H2O2_2` | `10uM_H2O2_2` | `10uM_H2O2_2_S28_R1_001.fastq.gz` | `10uM_H2O2_2_S28_R2_001.fastq.gz` |
| 12 | 10 μM H2O2 | 3 | `PYM_10uM_H2O2_3` | `10uM_H2O2_3` | `10uM_H2O2_3_S29_R1_001.fastq.gz` | `10uM_H2O2_3_S29_R2_001.fastq.gz` |

### Matrix column 규칙

`counts.tsv`의 sample column은 위 `library_name`과 정확히 일치해야 합니다.

```text
feature_id  gene_id  gene_name  gene_biotype  Vehicle_1  Vehicle_2  ...  10uM_H2O2_3
```

- 12개 sample column이 모두 있어야 합니다.
- Column 순서는 위 표의 library 순서를 권장합니다.
- `matrix_column`을 별도로 쓰는 경우 `libraries.tsv`에 반드시 기록합니다.
- Matrix header를 사람이 Excel에서 수정하지 말고 exporter가 생성하게 합니다.

---

## 4. NGS QC LIMS 요청 사항

### P0

- [ ] `10_wetlab/samples.tsv`
  - 12 biological samples
  - `condition`, `treatment`, `biological_replicate` 포함
  - `human_data_flag=false`
- [ ] `10_wetlab/libraries.tsv`
  - 12 libraries
  - `library_name`, `library_title`, `library_strategy=RNA-seq`, `organism`, `molecule`, `single_or_paired=paired-end`, `instrument_model`
- [ ] `10_wetlab/protocols.yaml`
  - `extraction.text_en`
  - `library_construction.text_en`
- [ ] `10_wetlab/ethics.yaml`
  - mouse data 여부, IACUC approval ID, PII 여부

### P1

- [ ] `10_wetlab/sequencing_runs.tsv`
- [ ] `10_wetlab/library_qc.tsv` (concentration, fragment size 등)
- [ ] `10_wetlab/batches.tsv`

### 확인 부탁드릴 항목

- [ ] Library prep kit와 vendor/version
- [ ] PolyA RNA인지 total RNA인지
- [ ] Strandedness
- [ ] Sequencing instrument model과 run/lane
- [ ] Index i7/i5 sequence
- [ ] Genotype, sex, age
- [ ] IACUC approval ID
- [ ] Sample/library batch

---

## 5. 2차-3차 분석 파이프라인 요청 사항

### P0

- [ ] `20_drylab/fastq_manifest.tsv`
  - 24 FASTQ files
  - R1/R2 pairing, read count, gzip integrity
  - MD5 checksum
- [ ] `20_drylab/analysis_manifest.yaml`
  - pipeline name/version/commit
  - aligner/quantifier 및 version
  - genome build, annotation version
  - data processing steps (GEO용 영문 문장)
- [ ] `20_drylab/processed/counts.tsv`
  - gene-level raw counts
  - 12 sample columns = `library_name`
  - 모든 gene 포함, DEG-only 금지
- [ ] `20_drylab/processed/processed_files.tsv`
  - processed file 목록, data type, MD5
- [ ] `20_drylab/raw_files.md5`, `20_drylab/processed_files.md5`
- [ ] `bundle_manifest.json`, `README.md`, `SHA256SUMS`

### P1

- [ ] `20_drylab/qc/sample_qc.tsv`
- [ ] `20_drylab/qc/multiqc.html`
- [ ] `20_drylab/processed/tpm.tsv`
- [ ] `20_drylab/processed/features.tsv`
- [ ] `20_drylab/software_versions.tsv`

### 확인 부탁드릴 항목

- [ ] Genome build: `mm10` 또는 `GRCm39`
- [ ] Annotation version (Ensembl release 등)
- [ ] Aligner/quantifier parameter
- [ ] Strandedness 설정
- [ ] Raw data가 이미 SRA에 제출되었는지 여부
- [ ] 분석에서 제외한 sample/file이 있는지 여부와 사유

---

## 6. PYM-specific acceptance criteria

- [ ] `samples.tsv` 12 rows, `libraries.tsv` 12 rows
- [ ] `fastq_manifest.tsv`에 `include=true`인 FASTQ가 정확히 24개
- [ ] 12개 R1/R2 pair가 모두 존재
- [ ] R1/R2 read count가 동일
- [ ] 모든 FASTQ의 MD5가 실제 파일과 일치
- [ ] 모든 `library_name`이 ASCII이며 unique
- [ ] `counts.tsv`에 12개 `library_name` column이 모두 존재
- [ ] `counts.tsv`에 중복 feature/column이 없음
- [ ] `analysis_manifest.yaml`에 genome build와 pipeline version이 있음
- [ ] `protocols.yaml`에 extraction/library construction 영문 원문이 있음
- [ ] `human_data_flag=false`이고 PII가 없음
- [ ] 필수 항목에 `TBD`, `TBA`, `unknown`이 없음

---

## 7. 납품 방법

```text
geo_bundle_2026-04-pym-rna_v1/
├─ README.md
├─ bundle_manifest.json
├─ SHA256SUMS
├─ 10_wetlab/
│  ├─ samples.tsv
│  ├─ libraries.tsv
│  ├─ sequencing_runs.tsv
│  ├─ protocols.yaml
│  └─ ethics.yaml
└─ 20_drylab/
   ├─ fastq_manifest.tsv
   ├─ analysis_manifest.yaml
   ├─ raw_files.md5
   ├─ processed_files.md5
   ├─ README.md
   ├─ qc/
   │  └─ sample_qc.tsv
   └─ processed/
      ├─ counts.tsv
      └─ processed_files.tsv
```

Raw FASTQ 52 GB는 bundle에 중복 복사하지 않아도 됩니다. 합의된 공유 저장소 경로를 `fastq_manifest.tsv`의 `relative_path`에 기록하고, GEO 제출 담당자가 접근 가능하도록 해 주세요.

전달 후 파일명 변경, matrix 재생성, metadata 수정이 발생하면 즉시 새 version으로 재납품해 주세요.

---

## 8. 전달용 요청 메일 초안

```text
제목: [요청] 2026-04-pym-rna GEO 제출용 데이터 번들 (P0: 10/23)

안녕하세요,

2026-04-pym-rna bulk RNA-seq의 GEO 제출을 준비하고 있습니다.
아래 두 pipeline의 데이터 번들이 필요합니다.

1. NGS QC LIMS
   - samples.tsv, libraries.tsv, protocols.yaml, ethics.yaml
2. 2차-3차 분석
   - fastq_manifest.tsv, analysis_manifest.yaml, counts.tsv, processed_files.tsv

P0 희망 납품일은 2026-10-23, P1은 2026-10-27입니다.
상세 field와 bundle 구조는 첨부한 요청서와 생산자 가이드를 참고해 주세요.

특히 아래를 확인 부탁드립니다.
- 12 libraries, 24 FASTQ (R1/R2) 일치
- counts.tsv의 12개 sample column = library_name
- genome build/annotation version
- library prep kit, extraction/library construction protocol
- 기존 SRA 제출 여부

전달은 승인된 공유 저장소/SFTP로 부탁드립니다.
감사합니다.
```
