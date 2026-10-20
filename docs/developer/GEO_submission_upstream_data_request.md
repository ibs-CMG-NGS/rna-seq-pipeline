# GEO 제출용 Upstream 데이터 번들 요청서 (공통 계약)

- 문서 버전: v1.0
- 작성일: 2026-10-20
- 문서 성격: 재사용 가능한 공통 계약
- 예시 프로젝트: `2026-04-pym-rna` (bulk RNA-seq)
- 요청 대상: NGS QC LIMS, 2차-3차 분석 파이프라인
- 요청 목적: GEO Series/GSE 및 Sample/GSM 제출에 필요한 metadata와 raw/processed data bundle을 표준화된 형식으로 수령

> 실제 PYM sample/file mapping과 납품 일정은 [`2026-04-pym-rna_GEO_data_request.md`](./2026-04-pym-rna_GEO_data_request.md)를 사용하세요. 이 문서는 다른 프로젝트에도 재사용하는 field/bundle 계약입니다.

### 관련 문서

- PYM-specific 요청: [`2026-04-pym-rna_GEO_data_request.md`](./2026-04-pym-rna_GEO_data_request.md)
- Dry-lab 생산자 가이드: [`../user/GEO_DRYLAB_BUNDLE_GUIDE.md`](../user/GEO_DRYLAB_BUNDLE_GUIDE.md)
- Dry-lab exporter (20_drylab header/field 정의): [`../../scripts/geo/export_drylab_bundle.py`](../../scripts/geo/export_drylab_bundle.py)
- Wet-lab(10_wetlab) header template: NGS QC LIMS 측에서 관리 (이 저장소에 없음)

---

## 1. 요청 배경과 범위

GEO high-throughput sequence submission에는 다음 세 가지가 필수입니다.

1. Metadata spreadsheet
2. Raw data files (FASTQ, BAM, CRAM)
3. Processed data files (정량 결과 matrix 또는 sample별 정량 파일)

GEO metadata spreadsheet 작성과 FTP 업로드, 최종 웹 제출은 GEO 제출 담당자가 수행합니다. **Upstream pipeline은 GEO spreadsheet를 직접 작성하지 않고, 원천 metadata와 데이터 번들을 제공합니다.**

### 예시 프로젝트 기준 범위

- 예시: `2026-04-pym-rna`
- 현재 확인된 규모: 12 libraries, 24 FASTQ files, 약 52.3 GB
- 실험: mouse primary cortical neurons
- 조건: Vehicle, 100 uM GABA, 1 uM H2O2, 10 uM H2O2
- 반복: 조건별 biological replicate 3개
- Sequencing: paired-end
- Data type: bulk RNA-seq

다른 프로젝트는 `project_id`, sample 수, file 수, genome build만 교체하여 같은 계약을 적용합니다.

### 요청하지 않는 범위

- GEO metadata spreadsheet 작성
- GEO FTP 업로드 및 웹 제출
- 논문 abstract, title, contributor 정보 작성
- Release date 및 reviewer access 정책 결정
- Human data의 controlled-access submission 판단

위 항목은 PI와 GEO 제출 담당자가 담당합니다. 단, Upstream은 필요한 사실 정보와 protocol 원문을 제공해야 합니다.

---

## 2. 전체 흐름과 책임

```text
NGS QC LIMS
  -> sample, library, sequencing run, protocol, ethics metadata
  -> 10_wetlab bundle

2차-3차 분석 파이프라인
  -> FASTQ manifest, QC, count matrix, pipeline parameters
  -> 20_drylab bundle

GEO 제출 담당자
  -> 두 bundle을 병합
  -> GEO metadata spreadsheet 생성
  -> 자동 검증
  -> staging 및 FTP 업로드
  -> GEO 웹 metadata 제출
  -> accession 및 release 상태 기록
```

| 역할 | 담당 | 책임 |
|---|---|---|
| Sample provenance | NGS QC LIMS | sample_id, 조건, replicate, tissue/cell type, genotype, ethics 정보 |
| Library provenance | NGS QC LIMS | library_id, library_name, library kit, index, instrument, run 정보 |
| Wet-lab protocol | NGS QC LIMS | growth, treatment, extraction, library construction 원문 |
| Raw data | 2차-3차 분석 | FASTQ 파일, R1/R2 pairing, read count, MD5, gzip 무결성 |
| Processed data | 2차-3차 분석 | count matrix, TPM/FPKM 선택 시 추가 matrix, feature annotation |
| Data processing metadata | 2차-3차 분석 | pipeline version, parameters, genome build, software versions |
| Study narrative | PI + GEO 담당자 | title, summary, experimental design, contributors |
| GEO mapping/validation | GEO 담당자 | spreadsheet 작성, 파일명/필드 검증, staging |
| 최종 승인 | PI | 공개 범위, release 정책, contributor, 최종 metadata 승인 |

---

## 3. 공통 원칙

1. **한 library = GEO sample row 1개**를 기본 단위로 합니다.
2. Biological replicate는 별도 row로 구분합니다.
3. Technical replicate는 같은 library row에 여러 raw file로 연결할 수 있습니다.
4. `library_name`은 ASCII letters, numbers, period, underscore, hyphen만 사용합니다. 공백은 금지합니다.
5. 모든 파일명은 unique해야 하며, manifest 작성 후 임의로 변경하지 않습니다.
6. Raw FASTQ는 개별 `.fastq.gz` 또는 `.fq.gz` 파일로 제공합니다. `.zip`, `.tar`, `.rar`로 묶지 않습니다.
7. 좌표/정량 결과의 genome build와 annotation version을 명시합니다.
8. 필수 항목에 `TBD`, `TBA`, `unknown`, 빈 값을 넣지 않습니다. 확인되지 않은 값은 `NOT_APPLICABLE` 또는 명시적 사유를 사용합니다.
9. 모든 텍스트는 UTF-8, TSV는 header 포함, 날짜는 ISO 8601(`YYYY-MM-DD`)을 사용합니다.
10. PII 또는 공개가 부적절한 정보는 포함하지 않습니다.
11. Human data 또는 controlled-access가 필요한 데이터는 GEO 제출 전에 별도 협의합니다.
12. Bundle은 immutable snapshot으로 납품하고, 수정 시 새 version과 changelog를 발행합니다.

### 필수/선택 표기

- `R`: P0 필수
- `C`: 조건부 필수
- `O`: P1 권장

---

## 4. 공통 식별자와 관계

```text
project_id
  └─ sample_id (biological sample, unique)
       └─ library_id (sequencing library, unique)
            └─ run_id / lane
                 ├─ FASTQ R1
                 ├─ FASTQ R2
                 └─ index reads (I1/I2, 해당 시)
```

### 식별자 규칙

| Field | 설명 | 예시 |
|---|---|---|
| `project_id` | 프로젝트 고유 ID | `2026-04-pym-rna` |
| `sample_id` | Biological sample 고유 ID | `PYM_VEH_1` |
| `library_id` | Library 고유 ID | `PYM_VEH_1_L001` |
| `library_name` | GEO `*library name` 후보. ASCII, unique | `Vehicle_1` |
| `library_title` | GEO `*title` 후보. 사람이 읽을 수 있는 이름 | `Vehicle biological replicate 1` |
| `run_id` | Sequencing run ID | `RUN_2026_001` |
| `matrix_column` | Processed matrix의 column 이름. 기본값은 `library_name` | `Vehicle_1` |

**중요:** GEO processed matrix의 column header는 `library_name` 또는 `sample_title`과 일치해야 합니다. Matrix column 이름이 다르면 `libraries.tsv`의 `matrix_column`에 반드시 기록합니다.

---

## 5. NGS QC LIMS 요구사항 (Wet-lab)

### 5.1 `10_wetlab/samples.tsv`

한 row는 biological sample 1개입니다. Biological replicate는 별도 row입니다.

| Field | 필수 | 형식/예시 | 설명 |
|---|---|---|---|
| `project_id` | R | `2026-04-pym-rna` | 프로젝트 ID |
| `sample_id` | R | `PYM_VEH_1` | 고유하고 변경되지 않는 ID |
| `sample_alias` | O | `Vehicle-1` | LIMS 내부 alias |
| `sample_title` | R | `Vehicle biological replicate 1` | GEO title 후보, unique |
| `organism` | R | `Mus musculus` | Scientific name |
| `strain` | O | `C57BL/6` | Strain/background |
| `genotype` | O | `WT` | Genotype. 확인된 경우만 기입 |
| `sex` | O | `male` / `female` / `pooled` | 확인된 경우만 기입 |
| `age` | O | `E14-E15` | 발달 단계 또는 나이 |
| `tissue` | C | `cerebral cortex` | Tissue. Cell line 사용 시 비울 수 있음 |
| `cell_type` | C | `primary cortical neuron` | Cell type. Primary culture인 경우 기입 |
| `cell_line` | C | `NOT_APPLICABLE` | Cell line 사용 시 기입 |
| `condition` | R | `Vehicle`, `GABA`, `1uM_H2O2`, `10uM_H2O2` | 실험군 |
| `treatment` | R | `100 uM GABA for 24 h` | GEO treatment 후보 문장 |
| `dose` | O | `100 uM` | 구조화된 용량 |
| `timepoint` | O | `24 h` | 구조화된 처리 시간 |
| `biological_replicate` | R | `1`, `2`, `3` | Biological replicate 번호 |
| `technical_replicate` | O | `1` | Technical replicate 번호 |
| `batch` | O | `B01` | 실험/배양/라이브러리 batch |
| `ethical_approval_id` | C | `IACUC-2025-001` | Animal/human approval ID |
| `human_data_flag` | R | `false` | Human data 여부 |
| `notes` | O | `...` | 특이사항. PII 금지 |

### 5.2 `10_wetlab/libraries.tsv`

한 row는 sequencing library 1개입니다.

| Field | 필수 | 형식/예시 | 설명 |
|---|---|---|---|
| `project_id` | R | `2026-04-pym-rna` | 프로젝트 ID |
| `library_id` | R | `PYM_VEH_1_L001` | 고유 library ID |
| `sample_id` | R | `PYM_VEH_1` | `samples.tsv` FK |
| `library_name` | R | `Vehicle_1` | GEO `*library name` 후보, ASCII unique |
| `library_title` | R | `Vehicle biological replicate 1` | GEO `*title` 후보, unique |
| `library_strategy` | R | `RNA-seq` | GEO library strategy |
| `library_source` | O | `transcriptomic` | Source |
| `library_selection` | O | `polyA` / `rRNA depletion` | Selection method |
| `molecule` | R | `polyA RNA` / `total RNA` | GEO `*molecule` |
| `single_or_paired` | R | `paired-end` | GEO `*single or paired-end` |
| `library_prep_kit` | R | `Illumina Stranded mRNA Prep` | Kit name/version |
| `library_construction_protocol_id` | R | `LIB_PROT_001` | `protocols.yaml` FK |
| `index_i7` | O | `ACGTACGT` | Index sequence, 해당 시 |
| `index_i5` | O | `ACGTACGT` | Index sequence, 해당 시 |
| `instrument_model` | R | `Illumina NovaSeq 6000` | GEO instrument model |
| `run_id` | O | `RUN_2026_001` | `sequencing_runs.tsv` FK |
| `lane` | O | `L001` | Lane |
| `batch` | O | `B01` | Library/sequencing batch |
| `strandness` | O | `reverse` / `forward` / `unstranded` | Library strandedness |
| `read_length` | O | `150` | Read length (bp) |
| `matrix_column` | C | `Vehicle_1` | Matrix header가 `library_name`과 다를 때 필수 |
| `notes` | O | `...` | 특이사항 |

### 5.3 `10_wetlab/sequencing_runs.tsv`

| Field | 필수 | 형식/예시 | 설명 |
|---|---|---|---|
| `run_id` | R | `RUN_2026_001` | 고유 run ID |
| `instrument_model` | R | `Illumina NovaSeq 6000` | 장비 모델 |
| `instrument_serial` | O | `...` | 장비 serial |
| `flowcell_id` | O | `...` | Flowcell ID |
| `lane` | O | `L001` | Lane |
| `run_date` | O | `2026-04-15` | Sequencing date |
| `sequencing_facility` | O | `...` | 수행 기관 |
| `read_length` | O | `150` | Read length |
| `paired_end` | R | `true` | Paired-end 여부 |
| `run_folder` | O | `...` | 원본 run folder 경로 |
| `notes` | O | `...` | 특이사항 |

### 5.4 `10_wetlab/protocols.yaml`

GEO에 공개 가능한 **영문 원문**을 제공합니다. 각 protocol은 ID와 version을 가집니다.

```yaml
protocols:
  growth:
    id: GROWTH_001
    version: "1.0"
    text_en: |
      Primary mouse cortical neurons were isolated from E14-E15 embryos...
  treatment:
    id: TREAT_001
    version: "1.0"
    text_en: |
      Cells were treated with vehicle, 100 uM GABA, 1 uM H2O2, or 10 uM H2O2 for 24 h...
  extraction:
    id: EXTRACT_001
    version: "1.0"
    text_en: |
      Total RNA was extracted using...
  library_construction:
    id: LIB_PROT_001
    version: "1.0"
    text_en: |
      RNA libraries were prepared using...
  qc:
    id: QC_001
    version: "1.0"
    text_en: |
      Library quality was assessed using...
```

| Protocol | GEO 대응 field | 필수 |
|---|---|---|
| `growth` | growth protocol | O |
| `treatment` | treatment protocol | O |
| `extraction` | `*extract protocol` | R |
| `library_construction` | `*library construction protocol` | R |
| `qc` | 내부 QC/description | O |

### 5.5 `10_wetlab/ethics.yaml`

```yaml
species: Mus musculus
human_data: false
controlled_access_required: false
pii_present: false
approval:
  required: true
  approval_id: IACUC-2025-001
  institution: "..."
consent:
  applicable: false
  status: not_applicable
data_use_restriction: none
notes: ""
```

Human data인 경우 `human_data: true`로 표시하고, GEO 제출을 중단한 뒤 dbGaP/controlled-access SRA 요건을 별도 협의합니다.

### 5.6 선택 자료

- `10_wetlab/batches.tsv`: batch, reagent lot, operator, date
- `10_wetlab/reagents.tsv`: kit, lot number, vendor
- `10_wetlab/library_qc.tsv`: library concentration, fragment size, Bioanalyzer/TapeStation 결과

이 자료는 GEO 필수는 아니지만, 재현성과 추후 문의 대응에 필요합니다.

### 5.7 Wet-lab acceptance criteria

- [ ] 모든 `sample_id`가 unique하고 `libraries.tsv`에서 참조됨
- [ ] 모든 `library_id`가 unique함
- [ ] `library_name`이 ASCII naming rule을 충족함
- [ ] `library_name`과 `library_title`이 unique함
- [ ] 각 library에 `organism`, `molecule`, `library_strategy`, `single_or_paired`, `instrument_model`이 있음
- [ ] 각 sample에 `condition`, `treatment`, `biological_replicate`가 있음
- [ ] `extraction`, `library_construction` protocol 원문이 있음
- [ ] `human_data_flag`와 ethics 정보가 있음
- [ ] 필수 항목에 빈 값, `TBD`, `unknown`이 없음

---

## 6. 2차-3차 분석 파이프라인 요구사항 (Dry-lab)

### 6.1 `20_drylab/fastq_manifest.tsv`

한 row는 FASTQ 파일 1개입니다. R1/R2/I1/I2를 모두 포함합니다. 제출에서 제외한 파일도 `include=false`와 사유를 기록합니다.

| Field | 필수 | 형식/예시 | 설명 |
|---|---|---|---|
| `project_id` | R | `2026-04-pym-rna` | 프로젝트 ID |
| `sample_id` | R | `PYM_VEH_1` | `samples.tsv` FK |
| `library_id` | R | `PYM_VEH_1_L001` | `libraries.tsv` FK |
| `library_name` | R | `Vehicle_1` | GEO library name |
| `run_id` | O | `RUN_2026_001` | Run ID |
| `lane` | O | `L001` | Lane |
| `read` | R | `R1`, `R2`, `I1`, `I2` | Read type |
| `file_name` | R | `Vehicle_1_S18_R1_001.fastq.gz` | 정확한 basename |
| `relative_path` | R | `fastq/Vehicle_1_S18_R1_001.fastq.gz` | Bundle 또는 공유 저장소 기준 경로 |
| `size_bytes` | R | `123456789` | 파일 크기 |
| `md5` | R | `d41d8cd98f00b204e9800998ecf8427e` | MD5 checksum |
| `sha256` | O | `...` | SHA-256 checksum |
| `gzip_ok` | R | `true` | gzip 무결성 검사 결과 |
| `read_count` | R | `25000000` | Read 수 |
| `read_length` | O | `150` | Read length |
| `instrument_model` | O | `Illumina NovaSeq 6000` | 장비 모델 |
| `pair_group` | R | `PYM_VEH_1_L001_RUN_2026_001_L001` | R1/R2 연결 key |
| `include` | R | `true` | GEO 제출 포함 여부 |
| `exclusion_reason` | C | `failed QC` | `include=false`인 경우 필수 |
| `notes` | O | `...` | 특이사항 |

**규칙**

- R1과 R2는 같은 `pair_group`을 가져야 합니다.
- R1/R2는 read 수와 read length가 같아야 합니다.
- R1/R2는 row-by-row order가 같아야 하며, 임의 trimming 후 재생성하지 않습니다.
- `.fastq.gz`/`.fq.gz`만 허용합니다. Raw BAM/CRAM을 제출할 경우 재압축하지 않습니다.
- 파일당 100 GiB, submission 전체 5 TiB를 넘지 않아야 합니다.
- GEO에 업로드할 파일은 `include=true`인 파일뿐입니다.

### 6.2 `20_drylab/analysis_manifest.yaml`

```yaml
pipeline:
  name: "..."
  version: "..."
  git_commit: "..."
  container_image: "..."
  container_digest: "sha256:..."
  run_date: "2026-04-20"
  operator: "..."
reference:
  genome: "Mus musculus"
  genome_build: "mm10"
  fasta: "..."
  annotation_gtf: "..."
  annotation_version: "..."
alignment:
  aligner: "STAR"
  aligner_version: "..."
  parameters_file: "..."
quantification:
  quantifier: "featureCounts"
  quantifier_version: "..."
  parameters_file: "..."
  strandedness: "reverse"
data_processing_steps:
  - "Reads were trimmed with..."
  - "Reads were aligned to mm10 using STAR..."
  - "Gene-level counts were generated using featureCounts..."
outputs:
  - file: "processed/counts.tsv"
    description: "Raw gene-level counts, all samples"
known_issues: []
contact: "..."
```

필수 key:

- `pipeline.name`, `pipeline.version`, `pipeline.git_commit` 또는 container digest
- `pipeline.run_date`
- `reference.genome_build`, `reference.annotation_version`
- `alignment.aligner`, `alignment.aligner_version`
- `quantification.quantifier`, `quantification.quantifier_version`
- `data_processing_steps` (GEO `*data processing step` 후보 영문 문장)
- `outputs`

### 6.3 `20_drylab/qc/sample_qc.tsv`

| Field | 필수 | 설명 |
|---|---|---|
| `sample_id` | R | Sample ID |
| `library_id` | R | Library ID |
| `raw_reads` | R | Raw read pairs 또는 reads |
| `q30_percent` | O | Q30 percentage |
| `mapping_rate` | O | Alignment rate |
| `unique_mapping_rate` | O | Unique mapping rate |
| `duplication_rate` | O | Duplication rate |
| `rrna_rate` | O | rRNA read fraction |
| `assigned_reads` | O | Quantification assigned reads |
| `mitochondrial_rate` | O | Mitochondrial read fraction |
| `outlier_flag` | O | `true`/`false` |
| `notes` | O | 사유/설명 |

`20_drylab/qc/multiqc.html`은 P1 권장 자료입니다.

### 6.4 Processed data

#### `20_drylab/processed/counts.tsv`

- 첫 column: `feature_id` (gene ID)
- 권장 column: `gene_id`, `gene_name`, `gene_biotype`
- 이후 column: 각 `library_name` 또는 `matrix_column`과 정확히 일치
- 값: raw integer count
- 모든 sample/library 포함
- 모든 feature 포함. DEG 목록만 제출 금지
- 중복 feature ID 금지
- 빈 값, `NaN`, `NA` 금지

예시:

```text
feature_id	gene_id	gene_name	gene_biotype	Vehicle_1	Vehicle_2	Vehicle_3	GABA_1	...
ENSMUSG00000000001	ENSMUSG00000000001	Gnai3	protein_coding	120	115	130	...
```

#### `20_drylab/processed/tpm.tsv` (선택)

- `counts.tsv`와 동일한 feature/column 구조
- TPM/FPKM 등 normalized value 사용 시 단위를 README에 명시
- GEO에는 raw counts와 normalized matrix를 함께 제공할 수 있음

#### `20_drylab/processed/processed_files.tsv`

| Field | 필수 | 설명 |
|---|---|---|
| `file_name` | R | Processed file basename |
| `data_type` | R | `raw_counts`, `tpm`, `fpkm`, `features` 등 |
| `content` | R | 파일 내용 요약 |
| `library_scope` | R | `all_samples` 또는 특정 `library_name` |
| `md5` | R | MD5 checksum |
| `notes` | O | 단위, 정규화 방법 등 |

#### `20_drylab/processed/features.tsv` (선택)

- `feature_id`, `gene_id`, `gene_name`, `gene_biotype`, `chromosome`, `start`, `end`, `strand`
- Genome build와 annotation version을 README에 명시

**Processed data 제외 대상**

- BAM, SAM, BED 등 alignment/intermediate file은 GEO processed data로 제출하지 않습니다.
- Differential expression 결과만 있는 파일은 제출하지 않습니다.
- 선택된 유전자만 포함한 subset matrix는 제출하지 않습니다.

### 6.5 Checksums and README

- `20_drylab/raw_files.md5`: 모든 FASTQ의 MD5
- `20_drylab/processed_files.md5`: 모든 processed file의 MD5
- `20_drylab/README.md`: 데이터 설명, 파일 목록, unit, genome build, pipeline 요약, 알려진 이슈
- `20_drylab/software_versions.tsv` (권장): tool, version, command

### 6.6 Dry-lab acceptance criteria

- [ ] 모든 FASTQ가 `fastq_manifest.tsv`에 있음
- [ ] R1/R2 pairing이 완전함
- [ ] R1/R2 read count가 같음
- [ ] gzip 무결성 검사 통과
- [ ] MD5가 실제 파일과 일치함
- [ ] 모든 `library_id`가 wet-lab `libraries.tsv`에 존재함
- [ ] `counts.tsv`의 모든 column이 `library_name`/`matrix_column`과 일치함
- [ ] 12개 library가 모두 matrix에 포함됨
- [ ] 중복 feature/column이 없음
- [ ] `analysis_manifest.yaml`에 pipeline version, genome build, parameters가 있음
- [ ] processed data에 BAM/SAM/BED 또는 DEG-only 파일이 없음
- [ ] raw/processed 파일명이 ASCII naming rule을 충족함

---

## 7. GEO metadata mapping

GEO 제출 담당자는 아래 mapping으로 spreadsheet를 생성합니다. Upstream은 이 표의 source field를 채워야 합니다.

| GEO field | Source | Source field |
|---|---|---|
| STUDY `*title` | PI + GEO 담당자 | 별도 제공 |
| STUDY `*summary (abstract)` | PI + GEO 담당자 | 별도 제공 |
| STUDY `*experimental design` | PI + LIMS | `samples.tsv`, `treatment` |
| STUDY `contributor` | PI | 별도 제공 |
| SAMPLE `*library name` | LIMS | `libraries.library_name` |
| SAMPLE `*title` | LIMS | `libraries.library_title` |
| SAMPLE `*library strategy` | LIMS | `libraries.library_strategy` |
| SAMPLE `*organism` | LIMS | `samples.organism` |
| SAMPLE `**tissue` | LIMS | `samples.tissue` |
| SAMPLE `**cell line` | LIMS | `samples.cell_line` |
| SAMPLE `**cell type` | LIMS | `samples.cell_type` |
| SAMPLE `genotype` | LIMS | `samples.genotype` |
| SAMPLE `treatment` | LIMS | `samples.treatment` |
| SAMPLE `batch` | LIMS | `libraries.batch` |
| SAMPLE `*molecule` | LIMS | `libraries.molecule` |
| SAMPLE `*single or paired-end` | LIMS | `libraries.single_or_paired` |
| SAMPLE `*instrument model` | LIMS | `libraries.instrument_model` |
| SAMPLE `processed data file` | Dry-lab | `processed_files.file_name` |
| SAMPLE `*raw file` | Dry-lab | `fastq_manifest.file_name` |
| PROTOCOL growth | LIMS | `protocols.growth.text_en` |
| PROTOCOL treatment | LIMS | `protocols.treatment.text_en` |
| PROTOCOL `*extract` | LIMS | `protocols.extraction.text_en` |
| PROTOCOL `*library construction` | LIMS | `protocols.library_construction.text_en` |
| PROTOCOL `*data processing step` | Dry-lab | `analysis_manifest.data_processing_steps` |
| PROTOCOL `*genome build/assembly` | Dry-lab | `analysis_manifest.reference.genome_build` |
| PROTOCOL `*processed data files format and content` | Dry-lab | `processed_files.tsv`, README |
| MD5 raw | Dry-lab | `fastq_manifest.md5` |
| MD5 processed | Dry-lab | `processed_files.md5` |

---

## 8. Bundle 구조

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
│  ├─ ethics.yaml
│  ├─ batches.tsv                 # optional
│  └─ library_qc.tsv              # optional
├─ 20_drylab/
│  ├─ fastq_manifest.tsv
│  ├─ analysis_manifest.yaml
│  ├─ software_versions.tsv
│  ├─ raw_files.md5
│  ├─ processed_files.md5
│  ├─ README.md
│  ├─ qc/
│  │  ├─ sample_qc.tsv
│  │  └─ multiqc.html             # optional
│  └─ processed/
│     ├─ counts.tsv
│     ├─ tpm.tsv                  # optional
│     ├─ features.tsv             # optional
│     └─ processed_files.tsv
└─ 30_geo/
   └─ geo_mapping_notes.md        # GEO 담당자 작성, upstream 납품 대상 아님
```

### Raw FASTQ 전달 방식

- 52 GB FASTQ는 bundle에 중복 복사하지 않아도 됩니다.
- 합의된 공유 저장소/SFTP/S3 경로에 두고, `fastq_manifest.tsv`에 안정적인 `relative_path` 또는 절대 경로를 기록합니다.
- GEO 제출 담당자가 staging 시 해당 경로에서 읽을 수 있어야 합니다.
- 파일명은 manifest 작성 후 변경하지 않습니다.

### `bundle_manifest.json` 예시

```json
{
  "schema_version": "1.0",
  "bundle_id": "geo_bundle_2026-04-pym-rna_v1",
  "project_id": "2026-04-pym-rna",
  "created_at": "2026-10-20T12:00:00+09:00",
  "source_systems": ["ngs_qc_lims", "rnaseq_drylab"],
  "record_counts": {
    "samples": 12,
    "libraries": 12,
    "fastq_files": 24,
    "processed_files": 1
  },
  "files": [
    {
      "path": "10_wetlab/samples.tsv",
      "role": "sample_metadata",
      "sha256": "..."
    }
  ],
  "contacts": {
    "wetlab_owner": "...",
    "drylab_owner": "...",
    "geo_submission_lead": "..."
  }
}
```

---

## 9. 검증 및 인수 기준

### P0 필수 납품물

- [ ] `10_wetlab/samples.tsv`
- [ ] `10_wetlab/libraries.tsv`
- [ ] `10_wetlab/protocols.yaml` (extraction, library construction 포함)
- [ ] `10_wetlab/ethics.yaml`
- [ ] `20_drylab/fastq_manifest.tsv`
- [ ] `20_drylab/analysis_manifest.yaml`
- [ ] `20_drylab/processed/counts.tsv`
- [ ] `20_drylab/processed/processed_files.tsv`
- [ ] `20_drylab/raw_files.md5`, `20_drylab/processed_files.md5`
- [ ] `bundle_manifest.json`, `README.md`, `SHA256SUMS`

### P1 권장 납품물

- [ ] `10_wetlab/sequencing_runs.tsv`
- [ ] `10_wetlab/batches.tsv`, `library_qc.tsv`
- [ ] `20_drylab/qc/sample_qc.tsv`
- [ ] `20_drylab/qc/multiqc.html`
- [ ] `20_drylab/processed/tpm.tsv`
- [ ] `20_drylab/processed/features.tsv`
- [ ] `20_drylab/software_versions.tsv`

### 자동 검증 항목

- Referential integrity: `sample_id`, `library_id`, `run_id`
- Uniqueness: `sample_id`, `library_id`, `library_name`, `library_title`, `file_name`
- ASCII filename rule
- FASTQ pairing, read count, gzip integrity
- MD5/SHA256 checksum
- Matrix column과 `library_name` 일치
- 모든 sample/library가 matrix에 포함
- 중복 feature/column
- 필수 field blank/TBD 여부
- PII/human data flag
- 파일 크기 제한 및 허용 확장자
- Metadata에 나열된 파일과 실제 파일 존재 여부

### Sign-off

| 역할 | 이름 | 서명/날짜 |
|---|---|---|
| Wet-lab data owner |  |  |
| Dry-lab data owner |  |  |
| GEO submission lead |  |  |

---

## 10. 납품 방법 및 일정

### 납품 방법

- 이메일 첨부 금지. 승인된 공유 저장소/SFTP/S3 사용
- 읽기 전용 immutable snapshot으로 전달
- 비밀번호/access key는 문서와 분리된 채널로 전달
- Human data 또는 민감 정보는 승인된 암호화 저장소 사용
- Bundle 수정 시 `v2` 등 새 version으로 납품하고 changelog 첨부

### 희망 일정

- P0 필수 납품: 요청일로부터 3영업일 이내
- P1 권장 납품: 요청일로부터 5영업일 이내
- 일정 조정 필요 시 GEO 제출 담당자에게 사전 통보

### 변경 관리

- 납품 후 raw file rename, matrix 재생성, metadata 수정이 발생하면 즉시 통보
- GEO 제출 후 변경은 accession update 절차가 필요할 수 있으므로, 제출 전 freeze를 원칙으로 함

---

## 11. 가정 및 확인 필요 사항

이 요청서는 아래 가정을 전제로 합니다. 다르면 납품 전에 알려주세요.

- 프로젝트: `2026-04-pym-rna`
- 12 libraries, 24 FASTQ
- Mouse primary cortical neurons
- Paired-end bulk RNA-seq
- Human data 아님
- Raw data는 아직 GEO/SRA에 제출되지 않음
- Genome build: `mm10` 또는 `GRCm39` 중 확인 필요
- Processed data: raw counts matrix 기본, TPM/FPKM 추가 가능
- Release 정책: publication 전 private 여부는 PI가 결정

### 확인 필요

- [ ] Genome build 및 annotation version
- [ ] Sequencing instrument model
- [ ] Library prep kit 및 extraction protocol
- [ ] Raw data의 기존 SRA 제출 여부
- [ ] Release date/private 정책
- [ ] Contributor 목록 및 공개 동의

---

## 12. 전달용 요청 메일 초안

```text
제목: [요청] GEO 제출용 2026-04-pym-rna 데이터 번들 (NGS QC LIMS / 2·3차 분석)

안녕하세요,

2026-04-pym-rna bulk RNA-seq 데이터의 GEO 제출을 준비하고 있습니다.
GEO metadata 작성과 FASTQ 업로드를 위해 아래 두 pipeline의 데이터 번들이 필요합니다.

1. NGS QC LIMS: sample/library/sequencing run/protocol/ethics metadata
2. 2차-3차 분석 pipeline: FASTQ manifest, QC, count matrix, pipeline metadata

첨부한 요청서의 P0 필수 항목을 우선 납품해 주시고,
P1 권장 항목은 가능한 범위에서 함께 전달해 주세요.

- P0 희망 납품일: 요청일로부터 3영업일 이내
- 전달 방법: 승인된 공유 저장소/SFTP (이메일 첨부 금지)
- Bundle 형식: 요청서 8장의 directory 구조와 bundle_manifest.json

특히 아래 항목을 확인 부탁드립니다.
- library_name과 processed matrix column 이름 일치
- R1/R2 pairing 및 read count 일치
- genome build/annotation version
- raw data의 기존 SRA 제출 여부
- human data 여부

문의는 [GEO 제출 담당자]에게 부탁드립니다.

감사합니다.
```

---

## Appendix A. 최소 예시

### `samples.tsv`

```text
project_id	sample_id	sample_title	organism	tissue	cell_type	condition	treatment	biological_replicate	human_data_flag
2026-04-pym-rna	PYM_VEH_1	Vehicle biological replicate 1	Mus musculus	cerebral cortex	primary cortical neuron	Vehicle	Vehicle for 24 h	1	false
2026-04-pym-rna	PYM_GABA_1	GABA biological replicate 1	Mus musculus	cerebral cortex	primary cortical neuron	GABA	100 uM GABA for 24 h	1	false
```

### `libraries.tsv`

```text
project_id	library_id	sample_id	library_name	library_title	library_strategy	molecule	single_or_paired	instrument_model	matrix_column
2026-04-pym-rna	PYM_VEH_1_L001	PYM_VEH_1	Vehicle_1	Vehicle biological replicate 1	RNA-seq	polyA RNA	paired-end	Illumina NovaSeq 6000	Vehicle_1
2026-04-pym-rna	PYM_GABA_1_L001	PYM_GABA_1	GABA_1	GABA biological replicate 1	RNA-seq	polyA RNA	paired-end	Illumina NovaSeq 6000	GABA_1
```

### `fastq_manifest.tsv`

```text
project_id	sample_id	library_id	library_name	read	file_name	relative_path	size_bytes	md5	gzip_ok	read_count	pair_group	include
2026-04-pym-rna	PYM_VEH_1	PYM_VEH_1_L001	Vehicle_1	R1	Vehicle_1_S18_R1_001.fastq.gz	fastq/Vehicle_1_S18_R1_001.fastq.gz	123456789	d41d8cd98f00b204e9800998ecf8427e	true	25000000	PYM_VEH_1_L001_RUN_2026_001_L001	true
2026-04-pym-rna	PYM_VEH_1	PYM_VEH_1_L001	Vehicle_1	R2	Vehicle_1_S18_R2_001.fastq.gz	fastq/Vehicle_1_S18_R2_001.fastq.gz	123456790	d41d8cd98f00b204e9800998ecf8427e	true	25000000	PYM_VEH_1_L001_RUN_2026_001_L001	true
```

---

## Appendix B. 납품 전 체크리스트

- [ ] `library_name`과 matrix column이 일치한다
- [ ] 모든 FASTQ가 R1/R2로 짝지어져 있다
- [ ] 모든 FASTQ의 MD5와 read count가 있다
- [ ] 모든 sample이 count matrix에 포함되어 있다
- [ ] 필수 protocol 원문이 영문으로 작성되어 있다
- [ ] genome build와 annotation version이 명시되어 있다
- [ ] human data/PII 여부가 명시되어 있다
- [ ] bundle_manifest.json과 SHA256SUMS가 있다
- [ ] 파일명이 ASCII이고 unique하다
- [ ] data owner sign-off를 받았다
