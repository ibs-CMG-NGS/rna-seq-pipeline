# Marmoset (Callithrix jacchus) Reference Genome 준비 계획

## 배경

Cross-species meta-analysis (human / mouse / rat / marmoset)를 위해 marmoset reference genome,
GTF annotation, STAR index를 사전 준비.

## 선택 근거

| 항목 | 선택 | 근거 |
|---|---|---|
| Genome build | mCalJac1.pat.X | Ensembl release 112 기준 최신 T2T급 고품질 조립본 (VGP 계열) |
| Annotation | Ensembl release 112 | rat와 동일 release로 통일 → GENCODE v46(human)/vM34(mouse)와 같은 release cycle에 맞춰 cross-species ortholog 일관성 확보 |
| sjdbOverhang | 149 | 150 bp reads 기준, 다른 종과 동일 |

## 디렉토리 구조

```
/media/ngs/MainStorage/genome/marmoset_mCalJac1/
  Callithrix_jacchus.mCalJac1.pat.X.dna.toplevel.fa    (~2.9 GB)
  Callithrix_jacchus.mCalJac1.pat.X.112.gtf            (~0.55 GB)
  Star_Index/                                           (예상 ~25-30 GB)
```

## 다운로드 파일

Ensembl FTP (release 112):

> **주의**: rat와 마찬가지로 marmoset도 Ensembl에 통합 `primary_assembly.fa.gz`가 없고
> 염색체별로 쪼개진 파일만 제공된다 (`primary_assembly.1-22.fa.gz`, `.X`, `.Y`).
> 전체 게놈이 필요하므로 대신 `dna.toplevel.fa.gz`(전체 염색체 + non-chromosomal 포함, 압축 814MB)를 사용한다.

```bash
# Genome (toplevel = 전체 염색체, primary_assembly 통합 파일 없음)
wget https://ftp.ensembl.org/pub/release-112/fasta/callithrix_jacchus/dna/Callithrix_jacchus.mCalJac1.pat.X.dna.toplevel.fa.gz

# GTF
wget https://ftp.ensembl.org/pub/release-112/gtf/callithrix_jacchus/Callithrix_jacchus.mCalJac1.pat.X.112.gtf.gz
```

## STAR index 빌드 커맨드

```bash
GENOME_DIR=/media/ngs/MainStorage/genome/marmoset_mCalJac1
STAR_INDEX=${GENOME_DIR}/Star_Index
FA=${GENOME_DIR}/Callithrix_jacchus.mCalJac1.pat.X.dna.toplevel.fa
GTF=${GENOME_DIR}/Callithrix_jacchus.mCalJac1.pat.X.112.gtf

mkdir -p ${STAR_INDEX}

/home/ngs/program/anaconda3/envs/rna-seq-pipeline/bin/STAR \
    --runMode genomeGenerate \
    --genomeDir ${STAR_INDEX} \
    --genomeFastaFiles ${FA} \
    --sjdbGTFfile ${GTF} \
    --sjdbOverhang 149 \
    --runThreadN 12 \
    --limitGenomeGenerateRAM 40000000000
```

예상 소요 시간: rat(2.7GB 게놈, 32분) 대비 게놈이 조금 더 커서(2.9GB) 비슷하거나 약간 더 소요 예상
예상 디스크: ~30 GB 총합

## ⚠️ DE_GO 3차 분석 제약사항 (중요)

**Bioconductor에 marmoset 전용 `org.db` 패키지가 없다** (`org.Cjacchus.eg.db` 같은 게 존재하지 않음 —
게놈 서열용 `BSgenome.Cjacchus.UCSC.calJac3/4`만 있고, gene ID ↔ GO/KEGG 매핑용 org.db는 없음).

- 2차 파이프라인(STAR align, featureCounts, QC)은 문제없이 동작함 (org.db는 3차에서만 필요)
- 3차 `RNA-Seq_DE_GO_analysis`의 `03_enrichment_analysis.R`은 `require(organism_db_name)`으로
  **고정 패키지명**을 로드하는 방식이라, 지금 구조로는 marmoset GO enrichment가 막힘
- 대안(향후 필요시 검토):
  - Bioconductor `AnnotationHub`을 통해 동적으로 OrgDb를 가져오는 방식으로 `03_enrichment_analysis.R` 수정
  - 또는 human ortholog로 매핑 후 human org.db(`org.Hs.eg.db`)로 우회 (본 프로젝트의 meta-analysis
    가이드 §5 "전체 정량 후 매핑" 원칙과도 부합 — ortholog 매핑은 어차피 3차에서 수행)
- **현재는 미해결 — marmoset 프로젝트의 DE_GO 3차 분석을 실제로 돌릴 때 다시 논의 필요**

## pipeline_tools.py / prepare_geo_dataset.py 업데이트

완료 (2026-07-03): `prepare_geo_dataset.py`의 `DEFAULTS`, `merge_lanes.py`의 `SPECIES_DEFAULTS`에
`marmoset_mCalJac1` / `marmoset` 항목 추가. 두 스크립트의 `--species` choices에도 `marmoset` 추가.
