# Rat Reference Genome 준비 계획

## 상태: 완료 (2026-07-02)

- Genome fasta / GTF 다운로드 완료 (toplevel 대체 확인)
- STAR index 빌드 완료 — 2026-07-02 05:59 시작, 06:31 종료 (32분), `finished successfully`
- 실제 디스크 사용량: 29GB (`Star_Index/` 25GB) — 예상치(~35GB)보다 적음
- `merge_lanes.py` / `prepare_geo_dataset.py`에 rat 기본값 추가 완료 (commit acfb3fd)
  - 부수적으로 `prepare_geo_dataset.py`의 genome_build fallback이 rat을 몰라 GRCh38로
    떨어지던 버그도 같이 수정함
- `--species rat`으로 GEO 데이터셋 준비 가능한 상태

## 배경

Cross-species meta-analysis (human / mouse / rat)를 위해 rat reference genome,
GTF annotation, STAR index를 사전 준비.

## 선택 근거

| 항목 | 선택 | 근거 |
|---|---|---|
| Genome build | mRatBN7.2 | 현재 표준 (2020). Rnor_6.0은 2014년 구버전 |
| Annotation | Ensembl release 112 | GENCODE는 rat 미지원. Ensembl 112 = GENCODE v46 (human) = GENCODE vM34 (mouse)와 동일 release cycle → cross-species ortholog 일관성 확보 |
| sjdbOverhang | 149 | 150 bp reads 기준, mouse/human과 동일 |

## 디렉토리 구조

```
/media/ngs/MainStorage/genome/rat_mRatBN7.2/
  Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa                 (~3 GB)
  Rattus_norvegicus.mRatBN7.2.112.gtf                         (~0.5 GB)
  Star_Index/                                                 (~26 GB)
```

## 다운로드 파일

Ensembl FTP (release 112):

> **주의**: mouse/human과 달리 rat은 Ensembl에 통합 `primary_assembly.fa.gz`가 없고
> 염색체별로 쪼개진 파일만 제공된다 (`primary_assembly.1.fa.gz` ~ `.20.fa.gz`, `.X`, `.Y`, `.MT`).
> 전체 게놈이 필요하므로 대신 `dna.toplevel.fa.gz`(전체 염색체 + non-chromosomal 포함, 압축 796MB)를 사용한다.

```bash
# Genome (toplevel = 전체 염색체, primary_assembly 통합 파일 없음)
wget https://ftp.ensembl.org/pub/release-112/fasta/rattus_norvegicus/dna/Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa.gz

# GTF
wget https://ftp.ensembl.org/pub/release-112/gtf/rattus_norvegicus/Rattus_norvegicus.mRatBN7.2.112.gtf.gz
```

## STAR index 빌드 커맨드

```bash
GENOME_DIR=/media/ngs/MainStorage/genome/rat_mRatBN7.2
STAR_INDEX=${GENOME_DIR}/Star_Index
FA=${GENOME_DIR}/Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa
GTF=${GENOME_DIR}/Rattus_norvegicus.mRatBN7.2.112.gtf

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

예상 소요 시간: 1.5~2시간 (12 threads)  
예상 디스크: ~35 GB 총합

## 실행 타이밍 (계획 당시)

- 당시 파이프라인(GSE104036 → GSE286075 → GSE173544) 실행 중
- STAR index 빌드는 CPU/메모리 집약 작업 → **파이프라인 완료 후 실행 권장**
- 여유 디스크: 6.2 TB (충분)
- → 실제로는 GSE142445 / GSE234052 파이프라인이 완전히 끝난 뒤(2026-07-02 05:59)에 실행함

## pipeline_tools.py / prepare_geo_dataset.py 업데이트

빌드 완료 후 `prepare_geo_dataset.py`의 `SPECIES_DEFAULTS`에 rat 항목 추가:

```python
"rat": {
    "genome_build": "mRatBN7.2",
    "annotation_source": "Ensembl",
    "annotation_release": "112",
    "genome_dir": "/media/ngs/MainStorage/genome/rat_mRatBN7.2",
    "star_index": "/media/ngs/MainStorage/genome/rat_mRatBN7.2/Star_Index",
    "annotation_gtf": "/media/ngs/MainStorage/genome/rat_mRatBN7.2/Rattus_norvegicus.mRatBN7.2.112.gtf",
},
```

`merge_lanes.py`의 `SPECIES_DEFAULTS`도 동일하게 추가.
