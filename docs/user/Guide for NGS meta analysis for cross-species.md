# 종간(Cross-Species) NGS 전사체 메타 분석을 위한 2차 분석(Secondary Analysis) 표준화 가이드

## TL;DR
- **gene ID를 맞추는 것은 reference genome 버전을 맞추는 것만큼 중요하다.** Ensembl/GENCODE stable ID(ENSG/ENSMUSG)를 primary key로 쓰고 gene symbol은 절대 primary key로 쓰지 말 것이며, ortholog 매핑의 안정적 단위도 stable ID다. 2차 분석에서 반드시 확정해야 할 4대 요소는 ①동일 assembly+annotation으로의 raw fastq 재처리, ②raw count(정수) 보존, ③stable gene ID 보존, ④풍부한 provenance/technical metadata 기록이다.
- **종간 비교에서 1:1 ortholog 교집합(common denominator)은 종이 추가될수록, 진화적 거리가 멀수록 급격히 줄어든다.** 인간-마우스는 Ensembl Compara 기준 1:1 ortholog가 15,893개(인간 단백질코딩 유전자의 80%, 마우스의 72%)지만, 닭·토끼·거북까지 포함하면 분석 가능 유전자가 수천 개 수준으로 떨어진다. 따라서 "전체 정량 후 매핑" 전략(각 종을 자기 reference로 완전 정량 → count matrix 단계에서 ortholog 매핑)이 권장되며, 정량 단계에서 미리 1:1 유전자만 정량하는 것은 권장되지 않는다.
- **batch effect 보정과 normalization은 대부분 3차 분석으로 미뤄야 하며, 2차 분석의 임무는 "원자료 보존"이다.** 단, ComBat-seq·메타 분석 통계가 정수 count를 요구하므로 raw count를 반드시 보존하고, TPM/FPKM은 부차적으로만 저장한다. library prep(poly-A vs ribo-depletion), strandedness 같은 보정 불가능한 기술적 변수는 2차 단계에서 반드시 메타데이터로 기록해야 한다.

---

## Key Findings

각 항목에 대해 **[필수]=반드시 맞춰야 함 / [권장]=맞추면 좋음 / [후순위]=3차 분석에서 처리 가능**으로 표기한다.

1. **Reference assembly 버전**: 같은 종 내 서로 다른 assembly(hg19 vs hg38, mm10 vs mm39)는 **[필수]** 동일 버전으로 통일해야 한다. liftOver는 변이/구간 좌표 변환에는 높은 성공률(UCSC liftOver 99.99%)을 보이나 RNA-seq 정량값 자체를 옮기지는 못한다 — fastq부터 재정렬(re-alignment)이 정답이다.
2. **Annotation(GTF/GFF) 버전**: **[필수에 가까운 권장]** 동일 종은 동일 annotation source+release로 통일. annotation은 정량의 feature 정의 자체이므로 RefSeq vs Ensembl vs GENCODE 혼용은 gene 개수·정량값을 바꾼다.
3. **Gene ID 체계**: **[필수]** Ensembl stable ID를 primary key로. gene symbol 금지, version suffix는 transcript→gene 집계 시 처리.
4. **Quantifier 일관성**: **[필수에 가까운 권장]** 동일 quantifier+동일 파라미터로 raw fastq부터 재처리. raw count 저장 필수.
5. **Cross-species ortholog**: **[전략적 결정]** 전체 정량 후 매핑. 1:1 ortholog 우선, Ensembl Compara/BioMart 기준.
6. **기술적 메타데이터**: **[필수 기록]** library prep, strandedness, read length, layout, depth.
7. **Biotype 필터링**: **[권장]** 보존적으로 정량(전체)하고 필터링은 downstream에서 통일.
8. **Batch/normalization**: **[후순위, 단 원자료 보존 필수]**
9. **scRNA-seq 특이사항**: reference/feature/ortholog 처리 추가 고려.
10. **Reproducibility**: provenance metadata 추적, recount3/ARCHS4 활용 검토.

---

## Details

### 1. Reference genome assembly 버전 일치 — [필수]

서로 다른 genome assembly 버전(human GRCh37/hg19 vs GRCh38/hg38, mouse GRCm38/mm10 vs GRCm39/mm39)은 chromosome 좌표 체계가 다를 뿐 아니라 gap이 메워지고, contig가 재배치되며, 일부 gene 정의가 추가·삭제·이동된다. 따라서 같은 종 데이터셋이라도 assembly가 다르면 정량값이 직접 비교 불가능하다.

**liftOver로 해결되는가?** liftOver/CrossMap/NCBI Remap 같은 도구는 **이미 산출된 좌표(변이, peak, BED 구간)**를 한 assembly에서 다른 assembly로 옮기는 도구다. ClinVar 변이를 GRCh37→GRCh38로 변환한 벤치마크(Kim et al., *Genes* 2023, 14(10):1875, PMID 37895222)에서 정확도는 "UCSC liftOver 99.99%(1,570,550/1,570,748), CrossMap 99.81%(1,567,838/1,570,748), NCBI Remap 99.69%"였다. 그러나 이는 "좌표 변환"이지 "발현 정량값 변환"이 아니다. RNA-seq read는 정렬 위치에 따라 어떤 gene에 배정되는지가 달라지므로, assembly가 다르면 gene별 count를 lift할 방법이 없다. 한 출처(Golden Helix)는 "두 assembly 간 완벽한 변환을 얻는 유일한 방법은 옛 데이터의 read를 새 reference에 재정렬하는 것"이라고 명시한다.

**결론**: 동일 종 내 assembly는 반드시 한 버전으로 통일하고, fastq부터 **재정렬(re-alignment)**한다. liftOver는 RNA-seq 정량 통합에는 부적합하다. 권장 기준 버전은 현재(2026년) human=GRCh38, mouse=GRCm39이며, 다른 종도 가장 최신의 안정적 Ensembl/RefSeq assembly로 통일한다.

### 2. Gene annotation (GTF/GFF) 버전 일치 — [필수에 가까운 권장]

동일 assembly라도 annotation source(Ensembl/GENCODE/RefSeq)와 release가 다르면 gene model, transcript 구조, gene 개수, biotype 분류가 달라진다. SEQC/MAQC-III 벤치마크 연구(*Impact of gene annotation choice on the quantification of RNA-seq data*)는 RefSeq annotation이 Ensembl보다 정량 정확도가 높았으나(800개 이상 qPCR 검증 유전자 기준), RefSeq의 최근 확장이 오히려 정확도를 낮췄다고 보고했다. 또 다른 연구(*Impact of human gene annotations on RNA-seq differential expression analysis*)는 annotation의 "mappability" 복잡도가 클수록 DE 분석 성능이 나빠진다고 했다 — annotation이 복잡해질수록(많은 isoform/pseudogene) multi-mapping이 늘어 정량이 불안정해진다.

annotation의 영향은 quantification 단계에서 발생하여 downstream으로 전파되므로, **같은 종 데이터셋은 동일 annotation source + 동일(또는 최대한 근접한) release로 통일**해야 한다. 실무적으로는 human/mouse는 GENCODE(Michael Love 등 Bioconductor 개발자들이 haplotype chromosome 중복 gene ID 문제를 피하기 위해 GENCODE 사용 권장), 다른 종은 Ensembl을 일관되게 쓰는 것이 안전하다.

### 3. Gene ID 체계 표준화 — [필수]

**primary key는 Ensembl stable gene ID(ENSG/ENSMUSG 등)로 한다.** 이유:

- **gene symbol은 불안정하다.** symbol은 시간에 따라 변경(예: ACPT → ACP4), 별칭(alias) 혼재, Excel 자동변환 오류, 그리고 **종간 대소문자 규칙 차이**(인간 전체 대문자 TP53 vs 마우스 첫글자만 대문자 Trp53)가 있어 dataset 간 join 시 silent mismatch가 발생한다. symbol을 join key로 쓰면 데이터 손실이 불가피하다.
- **여러 Ensembl ID가 같은 symbol에 매핑되는 경우**가 흔하다(biomaRt 기준 2,000개 이상의 symbol이 복수 ID와 연결). 따라서 symbol→ID는 one-to-many가 된다.
- Entrez/NCBI Gene ID도 안정적 tracked ID지만, RNA-seq 정량은 보통 Ensembl/GENCODE GTF로 수행되므로 Ensembl ID가 자연스러운 native key다. Entrez/symbol은 **부가 annotation 컬럼**으로만 보관한다.

**Version suffix(예: ENSG00000139618.15) 처리**: GTF의 ID에는 버전이 붙어 있고, AnnotationDbi/biomaRt 같은 매핑 DB는 보통 버전 없는 ID를 쓴다. 실무 권장: transcript→gene 집계 시 tximport의 `ignoreTxVersion = TRUE`로 버전을 제거하거나 `gsub("\\..*","",id)`로 stripping하여 **버전 없는 stable ID를 저장 표준으로** 삼는다. 단, 어떤 annotation release를 썼는지는 metadata에 기록한다(버전을 버리되 "어떤 버전이었는지"는 추적).

**ID mapping 문제**: deprecated/retired ID, one-to-many, many-to-one가 존재한다. biomaRt에서 옛 버전 ID로 질의하면 결과가 누락될 수 있어(최신 버전이 아니면 NA 반환) 버전 stripping이 권장된다. 매핑 시점의 release를 고정하고 기록해야 재현성이 보장된다.

### 4. Quantification 방법의 일관성 — [필수에 가까운 권장]

**alignment-based(STAR+featureCounts/HTSeq) vs pseudo-alignment(Salmon, kallisto):**
- pseudo-aligner들(Salmon, kallisto, Sailfish)은 서로 매우 높은 일치도(R²>0.96)를 보이고, RSEM과도 강하게 일치한다(*Evaluation and comparison of computational tools for RNA-seq isoform quantification*, BMC Genomics 2017).
- featureCounts/HTSeq는 multi-mapping/ambiguous read를 기본적으로 버리므로(featureCounts의 기본은 multi-mapping read drop), homologous sequence가 있는 gene이나 lncRNA에서 Salmon보다 과소계수(undercount)하는 경향이 있다. lncRNA 정량 벤치마크(*Benchmark of long non-coding RNA quantification*)에서 pseudo-aligner와 RSEM이 featureCounts/HTSeq를 능가했다.
- **메타 분석에 서로 다른 quantifier를 섞어도 되는가?** 동일 reference면 quantifier 차이는 비교적 작지만, 정량 단계의 체계적 차이(특히 multi-mapping 처리)는 batch effect의 한 축으로 작용한다. **이상적으로는 동일 quantifier+동일 파라미터로 raw fastq부터 전부 재처리(re-processing)**해야 한다. 이것이 "확정해야 할 사항" 중 가장 중요한 것 하나다. 재처리가 불가능한 일부 데이터셋만 섞는다면 quantifier 출처를 metadata에 기록하고 3차 분석에서 batch 변수로 모델링한다.

**저장 단위 — raw count vs TPM vs FPKM/RPKM:**
- **raw count(정수)를 반드시 저장한다.** DESeq2/edgeR, ComBat-seq, 대부분의 메타 분석 통계가 정수 count를 요구한다. TPM/FPKM은 sample 내 정규화 단위라 sample 간 합이 다르고, composition batch effect를 normalization만으로 제거할 수 없다(ComBat-seq 논문 명시).
- TPM은 시각화·일부 cross-sample 비교에 부가 저장 가능하나 primary가 아니다. FPKM/RPKM은 더 이상 권장되지 않는다.
- Salmon/kallisto를 쓸 경우 **tximport로 transcript→gene 집계**하면서 effective length offset을 함께 생성하여 DESeq2/edgeR에 전달한다. 이것이 isoform usage 변화로 인한 gene-level fold change 편향을 보정한다(Soneson, Love & Robinson 2015). `DESeqDataSetFromTximport`가 적절한 offset을 자동 생성한다. Salmon은 mapping-based 모드에서 **decoy-aware(selective alignment) 인덱스**와 `--gcBias` 사용이 공식 권장된다.

**gene-level vs transcript-level**: 메타 분석, 특히 종간 비교에서는 **gene-level**이 표준이다(transcript 구조는 종간 보존성이 낮고 ortholog는 gene 수준에서 정의됨). transcript-level은 tximport로 gene-level로 집계하되, 원본 transcript 정량(quant.sf)은 보관한다.

### 5. Cross-species ortholog mapping 전략 — [전략적 핵심 결정]

**핵심 원칙: "전체 정량 후 매핑"(quantify-then-map).** 각 종을 자기 자신의 최적 reference+annotation으로 완전하게 정량한 뒤, count matrix 단계에서 ortholog 테이블로 공통 feature space에 매핑하는 것이 표준이다. **정량 단계에서 미리 1:1 ortholog gene만 정량하는 것은 권장하지 않는다** — 이유는 (a) 어떤 종 조합을 분석할지 나중에 바뀔 수 있고, (b) mappability가 종마다 달라 미리 자르면 정보 손실이 크며, (c) 전체 정량을 보존해야 다른 ortholog 정의(1:many 포함)로 재매핑이 가능하기 때문이다.

**1:1 ortholog 교집합의 급격한 축소(common denominator problem)** — 이것이 사용자의 다종(인간·마우스·랫드·개·토끼·닭·거북) 설계에서 가장 중요한 제약이다:

- **인간↔마우스(근연):** Breschi, Gingeras & Guigó(*Comparative transcriptomics in human and mouse*, Nat Rev Genet 2017, PMC6413734)에 따르면 "80% of human and 72% of mouse protein-coding genes have a one-to-one orthologous relationship in the automatically derived Ensembl Compara (15,893)"이며, ENCODE 큐레이션 후에도 15,736개로 거의 동일하다. (단, release/방법론에 따라 ~15,700–17,007개로 변동하므로 실제 사용 release에서 직접 산출 권장.)
- **포유류 + 조류/파충류/어류 추가:** 1:1 교집합이 수천 개로 급감. 녹색아놀도마뱀 genome 연구(Alföldi et al. 2011, *Nature*)에서 인간·마우스·개·주머니쥐·오리너구리·닭·금화조·복어 8종 전체에서 1:1 ortholog는 약 3,994개에 불과했다.
- **닭↔인간:** 닭 genome 논문(*Nature* 2004)에 따르면 인간·닭·복어에서 1:1 ortholog를 갖는 "core" 유전자는 약 7,000개이며, 닭-인간 1:1 ortholog의 아미노산 서열 보존성도 낮아져(중앙값 ~75.3%, 설치류-인간 ~88% 대비) 매핑 신뢰도가 떨어진다.
- **거북 등 양막류(amniote) 다종 교집합:** 서부무늬거북 genome 연구(Shaffer et al., *Genome Biology* 2013)에서 9종 전체 1:1 ortholog는 3,222개, 7종 양막류 4,828개 수준.
- **명시적 일반 원칙:** Church, Mah & Dunn(*PLOS Biology* 2024)은 "the number of one-to-one orthologs decreases rapidly as species are added to the comparison, and as comparisons are made across deeper evolutionary distances"라고 명시한다. 실제로 103종 포유류 비교(Yu et al., *Aging Cell* 2023)에서 전 종 공통 유전자는 989개뿐이어서, 68종 이상 존재 기준으로 완화하여 13,746개 ortholog 그룹을 확보해야 했다. zebrafish의 경우 Ensembl 기준 인간 단백질코딩 유전자의 약 60%만 ortholog가 존재하며 다수가 many-to-many다.

**전략적 권고:**
- 매핑 단위는 반드시 **Ensembl stable gene ID** 기준(symbol 아님).
- **Ensembl Compara/BioMart**를 1차 ortholog source로 사용하고, **orthology confidence == 1** 필터를 기본으로 적용. 대안/보강으로 NCBI HomoloGene, OrthoFinder, eggNOG, InParanoid, OMA를 교차검증.
- **1:1 ortholog 우선**이 기본이나, 너무 적은 gene만 남으면 분석력이 떨어진다. 따라서 (a) 핵심 보존 분석은 strict 1:1 교집합으로, (b) 보조 분석은 종 수를 줄이거나(예: 포유류 그룹만) 1:many를 평균/합산으로 포함하는 relaxed 전략을 병행하는 **단계적(tiered) feature space**를 권장.
- 닭·토끼·거북처럼 annotation이 불완전한 종은 reference 자체의 incompleteness가 정량 편향을 일으킨다(닭 RNA-seq에서 gene feature 배정률이 인간 81.8% 대비 62.2%로 낮음, *A dual transcript-discovery approach*, 2018). 이런 종은 mappability/annotation 품질을 metadata에 기록하고 결과 해석 시 주의.
- mappability 차이로 인한 위양성 DEG를 줄이는 전용 도구(XSAnno 등)도 고려.

### 6. 기술적/실험적 메타데이터 표준화 — [필수 기록]

2차 분석에서 **보정할 수 없는** 변수들이므로 반드시 sample 단위로 기록해야 한다(3차 분석에서 batch 변수/공변량으로 사용):

- **Library prep(poly-A selection vs ribo-depletion)**: 이는 정량되는 gene set 자체를 바꾼다. Zhao, Zhang, Gamini, Zhang & von Schack(*Sci Rep* 2018, 8:4781, DOI 10.1038/s41598-018-23226-4)에 따르면 ribo-depletion은 더 많은 unique transcriptome feature(non-coding)를 잡지만, poly-A selection이 exonic coverage와 단백질코딩 gene 정량 정확도가 높다: "For blood- and colon-derived RNAs, we found that 220% and 50% more reads, respectively, would have to be sequenced to achieve the same level of exonic coverage in the rRNA depletion method compared with the polyA+ selection method." **두 방식 데이터를 섞으면 lncRNA/intron-retaining/pseudogene 영역에서 강한 batch effect**가 생기므로, 가능하면 prep 방식별로 그룹을 나누거나 최소한 protein-coding gene으로 분석을 제한하고, prep 방식을 반드시 batch 변수로 기록.
- **strandedness**: featureCounts `-s 0/1/2`, Salmon `-l A`(자동감지) 등 정량 시 올바른 설정 필수. 잘못 설정하면 정량이 크게 틀어진다. strandedness 정보를 기록.
- **read length, single-end vs paired-end**: read length는 검출 gene 수·mapping bias에 영향(긴 read는 mapping bias 감소, ambiguity 감소). single/paired layout 기록.
- **sequencing depth**: 검출 gene 수와 양의 상관(scRNA-seq에서 검출 gene 수와 depth의 Pearson 상관 ~0.89, read length와는 -0.93). depth 차이는 normalization으로 상당 부분 보정 가능하나 검출 한계(detection limit)는 보정 불가 → 기록 필수.

권장: ENA/SRA 수준의 표준 필드를 채택하여 instrument, layout, strandedness, selection method, read length, 추정 depth, RIN(가능시) 등을 구조화된 sample metadata 테이블로 관리.

### 7. Gene biotype/feature 필터링 일관성 — [권장]

- **정량 시점에는 보존적으로(전체 biotype 포함하여) 정량**하고, 필터링은 분석 직전 단계에서 데이터셋 전체에 동일하게 적용하는 것이 안전하다. 미리 protein-coding만 정량하면 나중에 lncRNA 분석으로 확장 불가.
- 단 **Salmon 등은 quantification 대상 transcriptome 구성에 민감**하다 — 단백질코딩만 인덱싱하면 lncRNA로 갈 read가 잘못 배정될 수 있으므로, **전체 transcriptome(coding+non-coding)을 함께 인덱싱**하는 것이 정량 specificity를 높인다(lncRNA 벤치마크에서 full transcriptome annotation이 specificity 크게 향상).
- 종간 비교에서는 **biotype 분류 기준이 종마다 다를 수 있으므로**(특히 비모델종) 공통 분석에서는 protein-coding 1:1 ortholog를 핵심 set으로 삼는 것이 가장 안전하다.
- **mitochondrial gene, ribosomal gene**: bulk에서는 MT/rRNA 비율을 QC 지표로 기록하고, library prep에 따라 비율이 크게 달라지므로(ribo-depletion에서 잔존 rRNA, globin 등) 필요시 필터. scRNA-seq에서는 MT% 비율이 QC(죽은 세포) 필터의 핵심 지표.

### 8. Batch effect 및 normalization — [후순위, 단 원자료 보존이 2차 분석의 임무]

**2차 분석 vs 3차 분석의 경계가 핵심이다:**
- **2차 분석의 임무는 batch correction을 "하는 것"이 아니라, 그것을 "가능하게 하는 원자료를 보존"하는 것**이다. 구체적으로: (a) **raw integer count 보존**(ComBat-seq, DESeq2, edgeR 모두 정수 요구), (b) batch을 식별할 수 있는 metadata 보존(study, prep, instrument 등), (c) gene ID/feature space 일관성 확보.
- normalization(TMM, RLE, median-of-ratios, CPM/TPM)과 batch correction(ComBat, ComBat-seq, RUV, limma `removeBatchEffect`)은 **3차 분석**에서 수행한다. 특히 **composition batch effect는 단순 normalization으로 제거되지 않으므로**(ComBat-seq 논문, Zhang/Parmigiani/Johnson, *NAR Genomics and Bioinformatics* 2020, lqaa078) raw count 기반 음이항(negative binomial) 모델이 필요하다 — ComBat-seq는 정수 count를 입력받아 정수 보정값을 출력해 DESeq2/edgeR와 호환된다.
- 메타 분석 통계 결합 방식: **effect size 기반**(fixed/random effects model; REM이 이질성에 robust)과 **p-value 기반**(Fisher, Stouffer, adaptively weighted)이 있다. 마이크로어레이+RNA-seq 혼합 메타 분석 비교(Marot et al.; Rau et al.)에서 p-value 결합(특히 inverse-normal/Fisher)이 effect size 결합보다 민감도·gene ranking이 우수하다는 보고가 있다(effect size 방법은 더 보수적). 도구로는 MetaIntegrator, metaVolcanoR, RankProd(rank 기반), scRNA-seq용 scMetaIntegrator 등.
- **함의**: count matrix 단계에서 **각 study별 per-gene 통계(log2FC, SE, p-value)를 산출할 수 있도록 study 구조와 raw count를 보존**하면, effect size 기반과 p-value 기반 메타 분석을 모두 선택할 수 있다. 즉 2차 산출물은 "study별 raw count matrix + 공통 gene ID + 풍부한 metadata"여야 한다.

### 9. scRNA-seq 특이 고려사항

bulk과 공유하는 원칙(동일 reference/annotation, stable gene ID, raw count 보존, metadata) 외에 추가로:
- **reference/feature**: 10x 등은 자체 reference(Cell Ranger) 또는 alevin/STARsolo로 정량. feature(gene) ID는 마찬가지로 Ensembl stable ID로 통일. **feature barcode/gene name 일관성**이 종간 통합 시 join key가 되므로 symbol이 아닌 ID 기반 매핑 필수.
- **종간 integration 시 ortholog 처리**: Seurat v4(CCA/RPCA), fastMNN, Harmony, scVI/scANVI, Scanorama, BBKNN 등 대부분의 통합 알고리즘은 **입력으로 동일 feature 이름(1:1 ortholog)만** 받는다. 따라서 raw count matrix를 1:1 ortholog로 concatenate한 뒤 통합한다. OrthoFinder 등으로 1:1 ortholog set을 만들어 subset.
- **알고리즘 선택(벤치마크 기반)**: BENGAL 벤치마크(*Benchmarking strategies for cross-species integration of single-cell RNA sequencing data*, Nat Commun 2023)에 따르면 근연종은 scVI(신뢰할 cell type annotation이 있으면 scANVI) 또는 Harmony; 원연종은 Seurat v4 방법(RPCA가 대규모에 scalable). **whole-body atlas나 gene homology annotation이 부실한 종**은 **SAMap**이 reciprocal BLAST 기반 gene-gene homology graph로 1:many/many:many까지 활용하여 우수. 1:many/many:many ortholog가 많은 종 쌍에서는 이들을 포함하면 통합이 개선됨.
- **공통 한계**: 1:1 ortholog만 쓰면 상당수 gene이 분석에서 빠진다(예: zebrafish 17,330개 중 최대 6,937개만 homolog로 포함). SAMap/SATURN은 gene sequence similarity를 써서 전체 gene 활용 가능. 종간 cell type은 1:1 대응이 아닐 수 있어 비1:1 cell type 매핑은 여전히 방법론적 난제.

### 10. 실무 모범 사례와 Reproducibility

- **Provenance metadata 추적**: 각 데이터셋별로 (a) reference assembly + 정확한 버전, (b) annotation source + release 번호, (c) quantifier + 버전 + 전체 파라미터, (d) ortholog source + release, (e) 기술적 metadata(§6)를 구조화하여 기록. Salmon은 `tximeta`가 정량에 사용된 transcriptome을 자동 인식·기록하여 provenance를 보존하므로 human/mouse 표준 reference에 특히 유용.
- **워크플로 관리**: Snakemake/Nextflow + 컨테이너(Docker/Singularity)로 파이프라인을 고정. recount3의 Monorail 파이프라인이 이 방식(단일 Docker/Singularity 이미지로 배포).
- **재처리된 공공 리소스 활용 — 메타 분석에 유리한가? (조건부 yes):**
  - **recount3**(Wilks et al., *Genome Biology* 2021, 22:323): 인간 316,443 + 마우스 416,803 run accession 포함, SRA 732,246 runs 등 총 763K 이상의 human/mouse 시퀀싱 run을 Monorail로 균일 처리. annotation-agnostic(base-level coverage) + annotation-dependent(gene/exon) 산출을 모두 제공하여 "human과 mouse 비교, cross-study 비교, 메타 분석"을 명시적 용도로 한다. **자체 데이터도 Monorail로 처리하면 recount3의 어떤 study와도 직접 비교 가능**한 것이 핵심 장점.
  - **ARCHS4**(Lachmann et al., *Nat Commun* 2018): GEO/SRA의 거의 모든 human/mouse RNA-seq를 Kallisto로 GRCh38/GRCm39, Ensembl release 107에 정렬하여 gene/transcript count를 H5로 제공. 공식 사이트 기준 인간 961,625 + 마우스 1,072,742 샘플(2023년 6월 기준 150만+ 샘플).
  - **refine.bio**: 다종 균일 처리 리소스(추가 옵션).
  - **장점**: 동일 파이프라인 재처리는 quantifier/parameter batch effect를 제거 → 메타 분석의 신뢰도를 크게 높인다. **단점/주의**: (a) human/mouse 위주여서 **랫드·개·토끼·닭·거북은 대부분 미포함** → 이들 종은 직접 재처리 필요, (b) 고정된 annotation 버전을 강제하므로 내 분석의 다른 데이터셋과 버전이 맞아야 함, (c) 균일 처리라도 원래 library prep/strandedness 차이는 남으므로 metadata 기반 batch 보정은 여전히 필요.
  - **권고**: human/mouse 데이터는 recount3/ARCHS4의 균일 처리 산출물을 적극 활용하되, **자체 facility 데이터와 비human/mouse 종은 recount3 Monorail 또는 ARCHS4 파이프라인으로 직접 재처리하여 동일 기준에 맞추는** 하이브리드 전략이 최선.

---

## Recommendations

**Stage 0 — 파이프라인 설계 시 즉시 확정(가장 중요, 변경 비용 큼):**
1. 종별 reference assembly와 annotation을 한 source/release로 고정: human=GRCh38+GENCODE, mouse=GRCm39+GENCODE, 그 외=동일 Ensembl release(예: release 113)로 통일. 결정과 버전을 문서화.
2. 단일 quantifier+파라미터 표준 확정. 권장: **Salmon(decoy-aware/selective alignment, `--gcBias`) → tximport(gene-level, offset 포함)**. raw fastq부터 전 데이터셋 재처리를 기본 정책으로.
3. primary key = **Ensembl stable gene ID(version stripped, release 기록)**. symbol/Entrez는 annotation 컬럼으로만.
4. 저장 표준 = **study별 raw integer count matrix(gene-level)** + 부가로 TPM. 원본 transcript 정량 보관.

**Stage 1 — 정량 실행 및 메타데이터:**
5. sample별 구조화 metadata 테이블 구축: library prep(poly-A/ribo-depletion), strandedness, read length, layout, depth, instrument, study ID, RIN. poly-A vs ribo-depletion은 별도 그룹/공변량으로 명시.
6. 전체 transcriptome(coding+non-coding)으로 인덱싱·정량하여 specificity 확보 및 향후 확장성 유지. 필터링은 하지 않고 보존.
7. tximeta/provenance 기록 자동화, Snakemake/Nextflow+컨테이너로 재현성 확보.

**Stage 2 — Ortholog feature space 구축:**
8. Ensembl Compara/BioMart에서 stable ID 기반 1:1 ortholog 테이블 생성(confidence==1). 단계적 feature space: ①core=전 종 1:1 교집합(보존 분석용, 본 설계에서는 수천 개 수준 예상), ②extended=포유류 그룹만 또는 1:many 포함(분석력 확보용).
9. 닭·토끼·거북 등 annotation 불완전 종은 mappability/feature 배정률을 QC로 기록하고 해석 시 주의.

**Stage 3 — Downstream(메타 분석 전용, 2차 산출물 보존이 전제):**
10. raw count에 ComBat-seq(또는 모델 내 batch 항)로 batch 보정, study별 DE 통계 산출 후 effect size(REM) 또는 p-value(Fisher/Stouffer/AW) 기반 메타 분석. scRNA-seq 종간 통합은 1:1 ortholog로 scVI/scANVI/Seurat, 원연·atlas는 SAMap.

**의사결정 변경 임계값(thresholds):**
- 1:1 ortholog core set이 **<2,000 gene**으로 떨어지면 → 종을 phylogenetic 그룹으로 분할하거나 1:many 포함 relaxed 전략으로 전환(103종 포유류 연구에서 전 종 교집합이 989개로 붕괴한 전례 참고).
- 재처리 비용이 과대하고 대상이 human/mouse이면 → recount3/ARCHS4 균일 산출물 직접 사용으로 전환.
- 데이터셋 간 library prep이 혼재(poly-A+ribo-depletion)하면 → 분석을 protein-coding으로 제한하거나 prep별 층화 분석.

---

## Caveats

- **"반드시 맞춰야 할 것"의 우선순위**: (1) reference assembly+annotation 동일화와 (2) gene ID 표준화는 사실상 필수이며 사후 교정이 어렵다. quantifier 통일은 강력 권장이나 일부 불가피한 혼용은 batch 변수로 흡수 가능. normalization/batch correction은 3차로 미뤄도 무방하되 raw count 보존이 절대 전제.
- **1:1 ortholog 수치는 Ensembl release와 방법론(tree-based Compara vs reciprocal best hit)에 따라 변동**한다. 인간-마우스 1:1 ortholog만 해도 출처에 따라 ~15,736(ENCODE 큐레이션)~17,007(Ensembl BioMart 2017)개로 차이가 있으므로, 본문 수치는 근사값으로 받아들이고 실제 분석 시 사용 release에서 직접 산출할 것.
- **비모델종(토끼·거북 등) reference 품질**이 정량의 숨은 변수다. annotation 불완전성은 mappability 편향과 feature 손실을 야기하므로, 이들 종 결과는 보수적으로 해석.
- p-value 기반 vs effect size 기반 메타 분석의 우월성은 **데이터 특성에 의존**한다(일부 연구는 p-value 결합이, 일부는 effect size가 우수). 두 방식 모두 가능하도록 산출물을 보존하는 것이 안전.
- 일부 출처(블로그, Q&A)는 1차 자료가 아니므로 핵심 의사결정은 Bioconductor/Ensembl/GENCODE 공식 문서 및 동료심사 논문을 우선 신뢰할 것.