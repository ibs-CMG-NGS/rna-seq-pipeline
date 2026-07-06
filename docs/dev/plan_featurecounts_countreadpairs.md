# featureCounts fragment-counting 및 config 배선(wiring) 감사

## 배경

2026-06-hiy-human-rna 프로젝트의 low-mapping 샘플(h_RNA_D1_2 등)을 조사하던 중
발견한 문제. STAR 파라미터 튜닝으로 구제 가능한지 확인하는 과정에서, `docs/dev/plan_star_params_config.md`에
이미 기록된 `star_params` 미배선 버그와 **동일한 패턴**의 버그가 featureCounts 쪽에도 있고,
추가로 methods 문서 생성기가 사실과 다른 내용을 인쇄하는 문제까지 발견했다.

## 버그 1: `--countReadPairs` 미적용 → read 수가 fragment 수의 약 2배로 집계됨

### 증상 (실측, h_RNA_D1_2 기준)

| 구분 | Assigned | 비고 |
|---|---|---|
| 원본 파이프라인 결과 (`-p`만 사용) | 41,096,841 | featureCounts 로그: `Count read pairs: no` / `The reads are assigned on the single-end mode` |
| `--countReadPairs -B -C` 로 재계산 | 20,644,221 | 실제 fragment(=read pair) 수 |
| 비율 | **1.99배** | mate 2개를 독립적으로 센 것과 정확히 일치 |

추가로 원본 결과의 `Unassigned_Singleton = 0`도 확인 — `-B`(양쪽 mate 모두 정렬된 pair만 카운트)가
실제로 적용됐다면 이 값이 0일 수 없음. 즉 **`-B`, `-C`도 실제로는 적용되지 않고 있었다.**

### 원인 — `Snakefile:551-571`, `featurecounts_quant` rule

```python
rule featurecounts_quant:
    params:
        paired_flag="-p" if IS_PAIRED else ""
    shell:
        f"""
        featureCounts -T {{threads}} {{params.paired_flag}} \
                      -t {{config[feature_type]}} \
                      -g {{config[attribute_type]}} \
                      -s {{config[strandedness]}} \
                      -a {ANNOTATION_GTF} \
                      -o {{output.counts}} \
                      {{input.bams}} > {{log}} 2>&1
        """
```

`config["featurecounts_params"]`는 **Snakefile 어디에서도 참조되지 않는다.** 실제 커맨드에 들어가는 건
`paired_flag`("-p" 또는 "") 하나뿐이며, `-B`, `-C`, `--countReadPairs`는 config에 뭐라고 적든 절대 적용되지 않는다.
`star_params`와 정확히 같은 클래스의 버그(config는 선언, 실행은 무시).

### 더 심각한 문제 — `generate_methods.py`가 사실과 다른 값을 하드코딩

`scripts/utils/generate_methods.py:304`:

```python
fc_params = config.get("featurecounts_params", "-p -B -C")
```

`featurecounts_params`가 config에 아예 없어도 **methods_section.md는 기본값으로 "-p -B -C"를
실제로 적용된 것처럼 인쇄한다.** 즉 이건 단순 미배선을 넘어서, **실행되지 않은 필터를 문서에는
실행된 것처럼 써놓는 하드코딩된 허위 기본값**이다. hiy-human-rna 프로젝트의
`methods_section.md`에 "-B -C flags were used" 식으로 기록된 내용은 사실이 아니다 — 논문/보고서에
그대로 인용했다면 정정이 필요하다.

## 영향 범위

### 이미 완료된 분석 (예: 2026-06-hiy-human-rna)

- `counts_matrix.txt`의 절대 카운트가 실제 fragment 수의 ~2배로 부풀려져 있음 (샘플별 1.97~1.99배, singleton 비율에 따라 미세하게 다름)
- **DE 분석(DESeq2/edgeR) 자체는 대체로 안전** — library size normalization이 샘플별 배율 차이를 흡수. 다만 배율이 완벽히 균일하지 않고 데이터 품질(오염도)과 약하게 연관되므로, 품질 차이가 처리군/대조군과 우연히 겹치면 미세한 교란 요인 가능
- methods_section.md의 "-B -C 적용" 서술이 허위
- 이미 분석 완료된 프로젝트의 config·산출물은 **이번 조사에서 손대지 않았음** (재분석 금지 원칙 준수)

### 아직 실행 안 된 프로젝트 — `config/projects/2026-06-jjh-mouse-rna.yaml` (시급)

이 config에도 동일하게 `star_params`, `featurecounts_params`가 설정되어 있는데
(`/media/ngs/MainStorage/ygkim/2026/results/2026-06-jjh-mouse-rna` 결과 디렉토리가 아직 없음 → 미실행 확인됨),
**Snakefile을 고치기 전에 이 프로젝트를 실행하면 두 파라미터 모두 조용히 무시된다.**
→ Snakefile 수정이 이 프로젝트 실행 전에 이뤄지면 바로 혜택을 받는 시급한 케이스.

### 버그의 발생 경로

`scripts/utils/pipeline_tools.py`의 프로젝트 config 생성 함수(약 163~173줄)가 새 프로젝트를 만들 때마다
`star_params`, `featurecounts_params`를 항상 채워 넣는다 — 즉 **에이전트로 새 프로젝트를 만들 때마다
이 두 키가 항상 딸려 들어가지만 실제로는 한 번도 적용된 적이 없다.**

반면 `scripts/data/prepare_geo_dataset.py`의 `write_config()` 함수는 이 두 키를 아예 생성하지 않는다
(STAR/featureCounts 기본값 그대로 사용, 허위 문서화 없음) — 이 경로로 만들어진 프로젝트는 이 문제와 무관.

## 수정 계획

### 1. `Snakefile` — `featurecounts_quant` rule 수정

현재 (`Snakefile:551-571`):
```python
rule featurecounts_quant:
    params:
        paired_flag="-p" if IS_PAIRED else ""
    shell:
        f"""
        featureCounts -T {{threads}} {{params.paired_flag}} \
                      -t {{config[feature_type]}} \
                      -g {{config[attribute_type]}} \
                      -s {{config[strandedness]}} \
                      -a {ANNOTATION_GTF} \
                      -o {{output.counts}} \
                      {{input.bams}} > {{log}} 2>&1
        """
```

변경 후:
```python
rule featurecounts_quant:
    params:
        paired_flag="-p" if IS_PAIRED else "",
        extra=config.get("featurecounts_params", "--countReadPairs -B -C" if IS_PAIRED else ""),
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
```

- `featurecounts_params`가 config에 없으면 paired-end는 `--countReadPairs -B -C` 기본 적용 (fragment 단위 집계가
  올바른 기본 동작이어야 하므로, `star_params`처럼 빈 문자열 기본값이 아니라 이쪽은 안전한 기본값을 명시).
- 기존에 `featurecounts_params: -p -B -C`처럼 `-p`를 중복 포함해 적어둔 project config가 있다면
  `--countReadPairs`가 없는 옛날 값이므로 **config 쪽도 함께 교정 필요** (아래 3번 참고).

### 2. `generate_methods.py` — 하드코딩된 허위 기본값 제거

`scripts/utils/generate_methods.py:304`:
```python
fc_params = config.get("featurecounts_params", "-p -B -C")
```
→
```python
fc_params = config.get("featurecounts_params", "--countReadPairs -B -C" if paired else "")
```
그리고 Methods 표에 "Count read pairs"가 실제로 켜져 있는지(`--countReadPairs` 포함 여부)를 명시적으로
한 줄 추가해서, 향후 이런 문서-실행 불일치가 조용히 반복되지 않도록 한다.

### 3. 이미 존재하는 project config들의 `featurecounts_params` 교정

`config/projects/2026-06-jjh-mouse-rna.yaml:34` 등, `-p -B -C`로 적힌 기존 값들은
`--countReadPairs`가 빠져 있으므로 실제로는 여전히 read 단위 집계가 된다.
Snakefile 수정과 함께 **`-p --countReadPairs -B -C`로 값 자체도 교정**해야 한다
(이 프로젝트는 아직 미실행이므로 config 수정에 제약 없음).

### 4. `config/config.yaml` 템플릿에 옵션 노출

`star_params` 항목 근처에 아래 추가 (현재 템플릿엔 `featurecounts_params` 예시가 전혀 없음):
```yaml
# featureCounts extra parameters (optional)
# 미설정 시 paired-end 기본값: --countReadPairs -B -C (fragment 단위 집계 + 양쪽 mate 정렬 요구)
# featurecounts_params: "--countReadPairs -B -C"
```

## 부수 발견 — 감사 중 확인한 나머지 항목 (문제 없음)

Snakefile 전체와 `generate_methods.py`의 모든 `config.get(...)` 호출을 대조한 결과:

| config 키 | 배선 상태 |
|---|---|
| `adapter_r1` / `adapter_r2` / `min_read_length` / `quality_cutoff` (cutadapt) | ✅ 정상 (`Snakefile:470-491`에서 직접 참조) |
| `feature_type` / `attribute_type` / `strandedness` (featureCounts) | ✅ 정상 (`Snakefile:565-567`) |
| `qc_thresholds` (STAR/featureCounts 기반 PASS/WARN/FAIL 판정) | ✅ 정상 — `evaluate_pipeline_qc.py:430-432`에서 실제로 override됨. 다만 **`config.yaml` 템플릿에 예시 블록이 없어서** (`fastqc_evaluation:`엔 있음) 사용자가 존재를 모르기 쉬움 — 문서 개선 여지 (버그는 아님) |
| `prepare_geo_dataset.py`의 `write_config()` | ✅ `star_params`/`featurecounts_params` 자체를 생성하지 않음 — 이 경로로 만든 프로젝트는 이번 이슈와 무관 |

즉 이번에 발견된 "config는 선언, 실행은 무시" 패턴은 **`star_params`, `featurecounts_params` 두 건에 한정**되며,
둘 다 `pipeline_tools.py`의 프로젝트-생성 함수가 채워 넣는 값이라는 공통점이 있다 (에이전트로 새 프로젝트를
만들 때 생기는 경로에서만 발생).

## 주의사항 (기존 STAR 계획 문서와 동일)

- Snakefile 수정은 **실행 중인 잡이 없을 때** 진행 (DAG 재계산 위험)
- 이미 완료된 샘플은 checkpoint로 skip되므로, 기존 프로젝트 재실행은 불필요/무관
- 이미 분석 완료된 프로젝트(hiy-human-rna 등)의 config·counts_matrix는 이번 수정과 무관하게 그대로 둔다
- `2026-06-jjh-mouse-rna`처럼 **아직 실행 전인 프로젝트가 있다면, 이 수정 + config 값 교정을 먼저 적용하고 실행하는 것을 권장**

## 실행 순서 제안

1. `docs/dev/plan_star_params_config.md`의 STAR 수정 적용
2. 본 문서의 featureCounts 수정 적용 (Snakefile + generate_methods.py)
3. `config/config.yaml` 템플릿에 두 옵션 모두 예시로 노출
4. `2026-06-jjh-mouse-rna.yaml`의 `featurecounts_params` 값을 `-p --countReadPairs -B -C`로 교정
5. 위 변경들 이후 신규 프로젝트 1건으로 smoke test (STAR 로그에 필터 파라미터 반영 여부 확인, featureCounts 로그에 `Count read pairs: yes` 확인)
