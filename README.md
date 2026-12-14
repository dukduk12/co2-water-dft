<a id="top"></a>

# H₂O···CO₂ | DFT 연구노트

> **연구 질문** · 물 한 분자와 CO₂ 한 분자가 특정 방향으로 가까워질 때 계산 에너지는 어떻게 변하는가? 함께 놓인 구조가 떨어진 분자보다 안정한 구간이 있는가?

`ORCA 7.0.0` · `B3LYP-D4/def2-SVP` · `Python 3.13.1` · `Matplotlib 3.10.3` · `Git/GitHub`

**한 줄 결론** · 이 고정 방향에서는 3.0 Å가 계산한 12점 중 가장 낮았고(`−10.780 kJ/mol`), 2.0 Å에서는 강하게 반발했습니다(`+154.378 kJ/mol`).

[English](README.en.md) · [거리별 에너지 곡선](results/distance_scan.png) · [거리별 데이터](results/distance_scan.csv) · [계산 입력](inputs/) · [실행 코드](scan_distance.py)

![물과 이산화탄소의 거리별 상호작용 에너지](results/distance_scan.png)

## 1. 무엇을 보기 위해 계산했나

이것은 설치 확인에서 한 단계 나아간 **작은 계산 실험**입니다. 처음에는 H₂O, CO₂, H₂O···CO₂ 세 계를 최적화해 함께 있을 때의 에너지 차이를 얻었습니다. 이번에는 두 분자의 **내부 구조와 상대 방향을 고정**하고 물의 O에서 가까운 CO₂의 O까지의 거리 `R`만 바꿔, 접근할 때의 에너지 변화를 직접 계산했습니다.

가설은 다음과 같습니다. 멀리 있을 때 상호작용 에너지는 0에 가까워지고, 적당한 거리에서는 인력 때문에 음수가 되며, 너무 가까우면 전자구름의 겹침에 따른 반발로 다시 증가할 것입니다. 이는 **한 방향에서의 퍼텐셜 에너지 단면**에 관한 가설이지, 실제 기체·액체·Cu-BTC의 흡착량에 관한 가설은 아닙니다.

## 2. 어떤 이론을 바탕으로 했나

[유기화학의 분자 간 비공유 상호작용](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)에는 정전기적 상호작용, 분산력, 수소 결합 등이 있습니다. 물은 굽은 극성 분자입니다. 선형 CO₂의 **전체 쌍극자는 0**이지만 내부 전하 분포와 사중극자 성질이 있으며, [문헌](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)은 물 O와 CO₂ C 사이 정전기적 인력의 중요성을 지적합니다. 따라서 이 실험은 **분산력만 분리해 측정한 것**이 아닙니다.

ORCA는 각 원자 배치에서 `B3LYP` 밀도범함수이론(DFT)으로 에너지를 근사하고, `D4`로 분산 보정을 더합니다. `def2-SVP`는 전자 상태를 표현하는 기저 집합입니다. [ORCA 매뉴얼](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)에 따라 **최종 에너지에는 D4가 이미 포함**됩니다. 이 계산의 관찰량은 여러 물리적 효과가 합쳐진 **총 에너지 차이**입니다. 특정 결합이나 힘의 기여율을 판정하는 에너지 분해 계산은 하지 않았습니다.

고정 거리 스캔에서는 각 배치의 단일점 에너지 `E(R)`를 구하고, 같은 내부 구조의 단독 분자 에너지를 뺍니다.

```text
V(R) = E(H₂O···CO₂; R) − E(H₂O) − E(CO₂)
```

이 차이는 고정 방향의 **상호작용 에너지 곡선**입니다. `V(R) < 0`이면 그 거리의 계산 에너지가 분리된 두 분자보다 낮습니다. 온도·엔트로피를 포함한 자유에너지, 실험 흡착열, 화학 반응 `CO₂ + H₂O → H₂CO₃`의 에너지는 아닙니다.

## 3. 계산 조건과 재현 방법

| 항목 | 고정한 조건 |
| --- | --- |
| 분자 | 최적화된 H₂O 1개 + CO₂ 1개, 총 6원자. [물 좌표](results/water_opt.xyz), [CO₂ 좌표](results/co2_opt.xyz) |
| 배치 | 물 O를 원점, 물 H가 `+z`를 향함. CO₂의 가까운 O를 `+z`축의 `R`에 놓음. 두 분자는 같은 축 방향으로 정렬 |
| 바꾼 변수 | 물 O–가까운 CO₂ O 거리 `R`: 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 5.0, 6.0, 8.0 Å |
| 고정한 변수 | 분자 내부 결합 길이·각도, 상대 방향, 전하 0, 스핀 다중도 1, 진공, 계산법 |
| ORCA 입력 | `! B3LYP D4 def2-SVP TightSCF SP` · `SP`는 구조 최적화 없이 그 좌표의 에너지만 계산 |
| 기준 에너지 | 두 단독 분자를 **스캔과 같은 고정 구조·계산법**으로 각각 다시 단일점 계산 |

`py -3 scan_distance.py`가 입력 파일을 생성하고 ORCA를 실행해 [`distance_scan.csv`](results/distance_scan.csv)를 만듭니다. `py -3 plot_distance_scan.py`는 CSV로 PNG·SVG 곡선을 만듭니다. 원시 ORCA 출력은 로컬 `runs/distance_scan/`에 남으며 Git에서는 제외합니다. 다른 PC에서는 양자화학 ORCA를 설치하고 `ORCA_BIN` 환경 변수에 실행 파일의 전체 경로를 지정합니다.

단독 분자 기준 에너지는 [기준값 CSV](results/distance_scan_references.csv)에, 14개 계산(기준 2개 + 거리 12개)의 최종 ORCA 에너지·정상 종료 문구는 [출력 발췌](results/distance_scan_output_excerpts.txt)에 보존했습니다.

## 4. 결과와 해석

### 거리 스캔

| 물 O–가까운 CO₂ O 거리 `R` | 상호작용 에너지 `V(R)` | 관찰 |
| ---: | ---: | --- |
| 2.0 Å | +154.378 kJ/mol | 너무 가까워 강한 반발 |
| 2.6 Å | −2.233 kJ/mol | 이 표본부터 분리된 분자보다 낮음 |
| **3.0 Å** | **−10.780 kJ/mol** | **측정한 12점의 최저값** |
| 4.0 Å | −4.280 kJ/mol | 멀어지며 인력이 약해짐 |
| 8.0 Å | −0.367 kJ/mol | 0에 접근하지만 아직 정확히 0은 아님 |

모든 12점의 원시 수치는 [CSV](results/distance_scan.csv)에 있습니다. D4 보정항의 차이도 같은 CSV에 따로 기록했지만, 그 열은 **순수한 분산 결합 에너지**를 뜻하지 않습니다.

곡선의 점은 **ORCA가 실제로 계산한 좌표**이고, 점 사이를 잇는 선은 읽기 쉽게 그린 것입니다. 가장 낮은 **표본 점**은 연속적인 곡선의 정확한 극소점이라고 단정할 수 없습니다. 8.0 Å도 수학적으로 무한히 먼 거리는 아닙니다.

### 앞선 구조 최적화와의 관계

| 계산 | 바꿀 수 있었던 것 | 결과 |
| --- | --- | --- |
| 앞선 [`run.py`](run.py) | 6원자의 좌표를 함께 최적화 | `ΔE = −10.946 kJ/mol` · [CSV](results/energies.csv) · [최적화 구조](results/water_co2.xyz) |
| 이번 [`scan_distance.py`](scan_distance.py) | 내부 구조와 방향은 고정, `R`만 12개 값으로 변경 | 위 곡선과 [CSV](results/distance_scan.csv) |

두 값은 **서로 다른 계산 조건**의 결과입니다. 앞선 최적화 값은 거리 스캔의 한 점으로 옮겨 찍지 않았습니다. 앞선 ORCA 최종 에너지와 D4 항은 [출력 발췌](results/orca-output-excerpts.txt)에서 확인할 수 있습니다. 그 계산의 D4 보정항 차이는 `−2.510 kJ/mol`이지만, 이것도 순수한 분자 간 분산력의 측정값은 아닙니다.

## 5. 결론, 한계, 다음 단계

**결론** · 가설과 맞게 이 고정 방향의 곡선에는 **짧은 거리의 반발**, **중간 거리의 에너지 우물**, **먼 거리에서 0으로 향하는 경향**이 나타났습니다. 가장 낮은 *계산 표본*은 `R = 3.0 Å`, `V = −10.780 kJ/mol`입니다. 따라서 이 조건에서는 일정 거리에서 두 분자를 함께 둔 배치의 계산 에너지가 분리된 경우보다 낮습니다. 이것이 이번 계산으로 직접 뒷받침되는 결론입니다.

**한계** · 이것은 물과 CO₂ 각각 한 분자의 **한 방향·고정 내부 구조·진공 중** 단면입니다. 다른 방향의 더 낮은 구조를 찾지 않았고, 기저 집합 중첩 오차(BSSE), 더 큰 기저 집합, 진동수·영점에너지, 온도·엔트로피, 용매, 많은 분자의 통계적 평균을 평가하지 않았습니다. [Wheatley와 Harvey (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)는 여러 방향을 조사해 물 O가 CO₂ C에 가까운 T자형 부근에서 약 `−11.8 kJ/mol` 규모의 이론적 상호작용 에너지를 보고합니다. 그 수치는 **다른 구조·계산법의 참고값**이며 이번 곡선의 정답선이 아닙니다.

**다음 단계** · CO₂를 회전한 여러 방향의 곡선을 비교하고, 각 후보 구조를 최적화합니다. 이후 진동수로 극소점을 확인하고 BSSE와 기저 집합 의존성을 평가하면 결론이 강해집니다. Cu-BTC 흡착을 주장하려면 실제 결정·구리 결합 자리와 다수의 CO₂/H₂O 배치를 포함하는 별도 모델이 필요합니다.

## 6. 데이터 출처와 참고 문헌

- **직접 생성한 데이터:** 초기 좌표는 예제용으로 정한 [`inputs/`](inputs/)에서 시작했습니다. 최적화된 단독 분자 좌표는 ORCA 출력에서 [H₂O](results/water_opt.xyz)와 [CO₂](results/co2_opt.xyz)로 보존했습니다. 이번 스캔의 입력 좌표·에너지는 [`scan_distance.py`](scan_distance.py)가 생성하며, [기준값](results/distance_scan_references.csv)·[출력 발췌](results/distance_scan_output_excerpts.txt)로 추적할 수 있습니다. 숫자는 문헌에서 복사하지 않았습니다.
- **이론:** [OpenStax *Organic Chemistry* §2.12, 분자 간 상호작용](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules); [ORCA 7.0 D4 매뉴얼](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html); [ORCA 단일점 에너지 안내](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html).
- **비교할 논문:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — 물–CO₂의 여러 방향·거리에 대한 퍼텐셜 에너지 표면과 문헌값; [Kieninger & Ventura, 물–CO₂ 복합체의 구조와 에너지 계산 연구](https://www.sciencedirect.com/science/article/pii/S0166128096047707) — 계산법에 따른 차이를 읽을 때 참고.
- **후속 구조 자료:** [NIST CCCBDB](https://cccbdb.nist.gov/geometries.asp)와 [PubChem 3D 구조](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer)를 다음 입력 구조의 출처로 사용할 수 있습니다. 이번 입력에는 사용하지 않았습니다.

---

**H₂O···CO₂ DFT 연구노트** · 계산 데이터는 로컬 ORCA 7.0 출력에서 생성 · [English](README.en.md) · [맨 위로](#top)
