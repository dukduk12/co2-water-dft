<a id="top"></a>

# H₂O···CO₂ | DFT 연구노트

> **연구 질문** · 앞서 얻은 T자형 물–CO₂ 에너지 `−20.780 kJ/mol`은 작은 기저 집합 때문에 얼마나 과장되었을까? BSSE를 보정하고 기저 집합을 키우면 값이 어떻게 바뀔까?

`ORCA 7.0.0` · `B3LYP-D4/def2-SVP` · `Python 3.13.1` · `Matplotlib 3.10.3` · `Git/GitHub`

**한 줄 결론** · 같은 T자형 좌표에서 `def2-SVP`의 `−20.780`은 CP 보정 후 `−12.580 kJ/mol`이 되었고, 더 큰 `def2-TZVPD`에서는 보정 후 `−10.315 kJ/mol`이었습니다.

[처음부터 배우는 이론](theory/README.md) · [English](README.en.md) · [BSSE 비교 데이터](results/bsse_basis.csv) · [앞선 방향 비교](results/orientation_scan.png) · [계산 코드](compare_bsse_basis.py)

![기저 집합 및 BSSE 보정 전후의 T자형 물–이산화탄소 에너지 비교](results/bsse_basis.png)

## 1. 무엇을 보기 위해 계산했나

앞선 실험에서 물의 구조·방향을 고정하고 CO₂만 90° 돌렸을 때 T자형에서 깊은 에너지 우물이 나타났습니다. 그러나 그 값은 **작은 `def2-SVP` 기저 집합의 BSSE 미보정 값**이었습니다. 이번에는 **그 T자형 좌표를 그대로 고정**하고, 기저 집합 세 종류와 Boys–Bernardi counterpoise(CP) 보정 전후를 비교합니다. [개념을 처음부터 설명한 별도 문서](theory/README.md)가 있습니다.

가설은 **작은 기저 집합일수록 복합체가 서로의 기저 함수를 빌려 쓰는 BSSE가 크고, CP 보정은 과도하게 음수인 에너지를 덜 음수로 바꿀 것**이라는 것입니다. 또한 더 큰 기저 집합에서는 CP 보정량이 줄어들 것으로 예상했습니다. 이것은 한 고정 구조의 계산 방법 민감도 실험이며, 실제 기체·액체·Cu-BTC의 흡착량 실험은 아닙니다.

## 2. 어떤 이론을 바탕으로 했나

**BSSE를 한 문장으로:** 물과 CO₂를 함께 계산할 때 각각의 전자가 상대 분자의 기저 함수까지 이용할 수 있어, 작은 기저 집합에서 복합체만 수치적으로 유리해지는 오차입니다. **CP 보정**은 각 단독 분자를 계산할 때 상대편 원자는 유령 원자로 두어 **기저 함수만 빌려 주고 핵·전자는 빼는 방법**입니다. 식, ORCA의 `O:` 입력, 기저 집합의 의미는 [초보자용 이론 문서](theory/README.md)에 순서대로 설명했습니다. [ORCA 공식 설명](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html)

[유기화학의 분자 간 비공유 상호작용](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)에는 정전기적 상호작용, 분산력, 수소 결합 등이 있습니다. 물은 굽은 극성 분자입니다. 선형 CO₂의 **전체 쌍극자는 0**이지만 내부 전하 분포와 사중극자 성질이 있으며, [문헌](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)은 물 O와 CO₂ C 사이 정전기적 인력의 중요성을 지적합니다. 따라서 이 실험은 **분산력만 분리해 측정한 것**이 아닙니다.

ORCA는 각 원자 배치에서 `B3LYP` 밀도범함수이론(DFT)으로 에너지를 근사하고, `D4`로 분산 보정을 더합니다. `def2-SVP`는 전자 상태를 표현하는 기저 집합입니다. [ORCA 매뉴얼](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)에 따라 **최종 에너지에는 D4가 이미 포함**됩니다. 이 계산의 관찰량은 여러 물리적 효과가 합쳐진 **총 에너지 차이**입니다. 특정 결합이나 힘의 기여율을 판정하는 에너지 분해 계산은 하지 않았습니다.

고정 거리 스캔에서는 각 배치의 단일점 에너지 `E(R)`를 구하고, 같은 내부 구조의 단독 분자 에너지를 뺍니다.

```text
V(R) = E(H₂O···CO₂; R) − E(H₂O) − E(CO₂)
```

이 차이는 고정 방향의 **상호작용 에너지 곡선**입니다. `V(R) < 0`이면 그 거리의 계산 에너지가 분리된 두 분자보다 낮습니다. 온도·엔트로피를 포함한 자유에너지, 실험 흡착열, 화학 반응 `CO₂ + H₂O → H₂CO₃`의 에너지는 아닙니다.

### 왜 그래프가 ‘안정화된 곳’을 갖나

맞습니다. 짧은 거리에서 반발이 크고, 조금 떨어지면 인력이 우세해 에너지가 내려가며, 아주 멀어지면 상호작용이 사라져 0에 가까워지는 모양은 익숙한 **분자 간 퍼텐셜 에너지 우물**과 닮았습니다. 거리 방향의 힘은 `F_R = −dV/dR`이므로 곡선의 바닥에서는 이 방향의 인력과 반발이 균형을 이룹니다. 다만 **그 방향으로 고정했을 때의 균형**입니다. CO₂가 회전하거나 물이 움직이거나 온도가 생기면 다른 배치가 더 유리할 수 있습니다. 이 곡선은 Lennard–Jones 식을 맞춘 그래프가 아니라 ORCA의 DFT-D4 단일점 계산 결과입니다.

## 3. 계산 조건과 재현 방법

### 이번 실험: 같은 T자형 구조에서 기저 집합·BSSE 비교

| 고정한 것 | 바꾼 것 |
| --- | --- |
| 물 O–CO₂ C 거리 `2.70 Å`인 T자형, 물 H는 CO₂ 반대쪽. 단독 분자와 복합체의 **모든 핵 좌표 동일** | `def2-SVP`, `def2-TZVP`, `def2-TZVPD` 세 기저 집합 |
| `B3LYP D4 TightSCF SP`, 중성·싱글렛, 진공. 구조 최적화 없이 단일점 에너지 계산 | 기저 집합마다 일반 단독 분자 2개와 상대 분자를 **유령 원자**로 둔 단독 분자 2개를 계산해 CP 전후 비교 |

기저 집합 하나당 ORCA 작업 **5개**(복합체 1개, 보통 단독 분자 2개, 유령 원자를 둔 단독 분자 2개)를 계산했습니다. 세 기저 집합에 총 15개입니다. [`compare_bsse_basis.py`](compare_bsse_basis.py)가 입력과 [결과 CSV](results/bsse_basis.csv)·[출력 발췌](results/bsse_basis_output_excerpts.txt)를 만들고 [`plot_bsse_basis.py`](plot_bsse_basis.py)가 위 그림을 만듭니다.

```powershell
py -3 compare_bsse_basis.py
py -3 plot_bsse_basis.py
```

### 앞선 실험: CO₂ 방향 비교

| 항목 | 조건 |
| --- | --- |
| 공통 거리 | 물 O–CO₂ C 거리 `R`; 두 곡선 모두 같은 정의 |
| 공통 배치 | 물 O를 원점에 두고 H는 CO₂의 반대쪽(`−z`)을 향하게 고정. CO₂ C는 `+z`의 `R`에 배치 |
| 정면 배치 `end_on` | CO₂ 축이 접근 방향과 평행: 물 O 쪽에 CO₂ O가 먼저 있음 (`O···O=C=O`) |
| T자형 `t_shaped` | CO₂ 축이 접근 방향과 수직: CO₂ C가 물 O를 향함 |
| 거리 표본 | 공통 2.6–8.0 Å의 13점; T자형 우물 확인을 위해 2.0, 2.2, 2.4, 2.5, 2.65, 2.70, 2.75 Å 추가 |
| 고정한 조건 | 분자 내부 구조, 물 방향, 중성·싱글렛, 진공, `B3LYP D4 def2-SVP TightSCF SP` |

[`scan_orientation.py`](scan_orientation.py)를 실행하면 두 단독 분자 기준값과 방향별 단일점 계산을 수행하고 [CSV](results/orientation_scan.csv)·[기준값 CSV](results/orientation_scan_references.csv)·[ORCA 출력 발췌](results/orientation_scan_output_excerpts.txt)를 만듭니다. [`plot_orientation_scan.py`](plot_orientation_scan.py)가 비교 그래프를 만듭니다.

```powershell
py -3 scan_orientation.py
py -3 plot_orientation_scan.py
```

### 앞선 실험: 한 방향의 거리 스캔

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

### 이번 실험: 기저 집합과 CP 보정의 효과

| 기저 집합 | 보정 전 | CP 보정 후 | BSSE 보정량 |
| --- | ---: | ---: | ---: |
| `def2-SVP` | −20.780 | −12.580 | **+8.200 kJ/mol** |
| `def2-TZVP` | −12.975 | −11.904 | +1.071 kJ/mol |
| `def2-TZVPD` | −10.546 | −10.315 | +0.231 kJ/mol |

**관찰:** 작은 `def2-SVP`에서 CP 보정은 에너지를 **8.200 kJ/mol 덜 음수**로 만듭니다. 더 큰 기저 집합으로 갈수록 CP 보정량이 줄어듭니다. 하지만 보정 후에도 `−12.580`과 `−10.315 kJ/mol`은 다르므로, **BSSE 보정만으로 기저 집합 의존성 전체가 사라지지는 않습니다**. 이는 모두 **같은 고정 구조의 단일점 계산**입니다. [문헌의 약 `−11.8 kJ/mol`](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)과 우연히 비슷한 값이 있어도 방법과 구조가 달라 정확도 검증으로 간주하지 않습니다.

### 앞선 실험: 방향만 바꿔 비교

![정면 배치와 T자형 배치의 물–이산화탄소 에너지 곡선](results/orientation_scan.png)

| 물 O–CO₂ C 거리 `R` | 정면 배치 | T자형 배치 |
| ---: | ---: | ---: |
| 2.6 Å | +745.226 kJ/mol | −20.374 kJ/mol |
| **2.70 Å** | — | **−20.780 kJ/mol (T자형 최저 표본)** |
| 3.0 Å | +176.459 kJ/mol | −18.097 kJ/mol |
| 4.0 Å | +2.952 kJ/mol | −5.501 kJ/mol |
| 8.0 Å | +0.259 kJ/mol | −0.252 kJ/mol |

정면 배치는 **당시 고정한 물 방향에서** 조사한 2.6–8.0 Å 내내 양수였습니다. T자형은 2.0 Å에서 `+42.120 kJ/mol`로 반발하지만, 중간 거리에서 음수 우물을 형성하고 2.70 Å가 표본 중 최저입니다. **같은 `R = 4.0 Å`에서도** 정면 `+2.952`, T자형 `−5.501 kJ/mol`로 부호가 다릅니다. 이는 거리만으로 상호작용을 설명할 수 없고 **방향도 중요하다**는 직접적인 비교입니다. 표의 모든 수치는 [전체 CSV](results/orientation_scan.csv)에 있습니다.

같은 `R`에서 정면 배치의 가까운 CO₂ O는 C보다 약 **1.16 Å** 물 쪽으로 나와 있습니다. T자형에서는 두 CO₂ O가 좌우로 놓입니다. 따라서 두 곡선의 차이는 **가까운 원자 간 거리와 전하 분포가 함께 달라진 결과**입니다. 총 에너지 곡선만으로 정전기와 분산력의 기여를 따로 확정할 수는 없습니다.

이 앞선 T자형 최저값은 `def2-SVP`의 **BSSE 미보정** 값입니다. 위의 새 계산에서 같은 좌표의 CP 보정량이 `+8.200 kJ/mol`임을 확인했습니다. 따라서 곡선의 깊이 `−20.780 kJ/mol`을 그대로 정량적 결합 에너지로 사용하면 안 됩니다. 이번에는 **우물 바닥 한 점만** 보정했으며, 곡선의 모든 거리점을 보정한 것은 아닙니다.

### 앞선 실험: 한 방향의 거리 스캔

![앞선 고정 방향 거리 곡선](results/distance_scan.png)

| 물 O–가까운 CO₂ O 거리 `R` | 상호작용 에너지 `V(R)` | 관찰 |
| ---: | ---: | --- |
| 2.0 Å | +154.378 kJ/mol | 너무 가까워 강한 반발 |
| 2.6 Å | −2.233 kJ/mol | 이 표본부터 분리된 분자보다 낮음 |
| **3.0 Å** | **−10.780 kJ/mol** | **측정한 12점의 최저값** |
| 4.0 Å | −4.280 kJ/mol | 멀어지며 인력이 약해짐 |
| 8.0 Å | −0.367 kJ/mol | 0에 접근하지만 아직 정확히 0은 아님 |

모든 12점의 원시 수치는 [CSV](results/distance_scan.csv)에 있습니다. D4 보정항의 차이도 같은 CSV에 따로 기록했지만, 그 열은 **순수한 분산 결합 에너지**를 뜻하지 않습니다.

이전 스캔에서는 **물 H가 CO₂ 쪽(`+z`)을 향했고**, 거리 축도 **물 O–가까운 CO₂ O**였습니다. 그다음 방향 비교에서는 물 H가 반대로 향하고 **물 O–CO₂ C**를 거리 축으로 씁니다. 따라서 이전의 `−10.780 kJ/mol` 우물을 이번 정면 곡선과 **같은 조건의 결과처럼 직접 겹쳐 비교하면 안 됩니다**. 물까지 뒤집으면 정면 곡선도 달라진다는 점 자체가 방향 의존성입니다.

곡선의 점은 **ORCA가 실제로 계산한 좌표**이고, 점 사이를 잇는 선은 읽기 쉽게 그린 것입니다. 가장 낮은 **표본 점**은 연속적인 곡선의 정확한 극소점이라고 단정할 수 없습니다. 8.0 Å도 수학적으로 무한히 먼 거리는 아닙니다.

### 앞선 구조 최적화와의 관계

| 계산 | 바꿀 수 있었던 것 | 결과 |
| --- | --- | --- |
| 앞선 [`run.py`](run.py) | 6원자의 좌표를 함께 최적화 | `ΔE = −10.946 kJ/mol` · [CSV](results/energies.csv) · [최적화 구조](results/water_co2.xyz) |
| 이번 [`scan_distance.py`](scan_distance.py) | 내부 구조와 방향은 고정, `R`만 12개 값으로 변경 | 위 곡선과 [CSV](results/distance_scan.csv) |

두 값은 **서로 다른 계산 조건**의 결과입니다. 앞선 최적화 값은 거리 스캔의 한 점으로 옮겨 찍지 않았습니다. 앞선 ORCA 최종 에너지와 D4 항은 [출력 발췌](results/orca-output-excerpts.txt)에서 확인할 수 있습니다. 그 계산의 D4 보정항 차이는 `−2.510 kJ/mol`이지만, 이것도 순수한 분자 간 분산력의 측정값은 아닙니다.

## 5. 결론, 한계, 다음 단계

**결론** · 앞선 방향 스캔은 T자형이 정면 배치보다 유리한 에너지 우물을 가짐을 보였습니다. 그러나 그 바닥의 `−20.780 kJ/mol`은 작은 기저 집합에서 크게 과장된 미보정 값이었습니다. **같은 좌표에서** CP 보정 후 `def2-SVP`는 `−12.580`, `def2-TZVP`는 `−11.904`, `def2-TZVPD`는 `−10.315 kJ/mol`입니다. CP 보정량이 `+8.200 → +1.071 → +0.231 kJ/mol`로 감소한 것이 이번 실험의 핵심 관찰입니다.

**한계** · CP·기저 집합 비교는 **T자형 한 좌표**에서만 했습니다. 세 기저 집합별로 구조를 다시 최적화하지 않았고, 거리 곡선 전체에도 CP를 적용하지 않았습니다. 함수형 오차, 진동수·영점에너지, 온도·엔트로피, 용매, 다른 회전각과 많은 분자의 통계적 평균도 남아 있습니다. [Wheatley와 Harvey (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)의 약 `−11.8 kJ/mol`은 **다른 구조·방법의 문헌 참고값**이지 이번 계산의 정답선이 아닙니다.

**다음 단계** · T자형 주변 거리도 큰 기저 집합과 CP로 다시 계산해 **보정된 곡선**을 만들고, CO₂의 중간 회전각과 구조 최적화·진동수 계산을 살펴봅니다. Cu-BTC 흡착을 주장하려면 실제 결정·구리 결합 자리와 다수의 CO₂/H₂O 배치를 포함하는 별도 모델이 필요합니다.

## 6. 데이터 출처와 참고 문헌

- **직접 생성한 데이터:** 초기 좌표는 예제용으로 정한 [`inputs/`](inputs/)에서 시작했고, 최적화된 단독 분자 좌표는 [H₂O](results/water_opt.xyz)와 [CO₂](results/co2_opt.xyz)에 있습니다. 이번 CP 비교의 다섯 원시 에너지는 [`bsse_basis.csv`](results/bsse_basis.csv)와 [ORCA 출력 발췌](results/bsse_basis_output_excerpts.txt)에서 추적할 수 있습니다. 앞선 [방향 비교](results/orientation_scan.csv)와 [한 방향 거리 스캔](results/distance_scan.csv)도 이 저장소에서 직접 계산했습니다. 숫자는 문헌에서 복사하지 않았습니다.
- **처음 배우는 이론:** [DFT·기저 집합·BSSE·유령 원자 해설](theory/README.md). 원전은 [OpenStax의 분자 간 상호작용](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules), [ORCA 7.0 counterpoise](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html)와 [D4 매뉴얼](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).
- **비교할 논문:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — 물–CO₂의 여러 방향·거리에 대한 퍼텐셜 에너지 표면과 문헌값; [Kieninger & Ventura, 물–CO₂ 복합체의 구조와 에너지 계산 연구](https://www.sciencedirect.com/science/article/pii/S0166128096047707) — 계산법에 따른 차이를 읽을 때 참고.
- **후속 구조 자료:** [NIST CCCBDB](https://cccbdb.nist.gov/geometries.asp)와 [PubChem 3D 구조](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer)를 다음 입력 구조의 출처로 사용할 수 있습니다. 이번 입력에는 사용하지 않았습니다.

---

**H₂O···CO₂ DFT 연구노트** · 계산 데이터는 로컬 ORCA 7.0 출력에서 생성 · [English](README.en.md) · [맨 위로](#top)
