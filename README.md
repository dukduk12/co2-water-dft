<a id="top"></a>

# CO₂–H₂O DFT 계산 연구 노트

> **연구 질문:** 진공 중에 물 분자 하나와 CO₂ 분자 하나를 선택한 배치로 놓았을 때, 같은 계산 조건에서 두 분자를 따로 최적화한 경우보다 DFT-D4 계산 에너지가 낮은가?

**상태:** 계산·그림 검증 완료 · **계산일:** 2026-12-14 · **문서 갱신:** 2026-12-15

`ORCA 7.0.0` · `B3LYP-D4/def2-SVP` · `Python 3.13.1` · `Matplotlib 3.10.3` · `Git/GitHub`

**바로 가기:** [English](README.en.md) · [입력 파일](inputs/) · [결과 CSV](results/energies.csv) · [에너지 그림](results/association_energy.png) · [최적화 좌표](results/water_co2.xyz)

## 이 프로젝트가 하는 일

물 분자 하나(H₂O), 이산화탄소 분자 하나(CO₂), 두 분자를 함께 놓은 구조(H₂O···CO₂)를 각각 ORCA 7.0.0으로 계산합니다. 세 구조의 에너지를 비교해 **선택한 시작 배치에서 두 분자가 함께 있을 때의 에너지 차이**를 구합니다. 실제로 계산한 예제이며, Cu-BTC 결정이나 기체 흡착 실험을 모델링한 결과는 아닙니다.

![분리된 분자를 0으로 둔 에너지 비교](results/association_energy.png)

## 연구 설계: 무엇을 확인했나요?

| 구분 | 이 프로젝트에서 정한 내용 |
| --- | --- |
| 검증할 주장 | 이 **한 시작 배치**에서 최적화된 H₂O···CO₂의 에너지가, 따로 최적화한 H₂O와 CO₂의 에너지 합보다 낮다 (`ΔE < 0`). |
| 비교 대상 | 분리된 H₂O + CO₂의 에너지 합과 두 분자를 함께 넣은 복합체의 에너지. |
| 동일하게 유지한 조건 | 세 계산 모두 `B3LYP D4 def2-SVP Opt TightSCF`, 중성 전하, 싱글렛, 진공 중 고립된 원자 집합. |
| 관찰량 | 구조 최적화의 수렴 여부, 최종 DFT-D4 에너지(Eh), 결합 에너지 차이 `ΔE`(kJ/mol), 최종 원자 좌표. |
| 판정 범위 | 이 계산 조건과 시작 배치에 대한 **계산 에너지 차이의 부호와 크기**만 확인한다. 실제 흡착성, 용해도, 반응성이나 실험 평형은 판정하지 않는다. |

## 유기화학에서 가져온 이론

[OpenStax *Organic Chemistry* 2.12절](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)은 분자 사이의 비공유 상호작용을 극성에 따른 정전기적 상호작용, 분산력, 수소 결합의 관점에서 설명합니다. 이 프로젝트는 **새 공유 결합을 만드는 반응**이 아니라, 물과 CO₂를 가까이 놓았을 때의 **분자 간 회합**을 묻습니다. 따라서 `CO₂ + H₂O → H₂CO₃` 같은 탄산 생성 반응을 계산한 것이 아닙니다.

물은 굽은 구조와 영구 쌍극자를 갖습니다. [MIT의 분자 극성 자료](https://live.ocw.mit.edu/courses/3-091-introduction-to-solid-state-chemistry-fall-2018/c8f459cf1366e48d0638df989419d11d_MIT3_091F18_REC9.pdf)는 선형 CO₂의 결합 쌍극자가 상쇄됨을 설명합니다. 두 분자의 상대 위치와 방향에 따라 전기적 상호작용과 분산력이 달라질 수 있습니다. 물의 O–H와 CO₂의 O 사이 접촉을 생각해 볼 수 있으나, **현재 총 에너지 하나만으로 ‘수소 결합이 원인’이라고 단정할 수 없습니다**. 각 상호작용의 기여를 분리하는 계산은 수행하지 않았습니다.

CO₂의 **전체 쌍극자가 0**이라는 말은 분자 안의 전하 분포까지 없다는 뜻이 아닙니다. CO₂에는 사중극자 성질이 있고 물에 의해 전자 분포가 변할 수도 있습니다. [Wheatley와 Harvey](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)는 가장 안정한 T자형 근처 구조에서 물의 O와 CO₂의 C 사이 정전기적 인력을 중요하게 설명합니다. 그러므로 이 예제를 “분산력만 보는 실험”이라고 부르면 물리를 놓칩니다.

### 이 계산은 분산력을 본 것인가요?

**분산력만 따로 측정한 것은 아닙니다.** 전자 밀도의 순간적인 요동 때문에 분자 사이에 생기는 인력을 분산 상호작용이라고 합니다. `B3LYP`만으로 부족할 수 있는 이 효과를 `D4` 보정으로 에너지와 구조 최적화에 반영했습니다. 하지만 여기서 보고하는 `ΔE`는 정전기, 분극, 교환 반발, 전자 상관, 구조 변화, D4 보정 등이 합쳐진 **총 계산 에너지의 차이**입니다. 어느 힘이 몇 퍼센트를 설명하는지는 이 계산만으로 알 수 없습니다. [ORCA의 D4 설명](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)도 D4 항이 최종 에너지에 포함된다고 명시합니다.

## 물리학·계산화학적 기반

원자핵을 특정 좌표에 놓으면 전자구조 계산이 그 배치의 에너지를 근사합니다. 원자를 조금씩 옮겨 에너지가 낮아지는 방향을 찾는 것이 **퍼텐셜 에너지 표면 위의 구조 최적화**입니다. ORCA의 `B3LYP`는 Kohn–Sham DFT 함수형이고, `D4`는 이 계산에서 중요한 분산 에너지를 더하는 보정입니다. `def2-SVP`는 전자 상태를 수치적으로 표현하는 기저 집합입니다. [ORCA 구조 최적화 안내](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html)와 [D4 설명](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)을 기준으로 했습니다.

세 계에서 **같은 방법으로 계산한 에너지**를 원자 수가 맞도록 빼서 `ΔE`를 얻습니다. 이 값은 진공 중 고립 분자의 **DFT 에너지와 경험적 D4 보정을 합친 값의 차이**입니다. 온도·엔트로피를 포함한 깁스 자유에너지 `ΔG`나 실험 흡착열이 아닙니다.

### 실제로 계산한 것과 계산하지 않은 것

맞습니다. **양자화학 계산은 ORCA가 수행하고 Python은 실행·결과 정리를 맡았습니다.** 사람이 H₂O와 CO₂의 처음 좌표를 정한 뒤, ORCA가 물만, CO₂만, 둘을 함께 둔 계를 각각 구조 최적화했습니다. 마지막에 `E(둘) − E(물) − E(CO₂)`를 계산했습니다. `Opt` 중에는 원자 사이 거리와 방향도 바뀌지만, **거리를 일정 간격으로 바꾸며 에너지 곡선을 스캔한 것은 아닙니다**. 따라서 “두 분자가 가까워질 때 에너지가 어떻게 변하는가” 전체를 그린 실험은 아닙니다.

실제 기체·액체·다공성 물질에는 많은 분자가 여러 방향과 거리로 존재합니다. 그런 계의 평균 흡착량이나 열역학을 알려면 여러 배치, 온도·압력, 주변 분자와 Cu-BTC 구조까지 포함하는 별도 모델과 샘플링이 필요합니다. 이 노트의 계는 그보다 작은 **6원자 출발 예제**입니다.

## ‘계(system)’는 무엇인가요?

계는 **한 번의 계산에 포함하는 원자 전체**입니다. 여기에는 원자 종류, 처음 놓은 3차원 좌표, 전체 전하, 스핀 다중도가 필요합니다. 이 프로젝트의 계는 세 개입니다.

| 계 | 포함한 원자 | 입력 파일 | 목적 |
| --- | --- | --- | --- |
| 물 | O 1개 + H 2개 | [`water.inp`](inputs/water.inp) | 물만 있을 때의 에너지 |
| CO₂ | C 1개 + O 2개 | [`co2.inp`](inputs/co2.inp) | CO₂만 있을 때의 에너지 |
| 물+CO₂ | 위 원자 6개 | [`water_co2.inp`](inputs/water_co2.inp) | 두 분자를 함께 놓았을 때의 에너지 |

물은 공기나 용매에서 자동으로 들어온 것이 아닙니다. 복합체 입력 파일에 H₂O 원자 세 개를 **명시적으로 넣었습니다**. CO₂도 마찬가지입니다. 다른 분자, 온도, 압력, 액체 물, Cu-BTC 원자는 이 계에 없습니다. 시작 좌표는 사람이 정한 출발점이고, `Opt`가 그 주변에서 에너지가 낮은 구조를 찾습니다.

## 각 프로그램과 파일의 역할

### 사용한 도구 · 인라인 기술 스택

`ORCA 7.0.0` **계산 엔진** — 세 계의 DFT-D4 구조 최적화와 에너지 계산.

`Python 3.13.1` **자동화** — [`run.py`](run.py)로 ORCA 실행·출력 검증·CSV 생성. Python 자체가 DFT를 계산하지는 않습니다.

`Matplotlib 3.10.3` **시각화** — [`plot_results.py`](plot_results.py)로 CSV에서 PNG·SVG 생성.

`Git` · `GitHub` **버전 관리** — 코드, 입력, 작은 결과와 문서의 변경 이력. 저장소는 비공개입니다.

`Avogadro 2.1.0` **선택적 3D 뷰어** — 설치되어 있으나 이번 수치 계산에는 사용하지 않았습니다.

### 데이터 흐름

```mermaid
flowchart LR
  A["세 .inp 입력"] --> B["run.py: 실행"] --> C["ORCA: DFT-D4 계산"] --> D["runs/: 원시 출력"] --> E["run.py: 에너지 추출"] --> F["results/energies.csv"] --> G["plot_results.py"] --> H["에너지 그림"]
```

| 항목 | 역할 |
| --- | --- |
| ORCA | 전자구조와 에너지를 계산하는 **양자화학 엔진**. PC에 별도로 설치하며 GitHub에 포함하지 않습니다. |
| `.inp` | ORCA에 계산법과 원자 좌표를 전달하는 **텍스트 입력 파일**. |
| [`run.py`](run.py) | 세 입력을 차례로 ORCA에 보내고 결과를 읽어 CSV로 정리하는 **자동화 코드**. Python 자체가 DFT를 계산하지는 않습니다. |
| `runs/` | ORCA가 실행 중 만든 출력·임시 파일. 크기가 커서 GitHub에서 제외합니다. |
| [`energies.csv`](results/energies.csv) | 계산에서 추출한 최종 에너지와 차이. |
| [`water_co2.xyz`](results/water_co2.xyz) | 최적화된 6개 원자의 좌표. Avogadro 2 등 XYZ 뷰어로 볼 수 있습니다. |
| [`plot_results.py`](plot_results.py) | CSV에서 [에너지 그림](results/association_energy.png)을 다시 만듭니다. |

## 입력 파일을 한 줄씩 읽기

세 입력 모두 같은 첫 줄을 사용합니다.

```text
! B3LYP D4 def2-SVP Opt TightSCF

* xyz 0 1
O   0.0000   0.0000   0.0000
...
*
```

- `!`: ORCA 계산 키워드의 시작.
- `B3LYP`: 전자 에너지를 근사하는 DFT 함수형. ‘DFT를 한다’는 핵심 선택입니다.
- `D4`: 분자 사이에 중요한 분산 상호작용을 보정합니다.
- `def2-SVP`: 전자 파동함수를 표현하는 유한한 **기저 집합**. 연습에 적당한 크기지만 결과의 정확도를 검증하기에는 더 큰 기저 집합과 비교해야 합니다.
- `Opt`: 입력한 시작 좌표에서 원자 위치를 움직여 구조를 최적화합니다. 처음 좌표가 최종 구조라는 뜻이 아닙니다.
- `TightSCF`: 전자 계산의 수렴 기준을 더 엄격하게 설정합니다.
- `* xyz 0 1`: 원자 좌표를 XYZ 형식으로 적고, 계의 전체 전하는 `0`, 스핀 다중도는 `1`(싱글렛)이라고 지정합니다. 좌표의 단위는 Å입니다. 마지막 `*`는 좌표 목록의 끝입니다.

## 계산과 그림 다시 만들기

Windows PowerShell에서 이 폴더로 이동한 뒤 실행합니다. Python 표준 라이브러리만으로 계산 자동화를 실행할 수 있습니다.

```powershell
py -3 run.py
```

이 PC에서는 `run.py`가 설치된 양자화학 ORCA 7.0의 전체 경로를 사용합니다. 다른 PC에서는 `ORCA_BIN` 환경 변수에 ORCA 실행 파일의 전체 경로를 지정할 수 있습니다. 같은 이름의 별도 앱이 있으므로 `orca`라는 명령만 무작정 실행하지 않습니다.

그림을 다시 만들고 싶으면 Matplotlib을 설치한 뒤 실행합니다.

```powershell
py -3 -m pip install -r requirements-plot.txt
py -3 plot_results.py
```

계산은 `runs/water/`, `runs/co2/`, `runs/water_co2/`에서 각각 진행합니다. 세 출력에 `THE OPTIMIZATION HAS CONVERGED`와 `ORCA TERMINATED NORMALLY`가 있는지 확인하고 마지막 `FINAL SINGLE POINT ENERGY`를 읽습니다.

## 결과는 무슨 뜻인가요?

ORCA 7.0.0으로 이 입력을 실행해 얻은 값은 다음과 같습니다. 에너지의 기본 단위는 Hartree(Eh)입니다.

| 계 | 최종 에너지 (Eh) |
| --- | ---: |
| H₂O | −76.321576977919 |
| CO₂ | −188.362038957014 |
| H₂O···CO₂ | −264.687785055865 |

원자 수가 다른 계의 **절대 에너지를 단순 비교하면 안 됩니다**. 물과 CO₂의 원자 수를 합친 값이 복합체의 원자 수와 같도록 아래 차이를 계산합니다.

```text
ΔE = E(H₂O···CO₂) − E(H₂O) − E(CO₂)
   = −0.004169120932 Eh
   = −10.946 kJ/mol
```

이 그림에서는 **서로 떨어진 H₂O + CO₂의 에너지 합을 0**으로 두고 복합체의 상대 에너지만 표시했습니다. 음수는 이 특정 최적화 구조가 분리된 두 분자보다 계산상 에너지가 낮다는 뜻입니다.

### 숫자의 출처와 다시 확인하는 방법

| 데이터 | 출처와 생성 과정 |
| --- | --- |
| 시작 원자 좌표 | 이 저장소의 [`inputs/*.inp`](inputs/). 예제용으로 직접 정한 시작 좌표이며 논문이나 실험 데이터베이스에서 가져온 구조가 아닙니다. |
| 세 최종 에너지 | 이 PC에서 ORCA 7.0.0을 실행해 얻은 `runs/<계>/<계>.out`의 마지막 `FINAL SINGLE POINT ENERGY`. 수렴·정상 종료 문구와 해당 숫자를 [작은 출력 발췌](results/orca-output-excerpts.txt)에 보존했습니다. |
| `−10.946 kJ/mol` | [`run.py`](run.py)가 위 세 에너지를 빼고 `1 Eh = 2625.499638 kJ/mol`로 환산한 값. [`energies.csv`](results/energies.csv)에 저장했습니다. |
| 그림과 최종 좌표 | CSV에서 [`plot_results.py`](plot_results.py)가 만든 [그림](results/association_energy.png), ORCA 최적화 결과를 담은 [`water_co2.xyz`](results/water_co2.xyz). |

원시 ORCA 출력은 크기 때문에 GitHub에 올리지 않았습니다. 동일한 ORCA 버전과 입력 파일로 `py -3 run.py`를 다시 실행하면 로컬의 `runs/`와 CSV를 재생성할 수 있습니다. **문헌값을 CSV에 복사해 넣은 것이 아닙니다.** 다른 시작 구조를 구하려면 [NIST CCCBDB의 분자 구조 자료](https://cccbdb.nist.gov/geometries.asp)나 [PubChem의 3D 구조 다운로드](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer)를 참고할 수 있습니다. 이 프로젝트의 좌표는 그 자료를 직접 사용하지 않았습니다.

### D4 항을 따로 읽으면

ORCA 출력의 마지막 `Dispersion correction`은 H₂O `−0.000312121 Eh`, CO₂ `−0.001593114 Eh`, 복합체 `−0.002861292 Eh`입니다. 복합체 항에서 두 단독 분자 항을 빼면 **`−0.000956057 Eh = −2.510 kJ/mol`**입니다. 이는 D4 보정항의 *차이*를 확인하는 진단값입니다. 단독 분자와 복합체의 최적화 구조가 달라졌고 다른 상호작용도 함께 변하므로, 이를 순수한 분자 간 분산력이나 결합 에너지의 일정 비율로 해석하면 안 됩니다. `−10.946 kJ/mol`은 D4를 **이미 포함**한 총 에너지 차이이므로 `−2.510`을 다시 더하지 않습니다.

최적화된 좌표에서 물의 H와 가까운 CO₂의 O 사이 거리는 약 **2.50 Å**입니다. 거리 하나나 음의 `ΔE`만으로 특정 결합 유형을 확정할 수 없습니다. [Wheatley와 Harvey의 물–CO₂ 이량체 연구](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)는 물의 O가 CO₂의 C에 가까운 T자형 배치에서 가장 낮은 상호작용 에너지를 보고합니다. 이 저장소는 그 여러 배치를 탐색하지 않았습니다.

### 문헌의 이론값과 비교

[Wheatley와 Harvey (2011)](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)는 여러 방향·거리를 계산한 물–CO₂ 퍼텐셜 에너지 표면에서 T자형에 가까운 구조의 상호작용 에너지를 약 **`−4500 μEh ≈ −11.8 kJ/mol`**로 제시했습니다. 이 값은 보편적인 단일 “정답”이나 직접 측정한 흡착열이 아닙니다. 그 논문은 주로 강체 분자, BSSE 보정, MP2/CCSD(T)와 더 큰 기저 집합을 사용했고, 이 노트는 한 시작 구조의 완화된 `B3LYP-D4/def2-SVP` 에너지 차이입니다. **숫자의 규모만 참고**할 수 있으며, 값이 비슷하다고 계산이 검증된 것은 아닙니다. 논문의 주요 메시지는 상대 방향에 따라 퍼텐셜 에너지가 달라지고, 가장 낮은 구조는 물 O가 CO₂ C에 가까운 쪽이라는 점입니다.

## 이 값으로 말할 수 없는 것

이 값은 **한 시작 배치에 대한, 보정하지 않은 결합(association) 에너지**입니다. 가장 안정한 배치를 찾았다고 증명하지 않았습니다. 진동수 계산으로 극소점인지 확인하지 않았고, 기저 집합 중첩 오차(BSSE), 영점 진동 에너지, 온도·엔트로피, 용매 효과, 함수형·기저 집합 수렴성도 평가하지 않았습니다. 따라서 실험 흡착열이나 Cu-BTC의 CO₂ 흡착 에너지로 해석하면 안 됩니다.

다음 단계는 CO₂의 시작 방향·거리를 여러 개 바꿔 최적화하고, 더 큰 기저 집합과 진동수 계산으로 결과를 확인하는 것입니다. Cu-BTC 자체를 다루려면 구리 결합 자리의 모델과 결정 구조를 따로 정의해야 합니다.

## 참고

- [OpenStax *Organic Chemistry*, 2.12: 분자 간 비공유 상호작용](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)
- [MIT OpenCourseWare: VSEPR와 분자 극성](https://live.ocw.mit.edu/courses/3-091-introduction-to-solid-state-chemistry-fall-2018/c8f459cf1366e48d0638df989419d11d_MIT3_091F18_REC9.pdf)
- [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI: 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)
- [Kieninger & Ventura, 물–CO₂ 복합체의 평형 구조와 결합 에너지에 대한 계산 연구](https://www.sciencedirect.com/science/article/pii/S0166128096047707) — DFT 계산법에 따른 구조·에너지 차이를 비교할 때 참고.
- [NIST CCCBDB: 분자 구조 자료](https://cccbdb.nist.gov/geometries.asp) · [PubChem: 3D 구조 다운로드](https://pubchem.ncbi.nlm.nih.gov/docs/3d-structure-viewer) — 다음 입력 구조를 찾을 때 사용할 수 있는 출처; 이번 입력에는 사용하지 않음.
- [ORCA 7.0: 입력 파일 형식](https://www.faccts.de/docs/orca/7.0/tutorials/first_steps/input_output.html)
- [ORCA 7.0: DFT 단일점 에너지](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html)
- [ORCA 7.0: 구조 최적화](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html)
- [ORCA 7.0: 분산 보정](https://www.faccts.de/docs/orca/7.0/tutorials/prop/disp.html)

---

**Project footer · CO₂–H₂O DFT 계산 연구 노트**

데이터 출처: 이 저장소의 [`inputs/`](inputs/), ORCA 7.0.0 실행의 [출력 발췌](results/orca-output-excerpts.txt)와 [`results/`](results/). 대용량 원시 출력과 ORCA 본체는 저장소에 포함하지 않습니다.

범위: 교육용 1배치 계산 · [English](README.en.md) · [맨 위로](#top)
