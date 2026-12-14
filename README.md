# CO₂–H₂O DFT 연습 / CO₂–H₂O DFT starter

**한국어 안내**입니다. [Read in English](README.en.md).

## 이 프로젝트가 하는 일

물 분자 하나(H₂O), 이산화탄소 분자 하나(CO₂), 두 분자를 함께 놓은 구조(H₂O···CO₂)를 각각 ORCA 7.0.0으로 계산합니다. 세 구조의 에너지를 비교해 **선택한 시작 배치에서 두 분자가 함께 있을 때의 에너지 차이**를 구합니다. 실제로 계산한 예제이며, Cu-BTC 결정이나 기체 흡착 실험을 모델링한 결과는 아닙니다.

![분리된 분자를 0으로 둔 에너지 비교](results/association_energy.png)

## ‘계(system)’는 무엇인가요?

계는 **한 번의 계산에 포함하는 원자 전체**입니다. 여기에는 원자 종류, 처음 놓은 3차원 좌표, 전체 전하, 스핀 다중도가 필요합니다. 이 프로젝트의 계는 세 개입니다.

| 계 | 포함한 원자 | 입력 파일 | 목적 |
| --- | --- | --- | --- |
| 물 | O 1개 + H 2개 | [`water.inp`](inputs/water.inp) | 물만 있을 때의 에너지 |
| CO₂ | C 1개 + O 2개 | [`co2.inp`](inputs/co2.inp) | CO₂만 있을 때의 에너지 |
| 물+CO₂ | 위 원자 6개 | [`water_co2.inp`](inputs/water_co2.inp) | 두 분자를 함께 놓았을 때의 에너지 |

물은 공기나 용매에서 자동으로 들어온 것이 아닙니다. 복합체 입력 파일에 H₂O 원자 세 개를 **명시적으로 넣었습니다**. CO₂도 마찬가지입니다. 다른 분자, 온도, 압력, 액체 물, Cu-BTC 원자는 이 계에 없습니다. 시작 좌표는 사람이 정한 출발점이고, `Opt`가 그 주변에서 에너지가 낮은 구조를 찾습니다.

## 각 프로그램과 파일의 역할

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

## 이 값으로 말할 수 없는 것

이 값은 **한 시작 배치에 대한, 보정하지 않은 결합(association) 에너지**입니다. 가장 안정한 배치를 찾았다고 증명하지 않았습니다. 진동수 계산으로 극소점인지 확인하지 않았고, 기저 집합 중첩 오차(BSSE), 영점 진동 에너지, 온도·엔트로피, 용매 효과, 함수형·기저 집합 수렴성도 평가하지 않았습니다. 따라서 실험 흡착열이나 Cu-BTC의 CO₂ 흡착 에너지로 해석하면 안 됩니다.

다음 단계는 CO₂의 시작 방향·거리를 여러 개 바꿔 최적화하고, 더 큰 기저 집합과 진동수 계산으로 결과를 확인하는 것입니다. Cu-BTC 자체를 다루려면 구리 결합 자리의 모델과 결정 구조를 따로 정의해야 합니다.

## 참고

- [ORCA 7.0: 입력 파일 형식](https://www.faccts.de/docs/orca/7.0/tutorials/first_steps/input_output.html)
- [ORCA 7.0: DFT 단일점 에너지](https://www.faccts.de/docs/orca/7.0/tutorials/prop/single_point.html)
- [ORCA 7.0: 구조 최적화](https://www.faccts.de/docs/orca/7.0/tutorials/prop/geoopt.html)
- [ORCA 7.0: 분산 보정](https://www.faccts.de/docs/orca/7.0/tutorials/prop/disp.html)
