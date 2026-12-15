<a id="top"></a>

# H₂O···CO₂ | 분자 간 상호작용 DFT 연구노트

> **연구 질문** · 물과 CO₂가 가까워질 때 에너지 우물은 어디에 생기며, 분자의 방향·기저 집합·BSSE 보정에 따라 그 결론은 어떻게 달라지는가?

`ORCA 7.0.0` · `B3LYP-D4` · `def2-SVP / TZVP / TZVPD` · `Boys–Bernardi CP` · `Python` · `Matplotlib`

**현재 결론** · 고정 T자형·`def2-TZVPD`에서 CP 보정 후 계산한 거리 점 중 최저값은 `R = 2.8 Å`, `−10.886 kJ/mol`입니다. 별도의 실제 DFT-MD 충돌에서는 `43 fs`에 최소 거리 `1.749 Å`를 지나 다시 멀어졌습니다. 두 값은 서로 다른 질문의 결과입니다.

[처음부터 배우는 이론·도구 안내](theory/README.md) · [English](README.en.md) · [보정 곡선 CSV](results/cp_curve.csv) · [접근 영상 MP4](results/approach_static_scan.mp4) · [계산 코드](scan_cp_curve.py)

![T자형 H₂O–CO₂의 BSSE 보정 전후 거리별 에너지 곡선](results/cp_curve.png)

## 1. 무엇을 검증하려 했나

H₂O 한 분자와 CO₂ 한 분자의 **비공유 상호작용**을 가장 작은 모델로 살펴봅니다. 단순히 ORCA 설치를 확인하는 데서 끝내지 않고, 네 가지 질문을 순서대로 검증했습니다.

1. **거리:** 분자를 가까이 하면 인력 구간과 짧은 거리의 반발이 나타나는가?
2. **방향:** 같은 거리라도 CO₂의 O가 물 O를 향할 때와 C가 향할 때 에너지가 다른가?
3. **계산의 신뢰도:** T자형 에너지 우물은 작은 기저 집합의 BSSE 때문에 얼마나 과장되며, CP 보정 곡선은 어떻게 달라지는가?
4. **실제 운동:** 초기 접근 속도를 주면 분자들은 시간에 따라 어디까지 가까워지고, 다시 멀어지는가?

모든 실험은 물·CO₂ 각각 **한 분자**, 진공, 중성·싱글렛으로 제한됩니다. 앞의 에너지 곡선은 정해 둔 구조와 방향의 **정적 전자구조 계산**이고, 마지막 충돌 실험은 같은 원자계의 **시간에 따른 DFT-MD**입니다. Cu-BTC 결정, 실제 용액·기체의 다수 분자, 온도·압력에 따른 흡착량은 모델에 없습니다.

## 2. 바탕 이론과 계산식

### 구조를 읽는 일과 전자를 계산하는 일

| 층위 | 입력과 질문 | 이 노트에서의 도구 |
| --- | --- | --- |
| **화학정보학** | 원자·결합의 그래프, SMILES·SMARTS; 어떤 구조가 있는가? | `RDKit`은 연결 구조·서술자를 다룰 때 유용하지만 이번 에너지를 계산하지 않았음 |
| **양자화학/DFT** | 원자핵의 3차원 좌표를 주고 전자밀도·에너지·힘을 근사; 왜 그 배치의 에너지가 다른가? | `ORCA`가 실제 전자구조 계산을 수행 |
| **분자 동역학(MD)** | 위치·속도·힘으로 다음 원자 위치를 계산; 시간이 지나면 어떻게 움직이는가? | `ORCA`의 DFT 힘 + `Python`의 시간 적분기 |
| **시각화** | 좌표나 전자밀도를 읽기 쉬운 그림으로 표현 | `Avogadro`와 `Matplotlib`; 화면에 보이는 결합선은 자동 추정일 수 있음 |

따라서 이번 충돌은 **DFT와 MD를 함께 사용한 계산**입니다. 일반적인 고전 MD는 미리 정한 힘장으로 원자를 움직이지만, 여기서는 매 시간 단계의 힘을 ORCA의 전자구조 계산에서 가져왔습니다. 도구의 역할, `SP`·`Opt`·`Freq`·`EnGrad`의 차이, HOMO/LUMO와 전자밀도의 구분은 [기초 이론 안내](theory/README.md)에 예제로 설명했습니다.

[유기화학의 분자 간 힘](https://openstax.org/books/organic-chemistry/pages/2-12-noncovalent-interactions-between-molecules)에는 정전기적 상호작용, 분산력, 수소 결합 등이 있습니다. CO₂는 선형이어서 전체 쌍극자는 상쇄되지만, 전하 분포와 사중극자 성질이 있어 상대 방향이 중요합니다. ORCA는 각 좌표의 전자 에너지를 `B3LYP` DFT로 근사하고 `D4` 분산 보정을 더합니다. **그래프는 분산력만의 곡선이 아니라 총 계산 에너지의 차이**입니다. [ORCA D4 설명](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html)

```text
보정 전 V(R) = E(물+CO₂; R) − E(물) − E(CO₂)
CP 보정 V_CP(R) = E(물+CO₂; R) − E(물 | CO₂ 유령) − E(CO₂ | 물 유령)
```

정적 에너지 곡선에서는 두 분자의 내부 구조를 고정하고 물 O–CO₂ C 거리 `R`을 바꿔 **각 점에서 별도 단일점(SP) 계산**을 했습니다. `V < 0`은 그 조건에서 함께 둔 구조의 에너지가 분리된 분자보다 낮다는 뜻입니다. 너무 가까운 거리의 반발과 중간 거리의 인력이 만드는 아래로 파인 부분이 **에너지 우물**입니다. 우물 바닥은 그 **고정 방향의 거리 축에서** 힘이 균형인 지점이며, 실제 온도에서 분자가 가만히 머무는 위치라는 뜻은 아닙니다. 기저 집합·BSSE·유령 원자의 의미는 [초보자용 이론 문서](theory/README.md)에 예시와 함께 설명했습니다.

## 3. 누적 계산 기록

| 기록 | 바꾼 조건 | 남긴 결과 |
| --- | --- | --- |
| 구조 최적화 | 물, CO₂, 한 복합체의 원자 좌표를 각각 최적화 | [`energies.csv`](results/energies.csv), [복합체 XYZ](results/water_co2.xyz) |
| 한 방향 거리 스캔 | 물 O–가까운 CO₂ O 거리 12점, H는 CO₂ 쪽 | [곡선](results/distance_scan.png), [CSV](results/distance_scan.csv) |
| 방향 비교 | 물 H를 반대쪽에 고정, CO₂ 축을 정면/T자형으로 전환. 두 곡선의 거리 축은 **물 O–CO₂ C** | [두 방향 곡선](results/orientation_scan.png), [CSV](results/orientation_scan.csv) |
| 기저 집합·BSSE | T자형 `R = 2.70 Å` 좌표 하나에서 `def2-SVP`, `def2-TZVP`, `def2-TZVPD`와 CP 전후 비교 | [비교 그림](results/bsse_basis.png), [CSV](results/bsse_basis.csv) |
| **T자형 CP 곡선** | 같은 T자형에서 `def2-TZVPD`와 CP를 거리별로 적용 | [위 곡선](results/cp_curve.png), [CSV](results/cp_curve.csv), [접근 영상](results/approach_static_scan.mp4) |
| **실제 DFT 분자 동역학** | 시작 위치와 접근 속도를 주고, ORCA의 힘으로 모든 원자의 위치·속도를 시간에 따라 계산 | [MD 영상](results/aimd_collision.mp4), [궤적 XYZ](results/aimd_collision.xyz), [시간별 CSV](results/aimd_collision.csv) |

표의 숫자를 가로로 섞어 비교할 때에는 **거리의 정의·물 방향·기저 집합·정적 계산인지 MD인지** 먼저 확인해야 합니다. 기저 집합·CP의 효과는 **같은 T자형 고정 좌표**끼리 비교하고, MD는 별도의 시간에 따른 운동으로 읽습니다.

## 4. 관찰한 결과

### 기저 집합과 BSSE

T자형 `R = 2.70 Å`의 **완전히 같은 좌표**에서 다섯 가지 에너지(복합체 1개, 일반 단독 분자 2개, 유령 원자를 둔 단독 분자 2개)를 기저 집합마다 계산했습니다.

| 기저 집합 | 보정 전 | CP 보정 후 | BSSE 보정량 |
| --- | ---: | ---: | ---: |
| `def2-SVP` | −20.780 | −12.580 | +8.200 kJ/mol |
| `def2-TZVP` | −12.975 | −11.904 | +1.071 kJ/mol |
| `def2-TZVPD` | −10.546 | −10.315 | +0.231 kJ/mol |

작은 기저 집합에서 **복합체가 상대 분자의 기저 함수를 빌려 얻은 수치적 이득**이 큽니다. CP 보정량은 기저 집합을 키우자 줄었습니다. 그렇지만 보정 후 값도 서로 같지는 않아서, BSSE만 해결하면 에너지의 정확도가 증명되는 것은 아닙니다. [원시 수치와 출력 발췌](results/bsse_basis_output_excerpts.txt)를 저장했습니다.

### 거리별 CP 보정 곡선

| 물 O–CO₂ C 거리 `R` | 보정 전 | CP 보정 후 | 읽을 점 |
| ---: | ---: | ---: | --- |
| 2.0 Å | +61.254 | +61.629 | 강한 근거리 반발 |
| 2.4 Å | −1.247 | −0.958 | 반발 구간에서 인력 구간으로 전환 |
| 2.7 Å | −10.546 | −10.315 | 기저 집합 비교에 사용한 좌표 |
| **2.8 Å** | **−11.102** | **−10.886** | 계산한 점 중 최저 에너지 |
| 2.9 Å | −11.056 | −10.852 | 바닥 부근의 완만한 변화 |
| 4.0 Å | −4.080 | −3.982 | 인력이 약해지는 구간 |
| 8.0 Å | −0.298 | −0.298 | 분리될수록 0에 접근 |

단위는 모두 `kJ/mol`입니다. 같은 `def2-TZVPD` 기저에서 CP 보정량은 우물 근처인 `R = 2.8 Å`에서 `+0.216 kJ/mol`입니다. 따라서 이 그림에서 `def2-SVP`의 깊은 곡선과 `def2-TZVPD`의 얕은 곡선 간 차이를 **CP 효과만**으로 해석할 수는 없습니다. 기저 집합도 함께 바뀌었습니다. 보정 전후를 분리해서 비교하려면 같은 색 계열의 `def2-TZVPD` 두 곡선을 보아야 합니다.

곡선의 점은 **ORCA 계산값**이며 선은 시각화를 위해 잇습니다. 그래프의 바닥은 계산한 거리 점 중 최저값입니다. 연속적인 곡선의 정확한 극소점, 진동을 포함한 해리 에너지 `D₀`, 온도·엔트로피가 포함된 자유에너지 `ΔG`는 아닙니다.

### 방향을 바꾸면

같은 물 O–CO₂ C 거리 `4.0 Å`에서 정면 배치는 `+2.952`, T자형은 `−5.501 kJ/mol`로 부호부터 달랐습니다. T자형에서는 물 O가 CO₂ C를 향하고, 정면 배치에서는 가까운 CO₂ O가 물 O 쪽으로 나옵니다. 이는 [물–CO₂ 이량체 문헌의 방향 의존성](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf)과 **정성적으로** 연결됩니다. 다만 이 문헌의 약 `−11.8 kJ/mol`은 다른 구조·방법으로 얻은 값이므로 이번 계산의 정답선이 아닙니다.

## 5. 접근 영상은 무엇을 보여 주나

![거리별 독립 계산을 이어 놓은 물–CO₂ 접근 애니메이션](results/approach_static_scan.gif)

[MP4 영상 열기](results/approach_static_scan.mp4) · [영상 생성 코드](animate_approach.py)

화면에서 CO₂가 물 쪽으로 움직이는 모습은 **계산한 거리별 원자 좌표를 차례로 보여 주는 설명용 애니메이션**입니다. 실제로 분자를 속도로 충돌시켜 시간에 따른 궤적을 푼 **분자 동역학(MD) 영상이 아닙니다**. 각 프레임은 따로 ORCA 단일점 계산을 했고, 아래의 점은 그 프레임의 CP 보정 에너지입니다. 그래서 “가까워지면 에너지가 내려가다가 너무 가까워지면 반발한다”를 눈으로 연결할 수 있습니다.

프레임을 만드는 순서는 간단합니다: **물 좌표 고정 → CO₂ 전체를 거리 `R`만큼 평행 이동 → 그 좌표에서 복합체·물(유령 CO₂)·CO₂(유령 물)의 에너지 세 개 계산 → CP 에너지를 그래프에 표시**. 이 과정을 여러 `R`에 반복하고, 계산 점 사이를 영상에서 순서대로 넘깁니다. 원자를 실제로 던지거나 충돌 후의 운동 경로를 예측하지는 않습니다. [실제 MD가 다루는 시간 적분](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html)은 별도 계산입니다.

## 6. 실제 분자 동역학: 충돌 후에는 어떻게 움직이나

![ORCA DFT 힘으로 계산한 물–CO₂ 충돌 궤적](results/aimd_collision.gif)

[MP4 영상 열기](results/aimd_collision.mp4) · [시간별 그래프](results/aimd_collision_plot.png) · [MD 실행 코드](run_aimd_collision.py) · [영상 코드](animate_aimd_collision.py)

이 영상은 위의 정적 거리 스캔과 달리 **실제 시간 적분으로 얻은 원자 궤적**입니다. 처음 물 O–CO₂ C 거리는 `3.2 Å`, 상대 접근 속도는 `0.04 Å/fs`(`4,000 m/s`)이고, 두 분자의 전체 운동량은 0으로 맞췄습니다. `0.5 fs`마다 ORCA가 `B3LYP-D4/def2-SVP`의 에너지 **기울기**를 새로 계산합니다. Python의 velocity-Verlet 적분기는 그 음수인 **힘**으로 6개 원자의 다음 위치와 속도를 구합니다. 온도 조절기를 사용하지 않은 진공 `NVE` 계산입니다. 위 영상의 원자는 계산된 좌표의 `x–z` 투영이며 재생 속도와 별개로 그래프 가로축의 단위는 실제 계산 시간 `fs`입니다. [ORCA의 MD·시간 적분 설명](https://www.faccts.de/docs/orca/7.0/manual/contents/moleculardynamics/moldyn.html)

**관찰** · `121`개 프레임(`0–60 fs`)에서 물 O–CO₂ C 거리는 `3.200 Å → 1.749 Å(43.0 fs) → 2.132 Å(60.0 fs)`로 변했습니다. 즉 주어진 초기 속도에서 접근한 뒤 반발하여 이탈했습니다. 가장 가까운 순간의 위치 에너지는 시작점보다 `+98.460 kJ/mol`, 운동 에너지는 `102.260 → 3.723 kJ/mol`로 바뀌었습니다. 운동 에너지가 위치 에너지로 전환되면서 접근이 멈춘 것입니다. 전체 궤적의 **총에너지 변화 최대 절댓값은 `0.090 kJ/mol`**로, 초기 운동 에너지의 약 `0.09%`입니다. 이는 이번 시간 간격에서 수치 적분이 에너지를 잘 보존했는지 점검한 값입니다.

MD의 위치 에너지는 **실제 움직이는 원자 좌표에서 계산한 보정 전 DFT 에너지**입니다. 앞 절의 고정 구조·`def2-TZVPD`·CP 보정 곡선과 숫자를 직접 겹쳐 해석하지 않습니다. 한 번의 초기 배치·속도에서 얻은 짧은 궤적이므로 충돌 확률이나 열평형 흡착을 나타내지 않습니다.

### 전자밀도도 시간에 따라 볼 수 있나?

![ORCA DFT 전자밀도의 x–z 단면을 MD 시간 순서로 표시](results/aimd_electron_density_slice.gif)

[전자밀도 MP4](results/aimd_electron_density_slice.mp4) · [생성 코드](animate_aimd_density.py) · [원자 궤적 MP4](results/aimd_collision.mp4)

가능합니다. MD 좌표의 `0–60 fs` 구간에서 **14개 시점**을 골라, 각 좌표에서 ORCA의 `B3LYP-D4/def2-SVP` 전자밀도를 다시 계산했습니다. 영상은 그 밀도의 **x–z 평면 단면**을 시간 순서로 보여 줍니다. 색이 밝을수록 해당 위치의 전자밀도가 높습니다. 프레임 사이는 보간하지 않았으며, 각 프레임의 시간은 실제 MD 시간이고 재생 속도는 설명을 위한 것입니다. 이는 전자가 고전적인 입자처럼 움직이는 영상이나 실시간 전자 동역학 계산은 아닙니다.

물과 CO₂ 사이에는 결합선을 그리지 않았습니다. Avogadro는 CUBE의 원자 좌표를 읽으며 가까운 물 O–CO₂ C 사이에 선을 자동 생성할 수 있지만, 그 선은 ORCA가 화학 결합을 판정한 결과가 아닙니다. 특히 이번 궤적의 `43 fs`에서 두 원자 거리는 `1.749 Å`이고 위치 에너지는 시작점보다 `98.460 kJ/mol` 높으며, 이후 다시 멀어집니다. **단면의 밝은 영역이 이어져 보이는 것만으로도 결합 형성을 판정할 수 없습니다.**

## 7. 결론과 남은 질문

**결론** · T자형 고정 배치에서 짧은 거리의 반발과 중간 거리의 에너지 우물이 CP 보정 후에도 남았습니다. `def2-TZVPD`의 계산 점 중 바닥은 `R = 2.8 Å`, `−10.886 kJ/mol`이며, CP는 그 점의 결합을 `0.216 kJ/mol` 덜 강하게 만듭니다. 실제 DFT-MD에서 빠르게 접근한 두 분자는 더 가까운 `1.749 Å`까지 갔다가 반발했습니다. **우물의 바닥**은 고정 구조의 에너지 최저점이고, **충돌의 최소 거리**는 초기 운동 에너지와 시간에 따른 힘이 정한 되돌림점이므로 같을 이유가 없습니다. 어느 쪽도 Cu-BTC 흡착량을 뜻하지 않습니다.

**한계** · 정적 스캔은 분자 내부 구조와 T자형 방향을 고정했고, 기저 집합 세 종류의 비교는 `R = 2.70 Å` 한 점에서 수행했습니다. CP 거리 곡선은 `def2-TZVPD` 한 방법으로만 만들었습니다. MD는 원자를 움직이게 했지만 단 하나의 빠른 초기 충돌이며 `def2-SVP`에서 CP 보정 없이 계산했습니다. 회전각 전체, 평형 구조의 진동·영점에너지, 온도·엔트로피, 용매, 함수형 의존성, 많은 분자의 통계적 평균은 계산하지 않았습니다. 그러므로 실험 흡착열이나 Cu-BTC의 CO₂ 포집 성능으로 해석할 수 없습니다.

**다음 단계** · T자형 부근의 구조 최적화와 진동수 계산으로 국소 극소점을 확인하고, 다른 CO₂ 각도에도 CP를 적용해 에너지 표면을 넓힙니다. 전자밀도 차이·정전기 퍼텐셜을 계산하면 상호작용의 전자적 원인을 더 살필 수 있지만, 현재 영상만으로 전하 이동이나 결합을 확정할 수는 없습니다. Cu-BTC로 확장하려면 구리 결합 자리와 결정 구조를 포함하는 별도 모델이 필요합니다. 약물 독성 예측으로 연결하는 아이디어와 검증 설계는 [이론 문서의 후속 연구 메모](theory/README.md#화학정보학과-독성-예측으로-연결하기)에 따로 적었습니다.

## 8. 재현과 출처

Windows PowerShell에서 양자화학 ORCA 7.0을 설치한 뒤 실행합니다. 다른 PC에서는 `ORCA_BIN`에 ORCA 실행 파일의 전체 경로를 지정합니다.

```powershell
py -3 -m pip install -r requirements-plot.txt
py -3 scan_cp_curve.py
py -3 plot_cp_curve.py
py -3 -m pip install -r requirements-animation.txt
py -3 animate_approach.py
py -3 run_aimd_collision.py
py -3 animate_aimd_collision.py
py -3 animate_aimd_density.py
```

- **데이터 출처:** 처음 좌표는 이 저장소의 [`inputs/`](inputs/)에서 정했습니다. 구조 최적화로 얻은 [물](results/water_opt.xyz)·[CO₂](results/co2_opt.xyz) 좌표를 후속 계산에 사용했습니다. CP 곡선의 각 복합체·유령 원자 에너지는 [CSV](results/cp_curve.csv)와 [ORCA 출력 발췌](results/cp_curve_output_excerpts.txt)에서 추적할 수 있습니다. 논문 숫자를 CSV에 복사하지 않았습니다. 원시 ORCA 출력은 로컬 `runs/`에 남고 Git에서는 제외합니다.
- **MD 기록:** [시간별 좌표 XYZ](results/aimd_collision.xyz)는 ORCA가 정상 종료한 각 힘 계산의 원자 좌표이고, [CSV](results/aimd_collision.csv)는 그 좌표에서 얻은 거리·위치 에너지·운동 에너지·총에너지 변화를 담습니다. [실행 코드](run_aimd_collision.py)에 초기 속도·원자 질량·적분식이 있으며, 단계별 ORCA 입력·출력과 재시작 기록은 로컬 `runs/aimd_collision/`에 보관됩니다.
- **이론:** [처음 배우는 DFT·기저 집합·BSSE](theory/README.md), [ORCA 7.0 counterpoise](https://www.faccts.de/docs/orca/7.0/manual/contents/essentials/counterpoise.html), [ORCA D4](https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/dispersioncorrections.html).
- **비교 문헌:** [Wheatley & Harvey, *J. Chem. Phys.* **134**, 134309 (2011), DOI 10.1063/1.3574345](https://www.nist.gov/system/files/documents/mml/acmd/fluids_modeling/Wheatley-Harvey-905716.pdf) — 여러 방향의 물–CO₂ 퍼텐셜 에너지 표면.

---

**H₂O···CO₂ DFT 연구노트** · 저장소의 현재 계산·그림·해석을 한 문서에 누적 · [English](README.en.md) · [맨 위로](#top)
