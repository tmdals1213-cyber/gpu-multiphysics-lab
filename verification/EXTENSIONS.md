# 소형 모듈 검증 범위

공통 코드의 9개 시험과 독립 확장 12개 시험을 분리했다. 이 표의 455조건은 확장 12개에서 사용한 문제 수의 합계다. 같은 실험을 반복한 표본 수나 제품 신뢰도를 의미하지 않는다.

각 행의 링크에서 남은 검증과 모델 제한을 확인한다. [원시 수치 요약](extensions)은 각 모듈의 입력 소스 해시, CPU와 CUDA의 결과, 두 구현의 차이를 기록한다. 결과는 모델마다 단위와 정규화 기준이 다르다.

| 순서 | 코드와 범위 | 조건 | 확인한 결과 | 다음 단계 |
|---|---|---:|---|---|
| 4 | [습공기](../extensions/moisture.cuh) | 6 | 물·얼음의 개별 침착과 수분·잠열 수지 | [배수·제상](../validation/pending/moisture.md) |
| 5 | [비뉴턴 및 균일 점탄성](../extensions/rheology.cuh) | 96 | 원관 유량 최대 상대오차 8.25 × 10⁻⁸ | [겔의 3D 유동](../validation/pending/rheology.md) |
| 6 | [채널](../extensions/channel.cuh) | 48 | 벽면 혼합 길이와 체적 발열, 점성 극한 | [DNS와 열전달](../validation/pending/channel.md) |
| 7 | [입자](../extensions/settling.cuh) | 64 | 0.5초 시점 54개 접촉, 10개 부유 | [부착과 재비산](../validation/pending/settling.md) |
| 8 | [압력–변위 연성](../extensions/piston.cuh) | 36 | 연속체 이론해 대비 상태 오차 0.000549 → 0.000137 | [구조 자유도 확장](../validation/pending/piston.md) |
| 9 | [배터리 RC](../extensions/cell.cuh) | 48 | 전류 펄스, 휴지, 역전류, 회로 및 열수지 | [열화 데이터](../validation/pending/cell.md) |
| 10 | [압축성 유동](../extensions/euler.cuh) | 5 | 100 → 400셀 밀도 L1 오차 0.0248 → 0.0111 | [다차원 확장](../validation/pending/euler.md) |
| B | [다중격자](../extensions/multigrid.cuh) | 3 | 균일 2D Poisson 제조해로 공간차수 확인 | [계면과 대형 격자](../validation/pending/multigrid.md) |
| C | [국부 세분화와 절단 셀](../extensions/cutmesh.cuh) | 48 | 선형 경계의 면적·모멘트·플럭스 | [움직이는 경계](../validation/pending/cutmesh.md) |
| D | [시간 간격 연성](../extensions/multirate.cuh) | 48 | 교환 에너지 보존과 시간 간격 민감도 | [공간 계면](../validation/pending/multirate.md) |
| E | [영역 분할](../extensions/partition.cuh) | 12 | 한 장치에 두 영역을 배치해 단일 영역과 대조 | [복수 GPU 전송](../validation/pending/partition.md) |
| F | [대리모델](../extensions/surrogate.cuh) | 41 | 25점 학습과 16점 독립 평가, 선택한 후보를 회로로 재계산 | [새로운 형상](../validation/pending/surrogate.md) |

## 후속 에이전트가 확인할 명령

```bash
python check.py --audit
python tools/extension.py --audit --require cuda
python tools/status.py --require small
python tools/status.py --case partition --require scale
```

마지막 명령은 단일 장치에서 얻은 결과만 존재하므로 종료 코드 3을 반환한다. 준비된 수치 모듈과 검증된 산업 응용을 구별하는 정상 동작이다. 소스가 바뀌면 이전 기록을 그대로 적용할 수 없다. 실험 대조와 대규모 검증 결과는 [별도 검토 형식](../validation/reviewed/README.md)에 맞춰 기록한다.
