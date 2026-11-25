# 제한효소 선택·탐색 및 예상 DNA 절단 패턴 분석 자동화

## 프로젝트 목적과 현재 상태
여러 DNA 서열에서 지원 효소의 인식 부위와 절단 위치를 탐색하고,
사용자가 고른 효소의 예상 조각 길이를 계산하는 과정을 자동화합니다.
FASTA를 입력받아 효소별 탐색표와 선택 효소의 상세 CSV·그림을 저장합니다.

- 절단 규칙을 확인한 제한효소 10종을 지원합니다.
- 기본 선택은 EcoRI이며, 기본 실행은 선택한 효소만 분석합니다.
- 부위·조각별 상세 CSV는 `--detailed`, 지원 효소 전체 탐색은 `--scan-all`을 명시해야 실행합니다.
- AI 작업 환경에서 자동 테스트 25개 통과를 확인했습니다.
- 사용자가 본인 컴퓨터에서 직접 실행·수정했는지는 아직 확인하지 않았습니다.
- 실제 실험과 시간 절감 효과 측정은 하지 않았습니다.
- 수업의 확정 평가표는 없으므로 적합성과 최종 범위는 교수님께 확인해야 합니다.

## 주차별 기록: 총 4회
11월 19일의 학습·발표·피드백은 학생이 전달한 실제 활동입니다.
나머지 회차는 해당 날짜에 수행한 학습·개발·검증 내용을 추가할 기록입니다.
현재 정리일은 2026-11-25이며, 미래 회차의 계획을 수행 완료로 표시하지 않습니다.

| 회차 | 날짜 | 기록 내용 | 현재 상태 |
|---|---|---|---|
| 1 | [11/19](docs/weeks/01-2026-11-19.md) | 제한효소 학습, 개발 주제 1분 발표, 교수님 피드백 | 실제 활동 기록 |
| 2 | [11/26](docs/weeks/02-2026-11-26.md) | FASTA 처리·절단 좌표·효소별 분석 기능 학습 | 코드 업데이트됨, 회차 기록은 직접 보완 |
| 3 | [12/3](docs/weeks/03-2026-12-03.md) | 효소 종류 확대와 범용성 개선, 테스트 확장 | 기능 초안 구현, 회차 기록 예정 |
| 4 | [최종](docs/weeks/04-final.md) | 완성 기능, 최종 실행·검증, 한계와 회고 | 날짜 미정·미완료 |

### 11/19 피드백과 개선 방향
처음에는 EcoRI 한 종류만 분석하려고 했지만, 교수님으로부터 효소 종류를 늘리는 등
범용성을 더 생각해 보라는 피드백을 받았습니다(학생이 전달한 내용의 요약).
현재 버전은 **지원 효소 10종을 개별 탐색**하고 선택 효소 1종의 상세 절단 패턴을 계산합니다.
이는 검증한 효소 목록이지 모든 제한효소를 뜻하지 않습니다. 여러 효소를 동시에
사용하는 이중 절단은 지원하지 않습니다. 선형 DNA·완전 절단 조건은 유지합니다.

## 학습과 진행 기록
- 위 주차별 기록에서 남아 있는 회차 문서를 확인할 수 있습니다.
- [실행 환경과 검증 기록](VERIFICATION.md)

## 목적
**여러 FASTA 서열에 대해 지원 제한효소를 탐색하고, 선택한 효소의 예상 절단 결과를
자동 계산·저장·시각화하는 것**입니다. 예시 데이터 비교는 프로그램 검증용입니다.

## 입력
`dna_sequences.fasta`는 EcoRI 기능의 회귀 확인용 120 bp 교육용 인공 DNA 3개입니다.
`multi_enzyme_examples.fasta`에는 지원 효소마다 짧은 확인용 서열이 있습니다.
두 FASTA 모두 실제 생물의 유전자 서열이 아닙니다.

## 가정과 좌표
- 입력 가닥은 5′→3′로 적고, 상보 가닥이 존재하는 선형 이중가닥 DNA로 봅니다.
- 지원 효소 10종: EcoRI, BamHI, HindIII, XhoI, PstI, KpnI, EcoRV, HaeIII, AluI, NotI.
- `--list-enzymes`로 효소별 인식 서열과 입력 가닥 절단 표시를 확인할 수 있습니다.
- 효소마다 인식 서열과 절단 오프셋을 적용합니다. EcoRI는 GAATTC의 G 뒤를,
  PstI는 CTGCAG 인식 서열 내부의 효소별 절단 오프셋을 사용합니다.
- 모든 인식 부위가 절단되는 완전 절단을 가정합니다.
- 메틸화, 효소 반응 조건, 말단 근처 절단 효율, 비특이적 절단은 반영하지 않습니다.
- 지원 목록 밖의 효소와 원형 DNA는 지원하지 않습니다.
- 효소를 각각 탐색하는 기능과 여러 효소를 동시에 적용하는 기능은 다릅니다. 동시 절단은 미지원입니다.
- recognition_start_1based는 인식 서열 첫 염기의 1부터 세는 위치입니다.
- cut_after_bp는 입력 가닥 앞에서 해당 수의 염기 뒤를 자른다는 뜻입니다.
- EcoRI에서는 인식 시작과 절단 위치 숫자가 우연히 같지만 다른 효소는 다를 수 있습니다.
- 조각 길이는 입력 가닥의 절단 좌표 차이를 쓰는 통상적 길이 표기입니다.
  상보 가닥의 엇갈린 절단에 따른 돌출 말단을 별도의 조각으로 세지 않습니다.
- DNA_C의 30 bp 조각 2개도 각각 보존합니다. 조각 수와 겔 밴드 수는 다릅니다.
- 그림은 예상 절단 지도와 조각 길이 비교이며 전기영동 시뮬레이션이 아닙니다.

## 내 컴퓨터의 터미널에서 실행
Python이 설치되어 있어야 합니다. 이 README와 코드가 있는 폴더에서
터미널을 열고 운영체제에 맞는 명령을 한 줄씩 실행합니다.

Windows PowerShell:
```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe analyze_restriction.py
.\.venv\Scripts\python.exe test_restriction.py
```

macOS / Linux:
```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python analyze_restriction.py
.venv/bin/python test_restriction.py
```

기본 실행은 EcoRI만 분석합니다. 효소 선택은 `--enzyme PstI`, 상세 CSV 추가 생성은
`--detailed`, 전체 효소 탐색은 `--scan-all`, 지원 목록은 `--list-enzymes`입니다.

Windows PowerShell:
```powershell
.\.venv\Scripts\python.exe analyze_restriction.py --input my.fasta --enzyme PstI
.\.venv\Scripts\python.exe analyze_restriction.py --input my.fasta --enzyme PstI --detailed
.\.venv\Scripts\python.exe analyze_restriction.py --input my.fasta --scan-all --output scan_results
.\.venv\Scripts\python.exe analyze_restriction.py --list-enzymes
```

macOS / Linux:
```bash
.venv/bin/python analyze_restriction.py --input my.fasta --enzyme PstI
.venv/bin/python analyze_restriction.py --input my.fasta --enzyme PstI --detailed
.venv/bin/python analyze_restriction.py --input my.fasta --scan-all --output scan_results
.venv/bin/python analyze_restriction.py --list-enzymes
```

기본 분석과 상세 분석은 `results`, 탐색 전용 결과는 `results_scan`에 저장합니다.
`--scan-all`은 선택 효소 분석과 별개로 실행되며 두 기능을 자동으로 연이어 실행하지 않습니다.
테스트 명령의 마지막에 `Ran 25 tests`와 `OK`가 나오면 자동 검사를 통과한 것입니다.

## Google Colab에서 실행 (선택)
왼쪽 파일 메뉴에 analyze_restriction.py, dna_sequences.fasta,
multi_enzyme_examples.fasta, test_restriction.py, requirements.txt를 업로드합니다.
일반 사용 시 예시 FASTA 중 하나를 입력으로 골라 사용할 수 있습니다.

첫 셀:
```python
%pip install -r requirements.txt
```

다음 셀:
```python
!python analyze_restriction.py --enzyme PstI
!python analyze_restriction.py --enzyme PstI --detailed
!python analyze_restriction.py --scan-all
!python test_restriction.py
```

그림 표시:
```python
from IPython.display import display, Image
display(Image(filename="results/digest_map.png"))
display(Image(filename="results/fragment_lengths.png"))
```

일반 Python 환경에서는 `python -m pip install -r requirements.txt` 후
`python analyze_restriction.py`, `python test_restriction.py` 순서로 실행합니다.
기본 입력과 결과 위치는 스크립트가 있는 폴더 기준입니다.
다른 FASTA는 `python analyze_restriction.py --input my.fasta --output my_results`로 분석합니다.
Colab 실행 환경은 초기화될 수 있으므로 필요한 결과는 내려받으세요.

## 출력
- 기본 실행 (`results`): `summary.csv`, `digest_map.png`, `fragment_lengths.png`
- `--detailed` 추가 실행 (`results`): 기본 파일에 `sites.csv`, `fragments.csv` 추가
- `--scan-all` 실행 (`results_scan`): `enzyme_scan.csv`만 생성
- `summary.csv`: 레코드별 효소·인식 서열·절단 표시·길이·상태·부위 수와 위치·조각 수·조각 길이 합계
- `sites.csv`: 선택 효소 인식 부위별 시작·끝·절단 위치 (상세 옵션만)
- `fragments.csv`: 선택 효소 조각별 입력 가닥 구간과 길이 (상세 옵션만)
- `enzyme_scan.csv`: 모든 레코드×지원 효소의 인식 서열·절단 표시·부위 수·위치·상태 (전체 탐색만)
- PNG 두 개는 선택 효소의 절단 지도와 조각 길이 그림입니다.

긴 FASTA 입력도 CSV에는 전체 기록을 저장합니다. 가독성을 위해 지도는 앞 20개 서열,
조각 길이 그림은 앞 40개 조각만 시각화할 수 있습니다.

CSV 목록 값은 세미콜론으로 구분합니다. 숫자 0은 정상 분석 결과이며,
빈 계산값은 해당 행을 분석하지 못했다는 뜻입니다. 상태는 ok,
empty_sequence, invalid_character로 구분합니다. 중복 ID는 record_no로 구분합니다.
SeqIO는 FASTA를 읽는 동안 일부 공백을 정리할 수 있으므로 원본 파일의
모든 서식 오류를 검출하는 프로그램은 아닙니다.
결과는 같은 출력 폴더에 재실행하면 덮어씁니다. 모드를 바꾸면 해당 모드에서
만들지 않는 이전 CSV·그림만 정리해 오래된 결과가 섞이지 않게 합니다.
정상 레코드가 하나도 없으면 새 그림을 만들지 않고 이전 그림을 정리합니다.

## EcoRI 기본 예시의 손 계산 예상값
| 서열 | 길이 bp | 절단 위치 | 입력 가닥 순서의 조각 길이 bp |
|---|---:|---|---|
| DNA_A | 120 | 20, 80 | 20, 60, 40 |
| DNA_B | 120 | 10, 50 | 10, 40, 70 |
| DNA_C | 120 | 30, 90 | 30, 60, 30 |

모두 내부 절단점 2개, 조각 3개, 조각 길이 합 120 bp여야 합니다.
multi_enzyme_examples.fasta에는 지원 10종 각각의 짧은 확인용 서열이 있습니다.
테스트는 효소별 인식·절단 규칙, 인식 서열 양 끝의 입력, 반복 부위,
전체 효소 탐색, 기본·상세·탐색 모드별 출력 파일, 옵션 충돌과 오류 처리를 검사합니다.
그림의 가독성은 직접 확인해야 합니다.

## 도구와 근거
Biopython SeqIO는 FASTA 읽기, Bio.Restriction은 효소별 절단 좌표 계산,
csv는 결과 전달, Matplotlib은 선택 효소 그림 저장을 담당합니다.
인식 서열 직접 탐색과 라이브러리 절단 좌표를 서로 대조합니다.
Biopython 공식 문서: https://biopython.org/docs/latest/api/Bio.Restriction.html

## 한계와 해석
이 프로그램은 검증한 10종만 지원하며 전체 제한효소를 구현한 것이 아닙니다.
교육용 FASTA는 자연 서열의 분포나 실험 성공률을 보여주지 않습니다.
메틸화·실제 반응 조건·원형 DNA·여러 효소의 동시 절단은 계산하지 않으며,
그림은 전기영동 밴드 예측이 아닙니다. 새 효소는 인식 서열뿐 아니라 양 가닥의
절단 위치, 경계 사례, 조각 길이 검증을 추가한 뒤 지원 목록에 넣어야 합니다.
실행 환경과 실제 테스트 기록은 VERIFICATION.md에 별도로 적습니다.
