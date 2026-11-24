# EcoRI 인식 부위 탐색 및 예상 DNA 절단 패턴 분석 자동화

## 프로젝트 목적과 현재 상태
여러 DNA 서열에서 EcoRI 인식 부위와 절단 위치를 찾고 예상 조각 길이를
계산하는 과정을 자동화합니다. FASTA를 입력받아 CSV와 그림을 저장합니다.
같은 길이·같은 인식 부위 수를 가진 예시 서열의 비교는 프로그램의 작동과
계산 정확성을 검증하기 위한 사례이며, 실제 입력에 이 조건이 필수인 것은 아닙니다.

- 코드·교육용 입력·자동 테스트·예시 결과를 준비했습니다.
- AI 작업 환경에서 테스트 9개 통과와 예시 그림을 확인했습니다.
- 사용자가 본인 컴퓨터에서 직접 실행·수정했는지는 아직 확인하지 않았습니다.
- 실제 실험과 시간 절감 효과 측정은 하지 않았습니다.
- 수업의 확정 평가표는 없으므로 적합성과 최종 범위는 교수님께 확인해야 합니다.

## 주차별 기록: 총 4회
11월 19일의 학습·발표·피드백은 학생이 전달한 실제 활동입니다.
나머지 회차는 해당 날짜에 수행한 학습·개발·검증 내용을 추가할 기록입니다.
현재 정리일은 2026-11-24이며, 미래 회차의 계획을 수행 완료로 표시하지 않습니다.

| 회차 | 날짜 | 기록 내용 | 현재 상태 |
|---|---|---|---|
| 1 | [11/19](docs/weeks/01-2026-11-19.md) | 제한효소 학습, 개발 주제 1분 발표, 교수님 피드백 | 실제 활동 기록 |
| 2 | [11/26](docs/weeks/02-2026-11-26.md) | 첫 코드 소개, FASTA 처리·절단 좌표·검증 흐름 학습 | 코드 준비됨, 회차 기록은 예정 |
| 3 | [12/3](docs/weeks/03-2026-12-03.md) | 효소 종류 확대와 범용성 개선, 테스트 확장 | 계획 |
| 4 | [최종](docs/weeks/04-final.md) | 완성 기능, 최종 실행·검증, 한계와 회고 | 날짜 미정·미완료 |

### 11/19 피드백과 개선 방향
처음에는 EcoRI 한 종류만 분석하려고 했지만, 교수님으로부터 효소 종류를 늘리는 등
범용성을 더 생각해 보라는 피드백을 받았습니다(학생이 전달한 내용의 요약).
현재 공개한 코드는 **EcoRI 전용 1차 구현**입니다. 여러 효소 중 분석할 효소를
선택하는 방향을 우선 검토하며, 아직 여러 효소 지원을 구현했다고 주장하지 않습니다.
여러 효소의 개별 분석과 여러 효소를 동시에 처리하는 이중 절단은 별개이므로,
지원 범위는 구현·검증 후 명시합니다. 선형 DNA·완전 절단 조건은 우선 유지합니다.

## 학습과 진행 기록
- [공부한 개념과 확인할 항목](docs/study.md)
- [4회차 진행 기록과 현재 개발 상태](docs/progress.md)
- [11/19 발표·피드백 기록과 후속 대본 초안](docs/presentation.md)
- [AI 활용 내역과 직접 검증할 내용](docs/ai_usage.md)
- [실행 환경과 검증 기록](VERIFICATION.md)

## 질문
다음 질문은 예시 데이터의 검증·설명에 사용합니다.
길이와 EcoRI 인식 부위 수가 같은 선형 DNA라도, 인식 위치가 다르면
예상 절단 조각의 길이 구성은 달라질까?

## 입력
`dna_sequences.fasta`는 직접 설계한 교육용 인공 DNA 3개입니다.
모두 120 bp, EcoRI 인식 부위 2개이며 실제 생물의 유전자가 아닙니다.
배경은 위치를 손으로 확인하기 쉬운 반복 서열입니다.

## 가정과 좌표
- 입력 가닥은 5′→3′로 적고, 상보 가닥이 존재하는 선형 이중가닥 DNA로 봅니다.
- EcoRI 인식 서열은 GAATTC이며 입력 가닥의 G 뒤에서 자릅니다: G|AATTC.
- 모든 인식 부위가 절단되는 완전 절단을 가정합니다.
- 메틸화, 효소 반응 조건, 말단 근처 절단 효율, 비특이적 절단은 반영하지 않습니다.
- 원형 DNA와 다른 제한효소는 지원하지 않습니다.
- recognition_start_1based는 인식 서열 첫 염기의 1부터 세는 위치입니다.
- cut_after_bp는 입력 가닥 앞에서 해당 수의 염기 뒤를 자른다는 뜻입니다.
- EcoRI는 G 뒤를 자르므로 두 좌표의 숫자가 우연히 같습니다. 개념은 다릅니다.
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

분석 명령이 CSV 3개와 그림 2개를 results 폴더에 만듭니다.
테스트 명령의 마지막에 `Ran 9 tests`와 `OK`가 나오면 준비한 검사를 통과한 것입니다.
다음 실행부터는 환경 생성과 설치를 반복할 필요 없이 분석 명령만 실행합니다.
다른 이름의 FASTA를 분석하려면 분석 명령 뒤에 `--input my.fasta --output my_results`를 붙입니다.

## Google Colab에서 실행 (선택)
왼쪽 파일 메뉴에 analyze_restriction.py, dna_sequences.fasta,
test_restriction.py, requirements.txt를 업로드합니다. 같은 폴더에 두세요.

첫 셀:
```python
%pip install -r requirements.txt
```

다음 셀:
```python
!python analyze_restriction.py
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
- results/summary.csv: 레코드별 길이, 상태, 인식 위치, 절단 위치, 조각 길이 목록
- results/sites.csv: 인식 부위별 시작·끝·절단 위치
- results/fragments.csv: 조각별 입력 가닥 구간과 길이
- results/digest_map.png: 절단 위치 지도, 막대 안 숫자는 조각 길이
- results/fragment_lengths.png: 입력 가닥 순서의 조각 길이 비교

CSV 목록 값은 세미콜론으로 구분합니다. 숫자 0은 정상 분석 결과이며,
빈 계산값은 해당 행을 분석하지 못했다는 뜻입니다. 상태는 ok,
empty_sequence, invalid_character로 구분합니다. 중복 ID는 record_no로 구분합니다.
SeqIO는 FASTA를 읽는 동안 일부 공백을 정리할 수 있으므로 원본 파일의
모든 서식 오류를 검출하는 프로그램은 아닙니다.
결과는 같은 출력 폴더에 재실행하면 덮어씁니다. 정상 레코드가 하나도 없으면
새 그림을 만들지 않으므로 이전 그림을 현재 결과로 해석하지 마세요.

## 실행 전 손으로 확인할 예상값
| 서열 | 길이 bp | 절단 위치 | 입력 가닥 순서의 조각 길이 bp |
|---|---:|---|---|
| DNA_A | 120 | 20, 80 | 20, 60, 40 |
| DNA_B | 120 | 10, 50 | 10, 40, 70 |
| DNA_C | 120 | 30, 90 | 30, 60, 30 |

모두 내부 절단점 2개, 조각 3개, 조각 길이 합 120 bp여야 합니다.
test_restriction.py는 위 예상값과 정상·경계·오류·파일 연결을 검사합니다.
그림의 가독성과 CSV와의 일치는 직접 확인해야 합니다.

## 도구와 근거
Biopython SeqIO는 FASTA 읽기, Bio.Restriction.EcoRI는 절단 좌표 탐색,
csv는 결과 전달, Matplotlib은 그림 저장을 담당합니다.
인식 서열 직접 탐색과 라이브러리 절단 결과를 서로 대조합니다.
Biopython 공식 문서: https://biopython.org/docs/latest/api/Bio.Restriction.html

## 한계와 해석
이 입력은 질문의 원리를 검증하기 위해 설계했으므로 자연 서열의 분포나
실험 성공률을 보여주지 않습니다. 인식 위치가 다르면 길이 구성이 달라질 수 있음을
확인하는 것이며, 위치가 다르면 항상 서로 다른 길이 구성이 된다는 주장은 아닙니다.
교수님의 프로젝트 수준 요구를 확인한 뒤 실제 공개 서열로 확장할 수 있습니다.
실행 환경과 실제 테스트 기록은 VERIFICATION.md에 별도로 적습니다.
