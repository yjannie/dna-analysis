# FASTA 데이터 안내

이 폴더에는 DNA Restriction Analyzer의 입력 및 비교 분석에 사용한 FASTA 서열 파일을 생물종과 DNA 종류별로 정리하였다.

## 데이터 구성

현재 저장소에는 8개 그룹, 총 32개의 FASTA 서열 파일이 포함되어 있다.

| 생물종 | DNA 종류 | 서열 수 |
|---|---|---:|
| 대장균 (*Escherichia coli*) | 염색체 | 4 |
| 고초균 (*Bacillus subtilis*) | 염색체 | 4 |
| 닭 (*Gallus gallus*) | 미토콘드리아 | 4 |
| 생쥐 (*Mus musculus*) | 미토콘드리아 | 4 |
| 인간 (*Homo sapiens*) | 미토콘드리아 | 4 |
| 벼 (*Oryza sativa*) | 엽록체 | 4 |
| 애기장대 (*Arabidopsis thaliana*) | 엽록체 | 4 |
| 옥수수 (*Zea mays*) | 엽록체 | 4 |

## 파일 및 서열 정보

각 FASTA 파일의 생물종, DNA 종류, 균주 또는 샘플명, NCBI accession 및 저장소 내 파일 경로는 [data_manifest.csv](data_manifest.csv)에 기록하였다.

- `sequence_accession`: FASTA 서열 레코드의 accession (파일명에 버전 번호가 표시된 경우 해당 버전 포함)
- `assembly_accession`: 대장균 파일의 assembly accession (해당하는 경우)
- `fasta_file`: 이 저장소에서 FASTA 파일을 찾을 수 있는 상대 경로

일부 파일명은 다운로드 당시의 이름을 유지하고 있다. 특히 옥수수의 `sequence (30).fasta` 등은 manifest의 accession과 대조하여 확인할 수 있다.

## 데이터 출처 및 재현

서열은 NCBI Nucleotide Database의 공개 서열을 바탕으로 준비하였다. 동일한 서열을 다시 받으려면 manifest의 accession을 NCBI Nucleotide에서 검색하고 FASTA 형식으로 다운로드하면 된다.

NCBI Nucleotide: https://www.ncbi.nlm.nih.gov/nuccore/

재현 절차:
1. `data_manifest.csv`에서 원하는 서열의 accession과 FASTA 파일 경로를 확인한다.
2. 저장소에 포함된 FASTA 파일을 그대로 사용하거나, NCBI에서 accession으로 동일한 서열을 FASTA 형식으로 다시 다운로드한다.
3. 프로그램의 데이터 관리 메뉴에서 FASTA 파일을 업로드한다.
4. 분석 대상 DNA의 구조(선형/원형)를 확인한 뒤 제한효소 분석을 실행한다.

## 분석 범위에 관한 주의

이 데이터 세트는 서로 다른 생물종과 DNA 종류(염색체, 미토콘드리아, 엽록체)를 포함한다. 따라서 모든 그룹을 하나의 동일한 생물학적 비교 집단으로 간주해서는 안 된다. 분석 결과는 입력한 서열에서 관찰된 제한효소 인식 부위와 예상 절단 패턴의 비교로 해석한다.

프로그램은 서열을 바탕으로 한 계산 결과를 제공하며, 실제 실험에서의 효소 반응이나 절단 여부를 검증하는 것은 아니다.
