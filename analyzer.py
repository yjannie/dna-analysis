
from dataclasses import dataclass
from io import StringIO

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Restriction import (
    EcoRI, BamHI, HindIII, XhoI, PstI,
    KpnI, EcoRV, HaeIII, AluI, NotI
)

# 지원하는 제한효소 10종
ENZYMES = [
    EcoRI, BamHI, HindIII, XhoI, PstI,
    KpnI, EcoRV, HaeIII, AluI, NotI
]

ENZYME_BY_NAME = {
    enzyme.__name__: enzyme
    for enzyme in ENZYMES
}


@dataclass
class SequenceRecord:
    species: str
    record_id: str
    description: str
    sequence: str


def parse_fasta_files(uploaded_files):
    """여러 FASTA 파일을 읽고 DNA 서열을 정리한다."""

    records = []
    errors = []

    for uploaded in uploaded_files:
        filename = getattr(
            uploaded,
            "name",
            "uploaded_sequence.fasta"
        )

        default_name = filename.rsplit(".", 1)[0]

        try:
            raw = uploaded.getvalue().decode("utf-8-sig")

            parsed = list(
                SeqIO.parse(StringIO(raw), "fasta")
            )

            if not parsed:
                errors.append(
                    f"{filename}: FASTA 서열을 찾지 못했습니다."
                )
                continue

            for i, item in enumerate(parsed, start=1):

                seq = str(item.seq).upper()
                seq = seq.replace(" ", "").replace("\n", "")

                invalid = sorted(set(seq) - set("ACGTN"))

                if not seq:
                    errors.append(
                        f"{filename} ({item.id}): 서열이 비어 있습니다."
                    )
                    continue

                if invalid:
                    errors.append(
                        f"{filename} ({item.id}): "
                        f"허용되지 않는 문자 {', '.join(invalid)}"
                    )
                    continue

                if len(parsed) == 1:
                    name = default_name
                else:
                    name = f"{default_name}_{i}"

                records.append(
                    SequenceRecord(
                        species=name,
                        record_id=item.id,
                        description=item.description,
                        sequence=seq
                    )
                )

        except UnicodeDecodeError:
            errors.append(
                f"{filename}: UTF-8 텍스트로 읽을 수 없습니다."
            )

        except Exception as exc:
            errors.append(
                f"{filename}: 파일 읽기 오류 ({exc})"
            )

    return records, errors


def analyze_sequence(sequence, enzyme_name, topology="선형"):
    """
    제한효소 인식 부위와 예상 절편을 계산한다.

    topology:
        선형: 양 끝이 연결되지 않은 DNA
        원형: 양 끝이 연결된 DNA
    """

    if enzyme_name not in ENZYME_BY_NAME:
        raise ValueError(
            f"지원하지 않는 제한효소입니다: {enzyme_name}"
        )

    if topology not in ["선형", "원형"]:
        raise ValueError("DNA 형태는 선형 또는 원형이어야 합니다.")

    sequence = sequence.upper()

    if not sequence:
        raise ValueError("DNA 서열이 비어 있습니다.")

    enzyme = ENZYME_BY_NAME[enzyme_name]
    seq = Seq(sequence)
    length = len(sequence)

    # Biopython의 제한효소 검색
    reported_positions = enzyme.search(
        seq,
        linear=(topology == "선형")
    )

    # 검색 결과를 절단 경계 좌표로 변환
    if topology == "선형":

        boundaries = sorted({
            int(position)
            for position in reported_positions
            if 0 < int(position) < length
        })

        points = [0] + boundaries + [length]

        fragments = [
            points[i + 1] - points[i]
            for i in range(len(points) - 1)
        ]

        cut_positions = boundaries

    else:

        # 원형 DNA는 마지막과 처음이 연결되어 있다.
        boundaries = sorted({
            int(position) % length
            for position in reported_positions
        })

        cut_positions = boundaries

        if not boundaries:

            # 절단 부위가 없으면 원형 DNA 전체가 하나의 분자
            fragments = [length]

        else:

            fragments = [
                (
                    boundaries[(i + 1) % len(boundaries)]
                    - boundaries[i]
                ) % length
                for i in range(len(boundaries))
            ]

            fragments = [
                fragment
                for fragment in fragments
                if fragment > 0
            ]

    site_count = len(cut_positions)

    sites_per_kb = site_count / (length / 1000)

    return {
        "site_count": site_count,
        "cut_positions": ", ".join(
            map(str, cut_positions)
        ),
        "fragment_count": len(fragments),
        "fragment_lengths": ", ".join(
            map(str, fragments)
        ),
        "length_bp": length,
        "sites_per_kb": sites_per_kb
    }


def build_analysis_tables(records, enzyme_names, topology):
    """여러 DNA 서열을 분석하고 결과 표를 생성한다."""

    rows = []

    for record in records:

        for enzyme_name in enzyme_names:

            result = analyze_sequence(
                record.sequence,
                enzyme_name,
                topology
            )

            rows.append({
                "Species": record.species,
                "FASTA record": record.record_id,
                "Topology": topology,
                "Enzyme": enzyme_name,
                "DNA length (bp)": result["length_bp"],
                "Recognition sites": result["site_count"],
                "Sites per kb": result["sites_per_kb"],
                "Predicted fragments": result["fragment_count"],
                "Cut positions (bp)": result["cut_positions"],
                "Fragment lengths (bp)": result["fragment_lengths"]
            })

    detail = pd.DataFrame(rows)

    if detail.empty:
        return detail, pd.DataFrame()

    # 종별·효소별 결과 요약
    summary = (
        detail.groupby(
            ["Species", "Topology", "Enzyme"],
            as_index=False
        )
        .agg({
            "DNA length (bp)": "sum",
            "Recognition sites": "sum",
            "Predicted fragments": "sum"
        })
    )

    # DNA 길이 차이를 보정한 절단 부위 빈도
    summary["Sites per kb"] = (
        summary["Recognition sites"]
        / (summary["DNA length (bp)"] / 1000)
    )

    return detail, summary