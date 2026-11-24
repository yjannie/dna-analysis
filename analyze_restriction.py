"""교육용 선형 DNA의 EcoRI 예상 절단 패턴 분석.

실제 소화 실험이 아닌 서열 기반 완전 절단 모형입니다.
인식 시작은 1-based, cut_after_bp는 입력 가닥 앞에서 센 염기 수입니다.
"""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Restriction import EcoRI


SUMMARY_COLUMNS = [
    "record_no", "sequence_id", "length_bp", "status", "site_count",
    "recognition_starts_1based", "cut_after_bp", "fragment_count",
    "fragment_lengths_bp", "fragment_sum_bp",
]
SITE_COLUMNS = [
    "record_no", "sequence_id", "site_no", "recognition_start_1based",
    "recognition_end_1based", "cut_after_bp",
]
FRAGMENT_COLUMNS = [
    "record_no", "sequence_id", "fragment_no", "start_1based",
    "end_1based", "length_bp",
]


def join_numbers(values):
    return ";".join(map(str, values))


def analyze_sequence(record_no, sequence_id, raw_sequence):
    """한 레코드 -> 요약 1행, 인식 부위 행 목록, 조각 행 목록.

    빈 서열과 A/C/G/T 외 문자는 오류로 보존하고 계산값은 비웁니다.
    소문자는 대문자로 바꾸되, 서열 내부 공백은 허용하지 않습니다.
    """
    sequence = str(raw_sequence).strip().upper()
    length = len(sequence)
    summary = dict.fromkeys(SUMMARY_COLUMNS, "")
    summary.update(record_no=record_no, sequence_id=sequence_id,
                   length_bp=length, status="ok")
    if length == 0:
        summary["status"] = "empty_sequence"
        return summary, [], []
    for base in sequence:
        if base not in "ACGT":
            summary["status"] = "invalid_character"
            return summary, [], []

    starts = []
    offset = 0
    while True:
        index = sequence.find(str(EcoRI.site), offset)
        if index == -1:
            break
        starts.append(index + 1)
        offset = index + 1

    # search()는 입력 가닥 절단 직후 염기의 1-based 위치를 반환합니다.
    # 예: GAATTC -> 2. 이를 '1번 염기 뒤 절단' 좌표 1로 변환합니다.
    cuts = []
    for position in EcoRI.search(Seq(sequence), linear=True):
        cuts.append(int(position) - 1)

    # 완전한 EcoRI 인식 부위마다 G 뒤 절단점이 있는지 교차 확인합니다.
    if cuts != starts:
        raise ValueError("인식 위치와 절단 좌표가 맞지 않아요. EcoRI 설정을 확인하세요.")

    sites = []
    for site_no, start in enumerate(starts, start=1):
        sites.append({
            "record_no": record_no, "sequence_id": sequence_id,
            "site_no": site_no, "recognition_start_1based": start,
            "recognition_end_1based": start + len(EcoRI.site) - 1,
            "cut_after_bp": cuts[site_no - 1],
        })

    fragments = []
    lengths = []
    boundaries = [0] + cuts + [length]
    for i in range(len(boundaries) - 1):
        left = boundaries[i]
        right = boundaries[i + 1]
        lengths.append(right - left)
        fragments.append({
            "record_no": record_no, "sequence_id": sequence_id,
            "fragment_no": i + 1, "start_1based": left + 1,
            "end_1based": right, "length_bp": right - left,
        })
    if sum(lengths) != length or len(lengths) != len(cuts) + 1:
        raise ValueError("조각 길이 합 또는 조각 개수가 원래 서열과 맞지 않아요.")

    summary.update(
        site_count=len(starts), recognition_starts_1based=join_numbers(starts),
        cut_after_bp=join_numbers(cuts), fragment_count=len(lengths),
        fragment_lengths_bp=join_numbers(lengths), fragment_sum_bp=sum(lengths),
    )
    return summary, sites, fragments


def analyze_fasta(path):
    """여러 줄 FASTA와 중복 ID도 입력 순서 및 레코드 번호로 보존합니다."""
    summaries = []
    sites = []
    fragments = []
    # 첫 유효 줄이 FASTA 헤더인지 최소한으로 검사합니다.
    with open(path, encoding="utf-8-sig") as handle:
        for line in handle:
            if line.strip():
                if not line.startswith(">"):
                    raise ValueError("FASTA의 첫 내용 줄은 >로 시작해야 해요.")
                break
        handle.seek(0)
        for number, record in enumerate(SeqIO.parse(handle, "fasta"), start=1):
            summary, record_sites, record_fragments = analyze_sequence(
                number, record.id, record.seq
            )
            summaries.append(summary)
            sites.extend(record_sites)
            fragments.extend(record_fragments)
    if not summaries:
        raise ValueError("FASTA에 분석할 레코드가 없어요.")
    return summaries, sites, fragments


def write_csv(path, columns, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def plot_results(summary_path, output_dir):
    """저장된 CSV를 다시 읽어 그래프와 표 사이의 연결을 유지합니다."""
    rows = []
    with open(summary_path, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] == "ok":
                rows.append(row)
    if not rows:
        print("정상 서열이 없어 새 그래프를 만들지 않았어요. 이전 그림과 구분하세요.")
        return

    colors = ["#287C8E", "#D28B36", "#7968AF", "#598E56"]
    height = max(3.2, len(rows) * 0.85 + 1.2)
    fig, ax = plt.subplots(figsize=(10, height))
    labels = []
    for y, row in enumerate(rows):
        lengths = list(map(int, row["fragment_lengths_bp"].split(";")))
        labels.append(row["record_no"] + ": " + row["sequence_id"])
        left = 0
        for i, size in enumerate(lengths):
            ax.barh(y, size, left=left, height=0.48,
                    color=colors[i % len(colors)], edgecolor="white")
            ax.text(left + size / 2, y, str(size), ha="center", va="center",
                    color="white", fontsize=10, fontweight="bold")
            left += size
        for cut in row["cut_after_bp"].split(";"):
            if cut:
                ax.vlines(int(cut), y - 0.33, y + 0.33, color="#242424")
                ax.text(int(cut), y - 0.38, cut, ha="center", fontsize=9)
    ax.set_yticks(range(len(rows)), labels)
    ax.invert_yaxis()
    ax.set_xlabel("Input-strand coordinate: number of bases from the left")
    ax.set_title("Predicted EcoRI digest map (linear DNA, complete digest)")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_axisbelow(True)
    ax.grid(axis="x", alpha=0.15)
    fig.tight_layout()
    fig.savefig(output_dir / "digest_map.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 4.5))
    labels = []
    values = []
    bar_colors = []
    for record_index, row in enumerate(rows):
        lengths = list(map(int, row["fragment_lengths_bp"].split(";")))
        for fragment_no, size in enumerate(lengths, start=1):
            labels.append(row["record_no"] + ":" + row["sequence_id"]
                          + "\nF" + str(fragment_no))
            values.append(size)
            bar_colors.append(colors[record_index % len(colors)])
    bars = ax.bar(labels, values, color=bar_colors)
    ax.bar_label(bars, padding=3)
    ax.set_ylabel("Predicted fragment length (bp)")
    ax.set_title("Fragments in input-strand order (not a gel simulation)")
    ax.set_ylim(0, max(values) * 1.2)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    fig.tight_layout()
    fig.savefig(output_dir / "fragment_lengths.png", dpi=180)
    plt.close(fig)


def run_analysis(input_path, output_dir):
    summaries, sites, fragments = analyze_fasta(input_path)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / "summary.csv"
    write_csv(summary_path, SUMMARY_COLUMNS, summaries)
    write_csv(output_dir / "sites.csv", SITE_COLUMNS, sites)
    write_csv(output_dir / "fragments.csv", FRAGMENT_COLUMNS, fragments)
    plot_results(summary_path, output_dir)
    for row in summaries:
        print(row["sequence_id"], "|", row["status"], "| 조각 길이(bp):",
              row["fragment_lengths_bp"])
    print("결과 저장 위치:", output_dir.resolve())
    return summaries


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="EcoRI 예상 절단 패턴 분석")
    parser.add_argument("--input", type=Path, default=base / "dna_sequences.fasta")
    parser.add_argument("--output", type=Path, default=base / "results")
    args = parser.parse_args()
    try:
        run_analysis(args.input, args.output)
    except (OSError, ValueError) as error:
        parser.exit(1, "분석하지 못했어요: " + str(error) + "\n")


if __name__ == "__main__":
    main()
