"""선형 DNA의 제한효소 10종 탐색과 선택 효소의 예상 절단 패턴 분석.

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
from Bio.Restriction import (
    EcoRI, BamHI, HindIII, XhoI, PstI, KpnI, EcoRV, HaeIII, AluI, NotI,
)


# 검증한 효소만 지원합니다. 이름을 임의의 Python 코드로 실행하지 않습니다.
SUPPORTED_ENZYMES = {
    "EcoRI": EcoRI, "BamHI": BamHI, "HindIII": HindIII, "XhoI": XhoI,
    "PstI": PstI, "KpnI": KpnI, "EcoRV": EcoRV, "HaeIII": HaeIII,
    "AluI": AluI, "NotI": NotI,
}


SUMMARY_COLUMNS = [
    "record_no", "sequence_id", "enzyme", "recognition_sequence",
    "cut_pattern", "length_bp", "status", "site_count",
    "recognition_starts_1based", "cut_after_bp", "fragment_count",
    "fragment_lengths_bp", "fragment_sum_bp",
]
SITE_COLUMNS = [
    "record_no", "sequence_id", "enzyme", "site_no", "recognition_start_1based",
    "recognition_end_1based", "cut_after_bp",
]
FRAGMENT_COLUMNS = [
    "record_no", "sequence_id", "enzyme", "fragment_no", "start_1based",
    "end_1based", "length_bp",
]
SCAN_COLUMNS = [
    "record_no", "sequence_id", "enzyme", "recognition_sequence", "cut_pattern",
    "length_bp", "status", "site_count", "recognition_starts_1based", "cut_after_bp",
]


def get_enzyme(name):
    """대소문자를 구분하지 않고 지원 효소 이름을 확인합니다."""
    if not isinstance(name, str):
        raise ValueError("효소 이름을 문자열로 입력해 주세요.")
    for canonical_name, enzyme in SUPPORTED_ENZYMES.items():
        if canonical_name.lower() == name.strip().lower():
            return canonical_name, enzyme
    raise ValueError(
        "지원하지 않는 효소예요: " + name + ". 지원 목록: "
        + ", ".join(SUPPORTED_ENZYMES)
    )


def join_numbers(values):
    return ";".join(map(str, values))

def error_summary(record_no, sequence_id, raw_sequence, enzyme_name, status):
    """분석 중 오류가 난 레코드를 계산값 없이 상태만 남겨 보존합니다."""
    canonical_name, enzyme = get_enzyme(enzyme_name)
    summary = dict.fromkeys(SUMMARY_COLUMNS, "")
    summary.update(record_no=record_no, sequence_id=sequence_id,
                   enzyme=canonical_name, recognition_sequence=str(enzyme.site),
                   cut_pattern=enzyme.elucidate(),
                   length_bp=len(str(raw_sequence).strip()), status=status)
    return summary

def analyze_sequence(record_no, sequence_id, raw_sequence, enzyme_name="EcoRI"):
    """한 레코드 -> 요약 1행, 인식 부위 행 목록, 조각 행 목록.

    빈 서열과 A/C/G/T 외 문자는 오류로 보존하고 계산값은 비웁니다.
    소문자는 대문자로 바꾸되, 서열 내부 공백은 허용하지 않습니다.
    """
    canonical_name, enzyme = get_enzyme(enzyme_name)
    sequence = str(raw_sequence).strip().upper()
    length = len(sequence)
    summary = dict.fromkeys(SUMMARY_COLUMNS, "")
    summary.update(record_no=record_no, sequence_id=sequence_id,
                   enzyme=canonical_name, recognition_sequence=str(enzyme.site),
                   cut_pattern=enzyme.elucidate(), length_bp=length, status="ok")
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
        index = sequence.find(str(enzyme.site), offset)
        if index == -1:
            break
        starts.append(index + 1)
        offset = index + 1

    # search()는 입력 가닥 절단 직후 염기의 1-based 위치를 반환합니다.
    # 예: EcoRI GAATTC -> 2. '1번 염기 뒤 절단' 좌표 1로 변환합니다.
    cuts = []
    for position in enzyme.search(Seq(sequence), linear=True):
        cuts.append(int(position) - 1)

    # 지원 10종은 비모호한 회문 인식 서열을 가지며 내부의 한 곳을 절단합니다.
    # 인식 시작과 절단점이 같다고 가정하지 않고, 효소별 입력 가닥 오프셋을 씁니다.
    expected_cuts = []
    for start in starts:
        expected_cuts.append(start - 1 + int(enzyme.fst5))
    if cuts != expected_cuts:
        raise ValueError("인식 위치와 절단 좌표가 맞지 않아요: " + canonical_name)
    for cut in cuts:
        if not 0 < cut < length:
            raise ValueError("선형 DNA 내부가 아닌 절단점이 있어요.")

    sites = []
    for site_no, start in enumerate(starts, start=1):
        sites.append({
            "record_no": record_no, "sequence_id": sequence_id, "enzyme": canonical_name,
            "site_no": site_no, "recognition_start_1based": start,
            "recognition_end_1based": start + len(enzyme.site) - 1,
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
            "record_no": record_no, "sequence_id": sequence_id, "enzyme": canonical_name,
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


def read_fasta(path):
    """여러 줄 FASTA와 중복 ID도 순서대로 한 번 읽어 보존합니다."""
    records = []
    # 첫 유효 줄이 FASTA 헤더인지 최소한으로 검사합니다.
    with open(path, encoding="utf-8-sig") as handle:
        for line in handle:
            if line.strip():
                if not line.startswith(">"):
                    raise ValueError("FASTA의 첫 내용 줄은 >로 시작해야 해요.")
                break
        handle.seek(0)
        for number, record in enumerate(SeqIO.parse(handle, "fasta"), start=1):
            records.append((number, record.id, str(record.seq)))
    if not records:
        raise ValueError("FASTA에 분석할 레코드가 없어요.")
    return records


def analyze_records(records, enzyme_name="EcoRI"):
    summaries = []
    sites = []
    fragments = []
    for number, sequence_id, sequence in records:
        try:
            summary, record_sites, record_fragments = analyze_sequence(
                number, sequence_id, sequence, enzyme_name
            )
        except ValueError as error:
            print("경고:", number, sequence_id, "분석 실패, 건너뜁니다 ->", error)
            summary = error_summary(number, sequence_id, sequence,
                                    enzyme_name, "analysis_error")
            record_sites = []
            record_fragments = []
        summaries.append(summary)
        sites.extend(record_sites)
        fragments.extend(record_fragments)
    return summaries, sites, fragments


def analyze_fasta(path, enzyme_name="EcoRI"):
    get_enzyme(enzyme_name)
    return analyze_records(read_fasta(path), enzyme_name)


def scan_records(records):
    """각 서열에 대해 10종을 각각 탐색합니다. 동시 절단이 아닙니다."""
    rows = []
    for number, sequence_id, sequence in records:
        for enzyme_name in SUPPORTED_ENZYMES:
            try:
                summary, _, _ = analyze_sequence(number, sequence_id, sequence, enzyme_name)
            except ValueError as error:
                print("경고:", number, sequence_id, enzyme_name, "분석 실패 ->", error)
                summary = error_summary(number, sequence_id, sequence,
                                        enzyme_name, "analysis_error")
            row = {}
            for column in SCAN_COLUMNS:
                row[column] = summary[column]
            rows.append(row)
    return rows

def write_csv(path, columns, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


GENERATED_OUTPUTS = {
    "summary.csv", "sites.csv", "fragments.csv", "enzyme_scan.csv",
    "digest_map.png", "fragment_lengths.png",
}


def prepare_output_dir(output_dir, keep):
    """이전 실행에서 남은 이 도구의 출력만 정리해 현재 모드를 분명히 합니다."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename in GENERATED_OUTPUTS - set(keep):
        (output_dir / filename).unlink(missing_ok=True)
    return output_dir


def plot_results(summary_path, output_dir):
    """저장된 CSV를 다시 읽어 그래프와 표 사이의 연결을 유지합니다."""
    rows = []
    with open(summary_path, encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] == "ok":
                rows.append(row)
    if not rows:
        # 이 프로그램이 생성하는 두 파일만 정리해 이전 결과가 남지 않게 합니다.
        for filename in ["digest_map.png", "fragment_lengths.png"]:
            (output_dir / filename).unlink(missing_ok=True)
        print("정상 서열이 없어 그림을 만들지 않고 이전 분석 그림을 정리했어요.")
        return

    enzyme_name = rows[0]["enzyme"]
    map_rows = rows[:20]
    if len(rows) > 20:
        print("절단 지도는 앞 20개 서열만 표시해요. 전체 결과는 CSV에 있어요.")
    colors = ["#287C8E", "#D28B36", "#7968AF", "#598E56"]
    height = max(3.2, len(map_rows) * 0.85 + 1.2)
    fig, ax = plt.subplots(figsize=(10, height))
    labels = []
    for y, row in enumerate(map_rows):
        lengths = list(map(int, row["fragment_lengths_bp"].split(";")))
        labels.append(row["record_no"] + ": " + row["sequence_id"][:30])
        left = 0
        for i, size in enumerate(lengths):
            ax.barh(y, size, left=left, height=0.48,
                    color=colors[i % len(colors)], edgecolor="white")
            if size / int(row["length_bp"]) >= 0.04:
                ax.text(left + size / 2, y, str(size), ha="center", va="center",
                        color="white", fontsize=10, fontweight="bold")
            left += size
        for cut in row["cut_after_bp"].split(";"):
            if cut:
                ax.vlines(int(cut), y - 0.33, y + 0.33, color="#242424")
                if int(row["site_count"]) <= 12:
                    ax.text(int(cut), y - 0.38, cut, ha="center", fontsize=9)
    ax.set_yticks(range(len(map_rows)), labels)
    ax.invert_yaxis()
    ax.set_xlabel("Input-strand coordinate: number of bases from the left")
    title = "Predicted " + enzyme_name + " digest map (linear DNA, complete digest)"
    if len(rows) > 20:
        title += "\nFirst 20 sequences only; see CSV for all results"
    ax.set_title(title)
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
            if len(values) < 40:
                labels.append(row["record_no"] + ":" + row["sequence_id"][:20]
                              + "\nF" + str(fragment_no))
                values.append(size)
                bar_colors.append(colors[record_index % len(colors)])
    total_fragments = sum(int(row["fragment_count"]) for row in rows)
    if total_fragments > 40:
        print("조각 길이 그림은 앞 40개만 표시해요. 전체는 CSV에 있어요.")
    if len(values) > 12:
        ax.tick_params(axis="x", labelrotation=70, labelsize=7)
    bars = ax.bar(labels, values, color=bar_colors)
    ax.bar_label(bars, padding=3)
    ax.set_ylabel("Predicted fragment length (bp)")
    title = enzyme_name + ": fragments in input-strand order (not a gel simulation)"
    if total_fragments > 40:
        title += "\nFirst 40 fragments only; see CSV for all results"
    ax.set_title(title)
    ax.set_ylim(0, max(values) * 1.2)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    fig.tight_layout()
    fig.savefig(output_dir / "fragment_lengths.png", dpi=180)
    plt.close(fig)


def print_scan(rows):
    print("\n서열\t효소\t인식 부위 수\t절단 위치(몇 염기 뒤)\t상태")
    for row in rows[:100]:
        print(row["sequence_id"], row["enzyme"], row["site_count"],
              row["cut_after_bp"] or "-", row["status"], sep="\t")
    if len(rows) > 100:
        print("화면에는 앞 100행만 표시해요. 전체는 enzyme_scan.csv에 있어요.")


def run_scan(input_path, output_dir):
    rows = scan_records(read_fasta(input_path))
    output_dir = prepare_output_dir(output_dir, {"enzyme_scan.csv"})
    write_csv(output_dir / "enzyme_scan.csv", SCAN_COLUMNS, rows)
    print_scan(rows)
    print("탐색 결과 저장 위치:", output_dir.resolve())
    return rows


def run_analysis(input_path, output_dir, enzyme_name="EcoRI"):
    canonical_name, _ = get_enzyme(enzyme_name)
    records = read_fasta(input_path)
    summaries, sites, fragments = analyze_records(records, canonical_name)
    keep = {"summary.csv", "sites.csv", "fragments.csv",
            "digest_map.png", "fragment_lengths.png"}
    output_dir = prepare_output_dir(output_dir, keep)
    summary_path = output_dir / "summary.csv"
    write_csv(summary_path, SUMMARY_COLUMNS, summaries)
    write_csv(output_dir / "sites.csv", SITE_COLUMNS, sites)
    write_csv(output_dir / "fragments.csv", FRAGMENT_COLUMNS, fragments)
    plot_results(summary_path, output_dir)
    print("\n선택 효소 분석 결과:", canonical_name)
    for row in summaries:
        print(row["sequence_id"], "|", canonical_name, "|", row["status"], "| 조각 길이(bp):",
              row["fragment_lengths_bp"])
    print("결과 저장 위치:", output_dir.resolve())
    return summaries


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="선택한 제한효소의 예상 절단 분석 또는 지원 효소 전체 탐색")
    parser.add_argument(
        "--input", type=Path,
        help="분석할 FASTA 파일 경로 (생략하면 파일 선택 창이 열립니다)"
    )
    parser.add_argument("--output", type=Path, help="결과 폴더 (기본 분석: results, 전체 탐색: results_scan)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--enzyme", default="EcoRI", help="분석 효소 (기본: EcoRI)")
    group.add_argument("--scan-all", action="store_true", help="지원 효소 10종을 각각 탐색해 표만 저장")
    group.add_argument("--list-enzymes", action="store_true", help="지원 효소·인식 서열·입력 가닥 절단 표시")
    args = parser.parse_args()

    # --input을 직접 지정하지 않았다면, 사용자가 분석할 FASTA 파일을 선택합니다.
    if args.input is None and not args.list_enzymes:
        try:
            import tkinter as tk
            from tkinter import filedialog, messagebox

            root = tk.Tk()
            root.withdraw()
            selected = filedialog.askopenfilename(
                title="분석할 FASTA 파일을 선택하세요",
                filetypes=[
                    ("FASTA files", "*.fasta *.fa *.fna *.fas"),
                    ("All files", "*.*"),
                ],
            )
            root.destroy()
            if not selected:
                print("파일 선택을 취소했습니다.")
                return
            args.input = Path(selected)
        except Exception as error:
            parser.exit(1, "파일 선택 창을 열지 못했어요: " + str(error) + "\n")

    try:
        if args.list_enzymes:
            print("효소\t인식 서열\t입력 가닥 절단 표시 (5′→3′)")
            for name, enzyme in SUPPORTED_ENZYMES.items():
                site = str(enzyme.site)
                cut = int(enzyme.fst5)
                print(name, site, site[:cut] + "|" + site[cut:], sep="\t")
        elif args.scan_all:
            out = args.output or base / "results" / (args.input.stem + "_scan")
            run_scan(args.input, out)
        else:
            canonical_name, _ = get_enzyme(args.enzyme)
            out = args.output or base / "results" / (args.input.stem + "_" + canonical_name)
            run_analysis(args.input, out, canonical_name)
    except (OSError, ValueError) as error:
        parser.exit(1, "분석하지 못했어요: " + str(error) + "\n")


if __name__ == "__main__":
    main()

