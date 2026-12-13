
import streamlit as st
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import math
import io
import zipfile

from analyzer import (
    ENZYMES,
    SequenceRecord,
    parse_fasta_files,
    analyze_sequence,
    build_analysis_tables
)


# ==================================================
# 1. 페이지 설정 및 디자인
# ==================================================

st.set_page_config(
    page_title="DNA Restriction Analyzer",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

st.markdown("""
<style>
    .block-container {
        padding-top: 2rem;
        padding-bottom: 3rem;
        max-width: 1450px;
    }

    h1, h2, h3 {
        letter-spacing: -0.5px;
    }

    .main-title {
        font-size: 30px;
        font-weight: 750;
        color: #173B35;
        margin-bottom: 4px;
    }

    .sub-title {
        color: #71827D;
        font-size: 14px;
        margin-bottom: 25px;
    }

    .metric-card {
        background: #F2F7F5;
        border: 1px solid #E0EBE6;
        border-radius: 14px;
        padding: 20px;
        min-height: 112px;
    }

    .metric-label {
        color: #637770;
        font-size: 13px;
        margin-bottom: 9px;
    }

    .metric-value {
        color: #173B35;
        font-size: 28px;
        font-weight: 750;
    }

    .section-label {
        color: #173B35;
        font-weight: 700;
        font-size: 19px;
        margin-top: 20px;
        margin-bottom: 12px;
    }

    div[data-testid="stMetric"] {
        background: #F2F7F5;
        border: 1px solid #E0EBE6;
        padding: 15px;
        border-radius: 12px;
    }

    div[data-testid="stMetric"] label {
        color: #637770;
    }

    div[data-testid="stMetricValue"] {
        color: #173B35;
    }

    .note-box {
        background: #F5F7FA;
        border-left: 4px solid #6B9B8D;
        padding: 13px 16px;
        border-radius: 5px;
        color: #52635D;
        font-size: 13px;
    }

    section[data-testid="stSidebar"] {
        background: #F5F8F6;
    }
</style>
""", unsafe_allow_html=True)


# ==================================================
# 2. 세션 상태
# ==================================================

defaults = {
    "records": [],
    "analysis_detail": pd.DataFrame(),
    "analysis_summary": pd.DataFrame(),
    "single_result": None,
    "single_record_label": None,
    "single_enzyme": None,
    "single_topology": None,
    "single_sequence_length": None
}

for key, value in defaults.items():
    if key not in st.session_state:
        st.session_state[key] = value


# ==================================================
# 3. 공통 함수
# ==================================================

def metric_card(label, value):
    st.markdown(
        f"""
        <div class="metric-card">
            <div class="metric-label">{label}</div>
            <div class="metric-value">{value}</div>
        </div>
        """,
        unsafe_allow_html=True
    )


def draw_dna_map(cut_positions, sequence_length, topology):
    """선형 또는 원형 DNA의 예상 절단 위치를 표시한다."""

    fig = go.Figure()

    if sequence_length <= 0:
        return fig

    positions = []

    for item in cut_positions:
        try:
            positions.append(int(str(item).strip()))
        except (ValueError, TypeError):
            continue

    cut_count = len(positions)

    if topology == "원형":

        theta = [
            i * 2 * math.pi / 400
            for i in range(401)
        ]

        fig.add_trace(
            go.Scatter(
                x=[math.cos(t) for t in theta],
                y=[math.sin(t) for t in theta],
                mode="lines",
                line=dict(color="#DCE8E3", width=9),
                hoverinfo="skip",
                showlegend=False
            )
        )

        tick_x = []
        tick_y = []

        for position in positions:

            angle = (
                (position % sequence_length)
                / sequence_length
            ) * 2 * math.pi

            tick_x.extend([
                0.92 * math.cos(angle),
                1.08 * math.cos(angle),
                None
            ])

            tick_y.extend([
                0.92 * math.sin(angle),
                1.08 * math.sin(angle),
                None
            ])

        fig.add_trace(
            go.Scattergl(
                x=tick_x,
                y=tick_y,
                mode="lines",
                line=dict(color="#D66C58", width=1.5),
                hoverinfo="skip",
                showlegend=False
            )
        )

        fig.add_annotation(
            x=0,
            y=0.08,
            text="<b>CIRCULAR DNA</b>",
            showarrow=False,
            font=dict(size=16, color="#24463C")
        )

        fig.add_annotation(
            x=0,
            y=-0.03,
            text=f"{sequence_length:,} bp",
            showarrow=False,
            font=dict(size=18, color="#24463C")
        )

        fig.add_annotation(
            x=0,
            y=-0.14,
            text=f"{cut_count:,} restriction sites",
            showarrow=False,
            font=dict(size=13, color="#71827D")
        )

        fig.update_layout(
            xaxis=dict(visible=False, range=[-1.3, 1.3]),
            yaxis=dict(visible=False, range=[-1.3, 1.3]),
            height=470,
            margin=dict(l=10, r=10, t=20, b=20),
            plot_bgcolor="white",
            paper_bgcolor="white",
            showlegend=False
        )

        fig.update_yaxes(
            scaleanchor="x",
            scaleratio=1
        )

    else:

        fig.add_shape(
            type="line",
            x0=0,
            y0=0,
            x1=sequence_length,
            y1=0,
            line=dict(color="#DCE8E3", width=12)
        )

        tick_x = []
        tick_y = []

        for position in positions:

            tick_x.extend([
                position,
                position,
                None
            ])

            tick_y.extend([
                -0.13,
                0.13,
                None
            ])

        fig.add_trace(
            go.Scattergl(
                x=tick_x,
                y=tick_y,
                mode="lines",
                line=dict(color="#D66C58", width=1.5),
                hoverinfo="skip",
                showlegend=False
            )
        )

        fig.update_layout(
            height=250,
            margin=dict(l=30, r=30, t=30, b=40),
            plot_bgcolor="white",
            paper_bgcolor="white",
            showlegend=False,
            xaxis=dict(
                title="DNA position (bp)",
                range=[0, sequence_length],
                showgrid=False
            ),
            yaxis=dict(
                visible=False,
                range=[-0.5, 0.5]
            )
        )

    return fig


def render_downloads(prefix, tables, figures):
    """
    분석 표와 그래프를 개별 파일 및 ZIP으로 다운로드한다.
    PNG 변환에 실패한 그래프는 다운로드 파일에 포함하지 않는다.
    """

    st.markdown("### 결과 파일 다운로드")

    zip_buffer = io.BytesIO()
    png_files = {}
    png_errors = []

    with zipfile.ZipFile(
        zip_buffer,
        "w",
        compression=zipfile.ZIP_DEFLATED
    ) as zip_file:

        # 표 CSV 저장
        for table_name, dataframe in tables.items():

            csv_data = dataframe.to_csv(
                index=False
            ).encode("utf-8-sig")

            zip_file.writestr(
                f"{prefix}/{table_name}.csv",
                csv_data
            )

        # 그래프 HTML 및 PNG 저장
        for figure_name, figure in figures.items():            
           
            try:
                png_data = figure.to_image(
                    format="png",
                    scale=2
                )

                png_files[figure_name] = png_data

                zip_file.writestr(
                    f"{prefix}/{figure_name}.png",
                    png_data
                )

            except Exception as exc:
                png_errors.append(
                    f"{figure_name}: {exc}"
                )

    # 개별 CSV 다운로드
    st.markdown("**표 다운로드**")

    csv_columns = st.columns(
        max(1, len(tables))
    )

    for i, (table_name, dataframe) in enumerate(tables.items()):

        csv_data = dataframe.to_csv(
            index=False
        ).encode("utf-8-sig")

        with csv_columns[i]:
            st.download_button(
                f"{table_name} CSV",
                data=csv_data,
                file_name=f"{prefix}_{table_name}.csv",
                mime="text/csv",
                key=f"{prefix}_{table_name}_csv"
            )

    # 개별 PNG 다운로드
    if figures:
        st.markdown("**그래프 다운로드 (PNG)**")

        if png_files:

            png_columns = st.columns(
                max(1, len(png_files))
            )

            for i, (figure_name, png_data) in enumerate(
                png_files.items()
            ):

                with png_columns[i]:
                    st.download_button(
                        f"{figure_name} PNG",
                        data=png_data,
                        file_name=f"{prefix}_{figure_name}.png",
                        mime="image/png",
                        key=f"{prefix}_{figure_name}_png"
                    )

        else:
            st.warning(
                "PNG 변환 기능을 사용할 수 없어 그래프 파일을 생성하지 못했습니다. "
                "표 데이터는 CSV와 ZIP으로 다운로드할 수 있습니다."
            )

    # 전체 ZIP 다운로드
    st.divider()

    st.download_button(
        "전체 결과 다운로드 (ZIP)",
        data=zip_buffer.getvalue(),
        file_name=f"{prefix}_results.zip",
        mime="application/zip",
        type="primary",
        key=f"{prefix}_zip"
    )

    if png_errors:
        with st.expander("PNG 저장 관련 안내"):
            st.caption(
                "PNG 변환에 실패한 그래프는 ZIP에 포함되지 않았습니다."
            )
            st.code("\n".join(png_errors))  


def reset_analysis():
    st.session_state.analysis_detail = pd.DataFrame()
    st.session_state.analysis_summary = pd.DataFrame()
    
    result_keys = [
        "single_result",
        "single_record_label",
        "single_enzyme",
        "single_topology",
        "single_sequence_length",
        "all_enzyme_results",
        "all_enzyme_record",
        "comparison_single_results",
        "comparison_single_enzyme",
        "comparison_all_results"
    ]

    for key in result_keys:
        st.session_state.pop(key, None)



# ==================================================
# 4. 사이드바
# ==================================================

st.sidebar.markdown("## 🧬 DNA Analyzer")
st.sidebar.caption("Restriction Enzyme Analysis")

page = st.sidebar.radio(
    "WORKSPACE",
    [
        "홈",
        "데이터 관리",
        "개별 분석",
        "제한효소 절단 패턴 비교",
    ]
)

st.sidebar.divider()

topology = st.sidebar.radio(
    "DNA 구조",
    ["선형", "원형"],
    help="분석할 DNA 서열의 실제 구조에 맞게 선택하세요."
)

st.sidebar.divider()

st.sidebar.markdown("**현재 데이터**")
st.sidebar.metric(
    "등록된 DNA 서열",
    len(st.session_state.records)
)

st.sidebar.caption(
    "DNA 서열 기반 제한효소 분석 도구"
)


# ==================================================
# 5. 상단 공통 제목
# ==================================================

st.markdown(
    '<div class="main-title">Restriction Enzyme Analyzer</div>',
    unsafe_allow_html=True
)

st.markdown(
    '<div class="sub-title">DNA sequence analysis & restriction pattern prediction</div>',
    unsafe_allow_html=True
)


# ==================================================
# 6. 홈
# ==================================================

if page == "홈":

    st.write(
        """
        FASTA 형식의 DNA 서열에서 제한효소 인식 부위를 탐색하고
        예상 절단 위치와 DNA 절편 정보를 계산하는 웹 기반 분석 프로그램입니다.

        개별 DNA 서열의 제한효소 절단 결과를 확인할 수 있으며,
        여러 서열의 분석 결과를 비교하는 기능도 제공합니다.
        """
    )

    st.divider()

    st.markdown("### Analysis Overview")

    col1, col2, col3 = st.columns(3)

    with col1:
        metric_card("지원 제한효소", "10종")

    with col2:
        metric_card("DNA 구조", "Linear / Circular")

    with col3:
        metric_card(
            "등록된 서열",
            f"{len(st.session_state.records)}개"
        )

    st.markdown("### 분석 과정")

    steps = [
        ("01", "데이터 관리", "FASTA 형식의 DNA 서열 등록"),
        ("02", "개별 분석", "제한효소 인식 부위와 예상 절편 계산"),
        ("03", "제한효소 절단 패턴 비교", "DNA 서열별 제한효소 인식 부위 수 비교"),
        ("04", "결과 확인", "그래프 및 CSV 데이터 확인")
    ]

    for number, title, description in steps:

        col1, col2 = st.columns([1, 5])

        with col1:
            st.markdown(f"### {number}")

        with col2:
            st.markdown(f"**{title}**")
            st.caption(description)

    st.divider()

    st.markdown(
        """
        <div class="note-box">
        본 분석은 입력된 DNA 서열을 기반으로 한 컴퓨터 예측입니다.
        실제 실험에서의 절단 여부를 확인하는 것은 아닙니다.
        </div>
        """,
        unsafe_allow_html=True
    )




# ==================================================
# 7. 데이터 관리
# ==================================================

elif page == "데이터 관리":

    st.markdown("## 데이터 관리")
    st.caption("분석할 DNA 서열을 등록하고 관리합니다.")

    # 파일 업로드 창 초기화용 버전 관리
    if "fasta_uploader_version" not in st.session_state:
        st.session_state.fasta_uploader_version = 0

    uploader_key = f"fasta_uploader_{st.session_state.fasta_uploader_version}"

    uploaded_files = st.file_uploader(
        "FASTA 파일 업로드",
        type=["fasta", "fa", "fna", "txt"],
        accept_multiple_files=True,
        key=uploader_key
    )

    # 이전 불러오기 결과 메시지
    if "data_load_message" in st.session_state:
        st.success(st.session_state.data_load_message)
        del st.session_state.data_load_message

    # DNA 서열 불러오기
    if st.button(
        "DNA 서열 불러오기",
        type="primary",
        disabled=not bool(uploaded_files)
    ):

        with st.spinner("DNA 서열을 읽는 중입니다..."):

            for file in uploaded_files:
                file.seek(0)

            new_records, errors = parse_fasta_files(
                uploaded_files
            )

        if new_records:

            st.session_state.records.extend(new_records)
            reset_analysis()

            st.session_state.data_load_message = (
                f"{len(new_records)}개의 서열을 추가했습니다."
            )

            # 업로드 창 초기화
            st.session_state.fasta_uploader_version += 1

            st.rerun()

        else:
            st.warning("불러올 수 있는 DNA 서열이 없습니다.")

        for error in errors:
            st.warning(error)

    st.divider()

    st.markdown("### 등록된 DNA 서열")

    records = st.session_state.records

    # 선택한 서열 삭제 함수
    def delete_selected_records():

        selected_indices = [
            i
            for i in range(len(st.session_state.records))
            if st.session_state.get(f"delete_record_{i}", False)
        ]

        # 체크박스 상태 초기화
        for i in range(len(st.session_state.records)):
            st.session_state.pop(f"delete_record_{i}", None)

        # 선택한 서열 제외
        st.session_state.records = [
            record
            for i, record in enumerate(st.session_state.records)
            if i not in selected_indices
        ]

        reset_analysis()

    # 전체 데이터 삭제 함수
    def delete_all_records():

        for i in range(len(st.session_state.records)):
            st.session_state.pop(f"delete_record_{i}", None)

        st.session_state.records = []
        st.session_state.confirm_delete_all = False

        reset_analysis()

    if records:

        st.info(f"현재 등록된 DNA 서열: {len(records)}개")

        # 표 제목
        header = st.columns([0.5, 1.5, 1.5, 3, 1])

        header[0].markdown("**선택**")
        header[1].markdown("**Species**")
        header[2].markdown("**FASTA ID**")
        header[3].markdown("**Description**")
        header[4].markdown("**Length (bp)**")

        st.divider()

        for i, record in enumerate(records):
            col = st.columns([0.5, 1.5, 1.5, 3, 1])

            with col[0]:
                st.checkbox(
                    "삭제 선택",
                    key=f"delete_record_{i}",
                    label_visibility="collapsed"
                )

            col[1].write(record.species)
            col[2].write(record.record_id)
            col[3].write(record.description)
            col[4].write(f"{len(record.sequence):,}")

        st.divider()

        # 삭제 버튼 나란히 배치
        
        col1, col2 = st.columns(2)

        with col1:
            st.button(
                "선택한 서열 삭제",
                type="primary",
                on_click=delete_selected_records,
                use_container_width=True
            )

        with col2:
            if st.button(
                "전체 데이터 삭제",
                use_container_width=True
            ):
                st.session_state.show_delete_confirm = True

        # 전체 삭제 확인 메시지
        if st.session_state.get("show_delete_confirm", False):

            st.warning("등록된 모든 DNA 서열을 삭제할까요?")

            confirm_col1, confirm_col2 = st.columns(2)

            with confirm_col1:
                if st.button("삭제 확인", type="primary"):
                    delete_all_records()
                    st.session_state.show_delete_confirm = False
                    st.rerun()

            with confirm_col2:
                if st.button("취소"):
                    st.session_state.show_delete_confirm = False
                    st.rerun()


    else:
        st.info("등록된 DNA 서열이 없습니다.")


# ==================================================
# 8. 개별 분석
# ==================================================

elif page == "개별 분석":

    st.markdown("## 개별 서열 분석")
    st.caption("선택한 DNA 서열의 제한효소 절단 양상을 분석합니다.")

    records = st.session_state.records

    if not records:

        st.warning("먼저 데이터 관리 메뉴에서 DNA 서열을 등록하세요.")

    else:

        labels = [
            f"{r.species} | {r.record_id}"
            for r in records
        ]

        selected_index = st.selectbox(
            "분석할 DNA 서열",
            range(len(records)),
            format_func=lambda i: labels[i]
        )

        record = records[selected_index]

       
        enzyme_names = [
            e.__name__ for e in ENZYMES
        ]

        analysis_mode = st.radio(
            "분석 방식",
            ["단일 효소 분석", "전체 효소 분석"],
            horizontal=True
        )

        col1, col2 = st.columns(2)

        with col1:
            st.info(f"DNA 길이: {len(record.sequence):,} bp")

        with col2:
            st.info(f"DNA 구조: {topology}")

        # =====================================
        # 단일 효소 분석
        # =====================================

        if analysis_mode == "단일 효소 분석":

            selected_enzyme = st.selectbox(
                "제한효소",
                enzyme_names
            )

            if st.button("분석 실행", type="primary"):

                try:
                    with st.spinner("DNA 서열을 분석하고 있습니다..."):

                        result = analyze_sequence(
                            record.sequence,
                            selected_enzyme,
                            topology
                        )

                    st.session_state.single_result = result
                    st.session_state.single_record_label = record.species
                    st.session_state.single_enzyme = selected_enzyme
                    st.session_state.single_topology = topology

                except Exception as exc:
                    st.error(f"분석 오류: {exc}")

            result = st.session_state.single_result

            if result is not None:

                st.divider()
                st.markdown("### Analysis Summary")

                col1, col2, col3 = st.columns(3)

                with col1:
                    metric_card("인식 부위 수", f'{result["site_count"]:,}')

                with col2:
                    metric_card("예상 절편 수", f'{result["fragment_count"]:,}')

                with col3:
                    metric_card("DNA 길이", f'{result["length_bp"]:,} bp')

                st.markdown("### DNA Cleavage Map")

                st.write(
                    f"**{st.session_state.single_record_label}**"
                    f" · {st.session_state.single_enzyme}"
                    f" · {st.session_state.single_topology} DNA"
                )

                positions = result["cut_positions"].split(",") \
                    if result["cut_positions"] else []

                fig = draw_dna_map(
                    positions,
                    result["length_bp"],
                    st.session_state.single_topology
                )

                st.plotly_chart(fig, use_container_width=True)

                st.caption(
                    "표시된 위치는 프로그램이 계산한 예상 절단 위치입니다."
                )

                st.divider()
                st.markdown("### 예상 절편 길이 분포")

                fragment_values = [
                    int(x.strip())
                    for x in result["fragment_lengths"].split(",")
                    if x.strip()
                ]

                fragment_df = pd.DataFrame({
                    "Fragment": [
                        f"Fragment {i+1}"
                        for i in range(len(fragment_values))
                    ],
                    "Length (bp)": fragment_values
                })

                if fragment_values:

                    fragment_chart = px.bar(
                        fragment_df,
                        x="Fragment",
                        y="Length (bp)",
                        title="Predicted Fragment Lengths",
                        color_discrete_sequence=["#6B9B8D"]
                    )

                    fragment_chart.update_layout(
                        plot_bgcolor="white",
                        paper_bgcolor="white",
                        xaxis_title="DNA fragment",
                        yaxis_title="Length (bp)"
                    )

                    st.plotly_chart(
                        fragment_chart,
                        use_container_width=True
                    )

               
                # 다운로드용 표 생성
                summary_df = pd.DataFrame([{
                    "Species": st.session_state.single_record_label,
                    "FASTA ID": record.record_id,
                    "제한효소": st.session_state.single_enzyme,
                    "DNA 구조": st.session_state.single_topology,
                    "DNA 길이 (bp)": result["length_bp"],
                    "인식 부위 수": result["site_count"],
                    "예상 절편 수": result["fragment_count"],                    
                }])

                position_df = pd.DataFrame({
                    "No.": range(1, len(positions) + 1),
                    "Cut position (bp)": [
                        int(x.strip()) for x in positions
                    ]
                })

                fragment_df = pd.DataFrame({
                    "Fragment": [
                        f"Fragment {i+1}"
                        for i in range(len(fragment_values))
                    ],
                    "Length (bp)": fragment_values
                })

                with st.expander("상세 절단 위치 확인"):

                    if not position_df.empty:
                        st.dataframe(
                            position_df,
                            use_container_width=True,
                            hide_index=True
                        )
                    else:
                        st.info("절단 위치가 없습니다.")
                               
                with st.expander("상세 절편 길이 확인"):

                    st.dataframe(
                        fragment_df,
                        use_container_width=True,
                        hide_index=True
                    )

                download_figures = {
                    "dna_cleavage_map": fig
                }

                if fragment_values:
                    download_figures["fragment_lengths_chart"] = fragment_chart

                render_downloads(
                    "single_enzyme",
                    {
                        "summary": summary_df,
                        "cut_positions": position_df,
                        "fragment_lengths": fragment_df
                    },
                    download_figures
                )


        # =====================================
        # 전체 효소 분석
        # =====================================

        else:

            if st.button("전체 효소 분석 실행", type="primary"):

                all_results = []

                try:
                    with st.spinner("전체 제한효소를 분석하고 있습니다..."):

                        for enzyme in enzyme_names:

                            result = analyze_sequence(
                                record.sequence,
                                enzyme,
                                topology
                            )

                            all_results.append({
                                "제한효소": enzyme,
                                "인식 부위 수": result["site_count"],
                                "예상 절편 수": result["fragment_count"],                  
                                "DNA 길이 (bp)": result["length_bp"]
                            })

                    st.session_state.all_enzyme_results = all_results
                    st.session_state.all_enzyme_record = record.species

                except Exception as exc:
                    st.error(f"전체 효소 분석 오류: {exc}")

            all_results = st.session_state.get(
                "all_enzyme_results", None
            )

            if all_results is not None:

                st.divider()
                st.markdown("### 전체 제한효소 분석 결과")

                st.write(
                    f"분석 대상: **{st.session_state.all_enzyme_record}**"
                )

                all_df = pd.DataFrame(all_results)

                st.dataframe(
                    all_df,
                    use_container_width=True,
                    hide_index=True
                )

                st.markdown("### 제한효소별 인식 부위 수")

                chart = px.bar(
                    all_df,
                    x="제한효소",
                    y="인식 부위 수",
                    color="제한효소",
                    title="Recognition Sites by Restriction Enzyme"
                )

                chart.update_layout(
                    showlegend=False,
                    plot_bgcolor="white",
                    paper_bgcolor="white",
                    xaxis_title="Restriction enzyme",
                    yaxis_title="Number of recognition sites"
                )

                st.plotly_chart(
                    chart,
                    use_container_width=True
                )
                                               

                render_downloads(
                    "individual_all_enzymes",
                    {
                        "analysis_table": all_df
                    },
                    {
                        "recognition_sites_chart": chart
                    }
                )



# ==================================================
# 9. 제한효소 절단 패턴 비교
# ==================================================

elif page == "제한효소 절단 패턴 비교":

    st.markdown("## 제한효소 절단 패턴 비교")
    st.caption(
        "여러 DNA 서열의 제한효소 인식 부위 수와 예상 절단 양상을 비교합니다."
    )

    records = st.session_state.records

    if len(records) < 2:

        st.warning(
            "비교 분석을 위해 최소 2개의 DNA 서열이 필요합니다."
        )

    else:

        enzyme_names = [
            e.__name__ for e in ENZYMES
        ]

        analysis_mode = st.radio(
            "분석 방식",
            ["단일 효소 분석", "전체 효소 분석"],
            horizontal=True
        )

        col1, col2 = st.columns(2)

        with col1:
            st.info(f"비교 대상 DNA: {len(records)}개")

        with col2:
            st.info(f"DNA 구조: {topology}")

        # =====================================
        # 단일 효소 분석
        # =====================================

        if analysis_mode == "단일 효소 분석":

            selected_enzyme = st.selectbox(
                "제한효소",
                enzyme_names
            )

            if st.button("분석 실행", type="primary"):

                comparison_results = []

                try:
                    with st.spinner("DNA 서열을 비교 분석하고 있습니다..."):

                        for record in records:

                            result = analyze_sequence(
                                record.sequence,
                                selected_enzyme,
                                topology
                            )

                            comparison_results.append({
                                "Species": record.species,
                                "FASTA ID": record.record_id,
                                "DNA 길이 (bp)": result["length_bp"],
                                "인식 부위 수": result["site_count"],
                                "예상 절편 수": result["fragment_count"],
                            })

                    st.session_state.comparison_single_results = comparison_results
                    st.session_state.comparison_single_enzyme = selected_enzyme

                except Exception as exc:
                    st.error(f"분석 오류: {exc}")

            comparison_results = st.session_state.get(
                "comparison_single_results", None
            )

            if comparison_results is not None:

                st.divider()
                st.markdown("### 단일 효소 분석 결과")

                st.write(
                    f"분석 제한효소: **{st.session_state.comparison_single_enzyme}**"
                )

                comparison_df = pd.DataFrame(comparison_results)

                st.dataframe(
                    comparison_df,
                    use_container_width=True,
                    hide_index=True
                )

                st.markdown("### DNA 서열별 인식 부위 수 비교")

                chart = px.bar(
                    comparison_df,
                    x="FASTA ID",
                    y="인식 부위 수",
                    color="Species",
                    barmode="group",
                    color_discrete_sequence=px.colors.qualitative.Set2,
                    title="Recognition Sites by DNA Sequence"
                )

                chart.update_layout(
                    plot_bgcolor="white",
                    paper_bgcolor="white",
                    xaxis_title="DNA sequence",
                    yaxis_title="Number of recognition sites"
                )

                st.plotly_chart(
                    chart,
                    use_container_width=True
                )
                
                render_downloads(
                    "single_enzyme_comparison",
                    {
                        "comparison_table": comparison_df
                    },
                    {
                        "recognition_sites_chart": chart
                    }
                )

        # =====================================
        # 전체 효소 분석
        # =====================================

        else:

            if st.button("전체 효소 분석 실행", type="primary"):

                all_results = []

                try:
                    with st.spinner("전체 제한효소와 DNA 서열을 분석하고 있습니다..."):

                        for record in records:

                             for enzyme in enzyme_names:

                                result = analyze_sequence(
                                    record.sequence,
                                    enzyme,
                                    topology
                                )

                                all_results.append({
                                    "Species": record.species,
                                    "FASTA ID": record.record_id,
                                    "제한효소": enzyme,
                                    "DNA 길이 (bp)": result["length_bp"],
                                    "인식 부위 수": result["site_count"],
                                    "예상 절편 수": result["fragment_count"],                 
                                })

                    st.session_state.comparison_all_results = all_results

                except Exception as exc:
                    st.error(f"전체 효소 분석 오류: {exc}")

            all_results = st.session_state.get(
                "comparison_all_results", None
            )

            if all_results is not None:

                st.divider()
                st.markdown("### 전체 효소 분석 결과")

                all_df = pd.DataFrame(all_results)

                st.dataframe(
                    all_df,
                    use_container_width=True,
                    hide_index=True
                )

                st.markdown("### DNA 서열별 제한효소 인식 부위 수")

                chart = px.bar(
                    all_df,
                    x="제한효소",
                    y="인식 부위 수",
                    color="Species",
                    barmode="group",
                    title="Recognition Sites by Enzyme and DNA Sequence"
                )

                chart.update_layout(
                    plot_bgcolor="white",
                    paper_bgcolor="white",
                    xaxis_title="Restriction enzyme",
                    yaxis_title="Number of recognition sites"
                )

                st.plotly_chart(
                    chart,
                    use_container_width=True
                )    
          
                render_downloads(
                "all_enzyme_comparison",
                {
                    "comparison_table": all_df
                },
                {
                    "recognition_sites_chart": chart,                 
                }
            )
  
