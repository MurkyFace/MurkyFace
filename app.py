import pandas as pd
import streamlit as st

from analysis_utils import (
    build_phylo_tree_from_fasta,
    compute_gene_correlation,
    plot_corr_scatter,
    plot_heatmap,
)

st.set_page_config(page_title="Bioinformatics Analysis Toolkit", layout="wide")
st.title("生物信息学分析软件原型")
st.caption("NCBI 基因信息整合 + 转录组相关性分析 + 可视化")

st.sidebar.header("功能导航")
module = st.sidebar.radio("选择模块", ["相关性分析", "热图", "系统发育树"]) 

if module == "相关性分析":
    st.subheader("转录组相关性分析")
    expr_file = st.file_uploader("上传表达矩阵 CSV（gene x sample）", type=["csv"], key="expr")
    target_file = st.file_uploader("上传目标变量 CSV（sample,value）", type=["csv"], key="target")
    method = st.selectbox("相关性方法", ["pearson", "spearman"])

    if expr_file and target_file:
        expr = pd.read_csv(expr_file, index_col=0)
        target = pd.read_csv(target_file)

        result = compute_gene_correlation(expr, target, method=method)
        st.dataframe(result.head(50), use_container_width=True)

        gene = st.selectbox("选择基因查看散点图", result["gene"].tolist())
        fig = plot_corr_scatter(expr, target, gene)
        st.pyplot(fig)

        st.download_button(
            "下载相关性结果 CSV",
            data=result.to_csv(index=False).encode("utf-8"),
            file_name="correlation_result.csv",
            mime="text/csv",
        )

elif module == "热图":
    st.subheader("表达热图")
    expr_file = st.file_uploader("上传表达矩阵 CSV", type=["csv"], key="expr_hm")
    top_n = st.slider("显示前 N 个基因", min_value=10, max_value=200, value=30, step=10)

    if expr_file:
        expr = pd.read_csv(expr_file, index_col=0)
        fig = plot_heatmap(expr, top_n=top_n)
        st.pyplot(fig)

else:
    st.subheader("系统发育树")
    fasta_file = st.file_uploader("上传 FASTA（请先完成序列对齐且长度一致）", type=["fasta", "fa", "faa"])

    if fasta_file:
        fasta_text = fasta_file.read().decode("utf-8")
        try:
            fig = build_phylo_tree_from_fasta(fasta_text)
            st.pyplot(fig)
        except ValueError as e:
            st.error(str(e))
