

import io
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st

# --------------------------------------------------
# PAGE CONFIG
# --------------------------------------------------
st.set_page_config(
    page_title="Volcano Plot",
    page_icon="🧬",
    layout="wide"
)






st.markdown("""
<style>
/* Remove extra top padding */
.block-container {
    padding-top: 2.8rem;
}

/* Header container */
.thunder-header {
    display: flex;
    align-items: center;
    gap: 16px;
    padding: 14px 22px;
    border-radius: 16px;
    background: linear-gradient(135deg, #5b6cff, #22d3ee);
    box-shadow: 0 8px 24px rgba(0,0,0,0.08);
    margin-bottom: 1.2rem;
}

/* Logo */
.thunder-logo {
    width: 52px;
    height: 52px;
    border-radius: 12px;
    background: white;
    padding: 6px;
}

/* Title text */
.thunder-title {
    font-size: 28px;
    font-weight: 800;
    color: white;
    line-height: 1.1;
}

.thunder-subtitle {
    font-size: 14px;
    color: #e0f2fe;
    margin-top: 2px;
}
</style>
""", unsafe_allow_html=True)

st.markdown("""
<style>
/* Push sidebar down */
section[data-testid="stSidebar"] > div {
    padding-top: 1.6rem;
}

/* Optional: align sidebar with header visually */
section[data-testid="stSidebar"] {
    top: 1.8rem;
}
</style>
""", unsafe_allow_html=True)





st.markdown("""
<div class="thunder-header">
    <img src="C:/Users/Admin/OneDrive/Documents/VennDrawBio/static/logo.png"
         class="thunder-logo">
    <div>
        <div class="thunder-title">Volcano Plot Generator</div>
        <div class="thunder-subtitle">ThunderBio</div>
    </div>
</div>
""", unsafe_allow_html=True)




# --------------------------------------------------
# FILE UPLOAD
# --------------------------------------------------
uploaded = st.file_uploader(
    "Upload CSV / TSV / Excel",
    type=["csv", "tsv", "txt", "xls", "xlsx"]
)

if uploaded:
    # Read file
    if uploaded.name.endswith(("xls", "xlsx")):
        df = pd.read_excel(uploaded)
    else:
        sep = "\t" if uploaded.name.endswith(("tsv", "txt")) else ","
        df = pd.read_csv(uploaded, sep=sep)

    # --------------------------------------------------
    # MAIN LAYOUT
    # --------------------------------------------------
    left_col, right_col = st.columns([1.1, 1.5])

    # ==================================================
    # LEFT COLUMN: INPUT SELECTION + DOWNLOAD BUTTONS
    # ==================================================
    with left_col:
        st.subheader(" Column Selection")

        log2fc_col = st.selectbox(
            "Log2 Fold Change column",
            df.columns
        )

        pval_col = st.selectbox(
            "P-value column",
            df.columns
        )

        gene_col = st.selectbox(
            "Gene Symbol column (optional)",
            [None] + list(df.columns)
        )

        st.markdown("---")
        st.subheader("⬇️ Download Significant Genes")

    # ==================================================
    # SIDEBAR: PLOT SETTINGS
    # ==================================================
    st.sidebar.header(" Plot Settings")

    fc_cutoff = st.sidebar.slider(
        "log2 Fold Change cutoff", 0.5, 5.0, 1.0, 0.1
    )

    p_cutoff = st.sidebar.slider(
        "P Value cutoff", 0.5, 10.0, 1.3, 0.1
    )

    point_size = st.sidebar.slider(
        "Point size", 3, 30, 8
    )

    up_color = st.sidebar.color_picker(
        "Up-regulated color", "#ef4444"
    )

    down_color = st.sidebar.color_picker(
        "Down-regulated color", "#2563eb"
    )

    ns_color = st.sidebar.color_picker(
        "Non-significant color", "#9ca3af"
    )

    label_genes = st.sidebar.checkbox(
        "Show top genes on plot", value=False
    )

    top_n = st.sidebar.number_input(
        "Number of genes to label",
        min_value=1, max_value=50, value=5
    )

    # --------------------------------------------------
    # DATA PROCESSING
    # --------------------------------------------------
    df["-log10(p)"] = -np.log10(df[pval_col])

    up_df = df[
        (df[log2fc_col] >= fc_cutoff) &
        (df["-log10(p)"] >= p_cutoff)
    ]

    down_df = df[
        (df[log2fc_col] <= -fc_cutoff) &
        (df["-log10(p)"] >= p_cutoff)
    ]

    ns_df = df.drop(up_df.index).drop(down_df.index)

    # --------------------------------------------------
    # DOWNLOAD BUTTONS (LEFT COLUMN)
    # --------------------------------------------------
    with left_col:
        st.download_button(
            "⬆️ Download Up-regulated Genes",
            up_df.to_csv(index=False).encode(),
            "up_regulated_genes.csv",
            "text/csv"
        )

        st.download_button(
            "⬇️ Download Down-regulated Genes",
            down_df.to_csv(index=False).encode(),
            "down_regulated_genes.csv",
            "text/csv"
        )

    # ==================================================
    # RIGHT COLUMN: VOLCANO PLOT
    # ==================================================
    with right_col:
        st.subheader(" Volcano Plot")

        fig, ax = plt.subplots(figsize=(6.8, 5.8))

        ax.scatter(
            ns_df[log2fc_col],
            ns_df["-log10(p)"],
            s=point_size,
            c=ns_color,
            alpha=0.6
        )

        ax.scatter(
            up_df[log2fc_col],
            up_df["-log10(p)"],
            s=point_size,
            c=up_color,
            label="Up"
        )

        ax.scatter(
            down_df[log2fc_col],
            down_df["-log10(p)"],
            s=point_size,
            c=down_color,
            label="Down"
        )

        ax.axvline(fc_cutoff, ls="--", color="gray")
        ax.axvline(-fc_cutoff, ls="--", color="gray")
        ax.axhline(p_cutoff, ls="--", color="gray")

        ax.set_xlabel("Log2 Fold Change")
        ax.set_ylabel("-log10(P-value)")
        ax.legend()
        ax.grid(alpha=0.3)

        # Optional gene labels
        if label_genes and gene_col:
            combined_df = pd.concat([up_df, down_df])
            top_genes = combined_df.nlargest(top_n, "-log10(p)")
            for _, row in top_genes.iterrows():
                ax.text(
                    row[log2fc_col],
                    row["-log10(p)"],
                    str(row[gene_col]),
                    fontsize=9
                )

        st.pyplot(fig)

        # Save plot image
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=300, bbox_inches="tight")
        st.download_button(
            "💾 Save Volcano Image",
            buf.getvalue(),
            "volcano_plot.png",
            "image/png"
        )
