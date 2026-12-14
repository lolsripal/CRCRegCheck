from dotenv import load_dotenv
load_dotenv()
import streamlit as st
from pathlib import Path
from crc_mvp.agent import run_agent

st.set_page_config(
    page_title="CRC Screening Assistant",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

st.markdown("""
<style>
body {
    background-color: #f8fafc;
}
.main {
    background-color: #f8fafc;
}
h1, h2, h3, h4 {
    color: #0f172a;
}
.block-container {
    padding-top: 2rem;
}
.card {
    background-color: #ffffff;
    padding: 1.5rem;
    border-radius: 12px;
    margin-bottom: 1rem;
    border: 1px solid #e2e8f0;
    box-shadow: 0 2px 4px rgba(0,0,0,0.04);
}
.small {
    color: #475569;
    font-size: 0.9rem;
}
.success {
    color: #15803d;
    font-weight: 600;
}
.warning {
    color: #b91c1c;
    font-weight: 600;
}
.sidebar .sidebar-content {
    background-color: #f1f5f9;
}
</style>
""", unsafe_allow_html=True)

st.markdown("""
<div class="card">
    <h1>🧬 Colorectal Cancer (CRC) Screening Assistant</h1>
    <p class="small">
        Upload your genetic data to screen for <b>possible regulatory signals</b> in CRC-relevant genes.
        <br>
        <b>This tool is non-diagnostic and for educational use only.</b>
    </p>
</div>
""", unsafe_allow_html=True)

st.sidebar.header("🛠 Controls")
st.sidebar.markdown("Upload genetic data or paste variants to begin screening.")

knowledge_pack_dir = Path(__file__).resolve().parents[1] / "crc_knowledge_pack"
evo2_base_url = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b"
api_key_env = "NVIDIA_API_KEY"

input_mode = st.sidebar.radio(
    "Select input type:",
    ["None", "VCF file", "23andMe raw file", "Paste variants"]
)

st.markdown("<div class='card'>", unsafe_allow_html=True)
st.subheader("1. Provide Genetic Data")

input_data = None

if input_mode == "VCF file":
    f = st.file_uploader("Upload VCF file", type=["vcf"])
    if f:
        path = Path(f"temp_{st.session_state.get('run_id','input')}.vcf")
        path.write_bytes(f.read())
        input_data = path
        st.success("VCF file uploaded")

elif input_mode == "23andMe raw file":
    f = st.file_uploader("Upload 23andMe raw data (.txt)", type=["txt"])
    if f:
        path = Path("temp_23andme.txt")
        path.write_bytes(f.read())
        input_data = path
        st.success("23andMe file uploaded")

elif input_mode == "Paste variants":
    text = st.text_area("Paste variants (format: chr pos ref alt per line)", height=150)
    if text.strip():
        input_data = text

else:
    st.info("Select an input type from the sidebar to begin.")

st.markdown("</div>", unsafe_allow_html=True)

st.markdown("<div class='card'>", unsafe_allow_html=True)
st.subheader("2. Run Screening")

run_clicked = st.button("🚀 Run CRC Screening", use_container_width=True)
st.markdown("</div>", unsafe_allow_html=True)

if run_clicked:
    if input_mode == "None" or input_data is None:
        st.error("Please upload or paste genetic data before running.")
    else:
        with st.spinner("🔬 Analyzing variants, mapping promoters, scoring with Evo2..."):
            mode_key = {
                "VCF file": "vcf",
                "23andMe raw file": "23andme",
                "Paste variants": "paste"
            }[input_mode]

            report, impact_df, trace = run_agent(
                input_mode=mode_key,
                input_data=input_data,
                knowledge_pack_dir=knowledge_pack_dir,
                evo2_base_url=evo2_base_url,
                api_key_env=api_key_env,
                out_dir=Path("chatbot_runs")
            )

        st.markdown("<div class='card'>", unsafe_allow_html=True)
        st.subheader("3. Results Summary")
        st.write(report["overall_summary"])
        st.markdown("</div>", unsafe_allow_html=True)

        if report["top_findings"]:
            st.markdown("<div class='card'>", unsafe_allow_html=True)
            st.subheader("🔎 Top Findings")
            for f in report["top_findings"]:
                st.write("•", f)
            st.markdown("</div>", unsafe_allow_html=True)

        st.markdown("<div class='card'>", unsafe_allow_html=True)
        st.subheader("⚠️ Limitations")
        for l in report["limitations"]:
            st.write("•", l)
        st.markdown("</div>", unsafe_allow_html=True)

        st.markdown("<div class='card'>", unsafe_allow_html=True)
        st.subheader("➡️ Suggested Next Steps")
        for n in report["suggested_next_steps"]:
            st.write("•", n)
        st.markdown("</div>", unsafe_allow_html=True)

        with st.expander("🧠 Show technical details (execution trace)"):
            for t in trace:
                st.write("•", t)

        if impact_df is not None and not impact_df.empty:
            st.markdown("<div class='card'>", unsafe_allow_html=True)
            st.subheader("📥 Variant Impact Table")
            st.dataframe(impact_df, use_container_width=True)
            st.markdown("</div>", unsafe_allow_html=True)
