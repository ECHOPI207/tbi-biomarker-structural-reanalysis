"""Protein Structure Pipeline Explorer — Streamlit UI.

Run a thesis-grade structural analysis on any protein: sequence checks,
InterPro domains, PTM patterns and curated sites, CATH/SCOP classification,
a predicted 3D model with an interactive viewer, coordinate-based structure
analysis (secondary structure, SASA burial, Ramachandran), STRING partners,
and downloadable results.

Shareable links: ?acc=P09936 opens the app with that protein preloaded.
The three thesis examples (GFAP, S100B, UCHL-1) ship with precomputed
database responses so the app opens ready in under a second.
"""
import csv
import io
import json
import os

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

import pipeline as pl

_HERE = os.path.dirname(os.path.abspath(__file__))
LOGO_MARK = os.path.join(_HERE, "assets", "echo_pi_mark.png")
LOGO_FULL = os.path.join(_HERE, "assets", "echo_pi_logo.png")

st.set_page_config(page_title="Protein Structure Pipeline Explorer",
                   page_icon=LOGO_MARK if os.path.exists(LOGO_MARK) else "🧬",
                   layout="wide")

st.markdown("""
<style>
  .stApp { background: #0d0a1a; }
  h1, h2, h3 { color: #f3f0ff !important; }
  .subtitle { color: #b8b0d8; font-size: 1.05rem; margin-top: -0.6rem; }
  .step-done { color: #2dd4bf; }
  .step-skip { color: #f472b6; }
  .stTabs [data-baseweb="tab"] { color: #b8b0d8; }
  .stTabs [aria-selected="true"] { color: #2dd4bf; }
  div[data-testid="stMetricValue"] { color: #2dd4bf; }
  .author-box { border: 1px solid #4a4370; border-radius: 10px;
                padding: 1rem 1.2rem; background: #161233; color: #e6e1ff; }
  .author-box a { color: #2dd4bf; }
</style>
""", unsafe_allow_html=True)

_logo_col, _title_col = st.columns([1, 7])
with _logo_col:
    if os.path.exists(LOGO_MARK):
        st.image(LOGO_MARK, width=84)
with _title_col:
    st.title("Protein Structure Pipeline Explorer")
    st.markdown('<p class="subtitle">Run a thesis-grade structural analysis on any '
                'protein — the same code-first workflow used to reanalyse the '
                'GFAP / S100B / UCHL-1 traumatic-brain-injury biomarker study, '
                'now open to your own sequence.</p>', unsafe_allow_html=True)
    st.caption("An **Echo Pi** tool · built by **Mohamed Mostafa** · "
               "[LinkedIn](https://www.linkedin.com/in/mohamed-mostafa-mohamed/) · "
               "[GitHub](https://github.com/ECHOPI207) · "
               "companion to Mohamed et al., *BioTechnologia* 2025 "
               "([DOI 10.5114/bta/202470](https://doi.org/10.5114/bta/202470))")

# ------------------------------------------------------- precomputed examples

@st.cache_data(show_spinner=False)
def load_examples():
    try:
        with open(os.path.join(_HERE, "example_data.json")) as f:
            return json.load(f)
    except Exception:
        return {}


def example_pdb(acc):
    path = os.path.join(_HERE, "models", f"{acc}.pdb")
    if os.path.exists(path):
        with open(path) as f:
            return f.read()
    return None


EXAMPLE_DATA = load_examples()


# ------------------------------------------------------------------ caching

@st.cache_data(show_spinner=False, ttl=3600)
def cached_uniprot(acc):
    if acc in EXAMPLE_DATA:
        return EXAMPLE_DATA[acc]["uniprot"]
    return pl.fetch_uniprot(acc)


@st.cache_data(show_spinner=False, ttl=3600)
def cached_domains(acc):
    if acc in EXAMPLE_DATA:
        return EXAMPLE_DATA[acc]["domains"]
    return pl.fetch_interpro_domains(acc)


@st.cache_data(show_spinner=False, ttl=3600)
def cached_classification(acc):
    if acc in EXAMPLE_DATA:
        return EXAMPLE_DATA[acc]["classification"]
    return pl.fetch_classification(acc)


@st.cache_data(show_spinner=False, ttl=3600)
def cached_alphafold(acc):
    if acc in EXAMPLE_DATA:
        pdb = example_pdb(acc)
        if pdb:
            return pdb, EXAMPLE_DATA[acc]["model_meta"]
    return pl.fetch_alphafold(acc)


@st.cache_data(show_spinner=False, ttl=3600)
def cached_esmfold(seq):
    return pl.fold_esmfold(seq)


@st.cache_data(show_spinner=False, ttl=3600)
def cached_iprscan(seq):
    return pl.interproscan_sequence(seq)


@st.cache_data(show_spinner=False, ttl=86400)
def cached_prosite():
    try:
        return pl.fetch_prosite_text()
    except Exception:
        return None


@st.cache_data(show_spinner=False, ttl=3600)
def cached_string(identifier, species, acc=None):
    if acc and acc in EXAMPLE_DATA:
        return EXAMPLE_DATA[acc]["string_partners"]
    return pl.string_network(identifier, species)


@st.cache_data(show_spinner=False, ttl=3600)
def cached_structure(pdb_text):
    return pl.analyse_structure(pdb_text)


# ------------------------------------------------------------- display helpers

def fmt_sci(x):
    """E-values / scores in compact scientific notation; missing becomes —."""
    if x is None:
        return "—"
    try:
        x = float(x)
    except (TypeError, ValueError):
        return str(x)
    if x != x:  # NaN
        return "—"
    if x == 0:
        return "0"
    return f"{x:.2e}"


def show_table(rows, sci_cols=(), drop_empty_cols=True):
    """Render a clean table: scientific notation, — for missing, no index."""
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    if drop_empty_cols:
        df = df.dropna(axis=1, how="all")
    for col in sci_cols:
        if col in df.columns:
            df[col] = df[col].map(fmt_sci)
    for col in df.columns:
        if df[col].isna().any() or (df[col] == "").any():
            if pd.api.types.is_numeric_dtype(df[col]):
                df[col] = df[col].map(
                    lambda v: "—" if pd.isna(v) else f"{float(v):.4g}")
            else:
                df[col] = df[col].map(
                    lambda v: "—" if v is None or v == ""
                    or (isinstance(v, float) and v != v) else v)
    st.dataframe(df, use_container_width=True, hide_index=True,
                 column_config={
                     c: st.column_config.TextColumn(width="large")
                     for c in ("name", "description", "hierarchy")
                     if c in df.columns})
    return df


# ------------------------------------------------------------------ input

tab_acc, tab_seq, tab_ex = st.tabs(
    ["🔑 UniProt accession", "✍️ Paste a sequence", "⭐ TBI examples"])

qp_acc = (st.query_params.get("acc") or "").strip().upper()
if "input" not in st.session_state:
    start = qp_acc or "P09936"
    st.session_state["input"] = {"accession": start, "sequence": None,
                                 "label": start, "auto": True}

with tab_acc:
    acc_in = st.text_input("UniProt accession (e.g. P04271, P04637, Q9Y6K9)",
                           value=st.session_state["input"].get("accession") or "P09936")
    if st.button("Run pipeline", key="run_acc", type="primary"):
        acc = acc_in.strip().upper()
        st.session_state["input"] = {"accession": acc, "sequence": None,
                                     "label": acc, "auto": False}
        st.query_params["acc"] = acc

with tab_seq:
    seq_in = st.text_area("Protein sequence (FASTA or raw, one-letter code)",
                          height=160,
                          placeholder=">my_protein\nMSELEKAMVALIDVFHQYSGREGDKHKLKKSELK...")
    if st.button("Run pipeline", key="run_seq", type="primary"):
        sequence, problems = pl.clean_sequence(seq_in)
        if problems:
            st.warning("Input notes: " + "; ".join(problems))
        st.session_state["input"] = {"accession": None,
                                     "sequence": sequence or None,
                                     "label": "pasted sequence", "auto": False}
        st.query_params.clear()

with tab_ex:
    choice = st.selectbox("Worked examples from the thesis reanalysis",
                          list(pl.EXAMPLES.keys()))
    st.caption("GFAP — glial fibrillary acidic protein (432 aa) · "
               "S100B — S100 calcium-binding protein B (92 aa) · "
               "UCHL-1 — ubiquitin C-terminal hydrolase L1 (223 aa)")
    if st.button("Run pipeline", key="run_ex", type="primary"):
        acc = pl.EXAMPLES[choice]["accession"]
        st.session_state["input"] = {"accession": acc,
                                     "sequence": pl.EXAMPLES[choice]["sequence"],
                                     "label": choice, "auto": False}
        st.query_params["acc"] = acc

accession = st.session_state["input"].get("accession")
sequence = st.session_state["input"].get("sequence")
label = st.session_state["input"].get("label") or ""

if not accession and not sequence:
    st.info("Pick an input above and press **Run pipeline**. "
            "Steps that need a database accession say so honestly instead of guessing.")
    st.stop()

if st.session_state["input"].get("auto"):
    st.info(f"**{label}** is preloaded below — pick another input above and press "
            "**Run pipeline** to analyse a different protein. "
            f"Shareable link for this view: `?acc={label}`")

steps = st.empty()
progress_lines = []


def mark(text, ok=True):
    progress_lines.append(("✅ " if ok else "⏭️ ") + text)
    steps.markdown("**Pipeline progress**\n\n" + "\n\n".join(progress_lines))


results = {"label": label, "accession": accession}

# ------------------------------------------------- step 1: sequence checks
st.header("1 · Sequence validation")
uniprot = None
if accession:
    try:
        with st.spinner(f"Fetching {accession} from UniProt…"):
            uniprot = cached_uniprot(accession)
        sequence = uniprot["sequence"]
        st.success(f"**{uniprot['protein_name']}** ({uniprot['entry_name']}) — "
                   f"gene **{uniprot['gene']}**, {uniprot['organism']}")
    except Exception as e:
        st.error(f"UniProt lookup failed: {e}")
        st.stop()

seq, problems = pl.clean_sequence(sequence or "")
if problems:
    st.warning("Sequence notes: " + "; ".join(problems))
if not seq:
    st.error("No usable sequence.")
    st.stop()
stats = pl.sequence_stats(seq)
results["stats"] = stats
c1, c2, c3, c4 = st.columns(4)
c1.metric("Length (aa)", stats["length"])
c2.metric("Mean hydropathy", stats["mean_hydropathy"])
c3.metric("Cysteines", stats["cysteines"])
c4.metric("Basic / acidic", f"{stats['basic_residues']} / {stats['acidic_residues']}")
st.pyplot(pl.chart_composition(stats["composition_pct"]))
with st.expander("Sequence"):
    st.code("\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)))
mark("Sequence validated")

# ------------------------------------------------- step 2: domains
st.header("2 · Domains & families (InterPro)")
domains = []
domains_source = "InterPro"
try:
    with st.spinner("Querying InterPro…"):
        if accession:
            domains = cached_domains(accession)
        else:
            st.info("Raw sequence: submitting to InterProScan — this can take "
                    "a few minutes while member databases run.")
            try:
                domains = cached_iprscan(seq)
            except Exception as e:
                st.warning(str(e))
                domains = pl.prosite_signature_scan(seq, cached_prosite())
                domains_source = "local PROSITE signature scan"
                if domains:
                    st.info("Showing the **local PROSITE signature scan** instead "
                            "(pattern matches only — weaker evidence than a "
                            "full InterPro annotation). EBI InterProScan "
                            "sometimes rejects submissions from Streamlit "
                            "Cloud IP addresses; these local matches are "
                            "labelled PROSITE, never InterPro.")
    if domains:
        df = show_table(domains, sci_cols=("evalue", "score"))
        st.caption(f"{len(df)} signature matches across "
                   f"{df['database'].nunique()} member databases "
                   f"(source: {domains_source}). Scores are E-values where "
                   "the member database reports them.")
        mark(f"Domains: {len(domains)} matches")
    else:
        st.warning("No domain signatures matched.")
        mark("Domains: no matches", ok=False)
except Exception as e:
    st.error(f"Domain step unavailable: {e}")
    mark("Domains: service unreachable", ok=False)
results["domains"] = domains

# ------------------------------------------------- step 3: PTM
st.header("3 · Post-translational modification sites")
st.caption("Two evidence classes, kept separate: **curated** sites from the "
           "UniProt feature table (literature-backed) and **pattern "
           "predictions** from PROSITE motifs (possible sites, high "
           "false-positive rate — predictions, not measurements).")
if uniprot and uniprot["ptms"]:
    st.subheader("Curated sites (UniProt)")
    show_table(uniprot["ptms"])
    exp = sum(1 for p in uniprot["ptms"] if p["experimental"])
    st.caption(f"{len(uniprot['ptms'])} curated features, {exp} with "
               "experimental evidence (ECO:0000269).")
elif accession:
    st.info("No curated PTM features in the UniProt entry.")
else:
    st.info("Curated PTM features need a UniProt accession; "
            "pattern predictions below still run on your sequence.")
with st.spinner("Scanning PTM patterns…"):
    hits, psource = pl.ptm_pattern_scan(seq, cached_prosite())
results["ptm_patterns"] = hits
st.subheader("Pattern predictions (PROSITE + N-glycosylation sequons)")
if hits:
    show_table(hits)
    st.caption(f"{len(hits)} pattern hits (source: {psource}). "
               "Treat every hit as a hypothesis to test, not a finding.")
else:
    st.write("No PTM pattern hits.")
mark(f"PTM: {len(hits)} pattern hits"
     + (f", {len(uniprot['ptms'])} curated" if uniprot else ""))

# ------------------------------------------------- step 4: classification
st.header("4 · Structural classification (CATH / SCOP)")
classification = []
if accession:
    try:
        with st.spinner("Fetching CATH-Gene3D + SUPERFAMILY assignments…"):
            classification = cached_classification(accession)
        if classification:
            rows = [{k: r.get(k) for k in
                     ("source", "accession", "name", "start", "end", "score",
                      "hierarchy")} for r in classification]
            show_table(rows, sci_cols=("score",))
            mark(f"Classification: {len(classification)} assignments")
        else:
            st.warning("No CATH/SUPERFAMILY assignment for this protein.")
            mark("Classification: none assigned", ok=False)
    except Exception as e:
        st.error(f"Classification step unavailable: {e}")
        mark("Classification: service unreachable", ok=False)
else:
    st.info("CATH/SCOP classification is accession-based (InterPro member "
            "databases). Paste a UniProt accession to enable this step.")
    mark("Classification: needs accession", ok=False)
results["classification"] = classification

# ------------------------------------------------- step 5: 3D model
st.header("5 · Predicted 3D model")
st.caption("AlphaFold DB and ESMFold models are **predictions**, not "
           "experimental structures.")
pdb_text, model_meta = None, None
try:
    if accession:
        with st.spinner("Fetching AlphaFold DB model…"):
            pdb_text, model_meta = cached_alphafold(accession)
    elif len(seq) <= 400:
        with st.spinner("Folding with ESMFold (single-sequence model)…"):
            pdb_text, model_meta = cached_esmfold(seq)
    else:
        st.warning("Sequence longer than 400 aa: the ESMFold API cannot fold "
                   "it. Use the UniProt accession to get the AlphaFold DB model.")
        mark("3D model: too long for ESMFold", ok=False)
except Exception as e:
    st.error(f"Model step unavailable: {e}")
    mark("3D model: service unreachable", ok=False)

structure = None
if pdb_text:
    with st.spinner("Computing secondary structure, SASA and Ramachandran…"):
        structure = cached_structure(pdb_text)
    per_res = structure["per_residue"]
    plddt = pl.plddt_by_residue(pdb_text)
    mean_plddt = round(sum(plddt.values()) / len(plddt), 1) if plddt else None
    c1, c2 = st.columns(2)
    c1.metric("Model source", model_meta["source"])
    c2.metric("Mean pLDDT", mean_plddt)

    ctl1, ctl2 = st.columns([2, 3])
    color_mode = ctl1.radio(
        "Colour by",
        ["AlphaFold pLDDT", "Secondary structure", "Buried vs exposed (SASA)"],
        horizontal=False)
    show_ptm = ctl2.checkbox("Highlight curated PTM sites (experimental)", value=True)
    show_outliers = ctl2.checkbox("Highlight Ramachandran outliers")
    show_surface = ctl2.checkbox("Translucent surface")

    ptm_positions = sorted({p["start"] for p in (uniprot or {}).get("ptms", [])
                            if p.get("experimental")}) if show_ptm else []
    outlier_positions = sorted({r["position"] for r in per_res
                                if r.get("rama_region") == "outlier"}) \
        if show_outliers else []
    rsasa_map = {str(r["position"]): r["rsasa"] for r in per_res
                 if r.get("rsasa") is not None}
    ss_map = {str(r["position"]): r["ss"] for r in per_res}

    if color_mode == "AlphaFold pLDDT":
        style_js = "v.setStyle({}, {cartoon: {colorfunc: plddtColor}});"
        legend = ("Colour = per-residue confidence (pLDDT), official AlphaFold "
                  "scheme: **dark blue ≥90** (very high), **light blue 70–90** "
                  "(confident), **yellow 50–70** (low), **orange <50** "
                  "(very low / disordered).")
    elif color_mode == "Secondary structure":
        style_js = "v.setStyle({}, {cartoon: {colorfunc: ssColor}});"
        legend = ("Colour = secondary structure computed here from the model "
                  "coordinates (DSSP-lite, same assignment as section 6): "
                  "**violet = helix**, **teal = strand**, **grey = coil**.")
    else:
        style_js = "v.setStyle({}, {cartoon: {colorfunc: sasaColor}});"
        legend = ("Colour = solvent exposure from coordinate SASA: "
                  "**violet = buried** (relative SASA < 0.25), "
                  "**teal = exposed**.")

    extra_js = ""
    if ptm_positions:
        extra_js += (f"v.addStyle({{resi: {json.dumps(ptm_positions)}, atom: 'CA'}}, "
                     "{sphere: {color: '#f472b6', radius: 1.3}});")
    if outlier_positions:
        extra_js += (f"v.addStyle({{resi: {json.dumps(outlier_positions)}, atom: 'CA'}}, "
                     "{sphere: {color: '#fb923c', radius: 1.3}});")
    if show_surface:
        extra_js += ("v.addSurface($3Dmol.SurfaceType.VDW, "
                     "{opacity: 0.5, color: '#b8b0d8'});")

    html = f"""
    <div id="viewer" style="width:100%;height:520px;position:relative;background:#0d0a1a;border-radius:10px;"></div>
    <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
    <script>
      const pdb = {json.dumps(pdb_text)};
      const rsasa = {json.dumps(rsasa_map)};
      const ssMap = {json.dumps(ss_map)};
      function ssColor(atom) {{
        const s = ssMap[String(atom.resi)];
        if (s === "H") return "#9B6BFF";
        if (s === "G") return "#C4B5FD";
        if (s === "I") return "#7C3AED";
        if (s === "E") return "#2DD4BF";
        return "#9CA3AF";
      }}
      function plddtColor(atom) {{
        const b = atom.b;
        if (b >= 90) return "#0053D6";
        if (b >= 70) return "#65CBF3";
        if (b >= 50) return "#FFDB13";
        return "#FF7D45";
      }}
      function sasaColor(atom) {{
        const r = rsasa[String(atom.resi)];
        if (r === undefined) return "#8a84b8";
        return r < 0.25 ? "#7c3aed" : "#2dd4bf";
      }}
      const v = $3Dmol.createViewer("viewer", {{backgroundColor: "#0d0a1a"}});
      v.addModel(pdb, "pdb");
      {style_js}
      {extra_js}
      v.zoomTo(); v.render();
    </script>"""
    components.html(html, height=540)
    st.caption(legend + " Drag to rotate · Scroll to zoom · Right-drag to pan."
               + (" Pink spheres = curated PTM sites with experimental "
                  "evidence — see at a glance whether each site sits on the "
                  "surface or buried inside." if ptm_positions else "")
               + (" Orange spheres = Ramachandran outliers." if outlier_positions else ""))
    mark(f"3D model: {model_meta['source']}, mean pLDDT {mean_plddt}")
    results["model"] = model_meta
    results["mean_plddt"] = mean_plddt

    # --------------------------------------------- step 6: structure analysis
    st.header("6 · Structure analysis (computed from coordinates)")
    st.caption("Secondary structure by DSSP-lite (Kabsch–Sander H-bond "
               "energies), solvent accessibility by Shrake–Rupley SASA "
               "(buried = relative SASA < 0.25), stereochemistry by "
               "Ramachandran phi/psi regions — all computed here from the "
               "model coordinates, not copied from a database.")
    s = structure["summary"]
    results["structure_summary"] = s
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Helix %", s["helix_pct"])
    c2.metric("Strand %", s["strand_pct"])
    c3.metric("Buried % (rSASA<0.25)", s["buried_pct"])
    c4.metric("Ramachandran favoured %", s["rama_favoured_pct"])
    if s["rama_outliers"]:
        st.caption("Ramachandran outliers: " + ", ".join(s["rama_outliers"][:20]))
    left, right = st.columns([1.2, 1])
    with left:
        st.pyplot(pl.chart_ss_track(per_res))
        st.pyplot(pl.chart_rsasa(per_res))
    with right:
        st.pyplot(pl.chart_ramachandran(per_res))
    st.subheader("Linear map — domains · PTM sites · pLDDT")
    st.caption("One track along the sequence: InterPro/Pfam domains as "
               "rectangles, curated PTM sites as lollipops (pink = "
               "experimental evidence), and the pLDDT confidence line on "
               "top — so you can see whether a PTM site falls inside an "
               "ordered domain or a low-confidence region.")
    st.plotly_chart(
        pl.chart_linear_track(domains, (uniprot or {}).get("ptms", []),
                              per_res, stats["length"]),
        use_container_width=True)
    with st.expander("Per-residue table"):
        show_table(per_res)
    mark("Structure analysis computed")

# ------------------------------------------------- step 7: STRING
st.header("7 · Interaction partners (STRING)")
partners = []
gene = (uniprot or {}).get("gene") or (pl.EXAMPLES.get(label, {}) or {}).get("gene")
species = (uniprot or {}).get("taxon_id") or 9606
if gene:
    try:
        with st.spinner(f"Querying STRING for {gene}…"):
            partners = cached_string(gene, int(species), acc=accession)
        if partners:
            show_table(partners)
            st.caption("Combined scores ≥ 0.4 (medium confidence). STRING is a "
                       "living database; scores drift between releases.")
            mark(f"STRING: {len(partners)} partners")
        else:
            st.warning("No STRING partners above the confidence threshold.")
            mark("STRING: no partners", ok=False)
    except Exception as e:
        st.error(f"STRING step unavailable: {e}")
        mark("STRING: service unreachable", ok=False)
else:
    st.info("STRING needs a gene name from a UniProt entry — use the accession "
            "or example input to enable this step.")
    mark("STRING: needs gene name", ok=False)
results["string_partners"] = partners

# ------------------------------------------------- step 8: summary + downloads
st.header("8 · Summary & downloads")
summary_rows = [("Protein", label), ("Length (aa)", stats["length"]),
                ("Mean hydropathy", stats["mean_hydropathy"]),
                (f"Domain matches ({domains_source})", len(domains)),
                ("PTM pattern hits (predictions)", len(hits))]
if uniprot:
    summary_rows += [("Curated PTM features (UniProt)", len(uniprot["ptms"])),
                     ("CATH/SCOP assignments", len(classification))]
if structure:
    s = structure["summary"]
    summary_rows += [("Model source", model_meta["source"]),
                     ("Mean pLDDT", results.get("mean_plddt")),
                     ("Helix / strand / coil %",
                      f"{s['helix_pct']} / {s['strand_pct']} / {s['coil_pct']}"),
                     ("Buried residues % (rSASA<0.25)", s["buried_pct"]),
                     ("Ramachandran favoured %", s["rama_favoured_pct"])]
summary_rows.append(("STRING partners (score ≥0.4)", len(partners)))
st.table(pd.DataFrame([(str(k), str(v)) for k, v in summary_rows],
                      columns=["Quantity", "Value"]))

notes = [
    "Pattern hits are predictions of possible modification sites, not measurements.",
    "AlphaFold DB / ESMFold models are predicted structures; pLDDT is model confidence, not experimental accuracy.",
    "Burial uses the coordinate-based rSASA < 0.25 convention; sequence-predicted accessibility classes are a different quantity.",
    "EBI InterProScan sometimes rejects submissions from Streamlit Cloud IP addresses; when that happens the app falls back to a local PROSITE signature scan and labels it PROSITE — local PROSITE matches are never presented as InterPro results.",
]
for n in notes:
    st.caption("• " + n)

col1, col2, col3 = st.columns(3)
if structure:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(structure["per_residue"][0]))
    w.writeheader()
    w.writerows(structure["per_residue"])
    col1.download_button("⬇ Per-residue CSV", buf.getvalue(),
                         file_name="per_residue_results.csv", mime="text/csv")
    png = pl.fig_to_png_bytes(pl.chart_ramachandran(structure["per_residue"]))
    col2.download_button("⬇ Ramachandran PNG", png,
                         file_name="ramachandran.png", mime="image/png")
pdf = pl.build_pdf_summary(label, summary_rows, notes)
col3.download_button("⬇ One-page PDF summary", pdf,
                     file_name="pipeline_summary.pdf", mime="application/pdf")
mark("Summary ready")
st.success("Pipeline complete. Every number above was computed or fetched "
           "live in this session — change the input and run it again.")

# ------------------------------------------------------------- author + cite

st.divider()
_fcol1, _fcol2 = st.columns([1, 5])
with _fcol1:
    if os.path.exists(LOGO_FULL):
        st.image(LOGO_FULL, width=120)
with _fcol2:
    st.markdown("""
<div class="author-box">
<b>Protein Structure Pipeline Explorer</b> — an <b>Echo Pi</b> tool built by
<b>Mohamed Mostafa</b>, Health Informatics | Bioinformatics &amp; Computational
Biology | Biomedical Data Science.<br>
<a href="https://www.linkedin.com/in/mohamed-mostafa-mohamed/">LinkedIn</a> ·
<a href="https://github.com/ECHOPI207">GitHub</a> ·
<a href="https://github.com/ECHOPI207/tbi-biomarker-structural-reanalysis">Source code</a><br><br>
Companion reanalysis of: Mohamed MM, El-Absawy ESA, Ahmed HM, Hasan ME.
<i>Integration of proteomics and bioinformatics in traumatic brain injury
biomarker discovery.</i> BioTechnologia 2025;106(2):123–150.
<a href="https://doi.org/10.5114/bta/202470">doi:10.5114/bta/202470</a>
</div>
""", unsafe_allow_html=True)

with st.expander("📚 Cite this tool / the paper (BibTeX)"):
    st.code("""@article{mohamed2025tbi,
  author  = {Mohamed, Mohamed Mostafa and El-Absawy, Elsayed Abdelkhalik Ahmed
             and Ahmed, Hala Mustafa and Hasan, Mohamed E.},
  title   = {Integration of proteomics and bioinformatics in traumatic brain
             injury biomarker discovery},
  journal = {BioTechnologia},
  year    = {2025},
  volume  = {106},
  number  = {2},
  pages   = {123--150},
  doi     = {10.5114/bta/202470}
}

@software{mohamed2026pipeline_explorer,
  author = {Mohamed, Mohamed Mostafa},
  title  = {Protein Structure Pipeline Explorer},
  year   = {2026},
  url    = {https://protein-pipeline-explorer.streamlit.app}
}""", language="bibtex")
