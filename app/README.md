# Protein Structure Pipeline Explorer

A Streamlit web app that runs the structural-analysis workflow of this
repository on any protein a student brings: UniProt accession, pasted
sequence, or one of the three thesis biomarkers (GFAP, S100B, UCHL-1) as
worked examples.

Pipeline steps: sequence validation · InterPro domains · PTM patterns +
UniProt-curated sites · CATH/SCOP classification · AlphaFold DB / ESMFold
model with an interactive 3D viewer · coordinate-based secondary
structure, SASA burial and Ramachandran analysis · STRING partners ·
downloadable CSV / PNG / PDF summary.

## Run locally

```bash
pip install -r app/requirements.txt
streamlit run app/streamlit_app.py
```

Python 3.11. Network access is required (UniProt, InterPro, AlphaFold DB,
ESM Atlas, STRING, Expasy). Pattern hits are predictions, and predicted
models are labelled as predictions throughout the app.
