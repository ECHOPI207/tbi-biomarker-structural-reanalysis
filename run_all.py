"""Run the full structural reanalysis pipeline end to end.

Usage: python run_all.py   (from the repository root, venv active)
Steps: fetch sequences -> fetch AlphaFold models -> secondary structure ->
SASA -> Ramachandran -> TM-scores -> conservation -> domains -> PROSITE
motifs -> PTM sites -> SCOP/CATH classification -> ESMFold comparison ->
STRING network -> comparison table -> figures.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))

import classification
import compare
import conservation
import domains
import esmfold
import fetch_sequences
import fetch_structures
import figures
import mega_analysis
import motifs
import ptm
import ramachandran
import sasa
import secondary_structure
import string_network
import thesis_domains_ss
import thesis_models
import thesis_tables
import tmalign


def main():
    fetch_sequences.main()
    fetch_structures.main()
    secondary_structure.main()
    sasa.main()
    ramachandran.main()
    tmalign.main()
    conservation.main()
    domains.main()
    motifs.main()
    ptm.main()
    classification.main()
    esmfold.main()
    string_network.main()
    # Thesis Drive artifacts (requires data/drive/ from fetch_drive_artifacts.py;
    # skipped with a message when the Drive subset has not been downloaded)
    from common import DATA
    if (DATA / "drive_manifest.csv").exists():
        thesis_tables.main()
        mega_analysis.main()
        thesis_domains_ss.main()
        thesis_models.main()
    else:
        print("Drive subset not present; run src/fetch_drive_artifacts.py "
              "(needs the Drive inventory) to enable thesis-artifact analyses.")
    compare.main()
    figures.main()
    print("Pipeline complete. Results in results/")


if __name__ == "__main__":
    main()
