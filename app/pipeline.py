"""Pipeline functions for the Protein Structure Pipeline Explorer.

Self-contained adaptations of the analysis logic in ../src (DSSP-lite
secondary structure after Kabsch & Sander 1983, Shrake-Rupley SASA with
Tien et al. 2013 maxima, rectangular Ramachandran regions, PROSITE PTM
patterns, InterPro / UniProt / AlphaFold DB / ESM Atlas / STRING REST
clients). Every function returns plain data structures so the Streamlit
UI and the unit tests share exactly the same code path.
"""
import io
import json
import math
import re
import time
from collections import Counter

import numpy as np
import requests

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_SET = set(AA20 + "XUOBZJ")
UA = {"User-Agent": "protein-structure-pipeline-explorer/1.0"}

# Tien et al. 2013 empirical maximum ASA (A^2)
MAX_ASA = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225,
    "GLU": 223, "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236,
    "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285,
    "TYR": 263, "VAL": 174,
}
AA3TO1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
          "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
          "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
          "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
          "SEC": "U", "PYL": "O"}

EXAMPLES = {
    "GFAP (P14136)": {
        "accession": "P14136", "gene": "GFAP",
        "sequence": ("MERRRITSAARRSYVSSGEMMVGGLAPGRRLGPGTRLSLARMPPPLPTRVDFSLAGALNA"
                     "GFKETRASERAEMMELNDRFASYIEKVRFLEQQNKALAAELNQLRAKEPTKLADVYQAEL"
                     "RELRLRLDQLTANSARLEVERDNLAQDLATVRQKLQDETNLRLEAENNLAAYRQEADEAT"
                     "LARLDLERKIESLEEEIRFLRKIHEEEVRELQEQLARQQVHVELDVAKPDLTAALKEIRT"
                     "QYEAMASSNMHEAEEWYRSKFADLTDAAARNAELLRQAKHEANDYRRQLQSLTCDLESLR"
                     "GTNESLERQMREQEERHVREAASYQEALARLEEEGQSLKDEMARHLQEYQDLLNVKLALD"
                     "IEIATYRKLLEGEENRITIPVQTFSNLQIRETSLDTKSVSEGHLKRNIVVKTVEMRDGEV"
                     "IKESKQEHKDVM")},
    "S100B (P04271)": {
        "accession": "P04271", "gene": "S100B",
        "sequence": ("MSELEKAMVALIDVFHQYSGREGDKHKLKKSELKELINNELSHFLEEIKEQEVVDKVMET"
                     "LDNDGDGECDFQEFMAFVAMVTTACHEFFEHE")},
    "UCHL-1 (P09936)": {
        "accession": "P09936", "gene": "UCHL1",
        "sequence": ("MQLKPMEINPEMLNKVLSRLGVAGQWRFVDVLGLEEESLGSVPAPACALLLLFPLTAQHE"
                     "NFRKKQIEELKGQEVSPKVYFMKQTIGNSCGTIGLIHAVANNQDKLGFEDGSVLKQFLSE"
                     "TEKMSPEDRAKCFEKNEAIQAAHDAVAQEGQCRVDDKVNFHFILFNNVDGHLYELDGRMP"
                     "FPVNHGASSEDTLLKDAAKVCREFTEREQGEVRFSAVALCKAA")},
}


class PipelineError(Exception):
    pass


# ---------------------------------------------------------------- sequence

def clean_sequence(raw: str):
    """Strip FASTA headers/whitespace/digits; return (sequence, problems)."""
    if raw is None:
        return "", ["empty input"]
    lines = [l.strip() for l in raw.strip().splitlines() if not l.startswith(">")]
    seq = re.sub(r"[^A-Za-z]", "", "".join(lines)).upper()
    problems = []
    if not seq:
        problems.append("no sequence characters found")
        return seq, problems
    bad = sorted(set(seq) - AA_SET)
    if bad:
        problems.append(f"non-amino-acid letters present: {', '.join(bad)}")
    if len(seq) < 10:
        problems.append("sequence shorter than 10 residues")
    return seq, problems


def sequence_stats(seq: str) -> dict:
    n = len(seq)
    counts = Counter(seq)
    comp = {aa: round(100 * counts.get(aa, 0) / n, 2) for aa in AA20} if n else {}
    # Kyte-Doolittle mean hydropathy
    kd = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
          "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
          "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
          "Y": -1.3, "V": 4.2}
    hydro = round(sum(kd.get(a, 0) for a in seq) / n, 3) if n else 0.0
    charged = counts.get("K", 0) + counts.get("R", 0) + counts.get("H", 0)
    acidic = counts.get("D", 0) + counts.get("E", 0)
    return {"length": n, "composition_pct": comp,
            "mean_hydropathy": hydro,
            "basic_residues": charged, "acidic_residues": acidic,
            "cysteines": counts.get("C", 0),
            "starts_with_M": seq.startswith("M")}


# ---------------------------------------------------------------- UniProt

PTM_FEATURE_TYPES = {"Modified residue", "Lipidation", "Glycosylation",
                     "Disulfide bond", "Cross-link"}


def fetch_uniprot(acc: str) -> dict:
    url = (f"https://rest.uniprot.org/uniprotkb/{acc}.json"
           "?fields=accession,id,protein_name,gene_primary,organism_name,"
           "organism_id,length,sequence,ft_mod_res,ft_lipid,ft_carbohyd,"
           "ft_disulfid,ft_crosslnk")
    r = requests.get(url, headers=UA, timeout=60)
    if r.status_code == 404:
        raise PipelineError(f"UniProt accession {acc} not found.")
    r.raise_for_status()
    p = r.json()
    ptms = []
    for f in p.get("features", []):
        if f["type"] not in PTM_FEATURE_TYPES:
            continue
        ev = f.get("evidences", [])
        ptms.append({
            "feature_type": f["type"],
            "start": f["location"]["start"]["value"],
            "end": f["location"]["end"]["value"],
            "description": f.get("description", ""),
            "evidence_codes": ";".join(sorted({e["evidenceCode"] for e in ev})),
            "experimental": any(e["evidenceCode"] == "ECO:0000269" for e in ev),
        })
    name = ""
    try:
        name = p["proteinDescription"]["recommendedName"]["fullName"]["value"]
    except (KeyError, TypeError):
        pass
    gene = ""
    try:
        gene = p["genes"][0]["geneName"]["value"]
    except (KeyError, IndexError, TypeError):
        pass
    return {"accession": p.get("primaryAccession", acc),
            "entry_name": p.get("uniProtkbId", ""),
            "protein_name": name, "gene": gene,
            "organism": p.get("organism", {}).get("scientificName", ""),
            "taxon_id": p.get("organism", {}).get("taxonId"),
            "sequence": p.get("sequence", {}).get("value", ""),
            "ptms": ptms}


# ---------------------------------------------------------------- InterPro

def _interpro_entries(payload):
    rows = []
    for entry in payload.get("results", []):
        md = entry["metadata"]
        for loc in entry.get("proteins", [{}])[0].get("entry_protein_locations", []):
            for frag in loc.get("fragments", []):
                rows.append({
                    "database": md.get("source_database"),
                    "accession": md.get("accession"),
                    "name": md.get("name"),
                    "type": md.get("type"),
                    "start": frag.get("start"), "end": frag.get("end"),
                    "evalue": loc.get("evalue"), "score": loc.get("score"),
                })
    return rows


def fetch_interpro_domains(acc: str):
    url = f"https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{acc}/?page_size=200"
    r = requests.get(url, headers={**UA, "Accept": "application/json"}, timeout=120)
    if r.status_code == 404:
        raise PipelineError(f"No InterPro entry for {acc}.")
    r.raise_for_status()
    return _interpro_entries(r.json())


CATH_NAMES = {
    "1": "Mainly Alpha", "2": "Mainly Beta", "3": "Alpha Beta",
    "1.10": "Orthogonal Bundle", "1.20": "Up-down Bundle",
    "2.60": "Sandwich", "3.40": "3-Layer(aba) Sandwich",
}


def cath_levels(code: str):
    nums = code.replace("G3DSA:", "").split(".")
    levels = [".".join(nums[:i + 1]) for i in range(len(nums))]
    return [(lv, CATH_NAMES.get(lv, "")) for lv in levels]


def fetch_classification(acc: str):
    rows = []
    for db, label in (("cathgene3d", "CATH-Gene3D"), ("ssf", "SUPERFAMILY (SCOP)")):
        url = f"https://www.ebi.ac.uk/interpro/api/entry/{db}/protein/uniprot/{acc}/?page_size=200"
        r = requests.get(url, headers=UA, timeout=120)
        if r.status_code == 404:
            continue
        r.raise_for_status()
        for row in _interpro_entries(r.json()):
            row["source"] = label
            if db == "cathgene3d":
                row["hierarchy"] = " > ".join(
                    f"{lv} {nm}".strip() for lv, nm in cath_levels(row["accession"]))
            else:
                row["hierarchy"] = row["name"] or ""
            rows.append(row)
    return rows


def interproscan_sequence(seq: str, email="pipeline-explorer@example.org",
                          max_wait=240, poll=10):
    """Submit a raw sequence to EBI InterProScan; poll until done."""
    base = "https://www.ebi.ac.uk/Tools/services/rest/iprscan5"
    r = requests.post(f"{base}/run", headers=UA, timeout=60, data={
        "email": email, "sequence": seq, "stype": "p",
        "appl": "Pfam,CDD,PROSITEProfiles,SMART,SUPERFAMILY,Gene3D",
        "goterms": "false", "pathways": "false"})
    if r.status_code != 200:
        desc = re.search(r"<description>(.*?)</description>", r.text, re.S)
        raise PipelineError(
            "EBI InterProScan rejected the submission"
            + (f": {desc.group(1).strip()}" if desc else f" (HTTP {r.status_code}).")
            + " The local PROSITE signature scan below still runs; "
              "a UniProt accession gives the full InterPro annotation.")
    job = r.text.strip()
    waited = 0
    while waited < max_wait:
        time.sleep(poll)
        waited += poll
        s = requests.get(f"{base}/status/{job}", headers=UA, timeout=60)
        status = s.text.strip()
        if status == "FINISHED":
            res = requests.get(f"{base}/result/{job}/json", headers=UA, timeout=120)
            res.raise_for_status()
            return _parse_iprscan(res.json())
        if status in ("FAILURE", "ERROR", "NOT_FOUND"):
            raise PipelineError(f"InterProScan job {status.lower()}.")
    raise PipelineError("InterProScan did not finish within the time budget; "
                        "try again or use a UniProt accession.")


def _parse_iprscan(payload):
    rows = []
    for res in payload.get("results", []):
        for m in res.get("matches", []):
            sig = m.get("signature", {})
            lib = sig.get("signatureLibraryRelease", {}).get("library", "")
            for loc in m.get("locations", []):
                rows.append({
                    "database": lib, "accession": sig.get("accession"),
                    "name": sig.get("name") or sig.get("description"),
                    "type": sig.get("type"),
                    "start": loc.get("start"), "end": loc.get("end"),
                    "evalue": loc.get("evalue"), "score": loc.get("score")})
    return rows


# ---------------------------------------------------------------- PTM patterns

def prosite_to_regex(pattern: str) -> str:
    p = pattern.strip().rstrip(".")
    p = p.replace("-", "").replace("x", ".")
    p = re.sub(r"\((\d+),(\d+)\)", r"{\1,\2}", p)
    p = re.sub(r"\((\d+)\)", r"{\1}", p)
    p = p.replace("<", "^").replace(">", "$")
    p = p.replace("{", "[^").replace("}", "]")
    return p


def parse_prosite(text):
    entries, current = [], {}
    for line in text.splitlines():
        if line.startswith("ID   "):
            current = {"id": line[5:].split(";")[0].strip()}
        elif line.startswith("AC   "):
            current["accession"] = line[5:].split(";")[0].strip()
        elif line.startswith("DE   "):
            current["description"] = line[5:].strip()
        elif line.startswith("PA   "):
            current.setdefault("pattern", "")
            current["pattern"] += line[5:].strip()
        elif line.startswith("//"):
            if "pattern" in current:
                entries.append(current)
            current = {}
    return entries


PTM_KEYWORDS = ("phosphorylation", "glycosylation", "myristoylation",
                "amidation", "sulfation", "prenylation", "farnesylation",
                "geranylgeranylation", "palmitoylation", "acetylation",
                "methylation", "ubiquitination", "sumoylation",
                "gpi-anchor", "signal peptide", "propeptide")

# Fallback PTM patterns (PROSITE ids) if prosite.dat cannot be downloaded.
BUILTIN_PTM_PATTERNS = [
    ("ASN_GLYCOSYLATION", "PS00001", "N-glycosylation site", "N-{P}-[ST]-{P}"),
    ("CAMP_PHOSPHO_SITE", "PS00004", "cAMP/cGMP-dependent protein kinase phosphorylation site", "[RK]-[RK]-x-[ST]"),
    ("PKC_PHOSPHO_SITE", "PS00005", "Protein kinase C phosphorylation site", "[ST]-x-[RK]"),
    ("CK2_PHOSPHO_SITE", "PS00006", "Casein kinase II phosphorylation site", "[ST]-x-x-[DE]"),
    ("TYR_PHOSPHO_SITE", "PS00007", "Tyrosine kinase phosphorylation site", "[RK]-x-x-x-x-x-x-x-[Y]"),
    ("MYRISTYL", "PS00008", "N-myristoylation site", "G-{EDRKHPFYW}-x-x-[STAGCN]-{P}"),
    ("AMIDATION", "PS00009", "Amidation site", "x-G-[RK]-[RK]"),
    ("CELL_ATTACHMENT", "PS00016", "Cell attachment sequence (RGD)", "R-G-D"),
    ("LEUCINE_ZIPPER", "PS00029", "Leucine zipper pattern", "L-x(6)-L-x(6)-L-x(6)-L"),
]


def prosite_signature_scan(seq: str, prosite_text):
    """All PROSITE patterns (local fallback for raw-sequence domain hints)."""
    rows = []
    if not prosite_text:
        return rows
    for e in parse_prosite(prosite_text):
        try:
            rx = re.compile(prosite_to_regex(e["pattern"]))
        except re.error:
            continue
        for m in rx.finditer(seq):
            rows.append({"database": "PROSITE (local scan)",
                         "accession": e.get("accession"),
                         "name": e.get("description"), "type": "pattern",
                         "start": m.start() + 1, "end": m.end(),
                         "evalue": None, "score": None})
    return rows


def fetch_prosite_text():
    r = requests.get("https://ftp.expasy.org/databases/prosite/prosite.dat",
                     headers=UA, timeout=180)
    r.raise_for_status()
    return r.text


def ptm_pattern_scan(seq: str, prosite_text=None):
    """PROSITE PTM-pattern hits + N-glyco sequons. Predictions, not measurements."""
    hits, source = [], "builtin-fallback"
    entries = []
    if prosite_text:
        entries = [e for e in parse_prosite(prosite_text)
                   if any(k in (e.get("description") or "").lower()
                          for k in PTM_KEYWORDS)]
        source = "prosite.dat"
    if not entries:
        entries = [{"id": i, "accession": a, "description": d, "pattern": p}
                   for i, a, d, p in BUILTIN_PTM_PATTERNS]
    for e in entries:
        try:
            rx = re.compile(prosite_to_regex(e["pattern"]))
        except re.error:
            continue
        for m in rx.finditer(seq):
            hits.append({"pattern_id": e["id"], "accession": e.get("accession"),
                         "description": e.get("description"),
                         "start": m.start() + 1, "end": m.end(),
                         "matched": m.group(0)})
    for m in re.finditer(r"N[^P][ST]", seq):
        hits.append({"pattern_id": "N-GLYC-SEQUON", "accession": "sequon-scan",
                     "description": "N-glycosylation sequon (N-X-S/T)",
                     "start": m.start() + 1, "end": m.end(),
                     "matched": m.group(0)})
    hits.sort(key=lambda h: (h["start"], h["pattern_id"]))
    return hits, source


# ---------------------------------------------------------------- structures

def fetch_alphafold(acc: str):
    r = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}",
                     headers=UA, timeout=60)
    if r.status_code == 404 or not r.json():
        raise PipelineError(f"No AlphaFold DB model for {acc}.")
    r.raise_for_status()
    info = r.json()[0]
    pdb = requests.get(info["pdbUrl"], headers=UA, timeout=180)
    pdb.raise_for_status()
    return pdb.text, {"source": "AlphaFold DB", "version": info.get("latestVersion"),
                      "created": info.get("modelCreatedDate"),
                      "pdb_url": info["pdbUrl"]}


def fold_esmfold(seq: str):
    if len(seq) > 400:
        raise PipelineError("ESMFold API accepts at most 400 residues; "
                            "use a UniProt accession (AlphaFold DB) for longer proteins.")
    r = requests.post("https://api.esmatlas.com/foldSequence/v1/pdb/",
                      data=seq.encode(), headers=UA, timeout=600)
    if r.status_code != 200 or not r.text.startswith("HEADER"):
        raise PipelineError(f"ESMFold folding failed (HTTP {r.status_code}).")
    return r.text, {"source": "ESMFold (ESM Atlas API)", "version": None,
                    "created": None, "pdb_url": None}


def plddt_by_residue(pdb_text: str):
    vals = {}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            vals[int(line[22:26])] = float(line[60:66])
    if vals and max(vals.values()) <= 1.5:  # ESM Atlas stores 0-1
        vals = {k: v * 100.0 for k, v in vals.items()}
    return vals


F1F2 = 27.888  # DSSP Kabsch-Sander constant


def _load_backbone(pdb_text):
    from Bio.PDB import PDBParser
    structure = PDBParser(QUIET=True).get_structure("m", io.StringIO(pdb_text))
    chain = next(structure.get_chains())
    residues = []
    for res in chain:
        if res.id[0] != " ":
            continue
        atoms = {a.get_name(): a.get_coord() for a in res
                 if a.get_name() in ("N", "CA", "C", "O")}
        if len(atoms) == 4:
            residues.append((res.id[1], res.get_resname(), atoms))
    return residues


def _place_hydrogens(residues):
    hs = []
    for i, (_, _, at) in enumerate(residues):
        if i == 0:
            hs.append(None)
            continue
        prev_c = residues[i - 1][2]["C"]
        n, ca = at["N"], at["CA"]
        v1 = (n - prev_c) / np.linalg.norm(n - prev_c)
        v2 = (ca - n) / np.linalg.norm(ca - n)
        direction = v1 - v2
        hs.append(n + direction / np.linalg.norm(direction) * 1.0)
    return hs


def _hbond_energy(c_o, n_h):
    (c, o), (n, h) = c_o, n_h
    return F1F2 * (1 / np.linalg.norm(o - n) + 1 / np.linalg.norm(c - h)
                   - 1 / np.linalg.norm(o - h) - 1 / np.linalg.norm(c - n))


def _find_hbonds(residues, hs):
    bonds = set()
    n = len(residues)
    for i in range(n):
        c_o = (residues[i][2]["C"], residues[i][2]["O"])
        for j in range(n):
            if hs[j] is None or abs(i - j) < 2:
                continue
            if np.linalg.norm(c_o[1] - residues[j][2]["N"]) > 4.5:
                continue
            if _hbond_energy(c_o, (residues[j][2]["N"], hs[j])) < -0.5:
                bonds.add((j, i))
    return bonds


def _assign_ss(residues, bonds):
    n = len(residues)
    ss = ["C"] * n

    def has(d, a):
        return (d, a) in bonds

    for step, label in ((4, "H"), (3, "G"), (5, "I")):
        for i in range(n - step - 1):
            if has(i + step, i) and has(i + step + 1, i + 1):
                for k in range(i + 1, i + step + 1):
                    if ss[k] == "C":
                        ss[k] = label
    strand = set()
    for i in range(n):
        for j in range(n):
            if abs(i - j) < 3:
                continue
            if (has(i, j) and has(j, i)) or \
               (i > 0 and j + 1 < n and has(i - 1, j) and has(j + 1, i)):
                strand.add(i)
                strand.add(j)
    for k in strand:
        if ss[k] == "C":
            ss[k] = "E"
    return ss


def rama_classify(phi, psi, resname, expand=0):
    def inbox(p, s, p0, p1, s0, s1):
        return p0 - expand <= p <= p1 + expand and s0 - expand <= s <= s1 + expand
    if inbox(phi, psi, -160, -30, -80, 10):
        return "favoured"
    if inbox(phi, psi, -180, -60, 80, 180) or inbox(phi, psi, -180, -60, -180, -160):
        return "favoured"
    if resname == "GLY" and inbox(phi, psi, 30, 90, 0, 80):
        return "favoured"
    if expand == 0:
        return "allowed" if rama_classify(phi, psi, resname, 30) == "favoured" else "outlier"
    return "outlier"


def analyse_structure(pdb_text: str) -> dict:
    """SS composition, SASA burial, Ramachandran, pLDDT — from coordinates."""
    from Bio.PDB import PDBParser, ShrakeRupley
    from Bio.PDB.vectors import Vector, calc_dihedral

    residues = _load_backbone(pdb_text)
    if not residues:
        raise PipelineError("No protein residues found in the model.")
    hs = _place_hydrogens(residues)
    bonds = _find_hbonds(residues, hs)
    ss = _assign_ss(residues, bonds)
    n = len(ss)
    helix = sum(1 for s in ss if s in "HGI")
    strand = sum(1 for s in ss if s == "E")
    coil = n - helix - strand

    structure = PDBParser(QUIET=True).get_structure("m", io.StringIO(pdb_text))
    sr = ShrakeRupley(probe_radius=1.4, n_points=100)
    sr.compute(structure, level="R")
    sasa_by_pos = {}
    for res in structure.get_residues():
        if res.id[0] == " " and res.get_resname() in MAX_ASA:
            sasa_by_pos[res.id[1]] = (round(float(res.sasa), 2),
                                      round(float(res.sasa) / MAX_ASA[res.get_resname()], 4))

    chain = next(structure.get_chains())
    chain_res = [r for r in chain if r.id[0] == " "]
    rama = {}
    for i in range(1, len(chain_res) - 1):
        prev, cur, nxt = chain_res[i - 1], chain_res[i], chain_res[i + 1]
        try:
            phi = math.degrees(calc_dihedral(Vector(prev["C"].get_coord()),
                                             Vector(cur["N"].get_coord()),
                                             Vector(cur["CA"].get_coord()),
                                             Vector(cur["C"].get_coord())))
            psi = math.degrees(calc_dihedral(Vector(cur["N"].get_coord()),
                                             Vector(cur["CA"].get_coord()),
                                             Vector(cur["C"].get_coord()),
                                             Vector(nxt["N"].get_coord())))
        except KeyError:
            continue
        rama[cur.id[1]] = (round(phi, 1), round(psi, 1),
                           rama_classify(phi, psi, cur.get_resname()))

    plddt = plddt_by_residue(pdb_text)
    rows = []
    for i in range(n):
        pos, resname = residues[i][0], residues[i][1]
        sasa, rsasa = sasa_by_pos.get(pos, (None, None))
        phi, psi, region = rama.get(pos, (None, None, None))
        rows.append({"position": pos, "residue": AA3TO1.get(resname, "X"),
                     "resname": resname, "ss": ss[i],
                     "sasa": sasa, "rsasa": rsasa,
                     "buried": (rsasa is not None and rsasa < 0.25),
                     "phi": phi, "psi": psi, "rama_region": region,
                     "plddt": round(plddt[pos], 1) if pos in plddt else None})
    buried = [r for r in rows if r["rsasa"] is not None]
    rama_vals = [r for r in rows if r["rama_region"]]
    summary = {
        "n_residues": n,
        "helix_pct": round(100 * helix / n, 2),
        "strand_pct": round(100 * strand / n, 2),
        "coil_pct": round(100 * coil / n, 2),
        "n_hbonds": len(bonds),
        "buried_pct": round(100 * sum(1 for r in buried if r["buried"]) / len(buried), 2) if buried else None,
        "total_sasa": round(sum(r["sasa"] for r in buried), 1) if buried else None,
        "mean_plddt": round(float(np.mean(list(plddt.values()))), 1) if plddt else None,
        "rama_favoured_pct": round(100 * sum(1 for r in rama_vals if r["rama_region"] == "favoured") / len(rama_vals), 2) if rama_vals else None,
        "rama_outliers": [f"{r['resname']}{r['position']}" for r in rama_vals if r["rama_region"] == "outlier"],
    }
    return {"summary": summary, "per_residue": rows}


# ---------------------------------------------------------------- STRING

def string_network(identifier: str, species: int = 9606, required_score=400):
    """Interaction partners for one protein (STRING, combined score >= 0.4)."""
    ident = requests.utils.quote(identifier)
    url = (f"https://string-db.org/api/tsv/interaction_partners"
           f"?identifiers={ident}&species={species}&required_score={required_score}"
           f"&caller_identity=protein-structure-pipeline-explorer")
    r = requests.get(url, headers=UA, timeout=120)
    r.raise_for_status()
    lines = [l for l in r.text.splitlines() if l.strip()]
    if len(lines) < 2:
        return []
    header = lines[0].split("\t")
    rows = []
    for l in lines[1:]:
        d = dict(zip(header, l.split("\t")))
        rows.append({"partner": d.get("preferredName_B"),
                     "partner_id": d.get("stringId_B"),
                     "score": float(d.get("score", 0)),
                     "experimental": float(d.get("escore", 0) or 0),
                     "database": float(d.get("dscore", 0) or 0),
                     "textmining": float(d.get("tscore", 0) or 0)})
    rows.sort(key=lambda x: -x["score"])
    return rows


# ---------------------------------------------------------------- charts + PDF

VIOLET = "#8b5cf6"
TEAL = "#2dd4bf"
DARK = "#0d0a1a"


def _style_ax(ax, title="", xlabel="", ylabel=""):
    ax.set_facecolor(DARK)
    for s in ax.spines.values():
        s.set_color("#4a4370")
    ax.tick_params(colors="#b8b0d8", labelsize=8)
    ax.title.set_color("#f3f0ff")
    ax.xaxis.label.set_color("#b8b0d8")
    ax.yaxis.label.set_color("#b8b0d8")
    if title:
        ax.set_title(title, fontsize=11, weight="bold")
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    ax.grid(color="#2a2450", lw=0.5)


def chart_ramachandran(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    fig.patch.set_facecolor(DARK)
    pts = [(r["phi"], r["psi"], r["rama_region"]) for r in rows if r["phi"] is not None]
    for region, color in (("favoured", TEAL), ("allowed", VIOLET), ("outlier", "#f472b6")):
        xy = [(p, s) for p, s, rg in pts if rg == region]
        if xy:
            ax.scatter([x for x, _ in xy], [y for _, y in xy], s=14,
                       c=color, alpha=0.8, label=region, edgecolors="none")
    ax.axhline(0, color="#4a4370", lw=0.7)
    ax.axvline(0, color="#4a4370", lw=0.7)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    _style_ax(ax, "Ramachandran plot", "phi (deg)", "psi (deg)")
    ax.legend(frameon=False, fontsize=8, labelcolor="#f3f0ff")
    fig.tight_layout()
    return fig


def chart_rsasa(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    fig.patch.set_facecolor(DARK)
    xs = [r["position"] for r in rows if r["rsasa"] is not None]
    ys = [r["rsasa"] for r in rows if r["rsasa"] is not None]
    ax.fill_between(xs, ys, color=VIOLET, alpha=0.35)
    ax.plot(xs, ys, color=VIOLET, lw=1.2)
    ax.axhline(0.25, color=TEAL, ls="--", lw=1.2, label="burial threshold (rSASA 0.25)")
    ax.set_ylim(0, 1.05)
    _style_ax(ax, "Per-residue relative SASA", "residue position", "rSASA")
    ax.legend(frameon=False, fontsize=8, labelcolor="#f3f0ff")
    fig.tight_layout()
    return fig


def chart_ss_track(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 1.8))
    fig.patch.set_facecolor(DARK)
    colors = {"H": VIOLET, "G": "#c4b5fd", "I": "#7c3aed", "E": TEAL, "C": "#3f3a63"}
    for r in rows:
        ax.axvspan(r["position"] - 0.5, r["position"] + 0.5,
                   color=colors.get(r["ss"], "#3f3a63"))
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    _style_ax(ax, "Secondary structure track (violet helix, teal strand, grey coil)",
              "residue position", "")
    fig.tight_layout()
    return fig


def chart_composition(comp_pct):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    fig.patch.set_facecolor(DARK)
    aas = list(comp_pct.keys())
    ax.bar(aas, [comp_pct[a] for a in aas], color=VIOLET, edgecolor=DARK)
    _style_ax(ax, "Amino-acid composition", "residue", "% of sequence")
    fig.tight_layout()
    return fig


def chart_linear_track(domains, ptms, per_residue, seq_len):
    """One horizontal map: InterPro/Pfam domains, curated PTM sites, pLDDT.

    Domains are rectangles on one lane per member database; curated PTM
    sites are lollipops (pink = experimental evidence, violet = curated
    without direct experimental evidence); the pLDDT line runs along the
    top lane so a reader can see at a glance whether a PTM site falls in
    an ordered domain or a low-confidence region.
    """
    import plotly.graph_objects as go

    fig = go.Figure()
    dbs = []
    for d in domains or []:
        if d.get("database") and d["database"] not in dbs:
            dbs.append(d["database"])
    dbs = dbs[:7]
    lane_of = {db: i for i, db in enumerate(dbs)}
    ptm_lane = len(dbs)
    plddt_base = len(dbs) + 1.2

    db_colors = ["#8b5cf6", "#2dd4bf", "#f472b6", "#facc15", "#60a5fa",
                 "#fb923c", "#a3e635"]
    for d in domains or []:
        db = d.get("database")
        if db not in lane_of or d.get("start") is None or d.get("end") is None:
            continue
        y = lane_of[db]
        fig.add_trace(go.Scatter(
            x=[d["start"], d["end"], d["end"], d["start"], d["start"]],
            y=[y - 0.32, y - 0.32, y + 0.32, y + 0.32, y - 0.32],
            fill="toself", mode="lines",
            line=dict(color=db_colors[y % len(db_colors)], width=1),
            fillcolor=db_colors[y % len(db_colors)], opacity=0.75,
            hovertemplate=(f"{d.get('name') or ''}<br>{db} {d.get('accession') or ''}"
                           f"<br>residues {d['start']}–{d['end']}<extra></extra>"),
            showlegend=False))

    for p in ptms or []:
        x = p.get("start")
        if x is None:
            continue
        color = "#f472b6" if p.get("experimental") else "#c4b5fd"
        fig.add_trace(go.Scatter(
            x=[x, x], y=[ptm_lane - 0.4, ptm_lane + 0.25], mode="lines",
            line=dict(color=color, width=1.4), hoverinfo="skip",
            showlegend=False))
        fig.add_trace(go.Scatter(
            x=[x], y=[ptm_lane + 0.32], mode="markers",
            marker=dict(color=color, size=8, line=dict(color="#0d0a1a", width=1)),
            hovertemplate=(f"{p.get('feature_type') or 'PTM'} · residue {x}<br>"
                           f"{p.get('description') or ''}<br>"
                           f"{'experimental evidence' if p.get('experimental') else 'curated, no direct experimental evidence'}"
                           "<extra></extra>"),
            showlegend=False))

    pts = [(r["position"], r["plddt"]) for r in (per_residue or [])
           if r.get("plddt") is not None]
    if pts:
        xs = [p[0] for p in pts]
        ys = [plddt_base + (p[1] / 100.0) * 0.9 for p in pts]
        fig.add_trace(go.Scatter(
            x=xs, y=ys, mode="lines", line=dict(color="#2dd4bf", width=1.6),
            hovertemplate="residue %{x}<br>pLDDT %{customdata:.1f}<extra></extra>",
            customdata=[p[1] for p in pts], showlegend=False))
        for thr, lab in ((90, "90"), (70, "70"), (50, "50")):
            fig.add_hline(y=plddt_base + (thr / 100.0) * 0.9,
                          line=dict(color="#4a4370", width=0.6, dash="dot"))

    tickvals = list(range(len(dbs))) + [ptm_lane, plddt_base + 0.45]
    ticktext = dbs + ["PTM sites", "pLDDT"]
    fig.update_layout(
        title="Linear map — domains · PTM sites · pLDDT",
        xaxis=dict(title="residue position",
                   range=[-max(2, seq_len * 0.015), seq_len + max(2, seq_len * 0.015)],
                   gridcolor="#2a2450", color="#b8b0d8"),
        yaxis=dict(tickvals=tickvals, ticktext=ticktext,
                   range=[-0.7, plddt_base + 1.1], gridcolor="#2a2450",
                   color="#b8b0d8"),
        plot_bgcolor=DARK, paper_bgcolor=DARK,
        font=dict(color="#f3f0ff"), height=340,
        margin=dict(l=110, r=20, t=50, b=45))
    return fig


def fig_to_png_bytes(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, facecolor=DARK, bbox_inches="tight")
    return buf.getvalue()


def build_pdf_summary(title, summary_rows, notes):
    """One-page PDF summary with reportlab. Returns bytes."""
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import (Paragraph, SimpleDocTemplate, Spacer,
                                    Table, TableStyle)
    buf = io.BytesIO()
    doc = SimpleDocTemplate(buf, pagesize=A4, topMargin=16 * mm,
                            bottomMargin=16 * mm, leftMargin=16 * mm,
                            rightMargin=16 * mm,
                            title="Protein Structure Pipeline Explorer — summary")
    styles = getSampleStyleSheet()
    story = [Paragraph("Protein Structure Pipeline Explorer", styles["Title"]),
             Paragraph(title, styles["Heading2"]), Spacer(1, 4 * mm)]
    data = [["Quantity", "Value"]] + [[str(k), str(v)] for k, v in summary_rows]
    t = Table(data, colWidths=[85 * mm, 85 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#5e17eb")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#8b5cf6")),
        ("FONTSIZE", (0, 0), (-1, -1), 8.5),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
    ]))
    story.append(t)
    story.append(Spacer(1, 5 * mm))
    for note in notes:
        story.append(Paragraph(note, styles["BodyText"]))
        story.append(Spacer(1, 2 * mm))
    doc.build(story)
    return buf.getvalue()
