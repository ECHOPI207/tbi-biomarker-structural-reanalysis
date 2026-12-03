"""Parse the thesis's own XLSX tables downloaded from Drive.

- Evaluation (version 1).xlsb.xlsx: the hand-transcribed model-evaluation
  matrix. Parsed structurally: dimensions, header band, ragged-row count
  and duplicate column labels are reported as findings, and any numeric
  TM-score/RMSD cells attributable to a predictor are extracted where the
  row layout permits.
- Conserved Region.xlsx, Secondary Structutre Protiens.xlsx,
  Predication of Motifs.xlsx: dumped to CSVs under results/thesis_tables/
  and summarised for the comparison table.
"""
import csv
from pathlib import Path

import openpyxl

from common import DATA, RESULTS, ensure_dirs

DRIVE = DATA / "drive"


def dump_sheet(ws, dest):
    rows = []
    for row in ws.iter_rows(values_only=True):
        if any(c is not None and str(c).strip() != "" for c in row):
            rows.append(["" if c is None else c for c in row])
    with open(dest, "w", newline="") as f:
        w = csv.writer(f)
        w.writerows(rows)
    return rows


def analyse_evaluation(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    findings = {}
    extracted = []
    for ws in wb.worksheets:
        rows = dump_sheet(ws, RESULTS / "thesis_tables" / f"evaluation_{ws.title}.csv")
        # metric header band is the row containing "TM SCORE"
        hdr_idx = next((i for i, r in enumerate(rows)
                        if any(str(c).strip().upper() == "TM SCORE" for c in r)), None)
        header = rows[hdr_idx] if hdr_idx is not None else []
        protein = str(rows[0][0]).strip() if rows else ""
        refiner = ""
        shifted = 0
        for r in rows[hdr_idx + 1:]:
            if len(r) < 12:
                continue
            if str(r[0]).strip():
                refiner = str(r[0]).strip()
            predictor = str(r[1]).strip()
            if not predictor or predictor.upper() in ("TM SCORE",):
                continue
            # ORION-style rows: text in a numeric column shifts the row
            try:
                tm = float(r[11])
            except (TypeError, ValueError):
                shifted += 1
                continue
            extracted.append({"protein": protein, "refiner_block": refiner,
                              "predictor": predictor, "tm_score_transcribed": tm,
                              "gdt_ha_transcribed": r[2], "qmean_transcribed": r[12]})
        findings[ws.title] = {
            "rows": len(rows),
            "metric_header_row": hdr_idx,
            "rmsd_columns": sum(1 for h in header if str(h).strip().upper() == "RMSD"),
            "header_cells": [str(h) for h in header if str(h).strip()],
            "rows_with_non_numeric_tm": shifted,
            "extracted_predictor_rows": len(extracted),
            "proteins_in_sheet": sorted({e["protein"] for e in extracted}),
        }
    with open(RESULTS / "thesis_tables" / "evaluation_extracted.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(extracted[0]))
        w.writeheader()
        w.writerows(extracted)
    return findings


def main():
    ensure_dirs()
    (RESULTS / "thesis_tables").mkdir(exist_ok=True)
    summary = {}
    ev = DRIVE / "Evaluation (version 1).xlsb.xlsx"
    if ev.exists():
        summary["evaluation"] = analyse_evaluation(ev)
        print("Evaluation workbook:", summary["evaluation"])
    for fname, tag in (("Conserved Region.xlsx", "conserved_region"),
                       ("Secondary Structutre Protiens.xlsx", "secondary_structure"),
                       ("Predication of Motifs.xlsx", "motifs")):
        p = DRIVE / fname
        if not p.exists():
            print("missing", fname)
            continue
        wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
        for ws in wb.worksheets:
            rows = dump_sheet(ws, RESULTS / "thesis_tables" / f"{tag}_{ws.title}.csv")
            summary[f"{tag}:{ws.title}"] = {"rows": len(rows),
                                            "first_row": [str(c)[:40] for c in rows[0][:8]] if rows else []}
            print(tag, ws.title, len(rows), "rows")
    import json
    (RESULTS / "thesis_tables" / "summary.json").write_text(json.dumps(summary, indent=2, default=str))
    return summary


if __name__ == "__main__":
    main()
