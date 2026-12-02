#!/usr/bin/env python3
"""
04_consulta_bold_v5.py

Queries public COI records for a target genus from the BOLD Systems v5 Portal API
(with automatic fallback to BOLD v4), deduplicates against existing GenBank
accessions in <dir>/<prefix>_metadatos.csv, validates quality (550-750 bp,
<=5 N/IUPAC, 0 stops in Genetic Code Table 2), and appends novel records to
<dir>/<prefix>_curado_raw.fas and <dir>/<prefix>_metadatos.csv.

Usage:
  python3 scripts/04_consulta_bold_v5.py --taxon Glyphonycteris --dir work/glyphonycteris --prefix glyphonycteris
"""

import argparse
import csv
import importlib.util
import io
import json
import os
import urllib.parse
import urllib.request
from collections import Counter

HEADERS = {"User-Agent": "coi-bat-delimitation-cli/1.0 (BOLD-v5-query)"}

# Dynamically load orient_and_validate_coi and clean_label from sibling script 03
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("gb_mod", os.path.join(_SCRIPT_DIR, "03_descarga_curaduria_genbank.py"))
_gb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_gb)


def fetch_bold_v5(taxon):
    q_url = "https://portal.boldsystems.org/api/query?" + urllib.parse.urlencode({"query": f"tax:genus:{taxon}"})
    with urllib.request.urlopen(urllib.request.Request(q_url, headers=HEADERS), timeout=30) as resp:
        qid = json.loads(resp.read().decode("utf-8")).get("query_id")
    if not qid:
        return []
    d_url = f"https://portal.boldsystems.org/api/documents/{urllib.parse.quote(qid, safe='')}/download?format=tsv"
    with urllib.request.urlopen(urllib.request.Request(d_url, headers=HEADERS), timeout=60) as resp2:
        raw = resp2.read().decode("utf-8", errors="replace")
    if not raw.strip() or raw.lstrip().startswith("<"):
        return []
    return list(csv.DictReader(io.StringIO(raw), delimiter="\t"))


def fetch_bold_v4(taxon):
    url = "https://v4.boldsystems.org/index.php/API_Public/combined?" + urllib.parse.urlencode({"taxon": taxon, "format": "tsv"})
    with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=45) as resp:
        raw = resp.read().decode("utf-8", errors="replace")
    if not raw.strip() or raw.lstrip().startswith("<"):
        return []
    return list(csv.DictReader(io.StringIO(raw), delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description="Complement a GenBank dataset with novel public BOLD v5 COI sequences")
    ap.add_argument("--taxon", required=True, help="Genus name (e.g., Glyphonycteris)")
    ap.add_argument("--dir", required=True, help="Genus working directory")
    ap.add_argument("--prefix", required=True, help="File prefix (e.g., glyphonycteris)")
    args = ap.parse_args()

    meta_csv = os.path.join(args.dir, f"{args.prefix}_metadatos.csv")
    raw_fas = os.path.join(args.dir, f"{args.prefix}_curado_raw.fas")

    exist_acc, meta_rows = set(), []
    if os.path.exists(meta_csv):
        with open(meta_csv, encoding="utf-8") as f:
            meta_rows = list(csv.DictReader(f))
            for r in meta_rows:
                exist_acc.add(r["accession"].split(".")[0].upper())

    recs, src = [], ""
    for fn, name in [(fetch_bold_v5, "BOLD_v5"), (fetch_bold_v4, "BOLD_v4")]:
        try:
            recs = fn(args.taxon)
            if recs:
                src = name
                break
        except Exception as e:
            print(f"[{name}] warning: {e}")

    print(f"[04] Records returned by {src or 'none'} for {args.taxon}: {len(recs)}")
    if not recs:
        return

    spp_all, seen_pid, novel = Counter(), set(), []
    for r in recs:
        sp = (r.get("species") or r.get("species_name") or r.get("identification") or "").strip()
        marker = (r.get("marker_code") or r.get("markercode") or "").upper()
        nuc = (r.get("nuc") or r.get("nucleotides") or "").upper().replace("-", "").strip()
        pid = (r.get("processid") or "").strip()
        gb_acc = (r.get("insdc_acs") or r.get("genbank_accession") or "").split(".")[0].upper().strip()
        pais = (r.get("country/ocean") or r.get("country") or "").strip()
        prov = (r.get("province/state") or r.get("province_state") or "").strip()
        loc = f"{pais}: {prov}" if (pais and prov) else pais
        voucher = (r.get("sampleid") or r.get("museumid") or pid).strip()
        bin_uri = (r.get("bin_uri") or "").strip()

        if sp:
            spp_all[sp] += 1
        if marker and "COI" not in marker and "COX1" not in marker:
            continue
        if not nuc or pid in seen_pid or (gb_acc and gb_acc in exist_acc):
            continue
        seen_pid.add(pid)
        L = len(nuc)
        if not (550 <= L <= 750):
            continue
        n_amb = sum(c not in "ACGT" for c in nuc)
        if n_amb > 5 or (n_amb / L) >= 0.01:
            continue
        ok, seq_ori, marco, _ = _gb.orient_and_validate_coi(nuc)
        if not ok:
            continue
        acc_id = f"BOLD_{pid}" + (f"_{bin_uri}" if bin_uri else "")
        if acc_id.upper() in exist_acc:
            continue
        label = _gb.clean_label(sp or args.taxon, pid)
        novel.append({
            "accession": acc_id, "etiqueta": label, "especie": sp or args.taxon,
            "pais_localidad": loc, "voucher": voucher, "longitud_pb": len(seq_ori),
            "anio": "BOLD", "n_amb": n_amb, "marco": marco,
            "tipo": "ref_ingroup_BOLD", "secuencia": seq_ori,
        })

    print(f"[04] Species breakdown in BOLD: {dict(spp_all)}")
    print(f"[04] Novel valid COI records to integrate: {len(novel)}")
    if not novel:
        return

    with open(raw_fas, "a", encoding="utf-8") as ff:
        for r in novel:
            ff.write(f">{r['etiqueta']}\n{r['secuencia']}\n")

    fields = ["accession", "etiqueta", "especie", "pais_localidad", "voucher", "longitud_pb", "anio", "n_amb", "marco", "tipo"]
    with open(meta_csv, "w", newline="", encoding="utf-8") as fc:
        w = csv.DictWriter(fc, fieldnames=fields)
        w.writeheader()
        for r in meta_rows:
            w.writerow({k: r[k] for k in fields})
        for r in novel:
            w.writerow({k: r[k] for k in fields})
    print(f"[04] Appended {len(novel)} BOLD records to {raw_fas} and {meta_csv}")


if __name__ == "__main__":
    main()
