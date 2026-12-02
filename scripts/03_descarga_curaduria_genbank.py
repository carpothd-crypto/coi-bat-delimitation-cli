#!/usr/bin/env python3
"""
03_descarga_curaduria_genbank.py

Downloads and curates COI/COX1 sequences from NCBI GenBank (550-750 bp, excluding
UNVERIFIED and complete mitogenomes) for a target bat genus plus 1 clean outgroup
(~658 bp, 0 N/IUPAC, 0 stops), enforces word-boundary taxonomic synonym filtering,
auto-orients sequences via Vertebrate Mitochondrial Genetic Code (Table 2), writes
metadata CSV, and optionally integrates user curated consensus sequences.

Usage:
  python3 scripts/03_descarga_curaduria_genbank.py Saccopteryx "Cormura brevirostris" work/saccopteryx \
      --fallback-outgroup "Peropteryx macrotis" --own-fasta consensos.fas --own-samples 50RM
"""

import argparse
import csv
import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter

HEADERS = {"User-Agent": "coi-bat-delimitation-cli/1.0 (reproducible-phylogenetics)"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

COMP = str.maketrans("ACGTRYMKWSBDHVN", "TGCAYRKMWSVHDBN")
GC2 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "W", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "M", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "*", "AGG": "*",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


def rc(seq):
    return seq.translate(COMP)[::-1]


def translate_mito(seq, fr):
    s = seq[fr - 1:]
    aa, stops = [], 0
    for i in range(0, len(s) - 2, 3):
        cod = s[i:i + 3]
        if cod in GC2:
            r = GC2[cod]
            aa.append(r)
            if r == "*":
                stops += 1
        else:
            opts = [IUPAC.get(c, "ACGT") for c in cod]
            aas = {GC2[a + b + c] for a in opts[0] for b in opts[1] for c in opts[2]}
            if len(aas) == 1:
                r = next(iter(aas))
                aa.append(r)
                if r == "*":
                    stops += 1
            else:
                aa.append("X")
    return "".join(aa), stops


def orient_and_validate_coi(seq):
    """Returns (ok, oriented_seq, frame, aa) if 0 internal stops under Table 2."""
    motifs = ("GAWAG", "TALS", "IIRAEL", "GQP", "GDDQ", "AHAF", "GGFG", "PLM", "MLLTDR", "FDPAG")

    def check_strand(s):
        best = None
        for fr in (1, 2, 3):
            aa, stops = translate_mito(s, fr)
            if stops == 0:
                score = sum(1 for m in motifs if m in aa)
                if best is None or score > best[0]:
                    best = (score, fr, aa)
        return best

    b_fwd = check_strand(seq)
    b_rev = check_strand(rc(seq))
    if b_fwd and (not b_rev or b_fwd[0] >= b_rev[0]):
        return True, seq, f"+{b_fwd[1]}", b_fwd[2]
    if b_rev:
        return True, rc(seq), f"+{b_rev[1]}(rc)", b_rev[2]
    return False, seq, "fail", ""


def clean_label(sp, acc, prefix=""):
    sp_c = re.sub(r"[^A-Za-z0-9]+", "_", sp).strip("_")
    base = f"{sp_c}_{acc}"
    return f"{prefix}{base}" if prefix else base


def fetch_url(url, retries=3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=60) as resp:
                return resp.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def esearch(term, retmax=5000, api_key="", email=""):
    params = {"db": "nuccore", "term": term, "retmax": str(retmax), "retmode": "json"}
    if api_key:
        params["api_key"] = api_key
    if email:
        params["email"] = email
    q = urllib.parse.urlencode(params)
    data = json.loads(fetch_url(f"{EUTILS}/esearch.fcgi?{q}").decode("utf-8"))
    return data["esearchresult"]["idlist"]


def efetch_gb_xml(id_list, batch_size=150, api_key="", email=""):
    records = []
    for i in range(0, len(id_list), batch_size):
        chunk = id_list[i:i + batch_size]
        params = {"db": "nuccore", "id": ",".join(chunk), "retmode": "xml"}
        if api_key:
            params["api_key"] = api_key
        if email:
            params["email"] = email
        q = urllib.parse.urlencode(params)
        xml_bytes = fetch_url(f"{EUTILS}/efetch.fcgi?{q}")
        root = ET.fromstring(xml_bytes)
        for gb in root.findall(".//GBSeq"):
            acc = (gb.findtext("GBSeq_primary-accession") or "").strip()
            defn = (gb.findtext("GBSeq_definition") or "").strip()
            org = (gb.findtext("GBSeq_organism") or "").strip()
            seq = (gb.findtext("GBSeq_sequence") or "").strip().upper()
            cdate = (gb.findtext("GBSeq_create-date") or gb.findtext("GBSeq_update-date") or "").strip()
            m_yr = re.search(r"(19|20)\d{2}", cdate)
            anio = m_yr.group(0) if m_yr else ""
            pais, voucher = "", ""
            for feat in gb.findall(".//GBFeature"):
                if feat.findtext("GBFeature_key") == "source":
                    for qual in feat.findall(".//GBQualifier"):
                        qn = qual.findtext("GBQualifier_name")
                        qv = (qual.findtext("GBQualifier_value") or "").strip()
                        if qn in ("geo_loc_name", "country") and not pais:
                            pais = qv
                        elif qn == "specimen_voucher" and not voucher:
                            voucher = qv
            records.append({
                "accession": acc, "definicion": defn, "especie": org,
                "pais_localidad": pais, "voucher": voucher, "longitud_pb": len(seq),
                "anio": anio, "secuencia": seq,
            })
        time.sleep(0.35 if api_key else 0.45)
    return records


def read_fas(path):
    d, h = {}, None
    with open(path, encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                h = s[1:].strip()
                d[h] = []
            else:
                d[h].append(s.upper())
    return {k: "".join(v) for k, v in d.items()}


def main():
    ap = argparse.ArgumentParser(description="Download and curate GenBank COI sequences + clean outgroup")
    ap.add_argument("genus", help="Target genus (e.g., Saccopteryx)")
    ap.add_argument("outgroup", help="Primary outgroup species (e.g., 'Cormura brevirostris')")
    ap.add_argument("out_dir", help="Output directory")
    ap.add_argument("--fallback-outgroup", default="Peropteryx macrotis")
    ap.add_argument("--excluir-especies", default="", help="Comma-separated synonyms/epithets to exclude (word-boundary regex)")
    ap.add_argument("--own-fasta", default="", help="Optional FASTA of user-curated consensus sequences")
    ap.add_argument("--own-samples", default="", help="Comma-separated sample IDs to integrate from --own-fasta")
    ap.add_argument("--check-acc", default="", help="Optional required accession to verify")
    args = ap.parse_args()

    api_key = os.environ.get("NCBI_API_KEY", "")
    email = os.environ.get("NCBI_EMAIL", "")
    excluir_pats = [re.compile(r"\b" + re.escape(x.strip().lower()) + r"\b")
                    for x in args.excluir_especies.split(",") if x.strip()]

    os.makedirs(args.out_dir, exist_ok=True)
    g_low = args.genus.lower()

    term_in = (
        f'"{args.genus}"[Organism] AND (COI[Gene] OR COX1[Gene] OR '
        f'"cytochrome oxidase subunit 1"[Title] OR "cytochrome c oxidase subunit I"[Title]) '
        f'AND 550:750[Sequence Length] NOT "complete genome"[Title] NOT "UNVERIFIED"[Title]'
    )
    print(f"[03] Querying GenBank ({args.genus})...")
    ids_in = esearch(term_in, api_key=api_key, email=email)
    print(f"  Records returned by esearch: {len(ids_in)}")
    recs_in = efetch_gb_xml(ids_in, api_key=api_key, email=email)

    seen, kept_in = set(), []
    dropped = Counter()
    for r in recs_in:
        acc = r["accession"]
        if acc in seen:
            dropped["duplicate"] += 1
            continue
        seen.add(acc)
        sp_low, dl = r["especie"].lower(), r["definicion"].lower()
        if excluir_pats and any(p.search(sp_low) or p.search(dl) for p in excluir_pats):
            dropped["synonym_excluded"] += 1
            continue
        if "unverified" in dl or "complete genome" in dl or "mitochondrion, complete" in dl:
            dropped["unverified_or_genome"] += 1
            continue
        seq = r["secuencia"]
        L = len(seq)
        if not (550 <= L <= 750):
            dropped["length"] += 1
            continue
        n_amb = sum(c not in "ACGT" for c in seq)
        if n_amb > 5 or (n_amb / L) >= 0.01:
            dropped["ambiguous"] += 1
            continue
        ok, seq_ori, marco, _ = orient_and_validate_coi(seq)
        if not ok:
            dropped["stops"] += 1
            continue
        r.update({"secuencia": seq_ori, "marco": marco, "n_amb": n_amb,
                  "tipo": "ref_ingroup", "etiqueta": clean_label(r["especie"], acc)})
        kept_in.append(r)

    print(f"  Ingroup retained: {len(kept_in)} | Dropped: {dict(dropped)}")
    if args.check_acc and not any(r["accession"] == args.check_acc for r in kept_in):
        raise RuntimeError(f"Required accession {args.check_acc} missing after filtering.")

    # Select 1 clean outgroup (~658 bp, 0 N/IUPAC, 0 stops)
    og_rec = None
    for og_sp in [args.outgroup, args.fallback_outgroup]:
        if not og_sp:
            continue
        term_og = (
            f'"{og_sp}"[Organism] AND (COI[Gene] OR COX1[Gene] OR '
            f'"cytochrome oxidase subunit 1"[Title] OR "cytochrome c oxidase subunit I"[Title]) '
            f'AND 620:720[Sequence Length] NOT "complete genome"[Title] NOT "UNVERIFIED"[Title]'
        )
        og_ids = esearch(term_og, retmax=100, api_key=api_key, email=email)
        if not og_ids:
            continue
        cands = []
        for r in efetch_gb_xml(og_ids[:50], api_key=api_key, email=email):
            dl = r["definicion"].lower()
            if "unverified" in dl or "complete genome" in dl or any(c not in "ACGT" for c in r["secuencia"]):
                continue
            ok, seq_ori, marco, _ = orient_and_validate_coi(r["secuencia"])
            if not ok:
                continue
            r.update({"secuencia": seq_ori, "marco": marco, "n_amb": 0, "tipo": "outgroup",
                      "etiqueta": clean_label(r["especie"], r["accession"], prefix="OUTGROUP_")})
            cands.append((abs(len(seq_ori) - 658), r))
        if cands:
            cands.sort(key=lambda x: x[0])
            og_rec = cands[0][1]
            print(f"  Selected outgroup: {og_rec['etiqueta']} ({og_rec['longitud_pb']} bp, 0 amb, 0 stops)")
            break
    if og_rec is None:
        raise RuntimeError("No clean outgroup found in GenBank.")

    # Optional own curated samples
    own_recs = []
    if args.own_fasta and args.own_samples and os.path.exists(args.own_fasta):
        own_fas = read_fas(args.own_fasta)
        for p in [x.strip() for x in args.own_samples.split(",") if x.strip()]:
            if p not in own_fas:
                raise RuntimeError(f"Sample '{p}' not found in {args.own_fasta}")
            ok, seq_ori, marco, _ = orient_and_validate_coi(own_fas[p])
            if not ok:
                raise RuntimeError(f"Own sample '{p}' failed Table 2 translation check.")
            own_recs.append({
                "accession": f"OWN_{p}", "etiqueta": f"{p}_{args.genus}",
                "especie": f"{args.genus} sp. ({p})", "pais_localidad": "User sample",
                "voucher": p, "longitud_pb": len(seq_ori), "anio": "",
                "n_amb": sum(c not in "ACGT" for c in seq_ori), "marco": marco,
                "tipo": "muestra_propia", "secuencia": seq_ori,
            })

    all_recs = own_recs + kept_in + [og_rec]
    fas_out = os.path.join(args.out_dir, f"{g_low}_curado_raw.fas")
    csv_out = os.path.join(args.out_dir, f"{g_low}_metadatos.csv")
    with open(fas_out, "w", encoding="utf-8") as f:
        for r in all_recs:
            f.write(f">{r['etiqueta']}\n{r['secuencia']}\n")
    fields = ["accession", "etiqueta", "especie", "pais_localidad", "voucher", "longitud_pb", "anio", "n_amb", "marco", "tipo"]
    with open(csv_out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in all_recs:
            w.writerow({k: r[k] for k in fields})
    print(f"[03] Saved {fas_out} ({len(all_recs)} sequences) and {csv_out}")


if __name__ == "__main__":
    main()
