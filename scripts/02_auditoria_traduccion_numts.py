#!/usr/bin/env python3
"""
02_auditoria_traduccion_numts.py

Two-mode quality-control module for mitochondrial COI (Vertebrate Mitochondrial
Genetic Code, Table 2):
  Mode A (--audit-fasta):
    Audits unaligned Sanger consensus FASTA for N/IUPAC counts, open reading
    frame (+1/+2/+3), stop codons (NUMT screening), and exports a QC report CSV.
  Mode B (--trim-alignment):
    Trims a MAFFT COI alignment to a clean Frame +1 coding block (cov >= min_cov),
    verifies 0 internal indels and 0 stop codons, applies the automatic GenBank
    nearest-neighbor (>15% p-distance) contaminant filter (including duplicate
    contaminant haplotypes, while always protecting own samples starting with a
    digit), and exports:
      - <prefix>_bloque_coi.fas
      - <prefix>_hap_con_og.fas
      - <prefix>_hap_mapa.csv
      - outliers_excluidos.csv

Usage:
  python3 scripts/02_auditoria_traduccion_numts.py --audit-fasta work/consensos.fas --out-csv work/audit_numts.csv
  python3 scripts/02_auditoria_traduccion_numts.py --trim-alignment work/gen/gen_mafft.fas --prefix work/gen/gen
"""

import argparse
import csv
import os
from collections import defaultdict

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


def read_fas_ordered(path):
    order, seqs, h = [], {}, None
    with open(path, encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                h = s[1:].strip()
                order.append(h)
                seqs[h] = []
            else:
                seqs[h].append(s.upper())
    return order, {k: "".join(seqs[k]) for k in order}


def count_stops_frame(seq, fr):
    s = seq[fr - 1:]
    stops = 0
    for i in range(0, len(s) - 2, 3):
        cod = s[i:i + 3]
        if "-" in cod:
            continue
        if cod in GC2:
            if GC2[cod] == "*":
                stops += 1
        else:
            opts = [IUPAC.get(c, "ACGT") for c in cod]
            aas = {GC2[a + b + c] for a in opts[0] for b in opts[1] for c in opts[2]}
            if len(aas) == 1 and next(iter(aas)) == "*":
                stops += 1
    return stops


def audit_fasta(fas_path, out_csv):
    order, seqs = read_fas_ordered(fas_path)
    rows = []
    for h in order:
        s = seqs[h].replace("-", "")
        n_N = s.count("N")
        n_iupac = sum(c not in "ACGTN" for c in s)
        best = min(((fr, count_stops_frame(s, fr)) for fr in (1, 2, 3)), key=lambda x: x[1])
        status = "PASS" if (best[1] == 0 and n_N == 0) else ("WARN_N" if best[1] == 0 else "FAIL_STOP_NUMT")
        rows.append({
            "sample": h,
            "length_bp": len(s),
            "n_N": n_N,
            "n_IUPAC": n_iupac,
            "best_frame": f"+{best[0]}",
            "stops_table2": best[1],
            "qc_status": status,
        })
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    n_pass = sum(1 for r in rows if r["stops_table2"] == 0)
    print(f"[02] NUMT/Translation audit: {n_pass}/{len(rows)} sequences with 0 stops (Table 2) -> {out_csv}")


def pdist_aligned(s1, s2, min_valid=150):
    valid = diff = 0
    for a, b in zip(s1, s2):
        if a in "ACGT" and b in "ACGT":
            valid += 1
            if a != b:
                diff += 1
    return (diff / valid) if valid >= min_valid else 1.0


def trim_alignment(aln_path, prefix, min_cov=0.90, max_nn_pdist=0.15):
    order, seqs = read_fas_ordered(aln_path)
    n_seq = len(order)
    aln_len = len(seqs[order[0]])
    print(f"[02] MAFFT alignment: {n_seq} sequences x {aln_len} columns")

    cov = [sum(1 for h in order if seqs[h][i] != "-") / n_seq for i in range(aln_len)]
    good_cols = [i for i, c in enumerate(cov) if c >= min_cov]
    ini, fin = good_cols[0], good_cols[-1] + 1
    low_internal = [i for i in range(ini, fin) if cov[i] < 0.05]
    keep_cols = [i for i in range(ini, fin) if cov[i] >= 0.05]
    print(f"[02] Initial block (cov >= {min_cov*100:.0f}%): cols {ini+1}..{fin} ({fin-ini} bp) | isolated cols (<5%): {len(low_internal)}")

    cons = []
    for i in keep_cols:
        bases = [seqs[h][i] for h in order if seqs[h][i] in "ACGT"]
        cons.append(max(set(bases), key=bases.count) if bases else "N")
    cons_str = "".join(cons)

    best_fr = next((fr for fr in (1, 2, 3) if count_stops_frame(cons_str, fr) == 0), None)
    if best_fr is None:
        raise RuntimeError("No stop-free reading frame found in consensus block (Table 2).")

    trim_cols = keep_cols[best_fr - 1:]
    n_codons = len(trim_cols) // 3
    trim_cols = trim_cols[:n_codons * 3]
    final_len = len(trim_cols)
    print(f"[02] Final Frame +1 COI block: {final_len} bp ({n_codons} codons)")

    trimmed, indels_bad, stops_bad = {}, [], []
    for h in order:
        s = "".join(seqs[h][i] for i in trim_cols)
        trimmed[h] = s
        s_strip = s.strip("-")
        if "-" in s_strip:
            indels_bad.append((h, s_strip.count("-")))
        st = count_stops_frame(s, 1)
        if st > 0:
            stops_bad.append((h, st))

    print(f"[02] Internal indels: {len(indels_bad)} | Stop codons (Table 2, +1): {len(stops_bad)}")
    if indels_bad or stops_bad:
        bad = {x[0] for x in indels_bad} | {x[0] for x in stops_bad}
        print(f"  [!] Excluding {len(bad)} anomalous sequences: {sorted(bad)}")
        order = [h for h in order if h not in bad]

    def is_own(lbl):
        return bool(lbl) and lbl[0].isdigit()

    og_list = [h for h in order if h.startswith("OUTGROUP_")]
    in_list = [h for h in order if not h.startswith("OUTGROUP_")]

    # Automatic nearest-neighbor (>15%) GenBank outlier filter (checks unique haplotypes,
    # including duplicate contaminant pairs, while protecting own samples).
    seq_to_hdrs = defaultdict(list)
    for h in in_list:
        seq_to_hdrs[trimmed[h]].append(h)
    uniq_seqs = list(seq_to_hdrs.keys())
    n_u = len(uniq_seqs)

    outliers_log, outliers_excl = [], set()
    if n_u >= 2:
        for i in range(n_u):
            hdrs_i = seq_to_hdrs[uniq_seqs[i]]
            s_i = uniq_seqs[i]
            best_d, best_nb = 1.0, ""
            for j in range(n_u):
                if i == j:
                    continue
                d = pdist_aligned(s_i, uniq_seqs[j])
                if d < best_d:
                    best_d = d
                    best_nb = seq_to_hdrs[uniq_seqs[j]][0]
                    if best_d <= max_nn_pdist:
                        break
            if best_d > max_nn_pdist:
                has_own = any(is_own(h) for h in hdrs_i)
                for h_i in hdrs_i:
                    if is_own(h_i) or has_own:
                        estado = "reportado_propia_protegida"
                        print(f"  [OWN SAMPLE >{100*max_nn_pdist:.0f}% PROTECTED] {h_i}: min_pdist={100*best_d:.2f}% (nearest={best_nb})")
                    else:
                        estado = "excluido_genbank"
                        outliers_excl.add(h_i)
                        print(f"  [OUTLIER EXCLUDED >{100*max_nn_pdist:.0f}%] {h_i}: min_pdist={100*best_d:.2f}% (nearest={best_nb})")
                    outliers_log.append({
                        "etiqueta": h_i,
                        "min_pdist_pct": f"{100*best_d:.2f}",
                        "vecino_mas_cercano": best_nb,
                        "estado": estado,
                    })

    out_outliers = os.path.join(os.path.dirname(os.path.abspath(prefix)), "outliers_excluidos.csv")
    with open(out_outliers, "w", newline="", encoding="utf-8") as fo:
        w = csv.DictWriter(fo, fieldnames=["etiqueta", "min_pdist_pct", "vecino_mas_cercano", "estado"])
        w.writeheader()
        w.writerows(outliers_log)

    if outliers_excl:
        order = [h for h in order if h not in outliers_excl]
        in_list = [h for h in in_list if h not in outliers_excl]
    print(f"[02] NN outlier filter (>{100*max_nn_pdist:.0f}%): {len(outliers_excl)} GenBank excluded | Log: {out_outliers}")

    out_blk = f"{prefix}_bloque_coi.fas"
    with open(out_blk, "w", encoding="utf-8") as f:
        for h in order:
            f.write(f">{h}\n{trimmed[h]}\n")

    # Collapse exact ingroup haplotypes (prioritizing own samples as representatives)
    groups = defaultdict(list)
    for h in in_list:
        groups[trimmed[h]].append(h)

    def prio(members):
        return (0 if any(is_own(m) for m in members) else 1, -len(members), members[0])

    sorted_groups = sorted(groups.values(), key=prio)
    hap_fas = f"{prefix}_hap_con_og.fas"
    hap_csv = f"{prefix}_hap_mapa.csv"
    with open(hap_fas, "w", encoding="utf-8") as ff, open(hap_csv, "w", newline="", encoding="utf-8") as fc:
        w = csv.writer(fc)
        w.writerow(["hap_id", "etiqueta_rep", "n_seqs", "miembros"])
        for i, members in enumerate(sorted_groups, 1):
            rep = sorted(members, key=lambda m: (0 if is_own(m) else 1, m))[0]
            ff.write(f">{rep}\n{trimmed[rep]}\n")
            w.writerow([f"H{i:03d}", rep, len(members), "; ".join(members)])
        for og in og_list:
            ff.write(f">{og}\n{trimmed[og]}\n")
            w.writerow(["OUTGROUP", og, 1, og])

    print(f"[02] Saved: {out_blk} ({len(order)} seqs x {final_len} bp)")
    print(f"[02] Saved: {hap_fas} ({len(sorted_groups)} ingroup haplotypes + {len(og_list)} outgroup)")


def main():
    ap = argparse.ArgumentParser(description="COI Table 2 translation audit, Frame +1 trimming, and >15% NN outlier filter")
    ap.add_argument("--audit-fasta", help="Unaligned consensus FASTA for NUMT/Table 2 audit")
    ap.add_argument("--out-csv", default="audit_numts.csv", help="Output CSV for --audit-fasta")
    ap.add_argument("--trim-alignment", help="MAFFT-aligned COI FASTA to trim and filter")
    ap.add_argument("--prefix", help="Output prefix for --trim-alignment")
    ap.add_argument("--min-cov", type=float, default=0.90, help="Minimum column occupancy (default: 0.90)")
    ap.add_argument("--max-nn-pdist", type=float, default=0.15, help="Max nearest-neighbor p-distance for GenBank ingroup (default: 0.15)")
    args = ap.parse_args()

    if args.audit_fasta:
        audit_fasta(args.audit_fasta, args.out_csv)
    elif args.trim_alignment:
        if not args.prefix:
            ap.error("--prefix is required with --trim-alignment")
        trim_alignment(args.trim_alignment, args.prefix, args.min_cov, args.max_nn_pdist)
    else:
        ap.error("Specify either --audit-fasta or --trim-alignment")


if __name__ == "__main__":
    main()
