#!/usr/bin/env python3
"""
Genera las dos tablas maestras del manuscrito en formatos CSV y Markdown:
  1) resultados_manuscrito/tabla_maestra_15_generos.{csv,md}
  2) resultados_manuscrito/tabla_29_muestras_curadas.{csv,md}

Lee exclusivamente datos de solo lectura desde:
  - resultados_pipeline/ (resultados previos de 307 pb / 2015)
  - consensos/resumen_consensos_curados.csv
  - datasets_actualizados/<genero>/ (resultados actualizados ~650 pb / 2026)

No modifica nada en Generos/ ni en datasets_actualizados/.
"""

import csv
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT_DIR = os.path.join(ROOT, "resultados_manuscrito")

GENERO_META = [
    # (dir_name, display_name, lote, is_new, sinonimias_nota)
    ("saccopteryx",    "Saccopteryx",    "Piloto", False, "0"),
    ("glyphonycteris", "Glyphonycteris", "Lote 1", False, "+1 BOLD v5 (ABGYH020-12)"),
    ("peropteryx",     "Peropteryx",     "Lote 1", False, "0"),
    ("vampyressa",     "Vampyressa",     "Lote 1", True,  "11 Vampyriscus excl."),
    ("micronycteris",  "Micronycteris",  "Lote 1", False, "0 (sinonimias filtradas)"),
    ("desmodus",       "Desmodus",       "Lote 1", False, "0"),
    ("noctilio",       "Noctilio",       "Lote 2", False, "0"),
    ("lophostoma",     "Lophostoma",     "Lote 2", False, "0 (Tonatia filtrada)"),
    ("phyllostomus",   "Phyllostomus",   "Lote 2", False, "0"),
    ("glossophaga",    "Glossophaga",    "Lote 2", False, "1 indel excl. (JF454702)"),
    ("molossus",       "Molossus",       "Lote 3", False, "0"),
    ("sturnira",       "Sturnira",       "Lote 3", False, "0"),
    ("pteronotus",     "Pteronotus",     "Lote 3", True,  "0"),
    ("carollia",       "Carollia",       "Lote 3", False, "0"),
    ("artibeus",       "Artibeus s.s.",  "Lote 3", False, "385 sin. + 9 Artibeus sp. (Dermanura)"),
]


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


def pdist_pct(s1, s2):
    v = d = 0
    for a, b in zip(s1, s2):
        if a in "ACGT" and b in "ACGT":
            v += 1
            if a != b:
                d += 1
    return (100.0 * d / v, d, v) if v > 0 else (100.0, 0, 0)


def parse_mptp(path):
    sp_map, sp_mem = {}, {}
    cur, lrt = None, ""
    with open(path, encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s.startswith("LRT:"):
                lrt = s.replace("LRT:", "").strip()
            m = re.match(r"^Species\s+(\d+):", s)
            if m:
                cur = int(m.group(1))
                sp_mem[cur] = []
            elif cur is not None and s and not s.startswith(("Command:", "Number ", "Null-", "Best ", "LRT")):
                sp_map[s] = cur
                sp_mem[cur].append(s)
    return sp_map, sp_mem, lrt


def fmt_og(og_label):
    # OUTGROUP_Cormura_brevirostris_JF454611 -> Cormura brevirostris (JF454611)
    s = og_label.replace("OUTGROUP_", "")
    parts = s.split("_")
    if len(parts) >= 3:
        acc = parts[-1]
        sp = " ".join(parts[:-1])
        return f"{sp} ({acc})"
    return s


def fmt_species_acc(label):
    # Saccopteryx_bilineata_MG191881 -> (Saccopteryx bilineata, MG191881)
    if label.startswith("BOLD_"):
        # BOLD_Glyphonycteris_sylvestris_ABGYH020_12
        parts = label.split("_")
        return f"{parts[1]} {parts[2]}", "-".join(parts[3:])
    parts = label.split("_")
    acc = parts[-1]
    sp = " ".join(parts[:-1])
    return sp, acc


def extract_ml_supports():
    """Usa ape en R para extraer el soporte SH-aLRT/UFBoot del clado informativo mas cercano a cada muestra propia."""
    r_code = r"""
library(ape)
generos <- c("saccopteryx","glyphonycteris","peropteryx","vampyressa","micronycteris",
             "desmodus","noctilio","lophostoma","phyllostomus","glossophaga",
             "molossus","sturnira","pteronotus","carollia","artibeus")
cat("genero\ttip\tclade_n\tsupport\tclade_desc\n")
for (g in generos) {
  tr <- read.tree(sprintf("datasets_actualizados/%s/%s_ml.treefile", g, g))
  og <- grep("^OUTGROUP_", tr$tip.label, value=TRUE)
  tr_in <- drop.tip(root(tr, outgroup=og, resolve.root=TRUE), og)
  nt <- Ntip(tr_in)
  own <- sort(grep("^[0-9]", tr_in$tip.label, value=TRUE))
  for (tip in own) {
    cur <- which(tr_in$tip.label == tip)
    best_n <- NA; best_lbl <- "NA"; best_desc <- ""
    first_lbl <- NA; first_n <- NA; first_desc <- ""
    for (step in 1:60) {
      e <- which(tr_in$edge[,2] == cur)
      if (length(e) == 0) break
      par <- tr_in$edge[e, 1]
      lbl <- tr_in$node.label[par - nt]
      cl <- extract.clade(tr_in, par)
      ncl <- Ntip(cl)
      gbs <- cl$tip.label[!grepl("^[0-9]", cl$tip.label)]
      sps <- sort(table(sub("^([^_]+_[^_]+)_.*$", "\\1", gbs)), decreasing=TRUE)
      desc <- if (length(sps) > 0) paste(names(sps)[1], as.integer(sps[1]), sep="=") else "propias"
      if (step == 1) {
        first_n <- ncl; first_lbl <- ifelse(is.na(lbl)||lbl=="", "-", lbl); first_desc <- desc
      }
      if (!is.na(lbl) && grepl("/", lbl)) {
        sh <- suppressWarnings(as.numeric(sub("/.*$", "", lbl)))
        ub <- suppressWarnings(as.numeric(sub("^.*/", "", lbl)))
        # Prefer first well-supported clade (UFBoot >= 75 and SH-aLRT >= 70, or UFBoot >= 85)
        if (!is.na(ub) && ((ub >= 75 && !is.na(sh) && sh >= 70) || ub >= 85)) {
          if (length(gbs) > 0 || ncl == 2) {
            best_n <- ncl; best_lbl <- lbl; best_desc <- desc
            break
          }
        }
      }
      cur <- par
    }
    if (is.na(best_n)) {
      best_n <- first_n; best_lbl <- first_lbl; best_desc <- first_desc
    }
    cat(sprintf("%s\t%s\t%d\t%s\t%s\n", g, tip, best_n, best_lbl, best_desc))
  }
}
"""
    res = subprocess.run(["Rscript", "-e", r_code], cwd=ROOT, capture_output=True, text=True, check=True)
    out = {}
    for line in res.stdout.strip().splitlines()[1:]:
        g, tip, ncl, sup, desc = line.split("\t")
        out[(g, tip)] = (int(ncl), sup, desc)
    return out


def load_field_metadata(root_dir):
    """Lee crudos/metadatos/datos_colombia_2016.xlsx (si existe) con stdlib zipfile+XML
    y devuelve diccionario indexado por numero de registro N° (int) -> metadatos de campo."""
    xlsx_path = os.path.join(root_dir, "crudos", "metadatos", "datos_colombia_2016.xlsx")
    if not os.path.exists(xlsx_path):
        return {}
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(xlsx_path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns):
                ss.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))

        def col_idx(ref):
            c = 0
            for ch in re.match(r"^([A-Z]+)", ref).group(1):
                c = c * 26 + (ord(ch) - ord("A") + 1)
            return c - 1

        sh = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        out = {}
        for row in sh.findall(".//m:sheetData/m:row", ns):
            rv = {}
            for cell in row.findall("m:c", ns):
                t = cell.attrib.get("t", "")
                v = cell.find("m:v", ns)
                val = ss[int(v.text)] if (t == "s" and v is not None and v.text) else (v.text if (v is not None and v.text) else "")
                rv[col_idx(cell.attrib.get("r", ""))] = val.strip()
            if not rv or 0 not in rv:
                continue
            try:
                num = int(float(rv[0]))
            except Exception:
                continue
            sex = "Macho" if rv.get(8, "").lower() == "x" else ("Hembra" if rv.get(9, "").lower() == "x" else "NA")
            edad = ("Juvenil (J)" if rv.get(12, "").lower() == "x" else
                    "Subadulto (SA)" if rv.get(13, "").lower() == "x" else
                    "Adulto (A)" if rv.get(14, "").lower() == "x" else "NA")
            ab_raw = rv.get(7, "")
            ab_str = f"{float(ab_raw):.2f}".rstrip("0").rstrip(".") if ab_raw else "NA"
            loc_raw = rv.get(2, "").replace('"', "").replace(" - ", ", ")
            sp_raw = rv.get(1, "")
            # Normalizar ortografia menor del Excel preservando fidelidad taxonomica
            sp_fix = {
                "Platirrhinus sp": "Platyrrhinus sp.",
                "Mycronicteris nicefori": "Micronycteris nicefori",
                "Mycronicteris megalotis": "Micronycteris megalotis",
                "Sturnira erithromus": "Sturnira erythromos",
                "Sturnira sp": "Sturnira sp.",
            }.get(sp_raw, sp_raw)
            out[num] = {
                "n_reg": num,
                "localidad": loc_raw,
                "sexo": sex,
                "edad": edad,
                "ab_mm": ab_str,
                "id_campo": sp_fix,
            }
    return out


def classify_field_sample(code, field_xlsx):
    """Devuelve procedencia real en Sucre, Colombia y metadatos de campo para cada una de las 29 muestras."""
    clow = code.lower()
    # 10/19 correcciones morfologicas directas en Coloso (+ 70co precisada en complejo M. megalotis/microtis)
    corr_gen = {"01co", "02co", "04co", "42co", "58co", "60co"}
    corr_sp  = {"03co", "07co", "62co", "65co"}

    if clow.endswith("co"):
        num = int(re.match(r"^(\d+)", clow).group(1))
        f = field_xlsx.get(num, {})
        if clow in corr_gen:
            conc = "Corregida por COI (género y especie)"
        elif clow in corr_sp:
            conc = "Corregida por COI (especie)"
        elif clow == "70co":
            conc = "Precisada por COI (complejo M. megalotis/microtis)"
        else:
            conc = "Confirmada por COI"
        return {
            "subregion_sucre": "Montes de María",
            "localidad_sucre": f.get("localidad", "Colosó, Sucre"),
            "registro_campo": f"N° {num}",
            "sexo": f.get("sexo", "NA"),
            "edad": f.get("edad", "NA"),
            "antebrazo_ab_mm": f.get("ab_mm", "NA"),
            "id_morfologica_campo": f.get("id_campo", "NA"),
            "concordancia_morfologia_coi": conc,
        }
    if clow == "14pa":
        f = field_xlsx.get(85, {})
        return {
            "subregion_sucre": "Montes de María",
            "localidad_sucre": "La Palmira, Toluviejo, Sucre",
            "registro_campo": "N° 85 (local #14)",
            "sexo": f.get("sexo", "NA"),
            "edad": f.get("edad", "NA"),
            "antebrazo_ab_mm": f.get("ab_mm", "NA"),
            "id_morfologica_campo": f.get("id_campo", "NA"),
            "concordancia_morfologia_coi": "Confirmada por COI",
        }
    if clow.endswith("pa"):
        return {
            "subregion_sucre": "Montes de María",
            "localidad_sucre": "La Palmira, Toluviejo, Sucre",
            "registro_campo": "Campaña adicional (no exportada en corte de 146 reg.)",
            "sexo": "NA",
            "edad": "NA",
            "antebrazo_ab_mm": "NA",
            "id_morfologica_campo": "NA (campaña adicional)",
            "concordancia_morfologia_coi": "No aplica (fuera de corte 146)",
        }
    if clow.endswith("rm"):
        return {
            "subregion_sucre": "Montes de María",
            "localidad_sucre": "Roca Madre, Toluviejo, Sucre",
            "registro_campo": "Campaña adicional (no exportada en corte de 146 reg.)",
            "sexo": "NA",
            "edad": "NA",
            "antebrazo_ab_mm": "NA",
            "id_morfologica_campo": "NA (campaña adicional)",
            "concordancia_morfologia_coi": "No aplica (fuera de corte 146)",
        }
    if clow.endswith("ti"):
        return {
            "subregion_sucre": "Sabana",
            "localidad_sucre": "Las Tinas, Corozal, Sucre",
            "registro_campo": "Campaña adicional (no exportada en corte de 146 reg.)",
            "sexo": "NA",
            "edad": "NA",
            "antebrazo_ab_mm": "NA",
            "id_morfologica_campo": "NA (campaña adicional)",
            "concordancia_morfologia_coi": "No aplica (fuera de corte 146)",
        }
    return {
        "subregion_sucre": "Sucre", "localidad_sucre": "Sucre, Colombia",
        "registro_campo": "NA", "sexo": "NA", "edad": "NA",
        "antebrazo_ab_mm": "NA", "id_morfologica_campo": "NA",
        "concordancia_morfologia_coi": "NA",
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # 1. Cargar datos legacy (307 pb / 2015)
    leg_res = {}
    with open(os.path.join(ROOT, "resultados_pipeline", "resumen_generos.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            leg_res[r["genero"].strip().lower()] = r

    leg_mptp = {}
    with open(os.path.join(ROOT, "resultados_pipeline", "comparacion_gmyc_mptp.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            leg_mptp[r["genero"].strip().lower()] = r

    leg_own = {}
    with open(os.path.join(ROOT, "resultados_pipeline", "asignacion_muestras_propias.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            # Normalizar codigo de muestra: 01CO_2_Carollia -> 01co, 6TI_2_Noctilio -> 6ti, 50RM_Saccopteryx -> 50rm
            code = r["muestra_propia"].split("_")[0].lower()
            leg_own[code] = r

    # 2. Cargar consensos curados (29 muestras)
    cur_meta = {}
    with open(os.path.join(ROOT, "consensos", "resumen_consensos_curados.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cur_meta[r["muestra"].strip().lower()] = r

    # 3. Cargar resumen global actualizado
    glob_2026 = {}
    with open(os.path.join(ROOT, "datasets_actualizados", "resumen_global_actualizado.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            glob_2026[r["genero"].strip().lower()] = r

    # 4. Soportes ML de todas las muestras propias y metadatos de campo (Sucre, Colombia)
    ml_sups = extract_ml_supports()
    field_xlsx = load_field_metadata(ROOT)

    rows_15 = []
    rows_29 = []

    for g, display, lote, is_new, sin_nota in GENERO_META:
        gd = os.path.join(ROOT, "datasets_actualizados", g)
        blk = read_fas(os.path.join(gd, f"{g}_bloque_coi.fas"))
        aln_len = len(next(iter(blk.values())))
        n_seqs_2026 = len(blk)
        hap_ml_2026 = len(read_fas(os.path.join(gd, f"{g}_hap_con_og.fas"))) - 1
        hap_gmyc_2026 = int(glob_2026[g]["hap_gmyc"])
        og_2026 = fmt_og(glob_2026[g]["outgroup"])

        # IQ-TREE2 model
        iq_txt = open(os.path.join(gd, f"{g}_ml.iqtree"), encoding="utf-8").read()
        mod_ml = re.search(r"Best-fit model according to BIC:\s*(\S+)", iq_txt).group(1)

        # Outliers
        out_path = os.path.join(gd, "outliers_excluidos.csv")
        out_rows = list(csv.DictReader(open(out_path, encoding="utf-8"))) if os.path.exists(out_path) else []
        out_genbank = [r for r in out_rows if r.get("estado") == "excluido_genbank"]
        if out_genbank:
            out_str = f"{len(out_genbank)} (" + ", ".join(
                f"{r['etiqueta'].split('_')[-1]} {r['min_pdist_pct']}%" for r in out_genbank
            ) + ")"
        else:
            out_str = "0"

        # KC
        kc_map = {}
        with open(os.path.join(gd, f"{g}_kendall_colijn.csv"), encoding="utf-8") as f:
            for r in csv.DictReader(f):
                kc_map[r["comparacion"]] = (r["kc_lambda_0"], float(r["kc_lambda_1"]))
        kc_l0 = "0"
        kc_ml_str = f"{kc_map['ML_norm vs strict'][1]:.2f}"
        kc_ml_corr = f"{kc_map['ML_norm vs correlated'][1]:.2f}"
        kc_str_corr = f"{kc_map['strict vs correlated'][1]:.2f}"

        # GMYC resumen
        gmyc_res = {}
        with open(os.path.join(gd, f"{g}_resumen_chronos_gmyc.csv"), encoding="utf-8") as f:
            for r in csv.DictReader(f):
                gmyc_res[r["modelo"]] = r

        def fmt_gmyc(cm, show_p=False):
            if cm not in gmyc_res or gmyc_res[cm]["entidades"] in ("NA", ""):
                return "NA"
            r = gmyc_res[cm]
            ent, sing = r["entidades"], r["singletons"]
            if show_p:
                pv = float(r["p_valor"])
                p_str = "0" if pv == 0 else (f"{pv:.2e}" if pv < 0.001 else f"{pv:.4f}")
                return f"{ent} ({sing}; p={p_str})"
            return f"{ent} ({sing})"

        # mPTP
        sp_map, sp_mem, lrt = parse_mptp(os.path.join(gd, f"{g}_mptp_multi.txt"))
        mptp_ent = len(sp_mem)
        mptp_sing = sum(1 for v in sp_mem.values() if len(v) == 1)
        mptp_str = f"{mptp_ent} ({mptp_sing})" + (" [LRT nulo]" if lrt != "passed" else "")

        # Metadatos + hap_mapa + GMYC asignaciones
        meta = {}
        with open(os.path.join(gd, f"{g}_metadatos.csv"), encoding="utf-8") as f:
            for r in csv.DictReader(f):
                meta[r["etiqueta"]] = r
        hap_rep, hap_members = {}, {}
        with open(os.path.join(gd, f"{g}_hap_mapa.csv"), encoding="utf-8") as f:
            for r in csv.DictReader(f):
                rep = r["etiqueta_rep"]
                mems = [x.strip() for x in r["miembros"].split(";")]
                hap_members[rep] = mems
                for m in mems:
                    hap_rep[m] = rep

        gmyc_asig = {}
        for cm in ["strict", "correlated", "relaxed"]:
            # Solo leer si el modelo no dio NA en el resumen actual (evita archivos obsoletos de corridas previas)
            if cm not in gmyc_res or gmyc_res[cm]["entidades"] in ("NA", ""):
                continue
            p = os.path.join(gd, f"{g}_gmyc_{cm}.csv")
            if os.path.exists(p):
                rows_g = list(csv.DictReader(open(p, encoding="utf-8")))
                if not rows_g:
                    continue
                scol = "sample_name" if "sample_name" in rows_g[0] else list(rows_g[0].keys())[1]
                ecol = "GMYC_spec" if "GMYC_spec" in rows_g[0] else list(rows_g[0].keys())[0]
                s2e, e2s = {}, {}
                for r in rows_g:
                    s2e[r[scol]] = r[ecol]
                    e2s.setdefault(r[ecol], []).append(r[scol])
                gmyc_asig[cm] = (s2e, e2s)

        # Procesar muestras propias de este genero
        own_keys = sorted([k for k in blk if k[0].isdigit()])
        own_codes = [k.split("_")[0] for k in own_keys]
        pd_2026_list = []
        pd_2015_list = []

        for ok in own_keys:
            code = ok.split("_")[0]
            clow = code.lower()
            s_own = blk[ok]

            # Vecino mas cercano en GenBank/BOLD
            best = (999.0, 0, 0, "")
            for k, s in blk.items():
                if k == ok or k.startswith("OUTGROUP_") or k[0].isdigit():
                    continue
                pd, d, v = pdist_pct(s_own, s)
                if pd < best[0] or (pd == best[0] and v > best[2]):
                    best = (pd, d, v, k)
            nb_lbl = best[3]
            nb_sp, nb_acc = fmt_species_acc(nb_lbl)
            nb_meta = meta.get(nb_lbl, {})
            pais = nb_meta.get("pais_localidad", "Desconocido")
            if not pais or pais == "NA":
                pais = "Desconocido"
            pd_2026_list.append(best[0])

            # Haplotipo compartido
            rep = hap_rep.get(ok, ok)
            shared_gb = [m for m in hap_members.get(rep, []) if m != ok and not m[0].isdigit()]

            # ML support
            ncl, sup_str, _ = ml_sups.get((g, rep), ml_sups.get((g, ok), (0, "NA", "")))
            ml_col = f"{sup_str} (n={ncl})"

            # mPTP asignacion
            mid = sp_map.get(rep, sp_map.get(ok, None))
            if mid is not None:
                mems = sp_mem[mid]
                mptp_asig = f"Sp{mid} (n={len(mems)})"
            else:
                mptp_asig = "NA"

            # GMYC asignacion (priorizar correlated; si NA o colapso Carollia indicar strict/nota)
            gmyc_parts = []
            for cm, tag in [("correlated", "corr"), ("strict", "str")]:
                if cm in gmyc_asig:
                    s2e, e2s = gmyc_asig[cm]
                    eid = s2e.get(rep, s2e.get(ok, None))
                    if eid is not None:
                        gmyc_parts.append(f"{tag}:E{eid}(n={len(e2s[eid])})")
            gmyc_asig_str = " / ".join(gmyc_parts) if gmyc_parts else "NA"

            # Legacy 307 pb info
            lrow = leg_own.get(clow, None)
            if lrow is not None:
                estado_prev = "Presente en Generos/ (307 pb)"
                id_prev = lrow["vecino_dna_sp"].replace("_", " ")
                pd_prev = float(lrow["p_dist_pct"])
                k2p_prev = float(lrow["k2p_pct"])
                pd_prev_str = f"{pd_prev:.2f}"
                k2p_prev_str = f"{k2p_prev:.2f}"
                delta_str = f"{best[0] - pd_prev:+.2f}"
                pd_2015_list.append(pd_prev)
            else:
                estado_prev = "Género nuevo (ausente en 2015)" if is_new else "Nueva muestra (ausente en 2015)"
                id_prev = "Ausente (nueva)"
                pd_prev_str = "NA"
                k2p_prev_str = "NA"
                delta_str = "NA"

            cm_row = cur_meta.get(clow, {})
            fld = classify_field_sample(code, field_xlsx)
            rows_29.append({
                "muestra": code,
                "genero": display,
                "subregion_sucre": fld["subregion_sucre"],
                "localidad_sucre": fld["localidad_sucre"],
                "registro_campo": fld["registro_campo"],
                "sexo": fld["sexo"],
                "edad": fld["edad"],
                "antebrazo_ab_mm": fld["antebrazo_ab_mm"],
                "id_morfologica_campo": fld["id_morfologica_campo"],
                "concordancia_morfologia_coi": fld["concordancia_morfologia_coi"],
                "estado_previo": estado_prev,
                "long_curada_pb": cm_row.get("longitud_final", ""),
                "origen_sanger": cm_row.get("origen", ""),
                "id_previa_307pb": id_prev,
                "pdist_previa_307pb_pct": pd_prev_str,
                "k2p_previa_307pb_pct": k2p_prev_str,
                "vecino_gb_2026": f"{nb_sp} ({nb_acc})",
                "pais_localidad_2026": pais,
                "pdist_2026_pct": f"{best[0]:.2f}",
                "diffs_sitios_2026": f"{best[1]}/{best[2]}",
                "delta_pdist_pct": delta_str,
                "hap_identico_gb": str(len(shared_gb)),
                "soporte_ml_shalrt_ufboot": ml_col,
                "gmyc_2026": gmyc_asig_str,
                "mptp_multi_2026": mptp_asig,
            })

        # Resumen de distancias p por genero
        def fmt_rng(vals):
            if not vals:
                return "NA"
            mn, mx = min(vals), max(vals)
            return f"{mn:.2f}%" if abs(mx - mn) < 0.005 else f"{mn:.2f}%–{mx:.2f}%"

        lr = leg_res.get(g, None)
        lm = leg_mptp.get(g, None)
        rows_15.append({
            "genero": display + (" (nuevo)" if is_new else ""),
            "lote": lote,
            "es_genero_nuevo": "Si" if is_new else "No",
            "n_propias_2015": lr["propias"] if lr else "0",
            "n_propias_2026": str(len(own_codes)),
            "muestras_propias_2026": ", ".join(own_codes),
            "n_seqs_2015": lr["seqs_total"] if lr else "NA",
            "n_seqs_2026": str(n_seqs_2026),
            "sinonimias_depuracion": sin_nota,
            "outliers_excluidos_gt15": out_str,
            "long_pb_2015": lr["long_pb"] if lr else "NA",
            "long_pb_2026": str(aln_len),
            "hap_2015": lr["haplotipos"] if lr else "NA",
            "hap_ml_2026": str(hap_ml_2026),
            "hap_gmyc_2026": str(hap_gmyc_2026),
            "outgroup_2026": og_2026,
            "modelo_ml_2026": mod_ml,
            "kc_l0_2026": kc_l0,
            "kc_l1_ml_str_2026": kc_ml_str,
            "kc_l1_ml_corr_2026": kc_ml_corr,
            "kc_l1_str_corr_2026": kc_str_corr,
            "gmyc_strict_2015": lr["strict_ent"] if lr else "NA",
            "gmyc_corr_2015": lr["corr_ent"] if lr else "NA",
            "mptp_multi_2015": lm["mptp_multi"] if lm else "NA",
            "gmyc_strict_2026": fmt_gmyc("strict"),
            "gmyc_corr_2026": fmt_gmyc("correlated", show_p=True),
            "gmyc_relax_2026": fmt_gmyc("relaxed"),
            "mptp_multi_2026": mptp_str,
            "pdist_propias_2015": fmt_rng(pd_2015_list),
            "pdist_propias_2026": fmt_rng(pd_2026_list),
        })

    # Ordenar tabla 29 por orden de genero en GENERO_META y luego codigo
    gen_order = {disp: i for i, (_, disp, _, _, _) in enumerate(GENERO_META)}
    rows_29.sort(key=lambda r: (gen_order[r["genero"]], r["muestra"]))

    # Escribir CSVs
    p15_csv = os.path.join(OUT_DIR, "tabla_maestra_15_generos.csv")
    with open(p15_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_15[0].keys()))
        w.writeheader()
        w.writerows(rows_15)

    p29_csv = os.path.join(OUT_DIR, "tabla_29_muestras_curadas.csv")
    with open(p29_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_29[0].keys()))
        w.writeheader()
        w.writerows(rows_29)

    # Escribir Markdown Tabla 1 (15 generos)
    p15_md = os.path.join(OUT_DIR, "tabla_maestra_15_generos.md")
    with open(p15_md, "w", encoding="utf-8") as f:
        f.write("# Tabla Maestra Comparativa de los 15 Géneros (2015 · `307 pb` vs. 2026 · `~650 pb`)\n\n")
        f.write("Cruce consolidado entre los datasets previos en `Generos/` (`resultados_pipeline/`, 13 géneros, `307 pb`) y los datasets actualizados en `datasets_actualizados/` (15 géneros, `606–657 pb`, GenBank + BOLD v5, `0` indels internos, `0` paradas en marco `+1`). *Vampyressa* y *Pteronotus* corresponden a **2 géneros nuevos** descubiertos tras la curaduría Sanger + BLAST.\n\n")
        f.write("| Género | Lote | Propias (2015 → 2026) | Seqs (2015 → 2026) | Outliers >15% | Bloque (pb) | Hap. 2015 → ML (GMYC) | *Outgroup* (2026) | Modelo ML | KC $\\lambda=0$ | KC $\\lambda=1$ (`ML_n–str` / `ML_n–corr` / `str–corr`) | GMYC `strict` | GMYC `corr` (*p*) | GMYC `relax` | **mPTP `multi`** (2015 → 2026) | *p*-dist propias (2015 → 2026) |\n")
        f.write("|---|---|---|---:|---|---:|---:|---|---|---:|---|---|---|---|---|---|\n")
        for r in rows_15:
            g_md = f"***{r['genero'].replace(' (nuevo)', '')}*** *(nuevo)*" if r["es_genero_nuevo"] == "Si" else f"*{r['genero']}*"
            f.write(
                f"| {g_md} | {r['lote']} | {r['n_propias_2015']} → **{r['n_propias_2026']}** (`{r['muestras_propias_2026']}`) "
                f"| {r['n_seqs_2015']} → **{r['n_seqs_2026']}** | {r['outliers_excluidos_gt15']} "
                f"| {r['long_pb_2015']} → **{r['long_pb_2026']}** "
                f"| {r['hap_2015']} → {r['hap_ml_2026']} ({r['hap_gmyc_2026']}) "
                f"| {r['outgroup_2026']} | `{r['modelo_ml_2026']}` | {r['kc_l0_2026']} "
                f"| `{r['kc_l1_ml_str_2026']}` / `{r['kc_l1_ml_corr_2026']}` / `{r['kc_l1_str_corr_2026']}` "
                f"| {r['gmyc_strict_2026']} | {r['gmyc_corr_2026']} | {r['gmyc_relax_2026']} "
                f"| {r['mptp_multi_2015']} → **{r['mptp_multi_2026']}** "
                f"| {r['pdist_propias_2015']} → **{r['pdist_propias_2026']}** |\n"
            )
        tot_s15 = sum(int(r["n_seqs_2015"]) for r in rows_15 if r["n_seqs_2015"] != "NA")
        tot_s26 = sum(int(r["n_seqs_2026"]) for r in rows_15)
        tot_h26 = sum(int(r["hap_ml_2026"]) for r in rows_15)
        tot_hg26 = sum(int(r["hap_gmyc_2026"]) for r in rows_15)
        f.write(f"\n**Totales globales:** `13 → 15` géneros (`+2` nuevos) | `24 → 29` muestras propias curadas (`0` N, `0` paradas) | `{tot_s15:,} → {tot_s26:,}` secuencias finales alineadas (`{tot_h26:,}` haplotipos ML; `{tot_hg26:,}` haplotipos GMYC) | `6` contaminantes GenBank (`>15%`) y `405` sinonimias/*Dermanura* excluidas automáticamente.\n")

    # Escribir Markdown Tabla 2 (29 muestras con metadatos de campo de Sucre, Colombia)
    p29_md = os.path.join(OUT_DIR, "tabla_29_muestras_curadas.md")
    with open(p29_md, "w", encoding="utf-8") as f:
        f.write("# Tabla Maestra de las 29 Muestras Curadas de Sucre, Colombia (`307 pb` · 2015 vs. `~650 pb` · 2026)\n\n")
        f.write("Resumen individuo por individuo integrando la **procedencia real y metadatos de campo en el departamento de Sucre, Colombia** (subregiones **Montes de María** —Colosó, Roca Madre y La Palmira en Toluviejo— y **Sabana** —Las Tinas en Corozal—), la asignación previa en `Generos/` (`307 pb`) y la ubicación filogenética actualizada en `datasets_actualizados/` (`606–657 pb`, IQ-TREE2 `SH-aLRT / UFBoot`, GMYC y `mPTP --ml --multi`).\n\n")
        f.write("> **Hallazgo morfológico vs. molecular en Colosó (19 muestras emparejadas 1:1 con N° 1–70 del inventario de campo):** el código de barras *COI* corrigió directamente **`10/19` (`52.6%`)** determinaciones morfológicas de campo (`6` a nivel de género: `01co`, `02co`, `04co`, `42co`, `58co`, `60co`; y `4` a nivel de especie: `03co`, `07co`, `62co`, `65co`), además de precisar `70co` dentro del complejo críptico *Micronycteris megalotis / microtis*. Destaca **`58co`** (hembra adulta, `AB = 41.1 mm`, Estación Primates, Colosó), determinada en campo como *Micronycteris nicefori* y revelada por *COI* como un linaje profundamente divergente de ***Glyphonycteris*** (`10.97%` vs. *G. sylvestris* `KX910802`). Las muestras `26RM–51RM` (Roca Madre, Toluviejo), `16pa` (La Palmira, Toluviejo) y `6TI–16TI` (Las Tinas, Corozal) provienen de campañas adicionales del inventario anual de Sucre no exportadas en el corte de `146` registros.\n\n")
        f.write("| Muestra | Género (COI) | Subregión · Localidad (Sucre, Colombia) | Reg. campo | Sexo / Edad / AB (mm) | ID morfológica campo | Concordancia morfología vs. COI | Long. (pb) | Vecino 2015 (`307 pb`, *p* / K2P) | Vecino más cercano 2026 (GenBank/BOLD · país) | *p*-dist 2026 ($\\Delta p$) | Soporte ML (`SH-aLRT / UFBoot`) | GMYC 2026 (`corr` / `str`) | **mPTP `multi` 2026** |\n")
        f.write("|---|---|---|---|---|---|---|---:|---|---|---:|---|---|---|\n")
        for r in rows_29:
            prev_col = f"{r['id_previa_307pb']} (`{r['pdist_previa_307pb_pct']}%` / `{r['k2p_previa_307pb_pct']}%`)" if r["pdist_previa_307pb_pct"] != "NA" else "Ausente (nueva)"
            dp = f" (`{r['delta_pdist_pct']}%`)" if r["delta_pdist_pct"] != "NA" else ""
            morf_col = f"{r['sexo']} · {r['edad']} · `{r['antebrazo_ab_mm']}`" if r["sexo"] != "NA" else "—"
            conc_md = f"**{r['concordancia_morfologia_coi']}**" if "Corregida" in r["concordancia_morfologia_coi"] else r["concordancia_morfologia_coi"]
            pais_corto = r["pais_localidad_2026"].split(":")[0]
            f.write(
                f"| **`{r['muestra']}`** | *{r['genero']}* | {r['subregion_sucre']} · {r['localidad_sucre']} "
                f"| {r['registro_campo']} | {morf_col} | {r['id_morfologica_campo']} | {conc_md} "
                f"| {r['long_curada_pb']} | {prev_col} "
                f"| {r['vecino_gb_2026']} ({pais_corto}) "
                f"| **{r['pdist_2026_pct']}%**{dp} "
                f"| `{r['soporte_ml_shalrt_ufboot']}` | `{r['gmyc_2026']}` | `{r['mptp_multi_2026']}` |\n"
            )

    print(f"OK: {p15_csv} ({len(rows_15)} filas) y {p15_md}")
    print(f"OK: {p29_csv} ({len(rows_29)} filas) y {p29_md}")


if __name__ == "__main__":
    main()
