# Multilocus Extension Guide (COI + CytB + Nuclear Loci)
# Guía de Extensión Multilocus (COI + CytB + Genes Nucleares)

> **Purpose / Propósito:** Single-locus mitochondrial DNA (*COI*) is ideal for rapid taxonomic screening, voucher auditing, and candidate-species discovery, but mitochondrial introgression, incomplete lineage sorting (ILS), or sex-biased dispersal can decouple gene trees from species boundaries. This guide provides a copy-pasteable CLI blueprint to scale `coi-bat-delimitation-cli` to **CytB** and **nuclear markers** (e.g., *Rag2*, *FGB-I7*, *STAT5A*, *THY*).

---

## English Version: Step-by-Step Terminal Blueprint

### 1. Locus-Specific Quality Control (Reading Frames & Heterozygotes)
Different markers require distinct translation tables and heterozygote handling before alignment:

| Marker class | Example loci | Genetic code | Heterozygote / indel policy |
|---|---|---|---|
| Mitochondrial protein-coding | `COI`, `CytB` | **Table 2** (Vertebrate Mitochondrial) | `0` internal indels, `0` stops; heterozygous calls indicate contamination or NUMTs |
| Nuclear exon | `Rag2`, `vWF`, `BRCA1` | **Table 1** (Standard) | Preserve genuine diploid IUPAC codes (`R,Y,S,W,K,M`); `0` stops; indels must be multiples of 3 bp |
| Nuclear intron | `FGB-I7`, `STAT5A`, `THY` | Non-coding | Phase heterozygous indels/SNPs into two alleles per individual using **SeqPHASE** + **PHASE 2.1** before coalescent delimitation |

```bash
# 1a. Validate mitochondrial CytB under Table 2 (reusing our module 02)
python3 scripts/02_auditoria_traduccion_numts.py \
  --audit-fasta multilocus/cytb_raw.fas \
  --out-csv multilocus/cytb_qc_table2.csv

# 1b. Align each locus independently with MAFFT
for locus in coi cytb rag2 fgb_i7; do
  mafft --auto --thread 6 "multilocus/${locus}_curated.fas" > "multilocus/${locus}_mafft.fas"
done

# 1c. (Optional for nuclear introns) Phase diploid alleles with SeqPHASE + PHASE
# perl SeqPHASE1.pl -1 multilocus/fgb_i7_mafft.fas -p multilocus/fgb_i7_phase
# PHASE multilocus/fgb_i7_phase.inp multilocus/fgb_i7_phase.out
# perl SeqPHASE2.pl -c multilocus/fgb_i7_phase.const -i multilocus/fgb_i7_phase.out -o multilocus/fgb_i7_phased.fas
```

### 2. Partitioned Concatenation (AMAS) + Concordance Factors (IQ-TREE2)
Ensure all FASTA files share identical individual voucher IDs (`>58co`, `>50RM`, etc.) before concatenation.

```bash
# 2a. Concatenate alignments and generate an IQ-TREE partition file with AMAS
AMAS.py concat \
  -i multilocus/coi_mafft.fas multilocus/cytb_mafft.fas multilocus/rag2_mafft.fas multilocus/fgb_i7_mafft.fas \
  -f fasta -d dna \
  -p multilocus/partitions.txt \
  -t multilocus/concat_multilocus.fas \
  -u fasta --part-format nexus

# 2b. Infer partitioned ML species tree with automatic partition merging (MFP+MERGE)
iqtree2 \
  -s multilocus/concat_multilocus.fas \
  -p multilocus/partitions.txt \
  -m MFP+MERGE \
  -B 1000 --alrt 1000 \
  -T AUTO --threads-max 6 \
  --prefix multilocus/concat_ml

# 2c. Infer individual gene trees for every locus
mkdir -p multilocus/gene_trees
for locus in coi cytb rag2 fgb_i7; do
  iqtree2 -s "multilocus/${locus}_mafft.fas" -m MFP -B 1000 -T AUTO --threads-max 6 \
    --prefix "multilocus/gene_trees/${locus}"
done
cat multilocus/gene_trees/*.treefile > multilocus/all_gene_trees.tre

# 2d. Compute Gene Concordance Factors (gCF) and Site Concordance Factors (sCF)
iqtree2 \
  -t multilocus/concat_ml.treefile \
  --gcf multilocus/all_gene_trees.tre \
  -s multilocus/concat_multilocus.fas \
  --scf 100 \
  -T 6 \
  --prefix multilocus/concordance
```

### 3. Coalescent Species Tree (ASTRAL) and Delimitation (BPP)
To account for Incomplete Lineage Sorting (ILS) across unlinked nuclear loci:

```bash
# 3a. Collapse poorly supported gene-tree branches (<10% UFBoot) and run ASTRAL
# (using Newick Utilities `nw_ed` or R/ape)
astral -i multilocus/all_gene_trees.tre -o multilocus/astral_species_tree.tre 2> multilocus/astral.log

# 3b. Run BPP v4 (A11: joint species delimitation and species tree estimation)
# Prepare Imap file (individual -> candidate lineage from COI mPTP/GMYC) and control file:
cat << 'EOF' > multilocus/bpp_A11.ctl
          seed = -1
       seqfile = multilocus/bpp_loci.txt
      Imapfile = multilocus/imap_candidates.txt
       outfile = multilocus/bpp_A11_out.txt
      mcmcfile = multilocus/bpp_A11_mcmc.txt

  speciesdelimitation = 1 0 2
          speciestree = 1
      species&tree = 3  LinA  LinB  LinC
                        5     6     4
                        ((LinA, LinB), LinC);
        usedata = 1
          nloci = 4
      cleandata = 0
    thetaprior = 3 0.004 e
      tauprior = 3 0.03
       finetune = 1: 5 0.001 0.001 0.001 0.3 0.33 1.0
         print = 1 0 0 0
        burnin = 20000
      sampfreq = 5
       nsample = 100000
EOF

bpp --cfile multilocus/bpp_A11.ctl
```

> **Best Practice:** Always run BPP under at least two contrasting prior combinations for ancestral population size ($\theta$) and root divergence time ($\tau$) (e.g., large $\theta$/shallow $\tau$ vs. small $\theta$/deep $\tau$) and report only species splits supported with posterior probability $\ge 0.95$ across priors.

---

## Versión en Español: Guía Práctica en Terminal

### 1. Control de calidad según tipo de marcador
Al incorporar **CytB** y marcadores nucleares (**Rag2** o intrones como **FGB-I7**, **STAT5A**), aplica reglas específicas antes de concatenar:
1. **Mitocondriales codificantes (`COI`, `CytB`):** validar en **Tabla genética 2** (mitocondrial de vertebrados) con `scripts/02_auditoria_traduccion_numts.py --audit-fasta` (`0` paradas, `0` indels internos).
2. **Exones nucleares (`Rag2`, `vWF`):** validar en **Tabla genética 1** (código estándar), conservando sitios heterocigotos IUPAC reales (`R, Y, S, W, K, M`) y verificando que cualquier indel sea múltiplo de `3 pb`.
3. **Intrones nucleares (`FGB-I7`, `STAT5A`):** no traducir; si existen sitios heterocigotos o indels en heterocigosis, fasear los dos alelos por individuo con **SeqPHASE + PHASE 2.1** antes de los análisis coalescentes.

### 2. Concatenación particionada y factores de concordancia (`AMAS` + `IQ-TREE2`)
1. Alinea cada gen por separado con `mafft --auto` asegurándote de que los encabezados FASTA usen el **mismo código de voucher** en todos los genes (`>58co`, `>50RM`, etc.).
2. Concatena con `AMAS.py concat` generando `partitions.txt`.
3. Corre `iqtree2 -s concat_multilocus.fas -p partitions.txt -m MFP+MERGE -B 1000 --alrt 1000` para seleccionar particiones y modelos óptimos en conjunto.
4. Estima un árbol ML individual por cada gen y calcula **gCF** y **sCF** (`iqtree2 -t concat_ml.treefile --gcf all_gene_trees.tre -s concat_multilocus.fas --scf 100`): esto permite detectar de inmediato discordancia mitonuclear (p. ej., introgresión de *COI* frente a *Rag2*).

### 3. Árbol de especies y delimitación coalescente (`ASTRAL` + `BPP`)
1. **ASTRAL:** toma los árboles de genes (`all_gene_trees.tre`) e infiere el árbol de especies consistente bajo el proceso coalescente multiespecie (ILS).
2. **BPP (modo `A11`):** usa las entidades candidatas delimitadas por `mPTP` / `GMYC` en *COI* como hipótesis inicial en `imap_candidates.txt` y evalúa la probabilidad posterior de cada especie integrando todos los loci (mitocondrial + nucleares). Repite siempre con al menos dos combinaciones de *priors* ($\theta$ y $\tau$) para verificar estabilidad.
