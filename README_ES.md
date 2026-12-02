# coi-bat-delimitation-cli · Manual Didáctico en Terminal (Español)

> **Guía paso a paso pensada para estudiantes y nuevos investigadores** que desean reproducir nuestro *pipeline* bioinformático de curaduría *COI*, filogenia de Máxima Verosimilitud (ML) y delimitación dual de especies (`GMYC` + `mPTP`) en murciélagos neotropicales desde Linux / WSL.  
> *(English overview & quickstart: [README.md](README.md))*

---

## 1. ¿Qué resuelve este repositorio?

Trabajar con códigos de barras de ADN (*COI*) en murciélagos neotropicales suele fallar por cuatro errores frecuentes que este *pipeline* automatiza y controla mediante **4 puntos de control de calidad (QC Gates)**:

1. **QC 1 · Cromatogramas Sanger y NUMTs:** ensambla pares Forward/Reverse (`.ab1`) aplicando recorte de Mott (`0.001` ≈ Q30) y traduce en **código genético 2** (mitocondrial de vertebrados) para garantizar `0` bases `N` y `0` codones de parada internos.
2. **QC 2 · Sinonimias taxonómicas en GenBank:** excluye mediante expresiones regulares de límite de palabra (`\b`) especies segregadas a otros géneros (*Vampyriscus* en *Vampyressa*, *Tonatia* en *Lophostoma*, *Dermanura*/*Enchisthenes*/*Koopmania* en *Artibeus sensu stricto*).
3. **QC 3 · Contaminantes de GenBank (`NN > 15%`):** tras alinear con MAFFT y recortar el bloque codificante en marco `+1` (`0` indels internos), excluye automáticamente cualquier secuencia pública cuya distancia *p* mínima contra el resto del género supere el `15%` (protegiendo siempre las muestras propias del usuario y registrando todo en `outliers_excluidos.csv`).
4. **QC 4 · Validación cruzada (`mPTP` + `Kendall-Colijn` + `GMYC`):** corre IQ-TREE2 sobre haplotipos únicos y contrasta `chronos` + GMYC contra `mPTP --ml --multi` (independiente de reloj molecular), midiendo además si la ultrametrización deformó las ramas mediante la métrica de **Kendall-Colijn normalizada** (`ML_ingroup` escalado a altura media `1.0`).

---

## 2. Instalación paso a paso (Linux / Ubuntu WSL)

Abre tu terminal y ejecuta los siguientes comandos bloque por bloque:

```bash
# Paso 1: Clonar el repositorio y entrar a la carpeta
git clone https://github.com/OWNER/coi-bat-delimitation-cli.git
cd coi-bat-delimitation-cli

# Paso 2: Crear y activar el entorno reproducible con Conda/Mamba
conda env create -f env/environment.yml
conda activate coi-bat-delimitation-cli

# Paso 3: Instalar paquetes de R de Bioconductor (sangeranalyseR, Biostrings) y splits/treespace
Rscript env/install_r_deps.R
```

Comprueba que todas las herramientas respondan correctamente:
```bash
mafft --version && iqtree2 --version | head -n 2 && mptp --version | head -n 2 && python3 --version && R --version | head -n 1
```

---

## 3. Primera prueba rápida sin internet (`--demo`, < 2 minutos)

Antes de descargar miles de secuencias de GenBank, verifica que toda la cadena funciona de punta a punta con el conjunto ligero incluido en `demo_data/` (*Glyphonycteris*, 18 secuencias: 15 de GenBank + 1 de BOLD v5 `ABGYH020-12` + nuestra muestra `58co` + *outgroup* *Trinycteris nicefori*):

```bash
./scripts/run_pipeline.sh --demo
```

**¿Qué hace exactamente `--demo`?**
1. Audita traducción mitocondrial (Tabla 2) con `scripts/02_auditoria_traduccion_numts.py --audit-fasta`.
2. Alinea con `mafft --auto`, recorta al marco `+1` (`654 pb`), ejecuta el filtro `NN > 15%` y colapsa haplotipos.
3. Reconstruye el árbol ML con `iqtree2 -m MFP -B 1000 --alrt 1000` y delimita con `mptp --ml --multi --outgroup_crop`.
4. Poda el *outgroup*, calibra `chronos` (`strict`, `correlated`, `relaxed`), calcula Kendall-Colijn normalizado y ejecuta GMYC.

Revisa los resultados del demo con:
```bash
cat demo_output/glyphonycteris/glyphonycteris_kendall_colijn.csv
cat demo_output/glyphonycteris/glyphonycteris_resumen_chronos_gmyc.csv
cat demo_output/resumen_global_actualizado.csv
```

---

## 4. Cómo ejecutar cada módulo en tus propios datos

### Paso 1 · Ensamblar tus cromatogramas Sanger (`.ab1`)
Coloca tus pares `_M13F.ab1` y `_M13R-pUC.ab1` en una carpeta (p. ej., `raw_ab1/`) y corre:
```bash
Rscript scripts/01_ensamblaje_sanger.R 0 0.001 raw_ab1 work/consensos 0 _M13F.ab1 _M13R-pUC.ab1
```
Revisa `work/consensos/resumen_consensos.csv` para ver qué muestras ensamblaron (`OK`) y cuáles requieren revisión individual de cromatogramas.

### Paso 2 · Auditar traducción mitocondrial (Tabla 2) y descartar NUMTs
```bash
python3 scripts/02_auditoria_traduccion_numts.py \
  --audit-fasta work/consensos/consensos.fas \
  --out-csv work/consensos/audit_numts.csv
```
Conserva en `work/consensos/consensos_curados.fas` únicamente secuencias con `0` codones de parada (`PASS`).

### Paso 3 · Consultar la configuración de los 15 géneros y ejecutar el *pipeline*
```bash
# Ver los 15 géneros, grupos externos aprobados y filtros taxonómicos
./scripts/run_pipeline.sh --list

# Opcional: definir tu correo/clave NCBI para descargas más rápidas
export NCBI_EMAIL="tu_correo@institucion.edu"

# Ejecutar un género individual integrando tus muestras curadas
./scripts/run_pipeline.sh --genus Saccopteryx \
  --own-fasta work/consensos/consensos_curados.fas \
  --threads 6

# Ejecutar un lote completo (Piloto, 1, 2 o 3)
./scripts/run_pipeline.sh --lote 1 \
  --own-fasta work/consensos/consensos_curados.fas \
  --threads 6
```

### Paso 4 · Complementar géneros con pocas secuencias mediante BOLD v5
```bash
python3 scripts/04_consulta_bold_v5.py \
  --taxon Glyphonycteris \
  --dir work/glyphonycteris \
  --prefix glyphonycteris
```
Luego vuelve a correr ese género con `--skip-download --force` para incorporar la nueva secuencia en MAFFT, IQ-TREE2, `mPTP` y GMYC.

### Paso 5 · Regenerar las figuras vectoriales del manuscrito (`.svg`, `.pdf`, `.png` 300 dpi)
```bash
for script in scripts/07_generar_tablas_figuras/fig*.R; do
  Rscript "$script"
done
ls -lh results/figuras/
```

---

## 5. Interpretación práctica para nuevos investigadores

* **Si `KC λ = 0` es `0`:** la ultrametrización con `chronos()` respetó 100% la topología ML de IQ-TREE2.
* **Si `KC λ = 1` se dispara (p. ej. `> 50–200`) o `chronos` reporta `convergio = FALSE`:** revisa primero `outliers_excluidos.csv` (un solo contaminante de GenBank puede romper `chronos`, como ocurrió con `JF459166` en *Glossophaga*; ver `Fig2`). En árboles muy grandes (`> 300–600` haplotipos como *Carollia*), `chronos` pierde convergencia y GMYC puede sobredelimitar: usa **`mPTP --ml --multi`** como referencia principal libre de reloj.
* **¿Quieres añadir `CytB` y genes nucleares (`Rag2`, intrones)?** Consulta nuestra guía práctica en terminal: [docs/multilocus_extension.md](docs/multilocus_extension.md).
* **¿Quieres ubicar qué script genera cada tabla o figura del artículo?** Consulta el mapa exacto en [docs/manuscript_code_map.md](docs/manuscript_code_map.md).
