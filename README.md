# variant-annotation-basics

Pipeline en Python para anotar variantes genéticas consultando la base de datos ClinVar del NCBI.

---

## ¿Qué es un archivo VCF y para qué se usa en diagnóstico genético?

Un archivo **VCF** (Variant Call Format) es el estándar de la industria para almacenar variantes genéticas detectadas mediante secuenciación de nueva generación (NGS). Después de secuenciar el ADN de un paciente, el software bioinformático genera un VCF con todas las diferencias encontradas respecto al genoma de referencia humano (GRCh37 o GRCh38).

Cada fila del VCF representa una variante con 8 columnas obligatorias:

| Columna  | Significado                                      | Ejemplo          |
|----------|--------------------------------------------------|------------------|
| `CHROM`  | Cromosoma donde se localiza la variante          | `17`             |
| `POS`    | Posición en el cromosoma (1-based)               | `43045629`       |
| `ID`     | Identificador de dbSNP (rsID) o `.` si desconocido | `rs80357906`  |
| `REF`    | Alelo de referencia (genoma GRCh38)              | `C`              |
| `ALT`    | Alelo alternativo detectado en el paciente       | `CT`             |
| `QUAL`   | Calidad de la llamada (Phred score)              | `100`            |
| `FILTER` | Estado del filtro de calidad                     | `PASS`           |
| `INFO`   | Información adicional en formato clave=valor     | `DP=52;AF=0.50`  |

En diagnóstico genético, el VCF es el punto de partida para:
- Identificar variantes causantes de enfermedades raras
- Clasificar variantes en cáncer hereditario (BRCA1, BRCA2, TP53...)
- Farmacogenómica: predecir respuesta a medicamentos
- Diagnóstico prenatal y screening neonatal

---

## ¿Qué es ClinVar y por qué es relevante clínicamente?

**ClinVar** ([clinvar.ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/clinvar/)) es la base de datos pública del NCBI que centraliza las interpretaciones clínicas de variantes genéticas enviadas por laboratorios acreditados de todo el mundo.

Cada variante en ClinVar tiene una **clasificación de 5 niveles** (ACMG/AMP 2015):

| Clasificación                     | Significado clínico                          |
|----------------------------------|----------------------------------------------|
| **Pathogenic**                   | Causa enfermedad con alta evidencia          |
| **Likely pathogenic**            | Probablemente causa enfermedad               |
| **Uncertain significance (VUS)** | Significado clínico desconocido              |
| **Likely benign**                | Probablemente no tiene efecto clínico        |
| **Benign**                       | Variante común sin efecto clínico            |

ClinVar es la referencia estándar en:
- Informes de diagnóstico genético molecular
- Guías clínicas (ACMG, ESHG, SEQC)
- Decisiones terapéuticas en oncología de precisión

---

## Estructura del repositorio

```
variant-annotation-basics/
├── parse_vcf.py          # Lee archivos VCF y extrae las variantes
├── query_clinvar.py      # Consulta la API de ClinVar (NCBI Entrez)
├── annotate_variants.py  # Script principal: combina los dos anteriores
├── examples/
│   └── test.vcf          # VCF de ejemplo con 5 variantes reales
├── requirements.txt      # Dependencias (solo stdlib de Python)
└── README.md
```

---

## Requisitos de instalación

- **Python 3.8 o superior** (sin dependencias externas)
- Conexión a internet (para consultar la API de NCBI)

```bash
# Verificar versión de Python
python3 --version

# Clonar el repositorio
git clone https://github.com/jaimehernangil/variant-annotation-basics.git
cd variant-annotation-basics
```

> **Clave API de NCBI (opcional pero recomendada):** sin clave, la API permite 3 peticiones/segundo. Con clave gratuita ([registro aquí](https://www.ncbi.nlm.nih.gov/account/)), el límite sube a 10/segundo. Se obtiene en segundos con una cuenta de NCBI.

---

## Uso de cada script

### 1. `parse_vcf.py` — Leer y visualizar un VCF

Extrae las variantes de un VCF y las muestra en pantalla.

```bash
python parse_vcf.py examples/test.vcf
```

Salida esperada:

```
Leyendo archivo VCF: examples/test.vcf

============================================================
  RESUMEN: 5 variantes encontradas
============================================================
  1. chr17:43045629  C → CT    [rs80357906]   FILTER=PASS
  2. chr13:32338271  AT → A    [rs80359550]   FILTER=PASS
  3. chr7:117548628  CTTT → C  [rs113993960]  FILTER=PASS
  4. chr17:43091983  A → G     [rs1799966]    FILTER=PASS
  5. chr17:7674220   G → A     [rs28934578]   FILTER=PASS
============================================================
```

---

### 2. `query_clinvar.py` — Consultar una variante en ClinVar

Busca el significado clínico de un rsID concreto.

```bash
python query_clinvar.py
```

O directamente desde Python:

```python
from query_clinvar import buscar_uid_por_rsid, obtener_datos_clinvar

uid = buscar_uid_por_rsid("rs80357906")
datos = obtener_datos_clinvar(uid)

print(datos["gen"])                  # BRCA1
print(datos["significado_clinico"])  # Pathogenic
print(datos["url"])                  # https://www.ncbi.nlm.nih.gov/clinvar/variation/...
```

---

### 3. `annotate_variants.py` — Pipeline completo (script principal)

Lee un VCF, consulta ClinVar para cada variante y genera un informe CSV.

```bash
# Uso básico (CSV se guarda como test_anotado.csv)
python annotate_variants.py examples/test.vcf

# Especificar nombre del archivo de salida
python annotate_variants.py examples/test.vcf --output informe_paciente.csv

# Con clave API de NCBI (más rápido)
python annotate_variants.py examples/test.vcf --api-key TU_CLAVE_NCBI

# Silencioso (solo genera el CSV, sin output en consola)
python annotate_variants.py examples/test.vcf --silencioso
```

---

## Ejemplo de output esperado

### Consola durante la ejecución:

```
============================================================
  PIPELINE DE ANOTACIÓN DE VARIANTES
  Fecha: 2024-06-01 10:32:15
============================================================

[1/3] Leyendo VCF: examples/test.vcf
      5 variante(s) encontrada(s).

[2/3] Consultando ClinVar (esto puede tardar unos segundos)...

  [1/5] chr17:43045629 (C>CT) [rs80357906]
  Buscando por rsID: rs80357906 ... OK → Pathogenic
  [2/5] chr13:32338271 (AT>A) [rs80359550]
  Buscando por rsID: rs80359550 ... OK → Pathogenic
  [3/5] chr7:117548628 (CTTT>C) [rs113993960]
  Buscando por rsID: rs113993960 ... OK → Pathogenic
  [4/5] chr17:43091983 (A>G) [rs1799966]
  Buscando por rsID: rs1799966 ... OK → Benign/Likely benign
  [5/5] chr17:7674220 (G>A) [rs28934578]
  Buscando por rsID: rs28934578 ... OK → Pathogenic

[3/3] Escribiendo informe: test_anotado.csv

============================================================
  INFORME GENERADO: test_anotado.csv
  Tiempo de ejecución: 8.3 segundos
============================================================

  Clasificaciones encontradas:
    [ ] Benigna: 1
    [!] Patogénica: 4

  Detalle de variantes:
  VARIANTE                     GEN        SIGNIFICADO CLÍNICO               rsID
  -----------------------------------------------------------------------------------------------
  chr17:43045629 C>CT          BRCA1      Patogénica                        rs80357906
  chr13:32338271 AT>A          BRCA2      Patogénica                        rs80359550
  chr7:117548628 CTTT>C        CFTR       Patogénica                        rs113993960
  chr17:43091983 A>G           BRCA1      Benigna                           rs1799966
  chr17:7674220 G>A            TP53       Patogénica                        rs28934578
```

### CSV generado (`test_anotado.csv`):

| cromosoma | posicion | rsid | referencia | alternativo | calidad | filtro | gen | significado_clinico | estado_revision | titulo_hgvs | url_clinvar |
|-----------|----------|------|------------|-------------|---------|--------|-----|---------------------|-----------------|-------------|-------------|
| chr17 | 43045629 | rs80357906 | C | CT | 100 | PASS | BRCA1 | Patogénica | reviewed by expert panel | NM_007294.4(BRCA1):c.5266dup | https://www.ncbi.nlm.nih.gov/clinvar/variation/... |
| chr13 | 32338271 | rs80359550 | AT | A | 95 | PASS | BRCA2 | Patogénica | reviewed by expert panel | NM_000059.4(BRCA2):c.6174del | https://www.ncbi.nlm.nih.gov/clinvar/variation/... |
| chr7 | 117548628 | rs113993960 | CTTT | C | 98 | PASS | CFTR | Patogénica | reviewed by expert panel | NM_000492.4(CFTR):c.1521_1523del | https://www.ncbi.nlm.nih.gov/clinvar/variation/... |
| chr17 | 43091983 | rs1799966 | A | G | 90 | PASS | BRCA1 | Benigna | reviewed by expert panel | NM_007294.4(BRCA1):c.4837A>G | https://www.ncbi.nlm.nih.gov/clinvar/variation/... |
| chr17 | 7674220 | rs28934578 | G | A | 92 | PASS | TP53 | Patogénica | reviewed by expert panel | NM_000546.6(TP53):c.523G>A | https://www.ncbi.nlm.nih.gov/clinvar/variation/... |

---

## Notas sobre la API de NCBI

- La API es gratuita y no requiere registro para uso básico
- Sin clave API: máximo 3 peticiones/segundo
- Con clave API gratuita: hasta 10 peticiones/segundo
- Registro gratuito: [https://www.ncbi.nlm.nih.gov/account/](https://www.ncbi.nlm.nih.gov/account/)
- Documentación E-utilities: [https://www.ncbi.nlm.nih.gov/books/NBK25497/](https://www.ncbi.nlm.nih.gov/books/NBK25497/)

---

## Limitaciones y próximos pasos

- Este pipeline es educativo; en producción clínica se usaría Ensembl VEP o ANNOVAR
- ClinVar se actualiza mensualmente; los resultados pueden variar con el tiempo
- Las variantes sin rsID asignado se buscan por posición cromosómica (menos preciso)
- Para VCFs con miles de variantes, considerar la API en batch o descargas FTP de ClinVar

---

*Proyecto educativo para aprender bioinformática clínica con Python.*
