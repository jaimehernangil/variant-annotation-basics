"""
============================================================
annotate_variants.py — Script principal de anotación de variantes
============================================================

¿QUÉ ES UN ARCHIVO VCF?
Un archivo VCF (Variant Call Format) almacena las variantes genéticas
detectadas en un paciente después de secuenciar su ADN. Contiene columnas
como CHROM (cromosoma), POS (posición), REF (alelo de referencia),
ALT (alelo alternativo detectado en el paciente), entre otras.

¿QUÉ HACE ESTE SCRIPT?
Este es el script principal del pipeline de anotación. Combina:
  - parse_vcf.py: para leer el archivo VCF del paciente
  - query_clinvar.py: para consultar la relevancia clínica de cada variante
                      en la base de datos ClinVar del NCBI

El resultado es un informe en CSV que los genetistas clínicos pueden abrir
en Excel o importar en herramientas de análisis, con una fila por variante
y columnas adicionales de ClinVar: gen afectado, significado clínico y
enlace directo a la entrada de ClinVar para revisión manual.

¿POR QUÉ ES ÚTIL EN DIAGNÓSTICO GENÉTICO?
En un pipeline clínico real, un paciente puede tener entre 3.000 y 5.000.000
variantes genéticas respecto al genoma de referencia. La mayoría son benignas.
Este script automatiza la consulta a ClinVar para priorizar las variantes
potencialmente patogénicas, reduciendo el tiempo de análisis manual de días
a minutos.

USO:
    python annotate_variants.py <archivo.vcf> [--output informe.csv] [--api-key XXXX]

EJEMPLOS:
    python annotate_variants.py examples/test.vcf
    python annotate_variants.py examples/test.vcf --output resultados.csv
    python annotate_variants.py examples/test.vcf --api-key TU_CLAVE_NCBI
"""

import argparse
import csv
import os
import sys
import time
from datetime import datetime

# Importar los módulos propios del pipeline
import parse_vcf
import query_clinvar


# Columnas que tendrá el CSV de salida, en orden
COLUMNAS_CSV = [
    "cromosoma",
    "posicion",
    "rsid",
    "referencia",
    "alternativo",
    "calidad",
    "filtro",
    "gen",
    "significado_clinico",
    "estado_revision",
    "titulo_hgvs",
    "url_clinvar",
]

# Mapeo de significados clínicos a categorías simplificadas
# (útil para colorear en Excel o filtrar rápidamente)
CATEGORIA_CLINICA = {
    "pathogenic": "Patogénica",
    "likely pathogenic": "Probablemente patogénica",
    "benign": "Benigna",
    "likely benign": "Probablemente benigna",
    "uncertain significance": "Incierta (VUS)",
    "conflicting interpretations of pathogenicity": "Interpretaciones conflictivas",
    "not provided": "No clasificada",
    "drug response": "Respuesta a fármaco",
}


def categorizar_significado(significado_raw):
    """
    Convierte el texto exacto de ClinVar en una categoría normalizada en español.

    Parámetros:
        significado_raw (str): Texto devuelto por la API de ClinVar.

    Retorna:
        str: Categoría en español, o el texto original si no hay mapeo.
    """
    clave = significado_raw.lower().strip()
    return CATEGORIA_CLINICA.get(clave, significado_raw)


def anotar_variantes(ruta_vcf, ruta_csv_salida, clave_api=None, verbose=True):
    """
    Función principal del pipeline: lee el VCF, consulta ClinVar y escribe el CSV.

    Parámetros:
        ruta_vcf (str): Ruta al archivo VCF de entrada.
        ruta_csv_salida (str): Ruta donde se guardará el informe CSV.
        clave_api (str | None): Clave API de NCBI (opcional, aumenta el límite).
        verbose (bool): Si True, imprime el progreso en tiempo real.

    Retorna:
        list[dict]: Lista de variantes anotadas (una por fila del CSV).

    Lanza:
        FileNotFoundError: Si el VCF no existe.
        PermissionError: Si no se puede escribir el CSV de salida.
    """
    inicio = time.time()

    # ── Paso 1: Leer el VCF ──────────────────────────────────
    if verbose:
        print(f"\n{'='*60}")
        print(f"  PIPELINE DE ANOTACIÓN DE VARIANTES")
        print(f"  Fecha: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        print(f"{'='*60}")
        print(f"\n[1/3] Leyendo VCF: {ruta_vcf}")

    variantes = parse_vcf.leer_vcf(ruta_vcf)

    if not variantes:
        print("No se encontraron variantes. Abortando.")
        return []

    if verbose:
        print(f"      {len(variantes)} variante(s) encontrada(s).")

    # ── Paso 2: Consultar ClinVar para cada variante ─────────
    if verbose:
        print(f"\n[2/3] Consultando ClinVar (esto puede tardar unos segundos)...")
        if clave_api:
            print("      Usando clave API de NCBI (hasta 10 peticiones/segundo).")
        else:
            print("      Sin clave API (hasta 3 peticiones/segundo). Agrega --api-key para ir más rápido.")
        print()

    variantes_anotadas = []
    for i, variante in enumerate(variantes, start=1):
        if verbose:
            rsid = variante.get("id", ".")
            print(
                f"  [{i}/{len(variantes)}] "
                f"chr{variante['chrom']}:{variante['pos']} "
                f"({variante['ref']}>{variante['alt']}) "
                f"[{rsid}]"
            )

        # Consultar ClinVar para esta variante
        variante_anotada = query_clinvar.anotar_variante(variante, clave_api=clave_api)

        # Normalizar el significado clínico al español
        significado_raw = variante_anotada.get("significado_clinico", "")
        variante_anotada["significado_clinico"] = categorizar_significado(significado_raw)

        variantes_anotadas.append(variante_anotada)

    # ── Paso 3: Escribir el informe CSV ──────────────────────
    if verbose:
        print(f"\n[3/3] Escribiendo informe: {ruta_csv_salida}")

    directorio_salida = os.path.dirname(ruta_csv_salida)
    if directorio_salida and not os.path.exists(directorio_salida):
        os.makedirs(directorio_salida)

    with open(ruta_csv_salida, "w", newline="", encoding="utf-8") as archivo_csv:
        escritor = csv.DictWriter(
            archivo_csv,
            fieldnames=COLUMNAS_CSV,
            extrasaction="ignore",  # ignorar campos internos que no van al CSV
        )
        escritor.writeheader()

        for v in variantes_anotadas:
            # Renombrar campos del diccionario interno a nombres de columna del CSV
            fila = {
                "cromosoma":        f"chr{v.get('chrom', '')}",
                "posicion":         v.get("pos", ""),
                "rsid":             v.get("id", "."),
                "referencia":       v.get("ref", ""),
                "alternativo":      v.get("alt", ""),
                "calidad":          v.get("qual", ""),
                "filtro":           v.get("filter", ""),
                "gen":              v.get("gen", "—"),
                "significado_clinico": v.get("significado_clinico", "—"),
                "estado_revision":  v.get("estado_revision", "—"),
                "titulo_hgvs":      v.get("titulo", "—"),
                "url_clinvar":      v.get("url_clinvar", "—"),
            }
            escritor.writerow(fila)

    duracion = time.time() - inicio

    # ── Resumen final ────────────────────────────────────────
    if verbose:
        imprimir_resumen(variantes_anotadas, ruta_csv_salida, duracion)

    return variantes_anotadas


def imprimir_resumen(variantes_anotadas, ruta_csv, duracion):
    """
    Imprime en consola un resumen visual del informe generado.

    Parámetros:
        variantes_anotadas (list[dict]): Lista de variantes con sus anotaciones.
        ruta_csv (str): Ruta del archivo CSV generado.
        duracion (float): Tiempo de ejecución en segundos.
    """
    print(f"\n{'='*60}")
    print(f"  INFORME GENERADO: {ruta_csv}")
    print(f"  Tiempo de ejecución: {duracion:.1f} segundos")
    print(f"{'='*60}\n")

    # Contar variantes por clasificación
    conteo = {}
    for v in variantes_anotadas:
        sig = v.get("significado_clinico", "Desconocida")
        conteo[sig] = conteo.get(sig, 0) + 1

    print("  Clasificaciones encontradas:")
    for clasificacion, n in sorted(conteo.items()):
        simbolo = _simbolo_clasificacion(clasificacion)
        print(f"    {simbolo} {clasificacion}: {n}")

    print(f"\n  Detalle de variantes:")
    print(f"  {'VARIANTE':<28} {'GEN':<10} {'SIGNIFICADO CLÍNICO':<35} {'rsID'}")
    print(f"  {'-'*95}")

    for v in variantes_anotadas:
        variante_str = f"chr{v.get('chrom')}:{v.get('pos')} {v.get('ref')}>{v.get('alt')}"
        gen = v.get("gen", "—")[:9]
        significado = v.get("significado_clinico", "—")[:34]
        rsid = v.get("id", ".")
        print(f"  {variante_str:<28} {gen:<10} {significado:<35} {rsid}")

    print(f"\n  Abre el CSV con Excel o LibreOffice Calc para explorar los resultados.")
    print(f"  Los enlaces en 'url_clinvar' permiten revisar cada variante en detalle.\n")


def _simbolo_clasificacion(clasificacion):
    """Devuelve un símbolo ASCII según la clasificación clínica."""
    clasificacion_lower = clasificacion.lower()
    if "patog" in clasificacion_lower:
        return "[!]"
    if "benigna" in clasificacion_lower:
        return "[ ]"
    if "incierta" in clasificacion_lower or "vus" in clasificacion_lower:
        return "[?]"
    return "[-]"


def construir_argumentos():
    """Define y parsea los argumentos de línea de comandos."""
    parser = argparse.ArgumentParser(
        description="Anota variantes genéticas de un VCF consultando ClinVar.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Ejemplos:
  python annotate_variants.py examples/test.vcf
  python annotate_variants.py mi_paciente.vcf --output informe_paciente.csv
  python annotate_variants.py mi_paciente.vcf --api-key TU_CLAVE_NCBI --output informe.csv
        """,
    )
    parser.add_argument(
        "vcf",
        help="Ruta al archivo VCF de entrada.",
    )
    parser.add_argument(
        "--output", "-o",
        default=None,
        help="Ruta del CSV de salida. Por defecto: <nombre_vcf>_anotado.csv",
    )
    parser.add_argument(
        "--api-key", "-k",
        default=None,
        dest="api_key",
        help="Clave API de NCBI (gratuita en https://www.ncbi.nlm.nih.gov/account/). "
             "Aumenta el límite de peticiones de 3 a 10 por segundo.",
    )
    parser.add_argument(
        "--silencioso", "-s",
        action="store_true",
        help="Suprimir la salida por consola (solo genera el CSV).",
    )
    return parser.parse_args()


# ──────────────────────────────────────────────────────────────
# Punto de entrada principal
# ──────────────────────────────────────────────────────────────
if __name__ == "__main__":
    args = construir_argumentos()

    # Determinar la ruta de salida del CSV
    if args.output:
        ruta_csv = args.output
    else:
        nombre_base = os.path.splitext(os.path.basename(args.vcf))[0]
        ruta_csv = f"{nombre_base}_anotado.csv"

    try:
        resultados = anotar_variantes(
            ruta_vcf=args.vcf,
            ruta_csv_salida=ruta_csv,
            clave_api=args.api_key,
            verbose=not args.silencioso,
        )
        sys.exit(0)

    except FileNotFoundError as e:
        print(f"\n[Error] Archivo no encontrado: {e}", file=sys.stderr)
        sys.exit(1)
    except PermissionError as e:
        print(f"\n[Error] Sin permisos para escribir el CSV: {e}", file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print("\n\n[Interrumpido] El usuario canceló la ejecución.", file=sys.stderr)
        sys.exit(130)
