"""
============================================================
parse_vcf.py — Módulo para leer y parsear archivos VCF
============================================================

¿QUÉ ES UN ARCHIVO VCF?
Un archivo VCF (Variant Call Format) es el estándar de la industria para
almacenar variantes genéticas detectadas mediante secuenciación de nueva
generación (NGS). Cada fila representa una variante (mutación, SNP, indel)
encontrada en el genoma de un paciente.

COLUMNAS OBLIGATORIAS DEL VCF:
  CHROM  → Cromosoma donde se localiza la variante (ej: 17, X, MT)
  POS    → Posición en el cromosoma (coordenada 1-based)
  ID     → Identificador de la variante (ej: rsXXXXXX de dbSNP) o '.' si desconocido
  REF    → Alelo de referencia (base en el genoma de referencia, ej: GRCh38)
  ALT    → Alelo alternativo observado en el paciente (la "mutación")
  QUAL   → Calidad de la llamada (Phred score; mayor = más confiable)
  FILTER → Estado del filtro de calidad: PASS si superó todos los filtros
  INFO   → Campo libre con información adicional en formato clave=valor

¿POR QUÉ ES ÚTIL EN DIAGNÓSTICO GENÉTICO?
Después de secuenciar el genoma o exoma de un paciente, el software de análisis
genera un VCF con miles de variantes. El reto clínico es identificar cuáles de
esas variantes son patogénicas (causantes de enfermedad). Este script es el
primer paso: extrae las variantes del VCF en un formato que luego se puede
consultar en bases de datos clínicas como ClinVar.
"""

import os


def leer_vcf(ruta_vcf):
    """
    Lee un archivo VCF y devuelve una lista de diccionarios con las variantes.

    Cada diccionario contiene las columnas estándar del VCF más un campo
    'info_dict' con el contenido del campo INFO ya parseado.

    Parámetros:
        ruta_vcf (str): Ruta al archivo VCF.

    Retorna:
        list[dict]: Lista de variantes. Cada variante es un diccionario con
                    las claves: chrom, pos, id, ref, alt, qual, filter, info,
                    info_dict.

    Lanza:
        FileNotFoundError: Si el archivo no existe.
        ValueError: Si el archivo no tiene el formato VCF esperado.
    """
    if not os.path.exists(ruta_vcf):
        raise FileNotFoundError(f"Archivo VCF no encontrado: {ruta_vcf}")

    variantes = []
    cabeceras_meta = []    # líneas ## (metadatos del VCF)
    cabecera_columnas = None  # línea #CHROM que define las columnas

    with open(ruta_vcf, "r", encoding="utf-8") as archivo:
        for numero_linea, linea in enumerate(archivo, start=1):
            linea = linea.rstrip("\n")

            # Saltar líneas vacías
            if not linea.strip():
                continue

            # Las líneas de metadatos empiezan con ##
            if linea.startswith("##"):
                cabeceras_meta.append(linea)
                continue

            # La línea de cabecera de columnas empieza con #CHROM
            if linea.startswith("#CHROM"):
                cabecera_columnas = linea.lstrip("#").split("\t")
                continue

            # Si llegamos aquí sin haber encontrado #CHROM, el VCF está malformado
            if cabecera_columnas is None:
                raise ValueError(
                    f"Línea {numero_linea}: se encontraron datos antes de la "
                    "cabecera #CHROM. ¿Es este un archivo VCF válido?"
                )

            # Parsear la línea de variante
            campos = linea.split("\t")

            # Un VCF válido debe tener al menos 8 columnas
            if len(campos) < 8:
                print(
                    f"  [Aviso] Línea {numero_linea} tiene solo {len(campos)} "
                    "campos (mínimo 8). Se omite."
                )
                continue

            # Construir el diccionario de la variante con las columnas estándar
            variante = {
                "chrom":  campos[0].replace("chr", ""),  # normalizar: "chr17" → "17"
                "pos":    int(campos[1]),
                "id":     campos[2],
                "ref":    campos[3].upper(),
                "alt":    campos[4].upper(),
                "qual":   campos[5],
                "filter": campos[6],
                "info":   campos[7],
            }

            # Parsear el campo INFO (formato: CLAVE=VALOR;CLAVE2=VALOR2;FLAG)
            variante["info_dict"] = parsear_campo_info(campos[7])

            variantes.append(variante)

    if not variantes:
        print(f"[Aviso] No se encontraron variantes en {ruta_vcf}")

    return variantes


def parsear_campo_info(campo_info):
    """
    Convierte el campo INFO del VCF en un diccionario Python.

    El formato estándar es: CLAVE1=VALOR1;CLAVE2=VALOR2;FLAG_SIN_VALOR
    Las flags (campos sin '=') se almacenan con valor True.

    Parámetros:
        campo_info (str): Contenido del campo INFO (columna 8 del VCF).

    Retorna:
        dict: Diccionario con las claves y valores del campo INFO.
    """
    if campo_info in (".", ""):
        return {}

    resultado = {}
    for elemento in campo_info.split(";"):
        if "=" in elemento:
            clave, valor = elemento.split("=", 1)
            resultado[clave.strip()] = valor.strip()
        else:
            # Es una flag booleana (ej: SOMATIC, GERMLINE)
            resultado[elemento.strip()] = True

    return resultado


def resumen_variantes(variantes):
    """
    Imprime un resumen legible de las variantes extraídas del VCF.

    Parámetros:
        variantes (list[dict]): Lista de variantes devuelta por leer_vcf().
    """
    print(f"\n{'='*60}")
    print(f"  RESUMEN: {len(variantes)} variantes encontradas")
    print(f"{'='*60}")

    for i, v in enumerate(variantes, start=1):
        rsid = v["id"] if v["id"] != "." else "sin rsID"
        print(
            f"  {i}. chr{v['chrom']}:{v['pos']}  "
            f"{v['ref']} → {v['alt']}  "
            f"[{rsid}]  "
            f"FILTER={v['filter']}"
        )

    print(f"{'='*60}\n")


# ──────────────────────────────────────────────────────────────
# Bloque de prueba: se ejecuta solo al correr este archivo directamente
# ──────────────────────────────────────────────────────────────
if __name__ == "__main__":
    import sys

    ruta = sys.argv[1] if len(sys.argv) > 1 else "examples/test.vcf"
    print(f"Leyendo archivo VCF: {ruta}")

    try:
        variantes = leer_vcf(ruta)
        resumen_variantes(variantes)
    except (FileNotFoundError, ValueError) as e:
        print(f"Error: {e}")
        sys.exit(1)
