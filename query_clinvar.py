"""
============================================================
query_clinvar.py — Consulta de la base de datos ClinVar via API NCBI
============================================================

¿QUÉ ES ClinVar?
ClinVar es la base de datos pública del NCBI (National Center for
Biotechnology Information) que recoge interpretaciones clínicas de
variantes genéticas. Cada variante puede tener una clasificación:
  - Pathogenic (Patogénica): causa enfermedad
  - Likely pathogenic (Probablemente patogénica)
  - Benign (Benigna): variante común sin efecto clínico
  - Likely benign (Probablemente benigna)
  - Uncertain significance (VUS): significado clínico desconocido
  - Conflicting interpretations: distintos laboratorios no se ponen de acuerdo

¿POR QUÉ ES ÚTIL EN DIAGNÓSTICO GENÉTICO?
Después de extraer las variantes de un VCF (ver parse_vcf.py), el siguiente
paso es determinar cuáles son clínicamente relevantes. ClinVar centraliza
interpretaciones de laboratorios clínicos de todo el mundo, por lo que es
el recurso de referencia para la clasificación de variantes en el contexto
de enfermedades raras, cáncer hereditario, farmacogenómica, etc.

CÓMO FUNCIONA LA API (NCBI E-utilities / Entrez):
  1. esearch: busca en ClinVar por rsID o posición cromosómica.
              Devuelve una lista de UIDs (identificadores internos de ClinVar).
  2. esummary: dados los UIDs, devuelve un resumen en JSON con la información
               clínica de cada variante.

  URL base: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/
  Sin clave API: máximo 3 peticiones/segundo
  Con clave API (gratuita en NCBI): hasta 10 peticiones/segundo
"""

import time
import json
import urllib.request
import urllib.parse
import urllib.error

# URL base de la API de NCBI Entrez
BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Pausa entre peticiones para respetar los límites de la API (3 req/s sin clave)
PAUSA_ENTRE_PETICIONES = 0.4  # segundos


def _hacer_peticion(url, timeout=15):
    """
    Realiza una petición HTTP GET y devuelve el cuerpo como texto.

    Centraliza el manejo de errores de red para el resto de funciones.

    Parámetros:
        url (str): URL completa a consultar.
        timeout (int): Segundos antes de considerar que la API no responde.

    Retorna:
        str | None: Cuerpo de la respuesta en texto, o None si hubo error.
    """
    try:
        with urllib.request.urlopen(url, timeout=timeout) as respuesta:
            return respuesta.read().decode("utf-8")
    except urllib.error.HTTPError as e:
        print(f"  [Error HTTP {e.code}] Al consultar: {url}")
        return None
    except urllib.error.URLError as e:
        print(f"  [Error de red] No se pudo conectar con la API: {e.reason}")
        return None
    except TimeoutError:
        print(f"  [Timeout] La API tardó más de {timeout}s en responder.")
        return None


def buscar_uid_por_rsid(rsid, clave_api=None):
    """
    Busca en ClinVar el UID (identificador interno) de una variante por rsID.

    El rsID es el identificador estándar de dbSNP (ej: rs80357906).
    La mayoría de variantes clínicas conocidas tienen un rsID asignado.

    Parámetros:
        rsid (str): rsID de la variante, con o sin el prefijo 'rs'.
        clave_api (str | None): Clave API de NCBI para aumentar el límite de
                                peticiones. Opcional pero recomendada.

    Retorna:
        str | None: UID de ClinVar de la primera coincidencia, o None si no
                    se encontró la variante.
    """
    # Normalizar: asegurar que tenga el prefijo 'rs'
    if not rsid.lower().startswith("rs"):
        rsid = f"rs{rsid}"

    # Construir la URL de búsqueda
    params = {
        "db": "clinvar",
        "term": f"{rsid}[rs]",  # [rs] es el campo de búsqueda por rsID
        "retmode": "json",
        "retmax": "5",
    }
    if clave_api:
        params["api_key"] = clave_api

    url = f"{BASE_URL}/esearch.fcgi?{urllib.parse.urlencode(params)}"
    respuesta_texto = _hacer_peticion(url)

    if respuesta_texto is None:
        return None

    try:
        datos = json.loads(respuesta_texto)
        uids = datos.get("esearchresult", {}).get("idlist", [])
        return uids[0] if uids else None
    except (json.JSONDecodeError, KeyError, IndexError):
        print(f"  [Error] Respuesta inesperada al buscar rsID {rsid}")
        return None


def buscar_uid_por_posicion(cromosoma, posicion, ensamblaje="38", clave_api=None):
    """
    Busca el UID de ClinVar de una variante por posición cromosómica.

    Útil cuando la variante no tiene rsID asignado o cuando el rsID
    no produjo resultados. Usa coordenadas del ensamblaje GRCh37 o GRCh38.

    Parámetros:
        cromosoma (str): Número o letra del cromosoma (ej: "17", "X").
        posicion (int|str): Posición en el cromosoma (1-based).
        ensamblaje (str): "37" para GRCh37/hg19, "38" para GRCh38/hg38.
        clave_api (str | None): Clave API de NCBI. Opcional.

    Retorna:
        str | None: UID de ClinVar o None si no se encontró.
    """
    # Campo de búsqueda según el ensamblaje de referencia
    campo_pos = f"chrpos{ensamblaje}"

    params = {
        "db": "clinvar",
        "term": f"{cromosoma}[chromosome] AND {posicion}[{campo_pos}]",
        "retmode": "json",
        "retmax": "5",
    }
    if clave_api:
        params["api_key"] = clave_api

    url = f"{BASE_URL}/esearch.fcgi?{urllib.parse.urlencode(params)}"
    respuesta_texto = _hacer_peticion(url)

    if respuesta_texto is None:
        return None

    try:
        datos = json.loads(respuesta_texto)
        uids = datos.get("esearchresult", {}).get("idlist", [])
        return uids[0] if uids else None
    except (json.JSONDecodeError, KeyError):
        print(f"  [Error] Respuesta inesperada al buscar chr{cromosoma}:{posicion}")
        return None


def obtener_datos_clinvar(uid, clave_api=None):
    """
    Obtiene el resumen clínico de una variante dado su UID de ClinVar.

    Usa el endpoint esummary de NCBI que devuelve información estructurada
    en JSON, incluyendo el significado clínico, el gen afectado y el
    estado de revisión.

    Parámetros:
        uid (str): UID interno de ClinVar (obtenido con buscar_uid_*).
        clave_api (str | None): Clave API de NCBI. Opcional.

    Retorna:
        dict | None: Diccionario con:
            - uid (str)
            - significado_clinico (str): clasificación de la variante
            - estado_revision (str): nivel de evidencia
            - gen (str): símbolo del gen afectado
            - titulo (str): nombre HGVS de la variante
            - url (str): enlace directo a la entrada en ClinVar
        Devuelve None si el UID no existe o hubo un error.
    """
    params = {
        "db": "clinvar",
        "id": uid,
        "retmode": "json",
        "version": "2.0",  # versión 2.0 incluye germline_classification
    }
    if clave_api:
        params["api_key"] = clave_api

    url = f"{BASE_URL}/esummary.fcgi?{urllib.parse.urlencode(params)}"
    respuesta_texto = _hacer_peticion(url)

    if respuesta_texto is None:
        return None

    try:
        datos = json.loads(respuesta_texto)
        resultado = datos.get("result", {})
        entrada = resultado.get(uid, {})

        if not entrada:
            return None

        # Extraer la clasificación clínica
        # La API puede usar 'germline_classification' (v2) o 'clinical_significance' (v1)
        clasificacion_obj = (
            entrada.get("germline_classification")
            or entrada.get("clinical_significance")
            or {}
        )
        significado = clasificacion_obj.get("description", "No disponible")
        estado_revision = clasificacion_obj.get("review_status", "No disponible")

        # El gen puede venir como string directo o como lista de objetos
        gen_raw = entrada.get("gene_sort", "")
        gen = gen_raw if isinstance(gen_raw, str) else ", ".join(gen_raw)

        return {
            "uid": uid,
            "significado_clinico": significado,
            "estado_revision": estado_revision,
            "gen": gen,
            "titulo": entrada.get("title", ""),
            "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
        }

    except (json.JSONDecodeError, KeyError, TypeError) as e:
        print(f"  [Error] No se pudieron interpretar los datos del UID {uid}: {e}")
        return None


def anotar_variante(variante, clave_api=None):
    """
    Función principal: anota una única variante consultando ClinVar.

    Estrategia de búsqueda:
      1. Si la variante tiene rsID → buscar por rsID (más preciso).
      2. Si no tiene rsID → buscar por posición cromosómica (GRCh38).
      3. Si no se encuentra → devolver anotación vacía con estado 'No encontrada'.

    Parámetros:
        variante (dict): Diccionario con chrom, pos, id, ref, alt
                         (formato devuelto por parse_vcf.leer_vcf).
        clave_api (str | None): Clave API de NCBI. Opcional.

    Retorna:
        dict: Variante original enriquecida con los campos de ClinVar:
              significado_clinico, estado_revision, gen, titulo, url_clinvar.
    """
    rsid = variante.get("id", ".")
    chrom = variante.get("chrom", "")
    pos = variante.get("pos", "")

    uid = None

    # Paso 1: intentar búsqueda por rsID
    if rsid and rsid != ".":
        print(f"  Buscando por rsID: {rsid} ...", end=" ", flush=True)
        uid = buscar_uid_por_rsid(rsid, clave_api=clave_api)
        time.sleep(PAUSA_ENTRE_PETICIONES)  # respetar límite de la API

    # Paso 2: si no hay rsID o no se encontró, buscar por posición
    if uid is None:
        print(f"  Buscando por posición: chr{chrom}:{pos} ...", end=" ", flush=True)
        uid = buscar_uid_por_posicion(chrom, pos, clave_api=clave_api)
        time.sleep(PAUSA_ENTRE_PETICIONES)

    # Paso 3: obtener los datos clínicos del UID encontrado
    if uid is None:
        print("No encontrada en ClinVar.")
        return {
            **variante,
            "uid": None,
            "significado_clinico": "No encontrada en ClinVar",
            "estado_revision": "—",
            "gen": "—",
            "titulo": "—",
            "url_clinvar": "—",
        }

    datos = obtener_datos_clinvar(uid, clave_api=clave_api)
    time.sleep(PAUSA_ENTRE_PETICIONES)

    if datos is None:
        print("Error al obtener datos.")
        return {
            **variante,
            "uid": uid,
            "significado_clinico": "Error al obtener datos",
            "estado_revision": "—",
            "gen": "—",
            "titulo": "—",
            "url_clinvar": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
        }

    print(f"OK → {datos['significado_clinico']}")

    return {
        **variante,
        "uid": datos["uid"],
        "significado_clinico": datos["significado_clinico"],
        "estado_revision": datos["estado_revision"],
        "gen": datos["gen"],
        "titulo": datos["titulo"],
        "url_clinvar": datos["url"],
    }


# ──────────────────────────────────────────────────────────────
# Bloque de prueba: se ejecuta solo al correr este archivo directamente
# ──────────────────────────────────────────────────────────────
if __name__ == "__main__":
    print("=== Prueba de consulta a ClinVar ===\n")

    # Prueba con un rsID conocido: BRCA1 5382insC (patogénica)
    rsid_prueba = "rs80357906"
    print(f"Buscando UID para {rsid_prueba}...")
    uid = buscar_uid_por_rsid(rsid_prueba)

    if uid:
        print(f"  UID encontrado: {uid}")
        datos = obtener_datos_clinvar(uid)
        if datos:
            print(f"  Gen:                   {datos['gen']}")
            print(f"  Significado clínico:   {datos['significado_clinico']}")
            print(f"  Estado de revisión:    {datos['estado_revision']}")
            print(f"  URL:                   {datos['url']}")
    else:
        print(f"  No se encontró {rsid_prueba} en ClinVar.")
