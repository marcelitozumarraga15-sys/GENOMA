import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import time
import gzip
import hashlib
import os
import re
import random
from collections import Counter
from fpdf import FPDF
from fpdf.fonts import FontFace
from datetime import datetime
import pytz
import plotly.graph_objects as go

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.title("ANALISIS DE GENOMA")
st.markdown("### Herramienta De Tamizaje Para Variantes Fundadoras y Recurrentes En El Ecuador")
st.warning("No sustituye el diagnóstico médico profesional. Los datos deben anonimizarse antes de subirse.")
st.markdown("---")

# --- 2. BASE DE VARIANTES PRIORITARIAS ECUATORIANAS (GRCh38) ---
VARIANTES_ECUADOR = {
    # Sanfilippo B (NAGLU) - c.1487T>C (p.Leu496Pro)
    ("chr17", "42543493", "T", "C"): {
        "patologia": "Sanfilippo B (NAGLU)",
        "variante": "c.1487T>C (p.Leu496Pro)",
        "region": "Manabí, Guayas, Los Ríos, Santo Domingo",
        "prioridad": "Alta",
        "nota": "Fundador; 24 pacientes ecuatorianos homocigotos; ClinVar conflicting (mayoría Pathogenic)"
    },
    # Wilson (ATP7B) - c.2052dupC (p.Met685*)
    ("chr13", "51958367", "C", "CC"): {
        "patologia": "Enfermedad de Wilson (ATP7B)",
        "variante": "c.2052dupC (p.Met685*)",
        "region": "Guayaquil (Costa)",
        "prioridad": "Alta",
        "nota": "Alelo recurrente costa; ClinVar Pathogenic"
    },
    # Wilson (ATP7B) - c.2012_2013insAT (p.Met671Ilefs*)
    ("chr13", "51960256", "A", "AAT"): {
        "patologia": "Enfermedad de Wilson (ATP7B)",
        "variante": "c.2012_2013insAT (p.Met671Ilefs*)",
        "region": "Cañar, Cuenca (Sierra)",
        "prioridad": "Alta",
        "nota": "Alelo recurrente sierra; nuevo patogénico"
    },
    # Laron (GHR) - E180splice
    ("chr5", "42699978", "G", "A"): {
        "patologia": "Síndrome de Laron (GHR)",
        "variante": "E180splice (c.594A>G)",
        "region": "Loja, El Oro (Sur de Ecuador)",
        "prioridad": "Alta",
        "nota": "Fundador; >97% alelos Laron Ecuador; ClinVar Pathogenic"
    },
}

# --- 2B. REGIONES GRCh38 DE GENES DIANA (FILTRO TEMPRANO) ---
REGIONES_DIANA = {
    "5":  (42420000, 42850000),   # GHR (Laron)
    "13": (51930000, 52030000),   # ATP7B (Wilson)
    "17": (42530000, 42550000),   # NAGLU (Sanfilippo B)
}

# Límites de seguridad / rendimiento
MAX_FILE_MB = 100
MAX_LINEAS_VCF = 2_000_000
MAX_VARIANTES_ANALIZAR = 300
API_EMAIL = os.getenv("NCBI_EMAIL", "marcelozumarraga01@gmail.com")

# --- 3. ANONIMIZACIÓN, HASH E INTERPRETACIÓN DE GENOTIPO ---
def hash_archivo(contenido_bytes):
    return hashlib.sha256(contenido_bytes).hexdigest()

def hash_archivo_stream(file_obj, chunk_size=1 << 20):
    """Hash SHA-256 en streaming para no cargar todo en RAM."""
    h = hashlib.sha256()
    file_obj.seek(0)
    for chunk in iter(lambda: file_obj.read(chunk_size), b""):
        if isinstance(chunk, str):
            chunk = chunk.encode("utf-8", errors="ignore")
        h.update(chunk)
    file_obj.seek(0)
    return h.hexdigest()

def interpretar_gt(gt):
    """Traduce el genotipo VCF a interpretación clínica breve."""
    gt_limpio = (gt or ".").strip().replace("|", "/")
    if gt_limpio in (".", "./.", ".|."):
        return "No informado"
    alelos = gt_limpio.split("/")
    if len(alelos) != 2:
        return "No especificado"
    a, b = alelos
    if a == b == "1":
        return "Homocigoto afectado"
    if a == b == "0":
        return "Sin variante"
    if "1" in (a, b) and a != b:
        return "Heterocigoto portador"
    if a != b and a not in (".", "0") and b not in (".", "0"):
        return "Heterocigoto compuesto"
    return "No especificado"

def anonimizar_vcf(file_obj):
    """
    Lee VCF/VCF.GZ en streaming, descarta columnas de muestra/ID de paciente
    y conserva solo las 8 columnas base + el genotipo (GT) anonimizado.
    Tolerante a tabuladores o espacios múltiples.
    """
    nombre = getattr(file_obj, "name", "").lower()
    if nombre.endswith(".gz"):
        f = gzip.open(file_obj, "rt", encoding="utf-8", errors="ignore")
    else:
        f = (line.decode("utf-8", errors="ignore") for line in file_obj)

    for line in f:
        if line.startswith("#"):
            yield line.strip()
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 8:
            parts = re.split(r"\s+", line.strip())
        if len(parts) < 8:
            continue

        parts = [p.strip() for p in parts]

        gt = "."
        if len(parts) >= 10:
            keys = [k.strip() for k in parts[8].split(":")]
            vals = [v.strip() for v in parts[9].split(":")]
            if "GT" in keys:
                idx = keys.index("GT")
                if idx < len(vals):
                    gt = vals[idx]

        yield "\t".join(parts[:8] + [gt])

# --- 4. ANOTACIÓN Y CLINVAR (CON MANEJO DE ERRORES SEGURO) ---
@st.cache_data(show_spinner=False, max_entries=500)
def obtener_gen_myvariant(cromosoma, posicion, ref, alt):
    crom = cromosoma.replace("chr", "")
    query = f"chr{crom}-{posicion}-{ref}-{alt}"
    url = "https://myvariant.info/v1/query"
    params = {
        "q": query,
        "fields": "dbnsfp.genename,clinvar.gene.symbol,snpeff.ann.genename,cadd.gene.genename",
        "assembly": "hg38"
    }
    try:
        r = requests.get(url, params=params, timeout=10)
        r.raise_for_status()
        data = r.json()
        if data.get("hits"):
            hit = data["hits"][0]
            if "dbnsfp" in hit and hit["dbnsfp"].get("genename"):
                return hit["dbnsfp"]["genename"]
            if "clinvar" in hit and hit["clinvar"].get("gene", {}).get("symbol"):
                return hit["clinvar"]["gene"]["symbol"]
            if "snpeff" in hit:
                ann = hit["snpeff"].get("ann")
                if isinstance(ann, list) and ann and ann[0].get("genename"):
                    return ann[0]["genename"]
                if isinstance(ann, dict) and ann.get("genename"):
                    return ann["genename"]
            if "cadd" in hit and hit["cadd"].get("gene", {}).get("genename"):
                return hit["cadd"]["gene"]["genename"]
        return "Desconocido"
    except Exception:
        return "Error de anotación"

@st.cache_data(show_spinner=False, max_entries=500)
def consultar_variante_acmg(cromosoma, posicion, ref, alt):
    crom = cromosoma.replace("chr", "")
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{crom}[chr] AND {posicion}[chrpos] AND {ref}[ref] AND {alt}[alt]",
        "retmode": "json",
        "tool": "NovarcelGenoma",
        "email": API_EMAIL
    }
    try:
        r = requests.get(url, params=params, timeout=10)
        r.raise_for_status()
        data = r.json()
        count = int(data["esearchresult"]["count"])
        if count == 0:
            # Fallback: buscar solo por posición
            params["term"] = f"{crom}[chr] AND {posicion}[chrpos]"
            r = requests.get(url, params=params, timeout=10)
            r.raise_for_status()
            data = r.json()
            count = int(data["esearchresult"]["count"])
            if count == 0:
                return "No reportada", "Sin datos", 0
        ids = data["esearchresult"]["idlist"]
        if not ids:
            return "No reportada", "Sin datos", 0
        variant_id = ids[0]
        summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        summary_params = {
            "db": "clinvar", "id": variant_id, "retmode": "json",
            "tool": "NovarcelGenoma", "email": API_EMAIL
        }
        sr = requests.get(summary_url, params=summary_params, timeout=10)
        sr.raise_for_status()
        sdata = sr.json()
        result = sdata.get("result", {}).get(variant_id, {})
        germline = result.get("germline_classification", {})
        description = germline.get("description", "")
        review = germline.get("review_status", "")
        if not description or "no classification" in description.lower():
            return "Sin clasificación clínica", "Sin revisión", count
        if "pathogenic" in description.lower():
            return "Patogénica", review, count
        if "benign" in description.lower():
            return "Benigna", review, count
        if "uncertain" in description.lower():
            return "Significado incierto", review, count
        return description, review, count
    except Exception:
        return "Error de consulta", "Desconocido", 0

# --- 5. GENERADOR DE PDF (A4 HORIZONTAL, SIN CORTES DE TEXTO) ---
def generar_reporte_pdf(df, prioritarias_df=None, meta=None):
    pdf = FPDF(orientation="L", unit="mm", format="A4")
    pdf.set_auto_page_break(auto=True, margin=15)
    pdf.add_page()
    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, "NOVARCEL GENOMA", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, "Reporte de Priorización de Variantes Ecuatorianas", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(5)

    zona_ecuador = pytz.timezone("America/Guayaquil")
    hora_ecuador = datetime.now(zona_ecuador).strftime("%Y-%m-%d %H:%M:%S")
    pdf.set_font("helvetica", "", 10)
    pdf.cell(0, 7, f"Fecha de generación: {hora_ecuador}", new_x="LMARGIN", new_y="NEXT")
    pdf.cell(0, 7, "Creado por Marcelo Zumarraga - Ecuador", new_x="LMARGIN", new_y="NEXT")
    if meta:
        pdf.cell(0, 7, f"Hash SHA-256 del VCF analizado: {meta.get('sha256', 'N/A')}", new_x="LMARGIN", new_y="NEXT")
        pdf.cell(0, 7, f"Variantes totales PASS: {meta.get('total_pass', 'N/A')} | Analizadas: {meta.get('analizadas', 'N/A')}", new_x="LMARGIN", new_y="NEXT")
        pdf.cell(0, 7, "Datos clínicos de muestra: anonimizados (solo columnas 1-8 + GT)", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(8)

    if prioritarias_df is not None and not prioritarias_df.empty:
        pdf.set_font("helvetica", "B", 14)
        pdf.cell(0, 10, "Variantes Prioritarias Ecuatorianas Detectadas", new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 9)
        headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(200, 0, 0))
        with pdf.table(
            headings_style=headings_style,
            text_align=("CENTER",) * 6,
            line_height=6,
            width=270,
            col_widths=(35, 40, 45, 20, 45, 85)
        ) as table:
            header = table.row()
            for h in ["Patología", "Variante", "Región", "Prioridad", "Genotipo", "Nota"]:
                header.cell(h)
            for _, row in prioritarias_df.iterrows():
                data_row = table.row()
                data_row.cell(str(row.get("Patología", ""))[:40])
                data_row.cell(str(row.get("Variante", ""))[:40])
                data_row.cell(str(row.get("Región", ""))[:45])
                data_row.cell(str(row.get("Prioridad", ""))[:15])
                data_row.cell(str(row.get("Genotipo", ""))[:25])
                data_row.cell(str(row.get("Nota", ""))[:120])
        pdf.ln(10)

    pdf.set_font("helvetica", "B", 14)
    pdf.cell(0, 10, "Anotación General de Variantes", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "B", 9)
    headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
    with pdf.table(
        headings_style=headings_style,
        text_align=("CENTER",) * 6,
        line_height=6,
        width=270,
        col_widths=(25, 30, 30, 35, 90, 60)
    ) as table:
        header = table.row()
        for h in ["Cromosoma", "Posición", "Cambio", "Gen", "Clasificación", "Genotipo"]:
            header.cell(h)
        for _, row in df.iterrows():
            data_row = table.row()
            data_row.cell(str(row.get("Cromosoma", ""))[:15])
            data_row.cell(str(row.get("Posición", ""))[:15])
            data_row.cell(str(row.get("Cambio", ""))[:20])
            data_row.cell(str(row.get("Gen", ""))[:30])
            data_row.cell(str(row.get("Clasificación", ""))[:60])
            data_row.cell(str(row.get("Genotipo", ""))[:25])
    pdf.ln(10)

    pdf.set_font("helvetica", "I", 8)
    pdf.cell(0, 10, "Este reporte es un prototipo generado por NOVARCEL GENOMA. No reemplaza el diagnóstico médico profesional.", align="C")
    return bytes(pdf.output())

# --- 5B. MOTOR DE SIMULACIÓN DE MUTACIONES ---
BASES = "ACGT"
COMPLEMENTO = {"A": "T", "T": "A", "C": "G", "G": "C"}

SECUENCIA_REFERENCIA = (
    "ATGGCCGAGGAGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCG"
    "GCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCG"
    "GCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCG"
)

def mutar_base(base):
    opciones = [b for b in BASES if b != base]
    return random.choice(opciones)

def simular_mutaciones(secuencia, tasa_mutacion, ticks, seed=None):
    """Generador que simula mutaciones aleatorias por tick."""
    if seed is not None:
        random.seed(seed)
    sec = list(secuencia)
    total_mut = 0
    for t in range(ticks):
        cambios = []
        for i in range(len(sec)):
            if random.random() < tasa_mutacion:
                base_original = sec[i]
                base_nueva = mutar_base(base_original)
                sec[i] = base_nueva
                total_mut += 1
                cambios.append({
                    "posicion": i + 1,
                    "ref": base_original,
                    "alt": base_nueva,
                    "tipo": "transicion" if COMPLEMENTO[base_original] == base_nueva else "transversion"
                })
        yield t, "".join(sec), cambios, total_mut

def secuencia_a_variantes(secuencia_ref, secuencia_mutada, cromosoma="chr17", offset=42530000):
    variantes = []
    for i, (ref, alt) in enumerate(zip(secuencia_ref, secuencia_mutada)):
        if ref != alt:
            variantes.append({
                "Cromosoma": cromosoma,
                "Posición": str(offset + i),
                "Ref": ref,
                "Alt": alt,
                "GT": "1/1"
            })
    return variantes

def frecuencia_nucleotidos(secuencia):
    c = Counter(secuencia)
    total = len(secuencia) or 1
    return {b: c.get(b, 0) / total for b in BASES}

def distancia_hamming(seq1, seq2):
    return sum(1 for a, b in zip(seq1, seq2) if a != b)

# --- 6. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio(
    "Selecciona el modo:",
    [
        "📂 Analizar Archivo VCF (REAL)",
        "🔍 Buscar Gen (NCBI)",
        "🧪 Simulador de Mutaciones (Tiempo Real)"
    ]
)

# --- 7. MODO VCF ---
if modo == "📂 Analizar Archivo VCF (REAL)":
    st.subheader("Análisis de Archivo VCF Real")
    uploaded_file = st.file_uploader("Elige un archivo VCF (.vcf, .vcf.gz, .txt)", type=["vcf", "txt", "gz"])

    if uploaded_file is not None:
        uploaded_file.seek(0, os.SEEK_END)
        size_mb = uploaded_file.tell() / (1024 * 1024)
        uploaded_file.seek(0)
        if size_mb > MAX_FILE_MB:
            st.error(f"El archivo supera el límite de {MAX_FILE_MB} MB ({size_mb:.1f} MB).")
        else:
            sha256 = hash_archivo_stream(uploaded_file)
            uploaded_file.seek(0)

            variantes = []
            total_pass = 0
            total_lineas = 0
            excedido = False

            for line in anonimizar_vcf(uploaded_file):
                if line.startswith("#"):
                    continue
                total_lineas += 1
                if total_lineas > MAX_LINEAS_VCF:
                    excedido = True
                    break

                parts = line.split("\t")
                if len(parts) < 8:
                    continue
                if parts[6].strip().upper() != "PASS":
                    continue

                total_pass += 1
                crom = parts[0].replace("chr", "")
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue

                if crom not in REGIONES_DIANA:
                    continue
                ini, fin = REGIONES_DIANA[crom]
                if not (ini <= pos <= fin):
                    continue

                variantes.append({
                    "Cromosoma": parts[0],
                    "Posición": parts[1],
                    "Ref": parts[3],
                    "Alt": parts[4],
                    "GT": parts[8] if len(parts) > 8 else "."
                })

            if excedido:
                st.error("El archivo excede el número máximo de líneas permitido.")
            elif len(variantes) > 0:
                st.success(f"Se encontraron **{len(variantes)}** variantes en genes diana con FILTER=PASS.")
                max_var = st.slider(
                    "¿Cuántas variantes analizar?",
                    min_value=1,
                    max_value=min(MAX_VARIANTES_ANALIZAR, len(variantes)),
                    value=min(50, len(variantes))
                )
                variantes = variantes[:max_var]

                resultados = []
                prioritarias = []
                progress_bar = st.progress(0)

                for i, v in enumerate(variantes):
                    with st.spinner(f"Anotando {v['Cromosoma']}:{v['Posición']}..."):
                        crom_norm = v["Cromosoma"].replace("chr", "")
                        key = (f"chr{crom_norm}", v["Posición"], v["Ref"], v["Alt"])
                        gt_texto = interpretar_gt(v.get("GT", "."))

                        if key in VARIANTES_ECUADOR:
                            info = VARIANTES_ECUADOR[key]
                            prioritarias.append({
                                "Patología": info["patologia"],
                                "Variante": info["variante"],
                                "Región": info["region"],
                                "Prioridad": info["prioridad"],
                                "Genotipo": gt_texto,
                                "Nota": info["nota"]
                            })
                            gen_asociado = (
                                info["patologia"].split("(")[1].replace(")", "")
                                if "(" in info["patologia"] else "Desconocido"
                            )
                            clasificacion = "Variante prioritaria Ecuador"
                            review = "Prioridad alta"
                            total = 1
                        else:
                            gen_asociado = obtener_gen_myvariant(v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
                            clasificacion, review, total = consultar_variante_acmg(
                                v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"]
                            )
                            time.sleep(0.15)

                        resultados.append({
                            "Cromosoma": v["Cromosoma"],
                            "Posición": v["Posición"],
                            "Cambio": f"{v['Ref']} > {v['Alt']}",
                            "Gen": gen_asociado,
                            "Clasificación": clasificacion,
                            "Revisión": review,
                            "Total Reportes": total,
                            "Genotipo": gt_texto
                        })
                    progress_bar.progress((i + 1) / len(variantes))

                df = pd.DataFrame(resultados)
                prioritarias_df = pd.DataFrame(prioritarias) if prioritarias else None

                if prioritarias_df is not None:
                    st.error(f"🚨 Se detectaron **{len(prioritarias_df)}** variantes prioritarias ecuatorianas:")
                    st.dataframe(prioritarias_df, use_container_width=True)

                st.dataframe(df, use_container_width=True)

                meta = {
                    "sha256": sha256,
                    "total_pass": total_pass,
                    "analizadas": len(variantes)
                }
                pdf_bytes = generar_reporte_pdf(df, prioritarias_df, meta=meta)
                st.download_button(
                    label="📄 Descargar Reporte Médico (PDF)",
                    data=pdf_bytes,
                    file_name=f"reporte_novarcel_{datetime.now().strftime('%Y%m%d')}.pdf",
                    mime="application/pdf"
                )
            else:
                st.warning("No se encontraron variantes en genes diana con FILTER=PASS en el archivo.")

# --- 8. MODO BUSCAR GEN ---
elif modo == "🔍 Buscar Gen (NCBI)":
    st.subheader("Búsqueda de Genes en Base de Datos Clínica")
    gen = st.text_input("Ingresa un gen (ej. DMD, APOE, BRCA1):", "").strip().upper()
    if st.button("Analizar Gen"):
        if gen:
            with st.spinner("Conectando con NCBI ClinVar..."):
                url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                params = {
                    "db": "clinvar",
                    "term": f"{gen}[gene]",
                    "retmax": 10,
                    "retmode": "json",
                    "tool": "NovarcelGenoma",
                    "email": API_EMAIL
                }
                try:
                    r = requests.get(url, params=params, timeout=10)
                    r.raise_for_status()
                    data = r.json()
                    count = int(data["esearchresult"]["count"])
                    if count > 0:
                        st.success(f"Se encontraron **{count}** registros clínicos para **{gen}**.")
                        ids = data["esearchresult"]["idlist"]
                        if ids:
                            st.write("Primeros IDs de ClinVar:", ", ".join(ids[:10]))
                    else:
                        st.warning(f"No se encontraron registros para **{gen}**.")
                except Exception:
                    st.error("No se pudo consultar NCBI ClinVar. Verifique conexión o intente más tarde.")

# --- 10. MODO SIMULADOR DE MUTACIONES ---
elif modo == "🧪 Simulador de Mutaciones (Tiempo Real)":
    st.subheader("🧪 Simulador de Alteraciones de ADN")
    st.markdown(
        "Genera mutaciones aleatorias sobre una secuencia de referencia y "
        "observa el efecto en tiempo real. Las variantes simuladas pasan por "
        "el mismo pipeline de priorización ecuatoriana."
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        tasa = st.slider(
            "Tasa de mutación por base/tick",
            min_value=0.001, max_value=0.10, value=0.01, step=0.001,
            format="%.3f"
        )
    with col2:
        ticks = st.slider("Número de ticks (generaciones)", 1, 100, 20)
    with col3:
        semilla = st.number_input("Semilla aleatoria (0 = aleatoria)", 0, 99999, 42)

    col4, col5 = st.columns(2)
    with col4:
        cromosoma_sim = st.text_input("Cromosoma simulado:", "chr17")
    with col5:
        offset_sim = st.number_input("Offset GRCh38 (posición inicial):", 1, 250_000_000, 42530000)

    usar_ref_propia = st.checkbox("Usar secuencia de referencia personalizada", value=False)
    if usar_ref_propia:
        secuencia_ref = st.text_area(
            "Secuencia de referencia (solo A/C/G/T):",
            SECUENCIA_REFERENCIA,
            height=100
        ).strip().upper()
        secuencia_ref = re.sub(r"[^ACGT]", "", secuencia_ref)
    else:
        secuencia_ref = SECUENCIA_REFERENCIA

    if not secuencia_ref:
        st.error("La secuencia de referencia está vacía o inválida.")
    else:
        st.info(f"📏 Longitud de referencia: **{len(secuencia_ref)} pb** | "
                f"Tasa: **{tasa:.3f}** | Ticks: **{ticks}** | "
                f"Offset: **{cromosoma_sim}:{offset_sim}**")

        if st.button("▶️ Iniciar simulación en tiempo real"):
            seed_val = semilla if semilla > 0 else None

            progreso = st.progress(0)
            estado = st.empty()
            visor_seq = st.empty()
            grafico_freq = st.empty()
            tabla_cambios = st.empty()
            alerta_prioritaria = st.empty()

            historial_seq = [secuencia_ref]
            historial_freq = [frecuencia_nucleotidos(secuencia_ref)]
            todas_variantes = []
            total_mut_acum = 0
            prioritarias_detectadas = []

            for tick, sec_actual, cambios, total_mut in simular_mutaciones(
                secuencia_ref, tasa, ticks, seed=seed_val
            ):
                total_mut_acum = total_mut
                historial_seq.append(sec_actual)
                historial_freq.append(frecuencia_nucleotidos(sec_actual))

                hamming = distancia_hamming(secuencia_ref, sec_actual)
                estado.markdown(
                    f"**Tick {tick + 1}/{ticks}** — "
                    f"Mutaciones acumuladas: **{total_mut}** — "
                    f"Distancia Hamming: **{hamming}** pb"
                )

                if cambios:
                    primer_cambio = cambios[0]["posicion"] - 1
                    inicio = max(0, primer_cambio - 40)
                    fin = min(len(sec_actual), inicio + 80)
                    fragmento_ref = secuencia_ref[inicio:fin]
                    fragmento_mut = sec_actual[inicio:fin]
                    html_ref = ""
                    html_mut = ""
                    for r, m in zip(fragmento_ref, fragmento_mut):
                        if r == m:
                            html_ref += f"<span style='color:#888'>{r}</span>"
                            html_mut += f"<span style='color:#888'>{m}</span>"
                        else:
                            html_ref += f"<span style='color:#000;font-weight:bold'>{r}</span>"
                            html_mut += f"<span style='color:#d00;font-weight:bold;background:#ffe0e0'>{m}</span>"
                    visor_seq.markdown(
                        f"**Ref (pos {inicio+1}-{fin}):** `{html_ref}`<br>"
                        f"**Mut:** `{html_mut}`",
                        unsafe_allow_html=True
                    )

                fig = go.Figure()
                for base in BASES:
                    fig.add_trace(go.Scatter(
                        y=[f[base] for f in historial_freq],
                        mode="lines+markers",
                        name=base,
                        line=dict(width=2)
                    ))
                fig.update_layout(
                    title="Frecuencia de nucleótidos por tick",
                    xaxis_title="Tick",
                    yaxis_title="Frecuencia",
                    height=300,
                    margin=dict(l=20, r=20, t=40, b=20),
                    legend=dict(orientation="h", yanchor="bottom", y=1.02)
                )
                grafico_freq.plotly_chart(fig, use_container_width=True, key=f"freq_{tick}")

                if cambios:
                    df_cambios = pd.DataFrame(cambios)
                    df_cambios.columns = ["Posición", "Ref", "Alt", "Tipo"]
                    tabla_cambios.dataframe(df_cambios, use_container_width=True)
                    todas_variantes.extend(cambios)

                variantes_vcf = secuencia_a_variantes(
                    secuencia_ref, sec_actual,
                    cromosoma=cromosoma_sim, offset=int(offset_sim)
                )
                prioritarias_detectadas = []
                for v in variantes_vcf:
                    key = (v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
                    if key in VARIANTES_ECUADOR:
                        info = VARIANTES_ECUADOR[key]
                        prioritarias_detectadas.append({
                            "Patología": info["patologia"],
                            "Variante": info["variante"],
                            "Región": info["region"],
                            "Prioridad": info["prioridad"],
                            "Genotipo": interpretar_gt(v["GT"]),
                            "Nota": info["nota"]
                        })

                if prioritarias_detectadas:
                    alerta_prioritaria.error(
                        f"🚨 **{len(prioritarias_detectadas)} variante(s) prioritaria(s) "
                        f"ecuatoriana(s) detectada(s) en la simulación:**"
                    )
                    alerta_prioritaria.dataframe(
                        pd.DataFrame(prioritarias_detectadas),
                        use_container_width=True
                    )

                progreso.progress((tick + 1) / ticks)
                time.sleep(0.08)

            st.success(
                f"✅ Simulación completada: **{total_mut_acum}** mutaciones en "
                f"**{ticks}** ticks sobre **{len(secuencia_ref)}** pb."
            )

            df_final = pd.DataFrame(todas_variantes)
            if not df_final.empty:
                df_final.columns = ["Posición", "Ref", "Alt", "Tipo"]
                st.download_button(
                    "📥 Descargar variantes simuladas (CSV)",
                    data=df_final.to_csv(index=False).encode("utf-8"),
                    file_name=f"simulacion_novarcel_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv",
                    mime="text/csv"
                )

            with st.expander("🔎 Ver secuencia final completa"):
                st.code(historial_seq[-1], language="text")

            if not df_final.empty:
                df_pdf = pd.DataFrame({
                    "Cromosoma": cromosoma_sim,
                    "Posición": df_final["Posición"].astype(str),
                    "Cambio": df_final["Ref"] + " > " + df_final["Alt"],
                    "Gen": "NAGLU (simulado)",
                    "Clasificación": "Simulación in-silico",
                    "Genotipo": "1/1"
                })
