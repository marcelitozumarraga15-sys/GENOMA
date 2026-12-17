import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import time
import gzip
import hashlib
import os
from fpdf import FPDF
from fpdf.fonts import FontFace
from datetime import datetime
import pytz

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.title("ANALISIS DE GENOMA")
st.markdown("### Herramienta De Tamizaje Para Variantes Fundadoras y Recurrentes En El Ecuador")
st.warning("No sustituye el diagnóstico médico profesional. Los datos deben anonimizarse antes de subirse.")
st.markdown("---")

# --- 2. BASE DE VARIANTES PRIORITARIAS ECUATORIANAS (GRCh38) ---
VARIANTES_ECUADOR = {
    ("chr17", "42543493", "T", "C"): {
        "patologia": "Sanfilippo B (NAGLU)",
        "variante": "c.1487T>C (p.Leu496Pro)",
        "region": "Manabí, Guayas, Los Ríos, Santo Domingo",
        "prioridad": "Alta",
        "nota": "Fundador; 24 pacientes ecuatorianos homocigotos; ClinVar conflicting (mayoría Pathogenic)"
    },
    ("chr13", "51958367", "C", "CC"): {
        "patologia": "Enfermedad de Wilson (ATP7B)",
        "variante": "c.2052dupC (p.Met685*)",
        "region": "Guayaquil (Costa)",
        "prioridad": "Alta",
        "nota": "Alelo recurrente costa; ClinVar Pathogenic"
    },
    ("chr13", "51960256", "A", "AAT"): {
        "patologia": "Enfermedad de Wilson (ATP7B)",
        "variante": "c.2012_2013insAT (p.Met671Ilefs*)",
        "region": "Cañar, Cuenca (Sierra)",
        "prioridad": "Alta",
        "nota": "Alelo recurrente sierra; nuevo patogénico"
    },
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
API_EMAIL = "marcelozumarraga01@gmail.com"

# --- 3. ANONIMIZACIÓN Y HASH ---
def hash_archivo(contenido_bytes):
    return hashlib.sha256(contenido_bytes).hexdigest()

def anonimizar_vcf(file_obj):
    """
    Devuelve un iterador de líneas VCF sin columnas de muestra/ID de paciente.
    Conserva solo las 8 columnas mínimas (CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO)
    y descarta FORMAT/sample (columnas 9+).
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
            continue
        # Solo columnas 1-8 (índice 0-7), sin muestra
        yield "\t".join(parts[:8])

# --- 4. ANOTACIÓN Y CLINVAR (CON MANEJO DE ERRORES SEGURO) ---
@st.cache_data(show_spinner=False, max_entries=500)
def obtener_gen_myvariant(cromosoma, posicion, ref, alt):
    crom = cromosoma.replace("chr", "")
    query = f"chr{crom}-{posicion}-{ref}-{alt}"
    url = "https://myvariant.info/v1/query"
    params = {
        "q": query,
        "fields": "dbnsfp.genename,clinvar.gene.symbol,snpeff.ann.genename,cadd.gene.genename"
    }
    try:
        r = requests.get(url, params=params, timeout=10)
        r.raise_for_status()
        data = r.json()
        if data.get("hits"):
            hit = data["hits"][0]
            for ruta in (
                lambda h: h.get("dbnsfp", {}).get("genename"),
                lambda h: h.get("clinvar", {}).get("gene", {}).get("symbol"),
                lambda h: (h.get("snpeff", {}).get("ann") or [{}])[0].get("genename")
                    if isinstance(h.get("snpeff", {}).get("ann"), list)
                    else h.get("snpeff", {}).get("ann", {}).get("genename"),
                lambda h: h.get("cadd", {}).get("gene", {}).get("genename"),
            ):
                gen = ruta(hit)
                if gen:
                    return gen
        return "Desconocido"
    except Exception:
        return "Error de anotación"

@st.cache_data(show_spinner=False, max_entries=500)
def consultar_variante_acmg(cromosoma, posicion, ref, alt):
    crom = cromosoma.replace("chr", "")
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{crom}[chr] AND {posicion}[chrpos]",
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

# --- 5. GENERADOR DE PDF ---
def generar_reporte_pdf(df, prioritarias_df=None, meta=None):
    pdf = FPDF()
    pdf.add_page()
    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, "NOVARCEL GENOMA", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, "Reporte de Priorización de Variantes Ecuatorianas", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(10)
    zona_ecuador = pytz.timezone("America/Guayaquil")
    hora_ecuador = datetime.now(zona_ecuador).strftime("%Y-%m-%d %H:%M:%S")
    pdf.set_font("helvetica", "", 10)
    pdf.cell(0, 8, f"Fecha de generación: {hora_ecuador}", new_x="LMARGIN", new_y="NEXT")
    pdf.cell(0, 8, "Creado por Marcelo Zumarraga - Ecuador", new_x="LMARGIN", new_y="NEXT")
    if meta:
        pdf.cell(0, 8, f"Hash SHA-256 del VCF analizado: {meta.get('sha256', 'N/A')}", new_x="LMARGIN", new_y="NEXT")
        pdf.cell(0, 8, f"Variantes totales PASS: {meta.get('total_pass', 'N/A')} | Analizadas: {meta.get('analizadas', 'N/A')}", new_x="LMARGIN", new_y="NEXT")
        pdf.cell(0, 8, "Datos clínicos de muestra: anonimizados (solo columnas 1-8)", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(10)

    if prioritarias_df is not None and not prioritarias_df.empty:
        pdf.set_font("helvetica", "B", 14)
        pdf.cell(0, 10, "Variantes Prioritarias Ecuatorianas Detectadas", new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 9)
        headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(200, 0, 0))
        with pdf.table(headings_style=headings_style, text_align=("CENTER",) * 6, line_height=6, width=190) as table:
            header = table.row()
            for h in ["Patología", "Variante", "Región", "Prioridad", "Genotipo", "Nota"]:
                header.cell(h)
            for _, row in prioritarias_df.iterrows():
                data_row = table.row()
                data_row.cell(str(row.get("Patología", ""))[:22])
                data_row.cell(str(row.get("Variante", ""))[:22])
                data_row.cell(str(row.get("Región", ""))[:18])
                data_row.cell(str(row.get("Prioridad", "")))
                data_row.cell(str(row.get("Genotipo", ""))[:8])
                data_row.cell(str(row.get("Nota", ""))[:30])
        pdf.ln(10)

    pdf.set_font("helvetica", "B", 14)
    pdf.cell(0, 10, "Anotación General de Variantes", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "B", 9)
    headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
    with pdf.table(headings_style=headings_style, text_align=("CENTER",) * 6, line_height=6, width=190) as table:
        header = table.row()
        for h in ["Cromosoma", "Posición", "Cambio", "Gen", "Clasificación", "Genotipo"]:
            header.cell(h)
        for _, row in df.iterrows():
            data_row = table.row()
            data_row.cell(str(row.get("Cromosoma", "")))
            data_row.cell(str(row.get("Posición", "")))
            data_row.cell(str(row.get("Cambio", "")))
            data_row.cell(str(row.get("Gen", "")))
            data_row.cell(str(row.get("Clasificación", ""))[:28])
            data_row.cell(str(row.get("Genotipo", ""))[:8])
    pdf.ln(10)
    pdf.set_font("helvetica", "I", 8)
    pdf.cell(0, 10, "Este reporte es un prototipo generado por NOVARCEL GENOMA. No reemplaza el diagnóstico médico profesional.", align="C")
    return bytes(pdf.output())

# --- 6. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio("Selecciona el modo:", ["📂 Analizar Archivo VCF (REAL)", "🔍 Buscar Gen (NCBI)"])

# --- 7. MODO VCF ---
if modo == "📂 Analizar Archivo VCF (REAL)":
    st.subheader("Análisis de Archivo VCF Real")
    uploaded_file = st.file_uploader("Elige un archivo VCF (.vcf, .vcf.gz, .txt)", type=["vcf", "txt", "gz"])

    if uploaded_file is not None:
        # Validar tamaño
        uploaded_file.seek(0, os.SEEK_END)
        size_mb = uploaded_file.tell() / (1024 * 1024)
        uploaded_file.seek(0)
        if size_mb > MAX_FILE_MB:
            st.error(f"El archivo supera el límite de {MAX_FILE_MB} MB ({size_mb:.1f} MB).")
            st.stop()

        # Hash del archivo (integridad/trazabilidad)
        raw_bytes = uploaded_file.getvalue()
        sha256 = hash_archivo(raw_bytes)
        uploaded_file.seek(0)

        # Filtro temprano y anonimización (streaming)
        variantes = []
        total_pass = 0
        total_lineas = 0
        for line in anonimizar_vcf(uploaded_file):
            if line.startswith("#"):
                continue
            total_lineas += 1
            if total_lineas > MAX_LINEAS_VCF:
                st.error("El archivo excede el número máximo de líneas permitido.")
                st.stop()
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
                "GT": "."  # Se completa si el VCF original traía GT; ver nota abajo
            })

        if len(variantes) > 0:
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
                    key = (v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
                    if key in VARIANTES_ECUADOR:
                        info = VARIANTES_ECUADOR[key]
                        prioritarias.append({
                            "Patología": info["patologia"],
                            "Variante": info["variante"],
                            "Región": info["region"],
                            "Prioridad": info["prioridad"],
                            "Genotipo": v.get("GT", "."),
                            "Nota": info["nota"]
                        })
                        gen_asociado = info["patologia"].split("(")[1].replace(")", "") if "(" in info["patologia"] else "Desconocido"
                        clasificacion = "Variante prioritaria Ecuador"
                        review = "Prioridad alta"
                        total = 1
                    else:
                        gen_asociado = obtener_gen_myvariant(v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
                        clasificacion, review, total = consultar_variante_acmg(v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
                    resultados.append({
                        "Cromosoma": v["Cromosoma"],
                        "Posición": v["Posición"],
                        "Cambio": f"{v['Ref']} > {v['Alt']}",
                        "Gen": gen_asociado,
                        "Clasificación": clasificacion,
                        "Revisión": review,
                        "Total Reportes": total,
                        "Genotipo": v.get("GT", ".")
                    })
                progress_bar.progress((i + 1) / len(variantes))
                time.sleep(0.15)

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
                params = {"db": "clinvar", "term": f"{gen}[gene]", "retmax": 10, "retmode": "xml"}
                try:
                    r = requests.get(url, params=params, timeout=10)
                    r.raise_for_status()
                    root = ET.fromstring(r.content)
                    count = int(root.find(".//Count").text)
                    if count > 0:
                        st.success(f"Se encontraron **{count}** registros clínicos para **{gen}**.")
                except Exception:
                    st.error("No se pudo consultar NCBI ClinVar. Verifique conexión o intente más tarde.")

# --- 9. VISOR IGV (con validación de locus para evitar inyección HTML) ---
st.markdown("---")
st.subheader("Visor Genómico (IGV.js)")
gen_visor = st.text_input("Buscar gen en el visor:", "DMD").upper()
# Sanitizar: solo letras, números, guion bajo y dos puntos
import re
if not re.fullmatch(r"[A-Za-z0-9_:\-]{1,50}", gen_visor):
    st.warning("Locus no válido para el visor.")
    gen_visor = "DMD"

igv_html = f"""
<div id="igv-container" style="height: 400px; border: 1px solid #ccc;"></div>
<script src="https://cdn.jsdelivr.net/npm/igv@3.0.8/dist/igv.min.js"></script>
<script>
    var options = {{ genome: "hg38", locus: "{gen_visor}", showNavigation: true, showRuler: true }};
    var igvDiv = document.getElementById("igv-container");
    igv.createBrowser(igvDiv, options);
</script>
"""
components.html(igv_html, height=450)

st.markdown("---")
st.caption("Marcelo Zumarraga - Ecuador")
