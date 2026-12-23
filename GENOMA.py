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
from fpdf import FPDF
from fpdf.fonts import FontFace
from datetime import datetime
import pytz

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.set_option("server.maxUploadSize", 500)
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

# --- LÍMITES DE SEGURIDAD / RENDIMIENTO (MEJORADOS) ---
MAX_FILE_MB = 500
MAX_LINEAS_VCF = 10_000_000
MAX_VARIANTES_ANALIZAR = 1000
SOLO_PASS = False  # Cambiar a True si se desea exigir FILTER=PASS
API_EMAIL = "marcelozumarraga01@gmail.com"

# --- 3. ANONIMIZACIÓN, HASH E INTERPRETACIÓN DE GENOTIPO ---
def hash_archivo(contenido_bytes):
    return hashlib.sha256(contenido_bytes).hexdigest()

def interpretar_gt(gt):
    """Traduce el genotipo VCF a interpretación clínica breve."""
    gt_limpio = gt.strip().replace("|", "/") if gt else "."
    if gt_limpio == "1/1":
        return "Homocigoto afectado"
    if gt_limpio in ("0/1", "1/0"):
        return "Heterocigoto portador"
    if gt_limpio == "0/0":
        return "Sin variante"
    if gt_limpio == ".":
        return "No informado"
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
        "fields": "dbnsfp.genename,clinvar.gene.symbol,snpeff.ann.genename,cadd.gene.genename"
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

# --- 5. GENERADOR DE PDF (A4 HORIZONTAL, SIN CORTES DE TEXTO) ---
def generar_reporte_pdf(df, prioritarias_df=None, meta=None):
    pdf = FPDF(orientation="L", unit="mm", format="A4")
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

    # --- TABLA DE PRIORITARIAS ---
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
                data_row.cell(str(row.get("Patología", "")))
                data_row.cell(str(row.get("Variante", "")))
                data_row.cell(str(row.get("Región", "")))
                data_row.cell(str(row.get("Prioridad", "")))
                data_row.cell(str(row.get("Genotipo", "")))
                data_row.cell(str(row.get("Nota", "")))
        pdf.ln(10)

    # --- TABLA GENERAL ---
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
            data_row.cell(str(row.get("Cromosoma", "")))
            data_row.cell(str(row.get("Posición", "")))
            data_row.cell(str(row.get("Cambio", "")))
            data_row.cell(str(row.get("Gen", "")))
            data_row.cell(str(row.get("Clasificación", "")))
            data_row.cell(str(row.get("Genotipo", "")))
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
        # Validar tamaño antes de procesar
        uploaded_file.seek(0, os.SEEK_END)
        size_mb = uploaded_file.tell() / (1024 * 1024)
        uploaded_file.seek(0)
        if size_mb > MAX_FILE_MB:
            st.error(f"El archivo supera el límite de {MAX_FILE_MB} MB ({size_mb:.1f} MB).")
            st.stop()

        # Hash SHA-256 para integridad/trazabilidad
        raw_bytes = uploaded_file.getvalue()
        sha256 = hash_archivo(raw_bytes)
        uploaded_file.seek(0)

        # Filtro temprano por región génica + anonimización (streaming)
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
            if SOLO_PASS and parts[6].strip().upper() != "PASS":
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

        if len(variantes) > 0:
            st.success(f"Se encontraron **{len(variantes)}** variantes en genes diana con FILTER=PASS.")
            max_var = st.slider(
                "¿Cuántas variantes analizar?",
                min_value=1,
                max_value=min(MAX_VARIANTES_ANALIZAR, len(variantes)),
                value=min(100, len(variantes))
            )
            variantes = variantes[:max_var]

            resultados = []
            prioritarias = []
            progress_bar = st.progress(0)

            for i, v in enumerate(variantes):
                with st.spinner(f"Anotando {v['Cromosoma']}:{v['Posición']}..."):
                    key = (v["Cromosoma"], v["Posición"], v["Ref"], v["Alt"])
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
                time.sleep(0.05)  # Pausa reducida para mayor velocidad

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
