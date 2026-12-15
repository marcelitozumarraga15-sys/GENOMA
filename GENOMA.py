import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import time
from fpdf import FPDF
from fpdf.fonts import FontFace
import io
from datetime import datetime
import pytz

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.title("ANALISIS DE GENOMA")
st.markdown("### Herramienta De Tamizaje Para Variantes Fundadoras y Recurrentes En El Ecuador")
st.warning("No sustituye el diagnóstico médico profesional.")
st.markdown("---")

# --- 2. BASE DE VARIANTES PRIORITARIAS ECUATORIANAS ---
# Formato: (cromosoma, posicion_hg38, ref, alt) -> info
# NOTA: las posiciones deben verificarse con la literatura; aquí se usan como ejemplo inicial.
VARIANTES_ECUADOR = {
    # Sanfilippo B (NAGLU) - c.1487T>C (p.Leu496Pro)
    # CORREGIDO: posición real chr17:42543493 (antes 42522200)
    ("chr17", "42543493", "T", "C"): {
        "patologia": "Sanfilippo B (NAGLU)",
        "variante": "c.1487T>C (p.Leu496Pro)",
        "region": "Manabí, Guayas, Los Ríos, Santo Domingo",
        "prioridad": "Alta",
        "nota": "Fundador; 24 pacientes ecuatorianos homocigotos; ClinVar conflicting (mayoría Pathogenic)"
    },
    # Wilson (ATP7B) - c.2052dupC (p.Met685*)
    # CORREGIDO: posición real chr13:51958367 (antes 51948000)
    ("chr13", "51958367", "C", "CC"): {
        "patologia": "Enfermedad de Wilson (ATP7B)",
        "variante": "c.2052dupC (p.Met685*)",
        "region": "Guayaquil (Costa)",
        "prioridad": "Alta",
        "nota": "Alelo recurrente costa; ClinVar Pathogenic"
    },
    # Wilson (ATP7B) - c.2012_2013insAT (p.Met671Ilefs*)
    # CORREGIDO: posición real chr13:51960256 (antes 51948000)
    ("chr13", "51960256", "A", "AAT"): {
        "patologia": "Enfermedad de Wilson (ATP7B)",
        "variante": "c.2012_2013insAT (p.Met671Ilefs*)",
        "region": "Cañar, Cuenca (Sierra)",
        "prioridad": "Alta",
        "nota": "Alelo recurrente sierra; nuevo patogénico"
    },
    # Laron (GHR) - E180splice
    # CORREGIDO: posición real chr5:42699978 (antes 42700000)
    ("chr5", "42699978", "G", "A"): {
        "patologia": "Síndrome de Laron (GHR)",
        "variante": "E180splice (c.594A>G)",
        "region": "Loja, El Oro (Sur de Ecuador)",
        "prioridad": "Alta",
        "nota": "Fundador; >97% alelos Laron Ecuador; ClinVar Pathogenic"
    },
}

# --- 3. FUNCIÓN PARA ANOTAR GEN DINÁMICAMENTE (MyVariant.info) ---
@st.cache_data(show_spinner=False)
def obtener_gen_myvariant(cromosoma, posicion, ref, alt):
    crom = cromosoma.replace("chr", "")
    query = f"chr{crom}-{posicion}-{ref}-{alt}"
    url = f"https://myvariant.info/v1/query?q={query}&fields=dbnsfp.genename,clinvar.gene.symbol,cadd.gene.genename"
    try:
        r = requests.get(url, timeout=10)
        data = r.json()
        if data.get("hits"):
            hit = data["hits"][0]
            gen = None
            if "dbnsfp" in hit and "genename" in hit["dbnsfp"]:
                gen = hit["dbnsfp"]["genename"]
            elif "clinvar" in hit and "gene" in hit["clinvar"]:
                gen = hit["clinvar"]["gene"].get("symbol")
            elif "cadd" in hit and "gene" in hit["cadd"]:
                gen = hit["cadd"]["gene"].get("genename")
            return gen if gen else "Desconocido"
        return "Desconocido"
    except:
        return "Error de anotación"

# --- 4. FUNCIÓN PARA CONSULTAR CLINVAR ---
@st.cache_data(show_spinner=False)
def consultar_variante_acmg(cromosoma, posicion, ref, alt):
    crom = cromosoma.replace("chr", "")
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{crom}[chr] AND {posicion}[chrpos]",
        "retmode": "json",
        "tool": "NovarcelGenoma",
        "email": "marcelozumarraga01@gmail.com"
    }
    try:
        r = requests.get(url, params=params, timeout=10)
        data = r.json()
        count = int(data['esearchresult']['count'])
        if count == 0:
            return "No reportada", "Sin datos", 0
        ids = data['esearchresult']['idlist']
        if ids:
            variant_id = ids[0]
            summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            summary_params = {
                "db": "clinvar", "id": variant_id, "retmode": "json",
                "tool": "NovarcelGenoma", "email": "marcelozumarraga01@gmail.com"
            }
            sr = requests.get(summary_url, params=summary_params, timeout=10)
            sdata = sr.json()
            try:
                result = sdata['result'][variant_id]
                germline = result.get('germline_classification', {})
                description = germline.get('description', '')
                if "no classification" in description.lower() or description == "":
                    return "Sin clasificación clínica", "Sin revisión", count
                elif "pathogenic" in description.lower():
                    return "Patogénica", germline.get('review_status', ''), count
                elif "benign" in description.lower():
                    return "Benigna", germline.get('review_status', ''), count
                elif "uncertain" in description.lower():
                    return "Significado incierto", germline.get('review_status', ''), count
                else:
                    return description, germline.get('review_status', ''), count
            except:
                return "Error de lectura", "Desconocido", count
    except:
        return "Error de red", "Desconocido", 0

# --- 5. GENERADOR DE PDF ---
def generar_reporte_pdf(df, prioritarias_df=None):
    pdf = FPDF()
    pdf.add_page()
    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, "NOVARCEL GENOMA", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, "Reporte de Priorización de Variantes Ecuatorianas", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(10)
    zona_ecuador = pytz.timezone('America/Guayaquil')
    hora_ecuador = datetime.now(zona_ecuador).strftime('%Y-%m-%d %H:%M:%S')
    pdf.set_font("helvetica", "", 10)
    pdf.cell(0, 8, f"Fecha de generación: {hora_ecuador}", new_x="LMARGIN", new_y="NEXT")
    pdf.cell(0, 8, "Creado por Marcelo Zumarraga - Ecuador", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(10)
    
    # Sección de variantes prioritarias
    if prioritarias_df is not None and not prioritarias_df.empty:
        pdf.set_font("helvetica", "B", 14)
        pdf.cell(0, 10, "Variantes Prioritarias Ecuatorianas Detectadas", new_x="LMARGIN", new_y="NEXT")
        pdf.set_font("helvetica", "B", 9)
        headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(200, 0, 0))
        with pdf.table(headings_style=headings_style, text_align=("CENTER",)*5, line_height=6, width=190) as table:
            header = table.row()
            for h in ["Patología", "Variante", "Región", "Prioridad", "Nota"]:
                header.cell(h)
            for _, row in prioritarias_df.iterrows():
                data_row = table.row()
                data_row.cell(str(row.get("Patología", ""))[:25])
                data_row.cell(str(row.get("Variante", ""))[:25])
                data_row.cell(str(row.get("Región", ""))[:20])
                data_row.cell(str(row.get("Prioridad", "")))
                data_row.cell(str(row.get("Nota", ""))[:35])
        pdf.ln(10)
    
    # Tabla general
    pdf.set_font("helvetica", "B", 14)
    pdf.cell(0, 10, "Anotación General de Variantes", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "B", 9)
    headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
    with pdf.table(headings_style=headings_style, text_align=("CENTER",)*5, line_height=6, width=190) as table:
        header = table.row()
        for h in ["Cromosoma", "Posición", "Cambio", "Gen", "Clasificación"]:
            header.cell(h)
        for _, row in df.iterrows():
            data_row = table.row()
            data_row.cell(str(row.get("Cromosoma", "")))
            data_row.cell(str(row.get("Posición", "")))
            data_row.cell(str(row.get("Cambio", "")))
            data_row.cell(str(row.get("Gen", "")))
            data_row.cell(str(row.get("Clasificación", ""))[:30])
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
    uploaded_file = st.file_uploader("Elige un archivo VCF", type=["vcf", "txt"])
    
    if uploaded_file is not None:
        variantes = []
        for line in uploaded_file:
            line = line.decode("utf-8")
            if not line.startswith("#"):
                parts = line.strip().split("\t")
                if len(parts) >= 8:
                    filtro = parts[6].strip().upper()
                    if filtro == "PASS":
                        variantes.append({
                            "Cromosoma": parts[0],
                            "Posición": parts[1],
                            "Ref": parts[3],
                            "Alt": parts[4]
                        })
        
        if len(variantes) > 0:
            st.success(f"Se encontraron **{len(variantes)}** variantes con FILTER=PASS.")
            max_var = st.slider("¿Cuántas variantes analizar?", min_value=1, max_value=min(200, len(variantes)), value=min(50, len(variantes)))
            variantes = variantes[:max_var]
            
            resultados = []
            prioritarias = []
            progress_bar = st.progress(0)
            
            for i, v in enumerate(variantes):
                with st.spinner(f"Anotando {v['Cromosoma']}:{v['Posición']}..."):
                    # 1. Verificar si es variante prioritaria ecuatoriana
                    key = (v['Cromosoma'], v['Posición'], v['Ref'], v['Alt'])
                    if key in VARIANTES_ECUADOR:
                        info = VARIANTES_ECUADOR[key]
                        prioritarias.append({
                            "Patología": info["patologia"],
                            "Variante": info["variante"],
                            "Región": info["region"],
                            "Prioridad": info["prioridad"],
                            "Nota": info["nota"]
                        })
                        gen_asociado = info["patologia"].split("(")[1].replace(")", "") if "(" in info["patologia"] else "Desconocido"
                        clasificacion = "Variante prioritaria Ecuador"
                        review = "Prioridad alta"
                        total = 1
                    else:
                        gen_asociado = obtener_gen_myvariant(v['Cromosoma'], v['Posición'], v['Ref'], v['Alt'])
                        clasificacion, review, total = consultar_variante_acmg(v['Cromosoma'], v['Posición'], v['Ref'], v['Alt'])
                    
                    resultados.append({
                        "Cromosoma": v['Cromosoma'], "Posición": v['Posición'], "Cambio": f"{v['Ref']} > {v['Alt']}",
                        "Gen": gen_asociado, "Clasificación": clasificacion, "Revisión": review, "Total Reportes": total
                    })
                progress_bar.progress((i + 1) / len(variantes))
                time.sleep(0.2)
            
            df = pd.DataFrame(resultados)
            prioritarias_df = pd.DataFrame(prioritarias) if prioritarias else None
            
            if prioritarias_df is not None:
                st.error(f"🚨 Se detectaron **{len(prioritarias_df)}** variantes prioritarias ecuatorianas:")
                st.dataframe(prioritarias_df, use_container_width=True)
            
            st.dataframe(df, use_container_width=True)
            pdf_bytes = generar_reporte_pdf(df, prioritarias_df)
            st.download_button(
                label="📄 Descargar Reporte Médico (PDF)",
                data=pdf_bytes,
                file_name=f"reporte_novarcel_{datetime.now().strftime('%Y%m%d')}.pdf",
                mime="application/pdf"
            )
        else:
            st.warning("No se encontraron variantes con FILTER=PASS en el archivo.")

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
                    root = ET.fromstring(r.content)
                    count = int(root.find(".//Count").text)
                    if count > 0:
                        st.success(f"Se encontraron **{count}** registros clínicos para **{gen}**.")
                except Exception as e:
                    st.error(f"Error: {e}")

# --- 9. VISOR IGV ---
st.markdown("---")
st.subheader("Visor Genómico (IGV.js)")
gen_visor = st.text_input("Buscar gen en el visor:", "DMD").upper()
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
