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

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.title("🧬 NOVARCEL GENOMA")
st.markdown("### Plataforma de Análisis e Interpretación de Variantes Genéticas")
st.markdown("---")

# --- 2. MAPA DE GENES (Híbrido para velocidad) ---
# Para hacerlo universal de verdad, se necesitaría descargar un GFF.
# Mantenemos un mapa ampliado para que el software sea rápido y funcional.
MAPA_GENES = {
    ("chrX", "31546497"): "DMD",
    ("chr19", "44905791"): "APOE",
    ("chr17", "41196312"): "BRCA1",
    ("chr7", "117559590"): "CFTR",
    ("chr13", "32315474"): "BRCA2",
    ("chr12", "111803962"): "ALDH2",
    ("chr1", "11856378"): "MTHFR",
    ("chr9", "21967751"): "CDKN2A",
    ("chr10", "89623195"): "PTEN",
    ("chr5", "112175000"): "APC",
    ("chr2", "48010300"): "MSH2",
    ("chr3", "37034800"): "MLH1",
    ("chr16", "23600000"): "PALB2",
    ("chr11", "108093000"): "ATM",
}

# --- 3. FUNCIÓN PARA CONSULTAR CLINVAR (Interpretación ACMG) ---
def consultar_variante_acmg(cromosoma, posicion, ref, alt):
    """
    Busca una variante específica y devuelve su clasificación clínica.
    """
    crom = cromosoma.replace("chr", "")
    
    # Estrategia 1: Intentar buscar por posición exacta (funciona a veces)
    # Estrategia 2: Si falla, buscar por gen y filtrar (más robusta pero más lenta)
    
    # Para este prototipo, haremos una búsqueda por posición intentando obtener el rsID
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{crom}[chr] AND {posicion}[chrpos]",
        "retmode": "json",
        "tool": "NovarcelGenoma",
        "email": "marcelozumarraga@ejemplo.com"
    }
    
    try:
        r = requests.get(url, params=params, timeout=10)
        data = r.json()
        count = int(data['esearchresult']['count'])
        
        if count == 0:
            return "No reportada en ClinVar", "Sin clasificación", 0
            
        # Si hay resultados, obtener el primer ID para consultar su resumen
        ids = data['esearchresult']['idlist']
        if ids:
            variant_id = ids[0]
            # Consultar el resumen (esummary) para obtener la clasificación clínica
            summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            summary_params = {
                "db": "clinvar",
                "id": variant_id,
                "retmode": "json",
                "tool": "NovarcelGenoma",
                "email": "marcelozumarraga@ejemplo.com"
            }
            sr = requests.get(summary_url, params=summary_params, timeout=10)
            sdata = sr.json()
            
            # Extraer la clasificación (la estructura JSON de ClinVar es compleja)
            try:
                result = sdata['result'][variant_id]
                germline = result.get('germline_classification', {})
                classification = germline.get('description', 'Sin clasificación')
                review_status = germline.get('review_status', '')
                return classification, review_status, count
            except:
                return "Error al leer", "Desconocido", count
        return "Sin clasificación", "Desconocido", count
        
    except Exception as e:
        return f"Error: {str(e)[:20]}", "Error de red", 0

# --- 4. GENERADOR DE PDF ---
def generar_reporte_pdf(df, nombre_archivo="reporte_novarcel.pdf"):
    pdf = FPDF()
    pdf.add_page()
    
    # Encabezado
    pdf.set_font("helvetica", "B", 20)
    pdf.cell(0, 10, "NOVARCEL GENOMA", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.set_font("helvetica", "I", 12)
    pdf.cell(0, 10, "Reporte de Análisis de Variantes Genéticas", align="C", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(10)
    
    # Información del reporte
    pdf.set_font("helvetica", "", 10)
    pdf.cell(0, 8, f"Fecha de generación: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}", new_x="LMARGIN", new_y="NEXT")
    pdf.cell(0, 8, "Creado por Marcelo Zumarraga - Ecuador", new_x="LMARGIN", new_y="NEXT")
    pdf.ln(10)
    
    # Tabla de resultados
    pdf.set_font("helvetica", "B", 10)
    headings_style = FontFace(emphasis="BOLD", color=255, fill_color=(0, 86, 179))
    
    with pdf.table(
        headings_style=headings_style,
        text_align=("CENTER", "CENTER", "CENTER", "CENTER", "CENTER"),
        line_height=6,
        width=190,
    ) as table:
        # Cabecera
        header = table.row()
        for h in ["Cromosoma", "Posición", "Cambio", "Gen", "Clasificación"]:
            header.cell(h)
        
        # Filas de datos
        for index, row in df.iterrows():
            data_row = table.row()
            data_row.cell(str(row.get("Cromosoma", "")))
            data_row.cell(str(row.get("Posición", "")))
            data_row.cell(str(row.get("Cambio", "")))
            data_row.cell(str(row.get("Gen", "")))
            # Acortar clasificación si es muy larga
            clasif = str(row.get("Clasificación", ""))
            if len(clasif) > 30:
                clasif = clasif[:27] + "..."
            data_row.cell(clasif)
    
    # Pie de página
    pdf.ln(10)
    pdf.set_font("helvetica", "I", 8)
    pdf.cell(0, 10, "Este reporte es un prototipo generado por NOVARCEL GENOMA. No reemplaza el diagnóstico médico profesional.", align="C")
    
    # Devolver como bytes
    return pdf.output()

# --- 5. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio("Selecciona el modo:", ["📂 Analizar Archivo VCF (REAL)", "🔍 Buscar Gen (NCBI)"])

# --- 6. MODO VCF (CON INTERPRETACIÓN ACMG Y PDF) ---
if modo == "📂 Analizar Archivo VCF (REAL)":
    st.subheader("Análisis de Archivo VCF Real")
    uploaded_file = st.file_uploader("Elige un archivo VCF", type=["vcf", "txt"])
    
    if uploaded_file is not None:
        variantes = []
        for line in uploaded_file:
            line = line.decode("utf-8")
            if not line.startswith("#"):
                parts = line.strip().split("\t")
                if len(parts) >= 5:
                    variantes.append({
                        "Cromosoma": parts[0],
                        "Posición": parts[1],
                        "Ref": parts[3],
                        "Alt": parts[4]
                    })
        
        if len(variantes) > 0:
            st.success(f"Se encontraron **{len(variantes)}** variantes. Analizando con ClinVar...")
            
            resultados = []
            progress_bar = st.progress(0)
            
            for i, v in enumerate(variantes):
                # Buscar el gen asociado (mapeo híbrido)
                gen_asociado = MAPA_GENES.get((v['Cromosoma'], v['Posición']), "Desconocido")
                
                # Consultar la clasificación clínica (ACMG)
                with st.spinner(f"Consultando {v['Cromosoma']}:{v['Posición']}..."):
                    clasificacion, review, total = consultar_variante_acmg(
                        v['Cromosoma'], v['Posición'], v['Ref'], v['Alt']
                    )
                    
                    resultados.append({
                        "Cromosoma": v['Cromosoma'],
                        "Posición": v['Posición'],
                        "Cambio": f"{v['Ref']} > {v['Alt']}",
                        "Gen": gen_asociado,
                        "Clasificación": clasificacion,
                        "Revisión": review,
                        "Total Reportes": total
                    })
                
                progress_bar.progress((i + 1) / len(variantes))
                time.sleep(0.3)  # Pausa para no saturar la API
            
            df = pd.DataFrame(resultados)
            
            # Mostrar tabla con colores
            st.dataframe(
                df,
                use_container_width=True,
                column_config={
                    "Clasificación": st.column_config.TextColumn(
                        "Clasificación Clínica",
                        help="Patogénica, Benigna, Incierta, etc."
                    )
                }
            )
            
            # Botón de descarga PDF
            pdf_bytes = generar_reporte_pdf(df)
            st.download_button(
                label="📄 Descargar Reporte Médico (PDF)",
                data=pdf_bytes,
                file_name=f"reporte_novarcel_{datetime.now().strftime('%Y%m%d')}.pdf",
                mime="application/pdf"
            )
            
        else:
            st.warning("El archivo no contiene variantes válidas.")

# --- 7. MODO BUSCAR GEN ---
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

# --- 8. VISOR IGV (INTERACTIVO) ---
st.markdown("---")
st.subheader("🧬 Visor Genómico (IGV.js)")
st.markdown("Escribe el nombre de un gen para visualizarlo en el genoma (ej. DMD, BRCA1, APOE).")

gen_visor = st.text_input("Buscar gen en el visor:", "DMD").upper()

igv_html = f"""
<div id="igv-container" style="height: 400px; border: 1px solid #ccc;"></div>
<script src="https://cdn.jsdelivr.net/npm/igv@3.0.8/dist/igv.min.js"></script>
<script>
    var options = {{
        genome: "hg38",
        locus: "{gen_visor}",
        showNavigation: true,
        showRuler: true
    }};
    var igvDiv = document.getElementById("igv-container");
    igv.createBrowser(igvDiv, options);
</script>
"""
components.html(igv_html, height=450)

st.markdown("---")
st.caption("Creado por Marcelo Zumarraga - Ecuador")
