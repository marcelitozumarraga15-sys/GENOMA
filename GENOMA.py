import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import io
import time
from datetime import datetime

# --- 1. CONFIGURACIÓN DE LA PÁGINA ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")

st.title("🧬 NOVARCEL GENOMA")
st.markdown("### Plataforma de Análisis e Interpretación de Variantes Genéticas")
st.markdown("---")

# --- 2. FUNCIÓN PARA CONSULTAR CLINVAR (REAL) ---
def consultar_clinvar(cromosoma, posicion):
    """Consulta la API de ClinVar para ver si hay reportes en esa posición."""
    # Limpiamos el nombre del cromosoma (ej. 'chr1' -> '1')
    crom = cromosoma.replace("chr", "")
    
    # Buscamos en ClinVar la posición exacta
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{crom}[chr] AND {posicion}[chrpos]",
        "retmode": "json",
        "tool": "NovarcelGenoma",
        "email": "tu_email@ejemplo.com" # CAMBIA ESTO POR TU CORREO
    }
    try:
        r = requests.get(url, params=params, timeout=5)
        data = r.json()
        count = int(data['esearchresult']['count'])
        return count
    except:
        return "Error"

# --- 3. BARRA LATERAL (CONTROLES) ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio("Selecciona el modo:", ["🔍 Buscar Gen (NCBI)", "📂 Analizar Archivo VCF (REAL)"])

# --- 4. MODO 1: BUSCAR GEN ---
if modo == "🔍 Buscar Gen (NCBI)":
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
                    st.error(f"Error de conexión: {e}")

# --- 5. MODO 2: ANALIZAR VCF REAL ---
elif modo == "📂 Analizar Archivo VCF (REAL)":
    st.subheader("Análisis de Archivo VCF Real")
    st.info("Sube un archivo .vcf. El software leerá las mutaciones y consultará su estado real en ClinVar.")
    
    uploaded_file = st.file_uploader("Elige un archivo VCF", type=["vcf", "txt"])
    
    if uploaded_file is not None:
        st.success("Archivo cargado. Procesando mutaciones...")
        
        # Leemos el archivo VCF línea por línea
        variantes = []
        for line in uploaded_file:
            line = line.decode("utf-8")
            # Ignoramos los encabezados (que empiezan con #)
            if not line.startswith("#"):
                parts = line.strip().split("\t")
                if len(parts) >= 5:
                    cromosoma = parts[0]
                    posicion = parts[1]
                    ref = parts[3]
                    alt = parts[4]
                    variantes.append({
                        "Cromosoma": cromosoma,
                        "Posición": posicion,
                        "Ref": ref,
                        "Alt": alt
                    })
        
        if len(variantes) > 0:
            st.write(f"Se encontraron **{len(variantes)}** variantes en tu archivo. Analizando las primeras 10 para no saturar la red...")
            
            # Creamos una tabla para mostrar los resultados
            resultados = []
            # Analizamos solo las primeras 10 variantes para que sea rápido
            for v in variantes[:10]: 
                with st.spinner(f"Consultando ClinVar para {v['Cromosoma']}:{v['Posición']}..."):
                    reportes = consultar_clinvar(v['Cromosoma'], v['Posición'])
                    time.sleep(0.5) # Pequeña pausa para no saturar el NCBI
                    
                    resultados.append({
                        "Cromosoma": v['Cromosoma'],
                        "Posición": v['Posición'],
                        "Cambio (Ref>Alt)": f"{v['Ref']} > {v['Alt']}",
                        "Reportes en ClinVar": reportes
                    })
            
            df = pd.DataFrame(resultados)
            st.dataframe(df, use_container_width=True)
            
            # Reporte descargable
            csv = df.to_csv(index=False).encode('utf-8')
            st.download_button("📄 Descargar Reporte Real (CSV)", csv, file_name="reporte_vcf_real.csv")
            
        else:
            st.warning("No se encontraron variantes en el archivo. Asegúrate de que sea un VCF válido.")

# --- 6. VISOR GENÓMICO (IGV.js) ---
st.markdown("---")
st.subheader("🧬 Visor Genómico Interactivo (IGV.js)")
igv_html = """
<div id="igv-container" style="height: 400px; border: 1px solid #ccc;"></div>
<script src="https://cdn.jsdelivr.net/npm/igv@3.0.8/dist/igv.min.js"></script>
<script>
    var options = { genome: "hg38", locus: "DMD", showNavigation: true };
    var igvDiv = document.getElementById("igv-container");
    igv.createBrowser(igvDiv, options);
</script>
"""
components.html(igv_html, height=450)

st.markdown("---")
st.caption("Creado por Marcelo Zumarraga - Ecuador")
