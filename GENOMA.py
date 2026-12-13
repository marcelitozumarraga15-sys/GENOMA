import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import io
from datetime import datetime

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.title("🧬 NOVARCEL GENOMA")
st.markdown("### Plataforma de Análisis e Interpretación de Variantes Genéticas")
st.markdown("---")

# --- 2. FUNCIÓN REAL PARA CONSULTAR CLINVAR POR POSICIÓN ---
def consultar_clinvar_real(cromosoma, posicion):
    # Limpiamos el "chr" del cromosoma
    crom = cromosoma.replace("chr", "")
    
    # Hacemos la consulta a ClinVar usando el formato que sí entiende
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{crom}[chr] AND {posicion}[chrpos]",
        "retmode": "xml",
        "tool": "NovarcelGenoma",
        "email": "tu_email@ejemplo.com" # <-- CAMBIA ESTO POR TU CORREO REAL
    }
    try:
        r = requests.get(url, params=params, timeout=10)
        root = ET.fromstring(r.content)
        count_node = root.find(".//Count")
        return int(count_node.text) if count_node is not None else 0
    except:
        return "Error de red"

# --- 3. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio("Selecciona el modo:", ["📂 Analizar Archivo VCF (REAL)", "🔍 Buscar Gen (NCBI)"])

# --- 4. MODO VCF ---
if modo == "📂 Analizar Archivo VCF (REAL)":
    st.subheader("Análisis de Archivo VCF Real")
    st.info("Sube un archivo .vcf. El software leerá las mutaciones y consultará su estado real en ClinVar.")
    
    uploaded_file = st.file_uploader("Elige un archivo VCF", type=["vcf", "txt"])
    
    if uploaded_file is not None:
        st.success("Archivo cargado. Procesando mutaciones...")
        
        # Leer el archivo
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
            st.write(f"Se encontraron **{len(variantes)}** variantes en tu archivo.")
            
            resultados = []
            for v in variantes: # Analizamos todas las que haya en tu archivo de prueba
                with st.spinner(f"Consultando ClinVar para {v['Cromosoma']}:{v['Posición']}..."):
                    reportes = consultar_clinvar_real(v['Cromosoma'], v['Posición'])
                    
                    resultados.append({
                        "Cromosoma": v['Cromosoma'],
                        "Posición": v['Posición'],
                        "Cambio": f"{v['Ref']} > {v['Alt']}",
                        "Reportes Clínicos": reportes
                    })
            
            df = pd.DataFrame(resultados)
            st.dataframe(df, use_container_width=True)
            
            # Descargar CSV
            csv = df.to_csv(index=False).encode('utf-8')
            st.download_button("📄 Descargar Reporte Real (CSV)", csv, file_name="reporte_vcf_real.csv")
            
        else:
            st.warning("No se encontraron variantes. Asegúrate de que sea un VCF válido.")

# --- 5. MODO BUSCAR GEN ---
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
                    st.error(f"Error de conexión: {e}")

# --- 6. VISOR IGV ---
st.markdown("---")
st.subheader("🧬 Visor Genómico (IGV.js)")
st.markdown("Escribe el nombre de un gen para visualizarlo en el genoma (ej. DMD, BRCA1, APOE).")

# Input para que el usuario busque en el visor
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
