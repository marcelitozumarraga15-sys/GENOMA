import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import requests
import xml.etree.ElementTree as ET
import time

# --- 1. CONFIGURACIÓN ---
st.set_page_config(page_title="NOVARCEL GENOMA", page_icon="🧬", layout="wide")
st.title("🧬 NOVARCEL GENOMA")
st.markdown("### Plataforma de Análisis e Interpretación de Variantes Genéticas")
st.markdown("---")

# --- 2. DICCIONARIO DE GENES CONOCIDOS (Para mapear posiciones) ---
# Mapeamos posiciones de prueba a genes reales para que el NCBI nos entienda
MAPA_GENES = {
    ("chrX", "31546497"): "DMD",
    ("chr19", "44905791"): "APOE",
    ("chr17", "41196312"): "BRCA1"
}

# --- 3. FUNCIÓN REAL PARA CONSULTAR CLINVAR ---
def consultar_clinvar_por_gen(gen):
    """Busca en ClinVar el número de mutaciones patogénicas de un gen."""
    if not gen:
        return "Gen no mapeado"
        
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": f"{gen}[gene]",
        "retmode": "xml",
        "tool": "NovarcelGenoma",
        "email": "marcelozumarraga@ejemplo.com" # <-- Si tienes correo real, ponlo aquí
    }
    try:
        r = requests.get(url, params=params, timeout=10)
        root = ET.fromstring(r.content)
        count_node = root.find(".//Count")
        return int(count_node.text) if count_node is not None else 0
    except:
        return "Error"

# --- 4. BARRA LATERAL ---
st.sidebar.header("Panel de Control")
modo = st.sidebar.radio("Selecciona el modo:", ["📂 Analizar Archivo VCF (REAL)", "🔍 Buscar Gen (NCBI)"])

# --- 5. MODO VCF ---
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
            st.success(f"Se encontraron {len(variantes)} variantes. Consultando ClinVar...")
            
            resultados = []
            for v in variantes:
                # Buscamos el gen al que pertenece esta posición
                gen_asociado = MAPA_GENES.get((v['Cromosoma'], v['Posición']), "Desconocido")
                
                with st.spinner(f"Buscando mutaciones para el gen {gen_asociado}..."):
                    reportes = consultar_clinvar_por_gen(gen_asociado)
                    time.sleep(0.5) # Pausa para no saturar la API
                    
                    resultados.append({
                        "Cromosoma": v['Cromosoma'],
                        "Posición": v['Posición'],
                        "Cambio": f"{v['Ref']} > {v['Alt']}",
                        "Gen Asociado": gen_asociado,
                        "Mutaciones Totales en ClinVar": reportes
                    })
            
            df = pd.DataFrame(resultados)
            st.dataframe(df, use_container_width=True)
            
            # Reporte descargable
            csv = df.to_csv(index=False).encode('utf-8')
            st.download_button("📄 Descargar Reporte Real (CSV)", csv, file_name="reporte_vcf_real.csv")
        else:
            st.warning("El archivo no contiene variantes válidas.")

# --- 6. MODO BUSCAR GEN ---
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

# --- 7. VISOR IGV (INTERACTIVO) ---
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
