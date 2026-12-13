%%writefile app.py
import streamlit as st
import requests
import xml.etree.ElementTree as ET

st.set_page_config(page_title="GenomaClinic", page_icon="🧬")
st.title("🧬 GenomaClinic")
st.write("Busca mutaciones reportadas en la base de datos ClinVar (NCBI)")

gen = st.text_input("Ingresa un gen (ej. DMD, APOE):", "").strip().upper()

if st.button("Analizar Gen"):
    if not gen:
        st.warning("Por favor, ingresa un nombre de gen válido.")
    else:
        with st.spinner("Conectando con el NCBI..."):
            url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            params = {
                "db": "clinvar",
                "term": f"{gen}[gene]",
                "retmax": 100,
                "retmode": "xml",
                "tool": "GenomaClinic",
                "email": "tu_email@ejemplo.com",  # <-- cámbialo
            }
            try:
                r = requests.get(url, params=params, timeout=15)
                r.raise_for_status()

                root = ET.fromstring(r.content)
                count_node = root.find(".//Count")
                count = int(count_node.text) if count_node is not None else 0

                if count > 0:
                    st.success(f"¡Éxito! Se encontraron {count} registros clínicos para el gen {gen}.")
                    ids = [e.text for e in root.findall(".//IdList/Id")]
                    if ids:
                        st.caption("Primeros IDs de ClinVar: " + ", ".join(ids[:10]))
                else:
                    st.warning(f"No se encontraron registros para {gen}.")
            except requests.exceptions.HTTPError as e:
                st.error(f"Error HTTP de NCBI: {e.response.status_code}")
            except requests.exceptions.RequestException as e:
                st.error(f"Error de conexión: {e}")
            except ET.ParseError as e:
                st.error(f"Error al parsear la respuesta XML: {e}")
            except Exception as e:
                st.error(f"Error inesperado: {e}")