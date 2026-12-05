"""Aplicación web editable de Biofísica · Universidad de Santiago de Compostela.

Estructura:
  01 problema -> 02 modelo -> 03 laboratorio -> 04 experimentos
  -> 05 analogía de imagen molecular -> 06 discusión, referencias.

Modelos físicos: modelo.py. Gráficas: graficos.py.
"""
from __future__ import annotations
import io
import numpy as np
import pandas as pd
import streamlit as st
from scipy.ndimage import gaussian_filter
from modelo import (simular, perfil_estacionario_analitico,
                    porcentaje_volumen_superior_umbral, perfil_en_2d)
from graficos import (mapa_concentracion, animacion_concentracion,
                      perfiles_tiempo, curvas_temporales, comparar_perfiles,
                      figura_imagenes, histograma_montecarlo)

st.set_page_config(page_title='Biofísica · Difusión tumoral', page_icon='🧫',
                   layout='wide', initial_sidebar_state='expanded')

# ---------- Estilo general (editable) ----------
st.markdown('''
<style>
  .block-container {padding-top:1.35rem; padding-bottom:3rem; max-width:1380px}
  h1,h2,h3 {letter-spacing:-.025em}
  h1 {font-size:2.25rem !important; line-height:1.17 !important}
  [data-testid="stSidebar"] {background-color:#F2F6FA}
  .hero {background:linear-gradient(105deg,#0E2940,#126878);
         border-radius:18px; padding:30px 34px; color:white; margin-bottom:20px}
  .hero h1 {color:white !important;margin:0.25rem 0 .8rem 0 !important}
  .hero p {color:#CEE8EE;font-size:1.04rem;margin-bottom:0}
  .eyebrow {letter-spacing:0.12em;text-transform:uppercase;color:#8BDFD6;
            font-weight:800;font-size:.79rem}
  .mini {color:#577186;font-size:.9rem}
  div[data-testid="stMetric"] {background:#F4F8FA; border:1px solid #DCE6EC;
      padding:16px; border-radius:14px}
  div[data-testid="stMetricLabel"]{color:#486275}
  .stTabs [data-baseweb="tab"] {font-weight:700; padding-left:10px; padding-right:10px}
  a {color:#087A87}
</style>
''', unsafe_allow_html=True)

# ---------- Estado y parámetros ----------
if 'D' not in st.session_state: st.session_state.D = 8.5
if 'k' not in st.session_state: st.session_state.k = 0.036
if 'R' not in st.session_state: st.session_state.R = 400
if 'horizonte' not in st.session_state: st.session_state.horizonte = 120


def restaurar():
    st.session_state.D = 8.5
    st.session_state.k = 0.036
    st.session_state.R = 400
    st.session_state.horizonte = 120

with st.sidebar:
    st.markdown('### ⚙️ Parámetros del tejido')
    st.caption('Cambia los valores y observa cómo responde el mismo modelo biofísico.')
    D = st.slider('Difusión D (µm²/s)', 0.5, 30.0, step=0.5, key='D',
                  help='Movilidad efectiva de la sustancia en el tejido.')
    
    k = st.slider(
        'Captación k (s⁻¹)',
        min_value=0.0,
        max_value=0.010,
        value=0.001,
        step=0.0001,
        key='captacion_k',
        format='%.4f',
        help=(
            "Constante que representa la velocidad de retirada del fármaco libre "
            "debido a procesos como la captación celular o la degradación. "
            "Cuanto mayor es k, más rápidamente disminuye la concentración libre "
            "y menor es su penetración característica en el tejido. "
            "Si k = 0, únicamente actúa la difusión. "
            "Unidad: s⁻¹."))


    R = st.slider('Radio R (µm)', 100, 600, step=25, key='R',
                  help='Radio del esferoide esférico idealizado.')
    horizonte = st.slider('Duración total (min)', 15, 480, step=15,
                          key='horizonte')
    st.button('↺ Restaurar valores iniciales', on_click=restaurar, use_container_width=True)
    st.divider()
    ell = np.inf if k==0 else np.sqrt(D/k)
    phi = 0 if k==0 else R/ell
    st.markdown('**Escalas físicas**')
    st.write(f'Longitud característica: **{"∞ - no existe una escala finita de penetración asociada a la captación (k = 0)" if k==0 else f"{ell:.1f} µm"}**')
    st.write(f'Parámetro adimensional: **φ = {phi:.2f}**')
    
@st.cache_data(show_spinner=False, max_entries=28)
def calcular(D, k, R, duracion_min, n=160):
    return simular(D, k, R, np.linspace(0, duracion_min*60, 101), n=n)
