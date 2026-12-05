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

/* Barra lateral de parámetros */
[data-testid="stSidebar"] {
    background-color: #374151 !important;
}

/* Títulos y textos de la barra lateral */
[data-testid="stSidebar"] h1,
[data-testid="stSidebar"] h2,
[data-testid="stSidebar"] h3,
[data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p,
[data-testid="stSidebar"] [data-testid="stWidgetLabel"] p,
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] p {
    color: #F9FAFB !important;
}

/* Recuadros de indicadores numéricos */
div[data-testid="stMetric"] {
    background-color: #374151 !important;
    border: 1px solid #4B5563 !important;
    padding: 16px;
    border-radius: 14px;
}

/* Textos dentro de los indicadores */
div[data-testid="stMetric"] [data-testid="stMetricLabel"],
div[data-testid="stMetric"] [data-testid="stMetricLabel"] *,
div[data-testid="stMetric"] [data-testid="stMetricValue"],
div[data-testid="stMetric"] [data-testid="stMetricValue"] * {
    color: #F9FAFB !important;
}

/* Botones de la barra lateral */
[data-testid="stSidebar"] .stButton button {
    background-color: #FFFFFF !important;
    border: 1px solid #D1D5DB !important;
    border-radius: 10px !important;
}

/* Texto oscuro dentro de los botones */
[data-testid="stSidebar"] .stButton button p,
[data-testid="stSidebar"] .stButton button span {
    color: #374151 !important;
    font-weight: 600 !important;
}

/* Efecto al pasar el ratón */
[data-testid="stSidebar"] .stButton button:hover {
    background-color: #E5E7EB !important;
    border-color: #9CA3AF !important;
}
</style>
''', unsafe_allow_html=True)
