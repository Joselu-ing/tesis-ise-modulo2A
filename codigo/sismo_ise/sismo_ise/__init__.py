# -*- coding: utf-8 -*-
"""
sismo_ise — Evaluación sísmica de edificios aporticados de concreto armado con OpenSeesPy:
modelo 3D y Norma E.030 (etapa 1); interacción suelo–estructura, pushover y desempeño (etapa 2); verificación de zapatas (etapa 3).
Desarrollado para la tesis «Influencia de la interacción suelo–estructura en el desempeño sísmico del Pabellón de
Aulas Módulo 2A EPIC-UNSCH al añadir un nivel» (J. L. Gomez Huamani, UNSCH).
"""
__version__ = "1.0.0"
from . import entrada, modelo3d, e030, nolineal, modelo2d, desempeno, zapatas
