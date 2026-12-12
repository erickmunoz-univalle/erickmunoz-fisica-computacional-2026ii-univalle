# ==============================================================================
# Módulo: lectura_sgc.py
# Asignatura: Física Computacional (106018C) - Proyecto 2
# Descripción: Lee y procesa los registros sísmicos (acelerogramas en formato .anc)
#              de la Red Nacional de Acelerógrafos del Servicio Geológico Colombiano
#              (SGC) correspondientes al evento SGC2026pqqmro. Extrae el intervalo
#              de muestreo y convierte las aceleraciones de cm/s^2 a m/s^2.
# Autor: Erick Alexander Muñoz Orozco
# Fecha: 11/12/2026
# ==============================================================================

import os
import glob
import numpy as np


# ------------------------------------------------------------------------------
# 1. Lectura de un registro individual del SGC (.anc)
# ------------------------------------------------------------------------------
def leer_estacion(ruta_archivo):
    """
    Lee un archivo .anc del SGC con tres componentes (EW, VER, NS) y convierte
    las aceleraciones al Sistema Internacional (m/s^2).

    Entradas:
        ruta_archivo (str): Ruta completa o relativa al archivo .anc.

    Salidas:
        dict: Diccionario con las claves:
              - 'codigo' (str): Código identificador de la estación (ej. 'TRUJ').
              - 'dt' (float): Intervalo de muestreo temporal [s].
              - 'tiempo' (np.ndarray): Vector de tiempos de la señal [s].
              - 'ew', 'ver', 'ns' (np.ndarray): Aceleraciones Este-Oeste,
                Vertical y Norte-Sur en [m/s^2].
    """
    dt = None
    filas_datos = []
    leyendo_datos = False
    # Extrae el código de estación desde el nombre estándar SGC2026pqqmro_<COD>_10.anc
    codigo = os.path.basename(ruta_archivo).split('_')[1]

    with open(ruta_archivo, 'r', encoding='utf-8', errors='ignore') as f:
        for linea in f:
            if 'INTERVALO DE MUESTREO' in linea:
                dt = float(linea.split(':')[1].strip())
            elif 'EW' in linea and 'VER' in linea and 'NS' in linea:
                # Marca el fin del encabezado e inicio de la tabla numérica
                leyendo_datos = True
            elif leyendo_datos:
                partes = linea.split()
                if len(partes) == 3:
                    try:
                        filas_datos.append([float(partes[0]), float(partes[1]), float(partes[2])])
                    except ValueError:
                        continue

    # Conversión de cm/s^2 (unidades del archivo SGC) a m/s^2
    datos_ms2 = np.array(filas_datos, dtype=np.float64) / 100.0
    tiempo = np.arange(len(datos_ms2)) * dt

    return {
        'codigo': codigo,
        'dt': dt,
        'tiempo': tiempo,
        'ew': datos_ms2[:, 0],
        'ver': datos_ms2[:, 1],
        'ns': datos_ms2[:, 2]
    }


# ------------------------------------------------------------------------------
# 2. Carga masiva de todas las estaciones disponibles en un directorio
# ------------------------------------------------------------------------------
def cargar_todas_las_estaciones(carpeta='datos', patron='SGC2026pqqmro_*_10.anc'):
    """
    Busca y carga todos los acelerogramas del SGC que coincidan con el patrón
    en la carpeta especificada.

    Entradas:
        carpeta (str): Directorio donde se alojan los archivos .anc.
        patron (str): Patrón comodín (glob) para filtrar los archivos del evento.

    Salidas:
        dict: Diccionario indexado por código de estación ('TRUJ', etc.), donde
              cada valor es el diccionario retornado por leer_estacion().
    """
    ruta_busqueda = os.path.join(carpeta, patron)
    archivos = sorted(glob.glob(ruta_busqueda))

    if not archivos:
        raise FileNotFoundError(f"No se encontraron archivos en: {ruta_busqueda}")

    estaciones = {}
    for ruta in archivos:
        est = leer_estacion(ruta)
        estaciones[est['codigo']] = est

    return estaciones
