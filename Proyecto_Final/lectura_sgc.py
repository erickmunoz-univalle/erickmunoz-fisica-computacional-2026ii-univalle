import os
import glob
import numpy as np

def leer_estacion(ruta_archivo):
    """Lee un archivo .anc del SGC en 3 columnas (EW, VER, NS) y convierte a m/s^2."""
    dt = None
    filas_datos = []
    leyendo_datos = False
    codigo = os.path.basename(ruta_archivo).split('_')[1]

    with open(ruta_archivo, 'r', encoding='utf-8', errors='ignore') as f:
        for linea in f:
            if 'INTERVALO DE MUESTREO' in linea:
                dt = float(linea.split(':')[1].strip())
            elif 'EW' in linea and 'VER' in linea and 'NS' in linea:
                leyendo_datos = True
            elif leyendo_datos:
                partes = linea.split()
                if len(partes) == 3:
                    try:
                        filas_datos.append([float(partes[0]), float(partes[1]), float(partes[2])])
                    except ValueError:
                        continue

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

def cargar_todas_las_estaciones(carpeta='datos', patron='SGC2026pqqmro_*_10.anc'):
    """Carga todas las estaciones de la carpeta en un diccionario."""
    ruta_busqueda = os.path.join(carpeta, patron)
    archivos = sorted(glob.glob(ruta_busqueda))

    if not archivos:
        raise FileNotFoundError(f"No se encontraron archivos en: {ruta_busqueda}")

    estaciones = {}
    for ruta in archivos:
        est = leer_estacion(ruta)
        estaciones[est['codigo']] = est

    return estaciones
