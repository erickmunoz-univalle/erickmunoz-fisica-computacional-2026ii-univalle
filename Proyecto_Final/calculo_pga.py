# ==============================================================================
# Módulo: calculo_pga.py
# Asignatura: Física Computacional (106018C) - Proyecto 2
# Descripción: Calcula la aceleración máxima del suelo (PGA, Peak Ground
#              Acceleration) mediante búsqueda secuencial propia sobre las series
#              temporales de cada estación e identifica la componente horizontal
#              crítica (EW o NS) para la excitación estructural.
# Autor: Erick Alexander Muñoz Orozco
# Fecha: 11/12/2026
# ==============================================================================


# ------------------------------------------------------------------------------
# 1. Búsqueda propia del máximo absoluto en una serie temporal
# ------------------------------------------------------------------------------
def buscar_maximo_abs(serie):
    """
    Recorre secuencialmente una serie de datos y devuelve su valor máximo
    absoluto (PGA) sin delegar el núcleo a funciones de biblioteca.

    Entradas:
        serie (iterable de float): Serie temporal de aceleraciones [m/s^2].

    Salidas:
        float: Valor máximo absoluto max(|a(t)|) [m/s^2].
    """
    max_val = 0.0
    for valor in serie:
        val_abs = abs(valor)
        if val_abs > max_val:
            max_val = val_abs
    return max_val


# ------------------------------------------------------------------------------
# 2. Cálculo de PGA por componente e identificación de componente crítica
# ------------------------------------------------------------------------------
def calcular_pga_estacion(estacion):
    """
    Calcula el PGA de las tres componentes (EW, VER, NS) de una estación y
    selecciona la componente horizontal de mayor amplitud para excitar los
    modelos de edificios de cortante.

    Entradas:
        estacion (dict): Diccionario de estación generado por leer_estacion()
                         con las series 'ew', 'ver' y 'ns' en [m/s^2].

    Salidas:
        dict: Diccionario con:
              - 'pga_ew', 'pga_ver', 'pga_ns' (float): PGA por componente [m/s^2].
              - 'pga_hor_max' (float): Mayor PGA entre EW y NS [m/s^2].
              - 'comp_critica' (str): Etiqueta de la componente crítica ('EW' o 'NS').
              - 'acel_critica' (np.ndarray): Serie temporal de aceleración crítica [m/s^2].
    """
    pga_ew = buscar_maximo_abs(estacion['ew'])
    pga_ver = buscar_maximo_abs(estacion['ver'])
    pga_ns = buscar_maximo_abs(estacion['ns'])

    # Selección de la componente horizontal dominante (criterio del enunciado)
    if pga_ew >= pga_ns:
        pga_hor_max = pga_ew
        comp_critica = 'EW'
        acel_critica = estacion['ew']
    else:
        pga_hor_max = pga_ns
        comp_critica = 'NS'
        acel_critica = estacion['ns']

    return {
        'pga_ew': pga_ew,
        'pga_ver': pga_ver,
        'pga_ns': pga_ns,
        'pga_hor_max': pga_hor_max,
        'comp_critica': comp_critica,
        'acel_critica': acel_critica
    }


# ------------------------------------------------------------------------------
# 3. Evaluación de PGA sobre el conjunto completo de estaciones
# ------------------------------------------------------------------------------
def calcular_pga_todas(estaciones):
    """
    Aplica el cálculo de PGA a todas las estaciones cargadas.

    Entradas:
        estaciones (dict): Diccionario de estaciones indexado por código.

    Salidas:
        dict: Diccionario indexado por código de estación con los resultados
              de calcular_pga_estacion().
    """
    resultados_pga = {}
    for codigo, datos_est in estaciones.items():
        resultados_pga[codigo] = calcular_pga_estacion(datos_est)
    return resultados_pga
