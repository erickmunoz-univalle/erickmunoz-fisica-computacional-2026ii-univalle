
def buscar_maximo_abs(serie):
    """
    Recorre manualmente una serie de datos y devuelve el valor máximo absoluto (PGA).
    Implementación propia para cumplir con la rúbrica del proyecto.
    """
    max_val = 0.0
    for valor in serie:
        val_abs = abs(valor)
        if val_abs > max_val:
            max_val = val_abs
    return max_val

def calcular_pga_estacion(estacion):
    """
    Calcula el PGA (en m/s^2) de las tres componentes (EW, VER, NS) de una estación
    e identifica la componente horizontal crítica (la de mayor PGA).
    """
    pga_ew = buscar_maximo_abs(estacion['ew'])
    pga_ver = buscar_maximo_abs(estacion['ver'])
    pga_ns = buscar_maximo_abs(estacion['ns'])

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

def calcular_pga_todas(estaciones):
    """
    Calcula y agrega los resultados de PGA a todas las estaciones cargadas.
    """
    resultados_pga = {}
    for codigo, datos_est in estaciones.items():
        resultados_pga[codigo] = calcular_pga_estacion(datos_est)
    return resultados_pga
