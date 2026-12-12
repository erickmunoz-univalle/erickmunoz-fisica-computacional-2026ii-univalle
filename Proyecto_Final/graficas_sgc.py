# ==============================================================================
# Módulo: graficas_sgc.py
# Asignatura: Física Computacional (106018C) - Proyecto 2
# Descripción: Genera las visualizaciones de los registros sísmicos del SGC
#              (evento SGC2026pqqmro), incluyendo gráficos detallados de las
#              tres componentes (EW, VER, NS) para una estación individual y
#              mosaicos comparativos de la componente horizontal crítica de las
#              ocho estaciones registradas.
# Autor: Erick Alexander Muñoz Orozco
# Fecha: 11/12/2026
# ==============================================================================

import matplotlib.pyplot as plt


# ------------------------------------------------------------------------------
# 1. Visualización individual de las tres componentes (EW, VER, NS)
# ------------------------------------------------------------------------------
def graficar_tres_componentes(estacion, pga_info=None, archivo_salida=None):
    """
    Grafica en tres paneles apilados las series temporales de aceleración (EW,
    VER y NS) de una estación sísmica, anotando opcionalmente el PGA de cada
    componente y exportando la figura en alta resolución.

    Entradas:
        estacion (dict): Diccionario de estación generado por leer_estacion()
                         con claves 'codigo', 'tiempo', 'ew', 'ver' y 'ns'.
        pga_info (dict, opcional): Resultados de calcular_pga_estacion() para
                                   mostrar los valores de PGA en los subtítulos.
        archivo_salida (str, opcional): Ruta de archivo para guardar la figura
                                        (ej. 'figuras/acelerograma_TRUJ.png').
    """
    fig, axs = plt.subplots(3, 1, figsize=(10, 7), sharex=True)
    t = estacion['tiempo']
    cod = estacion['codigo']

    # Título general y subtítulos por componente
    fig.suptitle(f"Acelerograma Estación {cod}", fontsize=13, fontweight='bold')

    titulo_ew = f"EW (PGA: {pga_info['pga_ew']:.4f} m/s²)" if pga_info else "EW"
    titulo_ver = f"VER (PGA: {pga_info['pga_ver']:.4f} m/s²)" if pga_info else "VER"
    titulo_ns = f"NS (PGA: {pga_info['pga_ns']:.4f} m/s²)" if pga_info else "NS"

    axs[0].plot(t, estacion['ew'], color='tab:blue', linewidth=0.6)
    axs[0].set_ylabel('Acel. [m/s²]')
    axs[0].set_title(titulo_ew, fontsize=10)
    axs[0].grid(True, linestyle='--', alpha=0.5)

    axs[1].plot(t, estacion['ver'], color='tab:green', linewidth=0.6)
    axs[1].set_ylabel('Acel. [m/s²]')
    axs[1].set_title(titulo_ver, fontsize=10)
    axs[1].grid(True, linestyle='--', alpha=0.5)

    axs[2].plot(t, estacion['ns'], color='tab:red', linewidth=0.6)
    axs[2].set_ylabel('Acel. [m/s²]')
    axs[2].set_title(titulo_ns, fontsize=10)
    axs[2].set_xlabel('Tiempo [s]')
    axs[2].grid(True, linestyle='--', alpha=0.5)

    plt.tight_layout()
    if archivo_salida:
        plt.savefig(archivo_salida, dpi=300, bbox_inches='tight')
    plt.show()


# ------------------------------------------------------------------------------
# 2. Cuadrícula comparativa (4x2) de las 8 estaciones registradas
# ------------------------------------------------------------------------------
def graficar_todas_las_estaciones(estaciones, resultados_pga, archivo_salida=None):
    """
    Genera una cuadrícula de 4x2 con la componente horizontal de mayor PGA
    (EW o NS) de cada una de las ocho estaciones del evento.

    Entradas:
        estaciones (dict): Diccionario de estaciones indexado por código.
        resultados_pga (dict): Diccionario de resultados generado por
                               calcular_pga_todas().
        archivo_salida (str, opcional): Ruta de archivo para guardar la figura.
    """
    codigos = sorted(estaciones.keys())
    fig, axs = plt.subplots(4, 2, figsize=(12, 10))
    axs = axs.flatten()

    for idx, cod in enumerate(codigos):
        est = estaciones[cod]
        pga = resultados_pga[cod]

        axs[idx].plot(est['tiempo'], pga['acel_critica'], color='black', linewidth=0.5)
        axs[idx].set_title(f"{cod} ({pga['comp_critica']}) - PGA: {pga['pga_hor_max']:.4f} m/s²", fontsize=9)
        axs[idx].set_ylabel('Acel. [m/s²]', fontsize=8)
        # Mostrar etiqueta del eje temporal únicamente en la fila inferior de la cuadrícula
        if idx >= 6:
            axs[idx].set_xlabel('Tiempo [s]', fontsize=8)
        axs[idx].grid(True, linestyle='--', alpha=0.4)

    plt.tight_layout()
    if archivo_salida:
        plt.savefig(archivo_salida, dpi=300, bbox_inches='tight')
    plt.show()
