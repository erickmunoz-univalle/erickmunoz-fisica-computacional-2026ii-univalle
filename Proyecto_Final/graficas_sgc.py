import matplotlib.pyplot as plt

def graficar_tres_componentes(estacion, pga_info=None, archivo_salida=None):
    """
    Grafica las tres componentes (EW, VER y NS) de una estación específica
    con un título general y subtítulos uniformes en cada panel.
    """
    fig, axs = plt.subplots(3, 1, figsize=(10, 7), sharex=True)
    t = estacion['tiempo']
    cod = estacion['codigo']

    # Título general de toda la figura
    fig.suptitle(f"Acelerograma Estación {cod}", fontsize=13, fontweight='bold')

    # Subtítulos uniformes para los 3 paneles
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

def graficar_todas_las_estaciones(estaciones, resultados_pga, archivo_salida=None):
    """
    Genera una cuadrícula de 4x2 con la componente horizontal de mayor PGA
    de cada una de las 8 estaciones.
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
        if idx >= 6:
            axs[idx].set_xlabel('Tiempo [s]', fontsize=8)
        axs[idx].grid(True, linestyle='--', alpha=0.4)

    plt.tight_layout()
    if archivo_salida:
        plt.savefig(archivo_salida, dpi=300, bbox_inches='tight')
    plt.show()
