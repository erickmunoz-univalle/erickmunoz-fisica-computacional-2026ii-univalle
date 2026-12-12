# Figuras del Análisis Sísmico (`SGC2026pqqmro`)

Gráficas generadas a partir de los registros acelerográficos del Servicio Geológico Colombiano (SGC) y las simulaciones dinámicas (RK4 + FFT) para la estación **Trujillo (`CTRUJ`)**:

* **`fig_trujillo_3comp.png`**: Acelerogramas de las tres componentes (`EW`, `VER`, `NS`) en la estación Trujillo (`CTRUJ`) con sus respectivos valores de PGA.
* **`fig_8_estaciones_pga.png`**: Comparativa de la componente horizontal crítica (mayor PGA) en las 8 estaciones registradas del evento sísmico.
* **`fig_espectro_resonancia.png`**: Espectro de Fourier del sismo en Trujillo frente a las frecuencias fundamentales ($f_1$) de los edificios de $N = 3, 5$ y $10$ pisos, junto con la respuesta espectral en sus azoteas.
* **`fig_respuesta_edificios.png`**: Historia temporal del desplazamiento relativo en la azotea y perfiles de desplazamiento máximo por piso ($N = 3, 5$ y $10$).
* **`fig_convergencia_rk4.png`**: Estudio de convergencia temporal (escala log-log) del integrador Runge-Kutta de 4.º orden (RK4) para el edificio de $N = 10$ pisos.
