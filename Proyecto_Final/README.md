# Proyecto Final — Física Computacional (2026-II)
## Respuesta Sísmica de Edificios de Cortante (Evento `SGC2026pqqmro`)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/erickmunoz-univalle/erickmunoz-fisica-computacional-2026ii-univalle/blob/main/Proyecto_Final/Proyecto_Final_Sismo_SGC_colab.ipynb)

Implementación híbrida de computación científica en **Fortran 2008** y **Python 3** para simular la dinámica estructural de edificios de cortante de $N = 3, 5$ y $10$ pisos sometidos a excitación sísmica real. El sistema resuelve las ecuaciones acopladas de movimiento mediante el método **Runge-Kutta de 4.º orden (RK4)** y evalúa el fenómeno de resonancia estructural mediante **Transformada Rápida de Fourier (FFT Radix-2)** sobre los registros acelerográficos del **Servicio Geológico Colombiano (SGC)**, enfocándose en la estación **Trujillo (`CTRUJ`)**.

---

## Autores
* **Integrante 1:** Erick Alexander Muñoz Orozco
* **Integrante 2:** Joseph David Cáliz Marmolejo

---

## Estructura del Repositorio y Descripción de Archivos

```text
Proyecto_Final/
├── README.md                              # Documentación general del proyecto
├── Proyecto_Final_Sismo_SGC_colab.ipynb   # Notebook principal (compilación, simulación y análisis)
├── Informe_Proyecto_Final.pdf             # Reporte técnico completo del proyecto (formato artículo)
├── Informe_Proyecto_Final.txt             # Código fuente en LaTeX / texto plano del informe
├── edificio_mod.f90                       # Módulo Fortran: dinámica estructural, RK4 y TDMA
├── espectral_mod.f90                      # Módulo Fortran: FFT Radix-2 y espectro unilateral
├── lectura_sgc.py                         # Módulo Python: lectura y conversión de archivos .anc
├── calculo_pga.py                         # Módulo Python: cálculo propio de aceleración máxima (PGA)
├── graficas_sgc.py                        # Módulo Python: visualización de acelerogramas SGC
├── datos/                                 # Registros sísmicos .anc del SGC (8 estaciones)
└── figuras/                               # Gráficas de alta resolución generadas para el análisis
```

### Detalle de cada componente
1. **Núcleo Numérico en Fortran 2008 (Implementación propia):**
   * **`edificio_mod.f90`**: Contiene las subrutinas de cálculo intensivo compiladas hacia Python mediante `f2py`:
     * `multiplicar_K`: Producto matriz-vector tridiagonal $f_k = K u$ sin almacenar ceros ($O(N)$), con condición de base fija y azotea libre.
     * `calcular_energia`: Cálculo de la energía mecánica total del sistema ($E = \frac{1}{2}v^T M v + \frac{1}{2}u^T K u$).
     * `derivadas`: Evaluación del sistema de $2N$ EDOs de primer orden acopladas.
     * `simular_edificio`: Integración temporal **RK4** con interpolación lineal de la aceleración del suelo $a_g(t + \Delta t/2)$ en los pasos intermedios.
     * `resolver_estatico`: Solucionador directo del sistema tridiagonal $Ku = F$ mediante el **algoritmo de Thomas (TDMA)**.
   * **`espectral_mod.f90`**: Implementa el análisis en el dominio de la frecuencia desde cero:
     * `fft_radix2`: Transformada Rápida de Fourier recursiva (algoritmo de Cooley-Tukey Radix-2).
     * `calcular_espectro`: Remoción de componente DC (centrado de señal), *zero-padding* a potencia de 2 y cálculo del espectro unilateral de amplitudes.

2. **Módulos de Procesamiento y Visualización en Python 3:**
   * **`lectura_sgc.py`**: Lee los archivos `.anc` de las 8 estaciones del SGC, extrae el intervalo de muestreo ($\Delta t = 0.01\text{ s}$) y convierte las aceleraciones de $\text{cm/s}^2$ (gals) a $\text{m/s}^2$.
   * **`calculo_pga.py`**: Implementa un bucle propio (`buscar_maximo_abs`) para hallar la aceleración máxima del suelo (PGA) en las tres componentes (`EW`, `VER`, `NS`) y seleccionar automáticamente la componente horizontal crítica.
   * **`graficas_sgc.py`**: Genera los acelerogramas de 3 componentes para Trujillo (`CTRUJ`) y la cuadrícula comparativa de las 8 estaciones.

3. **Notebook, Datos y Documentación:**
   * **`Proyecto_Final_Sismo_SGC_colab.ipynb`**: Orquesta todo el flujo de trabajo: instalación del entorno, escritura y compilación de módulos Fortran, ejecución de simulaciones, pruebas automatizadas `PASS/FAIL`, exportación de resultados (`.npz`) y generación de gráficas.
   * **`Informe_Proyecto_Final.pdf` y `Informe_Proyecto_Final.txt`**: Documento técnico final (y su código fuente) con el planteamiento físico-matemático, metodología numérica, verificación, resultados y discusión.
   * **`datos/`**: Contiene los 8 registros acelerográficos `.anc` del evento `SGC2026pqqmro` (`ARMEC`, `CANSE`, `CBOCA`, `CIRS`, `CTRUJ`, `FLND`, `MAN1C`, `RIO2C`).
   * **`figuras/`**: Almacena las 5 figuras exportadas a 300 dpi usadas en el informe.

---

## Compilación y Ejecución

Este proyecto está diseñado para ejecutarse directamente en **Google Colab** (sin necesidad de instalar programas localmente):

1. Abre el notebook **`Proyecto_Final_Sismo_SGC_colab.ipynb`** haciendo clic en el botón **Open in Colab** al inicio de este README.
2. Verifica que los 8 archivos `.anc` de la carpeta `datos/` estén disponibles en la carpeta `datos/` del entorno de Colab.
3. En el menú superior selecciona **Entorno de ejecución → Ejecutar todas** (*Run all*).
   * El notebook instala automáticamente `gfortran`, `meson` y `ninja`.
   * Compila los módulos de Fortran hacia Python mediante `f2py`:
     ```bash
     python3 -m numpy.f2py -c -m edificio_lib edificio_mod.f90
     python3 -m numpy.f2py -c -m espectral_lib espectral_mod.f90
     ```
   * Ejecuta las simulaciones sísmicas, las 4 verificaciones (`PASS/FAIL`) y genera todas las gráficas.

---

## Pruebas de Verificación Automatizadas (`PASS / FAIL`)
El notebook incluye 4 pruebas de validación numérica y física con tolerancias estrictas:
1. **Frecuencias de oscilación libre (`PASS`):** Comparación de los picos espectrales de la FFT en Fortran frente a la fórmula analítica $\omega_j = 2\sqrt{k/m}\sin\left(\frac{(2j-1)\pi}{2(2N+1)}\right)$ (error relativo máximo: **$0.0111\%$** $< 0.05\%$).
2. **Equilibrio estático $Ku = F$ (`PASS`):** Convergencia del estado estacionario del integrador RK4 amortiguado hacia la solución exacta del algoritmo TDMA en Fortran (error relativo: **$5.74 \times 10^{-16}$** $< 10^{-7}$).
3. **Validación de PGA frente al SGC (`PASS`):** Contraste de las aceleraciones máximas calculadas contra los valores oficiales reportados por el SGC en las 8 estaciones (error máximo: **$0.0233\%$** $< 1\%$).
4. **Conservación de energía mecánica (`PASS`):** Oscilación libre sin amortiguamiento ni excitación ($\beta = 0, a_g = 0$), verificando la invariancia de la energía total $E(t)$ (error relativo máximo: **$1.54 \times 10^{-8}$** $< 10^{-6}$).

---

## Resumen de Resultados (Estación Trujillo — `CTRUJ`)
* **Componente horizontal crítica:** Norte-Sur (`NS`), con $\text{PGA} = 1.3006\text{ m/s}^2$ y frecuencia dominante del sismo en **$f_{\text{dom}} = 1.875\text{ Hz}$**.
* **Edificio más exigido y nivel crítico:** El edificio de **$N = 10$ pisos** ($T_1 = 1.0\text{ s}$, $f_1 = 1.00\text{ Hz}$) registró el mayor desplazamiento relativo máximo con **$5.18\text{ cm}$ ($0.05179\text{ m}$)** en el **piso 10 (azotea)**, superando al edificio de $5$ pisos ($3.31\text{ cm}$, $f_1 = 2.00\text{ Hz}$) y al de $3$ pisos ($0.87\text{ cm}$, $f_1 = 3.33\text{ Hz}$) debido a la combinación de menor rigidez estructural ($k = 1767.29$) y la concentración de energía sísmica en la banda de bajas frecuencias ($0.5 - 2.5\text{ Hz}$).

