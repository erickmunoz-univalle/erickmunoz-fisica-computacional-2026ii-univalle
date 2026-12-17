# Librería de EDO en Fortran y caída con arrastre del aire

En esta carpeta se encuentran los códigos, archivos y notebooks trabajados en **Google Colab** para el **Taller 11 (Semana 11b)** del curso de Física Computacional (Univalle 2026-2).

### Contenido
- `modulo_edo.f90` → Módulo en Fortran 2008 (`edo`) que implementa los métodos numéricos de Euler, RK2 y RK4 para resolver la caída con arrastre cuadrático del aire, compilable mediante `F2PY`.
- `taller11_colab.ipynb` → Notebook principal con la compilación de la librería `edof`, las pruebas de verificación (`3/3 PASS`), las gráficas de convergencia y el análisis físico.
- `diagrama de flujo.png` → Diagrama lógico del algoritmo de integración paso a paso y su enlace con Python.

Estos archivos muestran el proceso de programación, pruebas y resultados obtenidos durante el taller.
