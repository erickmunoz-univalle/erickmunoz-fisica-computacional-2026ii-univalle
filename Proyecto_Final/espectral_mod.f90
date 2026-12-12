! ==============================================================================
! Módulo: espectral_mod
! Asignatura: Física Computacional (106018C) - Proyecto 2
! Descripción: Núcleo numérico en Fortran 90 para análisis espectral de señales
!              sísmicas y oscilaciones estructurales. Implementa la Transformada
!              Rápida de Fourier (FFT) recursiva de Cooley-Tukey radix-2 y el
!              cálculo del espectro unilateral de amplitudes con remoción de
!              nivel DC y relleno con ceros (zero-padding).
! Autor: Erick Alexander Muñoz Orozco
! Fecha: 11/12/2026
! ==============================================================================
module espectral_mod
  implicit none
  real(8), parameter :: PI = 3.14159265358979323846d0

contains

  ! ----------------------------------------------------------------------------
  ! Subrutina: fft_radix2
  ! Entradas: n (longitud del vector complejo; debe ser potencia de 2) [integer]
  ! Entrada/Salida: x (vector complejo de entrada que es sobrescrito con su
  !                 transformada discreta de Fourier X_k) [complex(8)(n)]
  ! Descripción: Implementación recursiva del algoritmo de Cooley-Tukey
  !              radix-2 (O(N log N)). Divide recursivamente la secuencia en
  !              subsecuencias de índices pares e impares y combina los
  !              resultados mediante factores de giro (twiddle factors)
  !              w_n = exp(-2*pi*i / n).
  ! ----------------------------------------------------------------------------
  recursive subroutine fft_radix2(x, n)
    integer, intent(in) :: n
    complex(8), intent(inout) :: x(n)
    complex(8), allocatable :: par(:), impar(:)
    complex(8) :: w, wn, t
    integer :: i, m

    if (n <= 1) return

    m = n / 2
    allocate(par(m), impar(m))

    ! Separación en subarreglos de muestras pares e impares
    do i = 1, m
      par(i)   = x(2*i - 1)
      impar(i) = x(2*i)
    end do

    call fft_radix2(par, m)
    call fft_radix2(impar, m)

    ! Factor de giro principal y acumulador unitario
    wn = cmplx(cos(2.0d0 * PI / dble(n)), -sin(2.0d0 * PI / dble(n)), kind=8)
    w  = cmplx(1.0d0, 0.0d0, kind=8)

    ! Combinación tipo mariposa (butterfly)
    do i = 1, m
      t = w * impar(i)
      x(i)     = par(i) + t
      x(i + m) = par(i) - t
      w = w * wn
    end do

    deallocate(par, impar)
  end subroutine fft_radix2

  ! ----------------------------------------------------------------------------
  ! Subrutina: calcular_espectro
  ! Entradas: n_datos (número de muestras reales de la señal) [integer]
  !           dt (intervalo de muestreo temporal) [real(8), s]
  !           senal (serie temporal real de entrada) [real(8)(n_datos)]
  !           n_fft (longitud de la FFT; potencia de 2 >= n_datos) [integer]
  ! Salidas:  freqs (vector de frecuencias desde 0 hasta Nyquist) [real(8)(n_fft/2 + 1), Hz]
  !           amplitudes (espectro unilateral |X(f)| * dt) [real(8)(n_fft/2 + 1)]
  ! Descripción: Valida dimensiones y potencia de 2 (mediante máscara binaria),
  !              remueve la media (componente DC) de la señal, aplica zero-padding
  !              hasta n_fft, ejecuta fft_radix2 y devuelve las frecuencias físicas
  !              f_k = k / (n_fft * dt) junto con la amplitud espectral continua
  !              aproximada |X_k| * dt hasta la frecuencia de Nyquist f_N = 1/(2*dt).
  ! ----------------------------------------------------------------------------
  subroutine calcular_espectro(n_datos, dt, senal, n_fft, freqs, amplitudes)
    integer, intent(in) :: n_datos, n_fft
    real(8), intent(in) :: dt
    real(8), intent(in) :: senal(n_datos)
    real(8), intent(out) :: freqs(n_fft/2 + 1)
    real(8), intent(out) :: amplitudes(n_fft/2 + 1)

    complex(8) :: x_pad(n_fft)
    real(8) :: df, media
    integer :: i, k_max

    ! Protección 1: Validar dimensiones positivas y condición de potencia de 2
    if (n_datos <= 0 .or. dt <= 0.0d0) then
      error stop "Error en calcular_espectro: n_datos y dt deben ser positivos."
    end if
    if (n_fft < n_datos) then
      error stop "Error en calcular_espectro: n_fft debe ser >= n_datos."
    end if
    if (iand(n_fft, n_fft - 1) /= 0) then
      error stop "Error en calcular_espectro: n_fft debe ser una potencia de 2."
    end if

    ! Protección 2: Eliminar componente DC (centrar la señal) y rellenar con ceros
    media = sum(senal) / dble(n_datos)

    x_pad = cmplx(0.0d0, 0.0d0, kind=8)
    do i = 1, n_datos
      x_pad(i) = cmplx(senal(i) - media, 0.0d0, kind=8)
    end do

    call fft_radix2(x_pad, n_fft)

    ! Construcción del eje de frecuencias unilateral y escala física (|X_k| * dt)
    k_max = n_fft / 2 + 1
    df = 1.0d0 / (dble(n_fft) * dt)

    do i = 1, k_max
      freqs(i) = dble(i - 1) * df
      amplitudes(i) = abs(x_pad(i)) * dt
    end do
  end subroutine calcular_espectro

end module espectral_mod
