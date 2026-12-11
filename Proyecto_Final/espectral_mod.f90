module espectral_mod
  implicit none
  real(8), parameter :: PI = 3.14159265358979323846d0

contains

  !-------------------------------------------------------------------------
  ! 1. FFT recursiva (Cooley-Tukey Radix-2) para N potencia de 2
  !-------------------------------------------------------------------------
  recursive subroutine fft_radix2(x, n)
    integer, intent(in) :: n
    complex(8), intent(inout) :: x(n)
    complex(8), allocatable :: par(:), impar(:)
    complex(8) :: w, wn, t
    integer :: i, m

    if (n <= 1) return

    m = n / 2
    allocate(par(m), impar(m))

    do i = 1, m
      par(i)   = x(2*i - 1)
      impar(i) = x(2*i)
    end do

    call fft_radix2(par, m)
    call fft_radix2(impar, m)

    wn = cmplx(cos(2.0d0 * PI / dble(n)), -sin(2.0d0 * PI / dble(n)), kind=8)
    w  = cmplx(1.0d0, 0.0d0, kind=8)

    do i = 1, m
      t = w * impar(i)
      x(i)     = par(i) + t
      x(i + m) = par(i) - t
      w = w * wn
    end do

    deallocate(par, impar)
  end subroutine fft_radix2

  !-------------------------------------------------------------------------
  ! 2. Cálculo del espectro unilateral con validación de dimensiones
  !-------------------------------------------------------------------------
  subroutine calcular_espectro(n_datos, dt, senal, n_fft, freqs, amplitudes)
    integer, intent(in) :: n_datos, n_fft
    real(8), intent(in) :: dt
    real(8), intent(in) :: senal(n_datos)
    real(8), intent(out) :: freqs(n_fft/2 + 1)
    real(8), intent(out) :: amplitudes(n_fft/2 + 1)

    complex(8) :: x_pad(n_fft)
    real(8) :: df, media
    integer :: i, k_max

    ! Protección 1: Validar dimensiones y potencia de 2
    if (n_datos <= 0 .or. dt <= 0.0d0) then
      error stop "Error en calcular_espectro: n_datos y dt deben ser positivos."
    end if
    if (n_fft < n_datos) then
      error stop "Error en calcular_espectro: n_fft debe ser >= n_datos."
    end if
    if (iand(n_fft, n_fft - 1) /= 0) then
      error stop "Error en calcular_espectro: n_fft debe ser una potencia de 2."
    end if

    ! Protección 2: Eliminar componente DC (centrar la señal) dentro de Fortran
    media = sum(senal) / dble(n_datos)

    x_pad = cmplx(0.0d0, 0.0d0, kind=8)
    do i = 1, n_datos
      x_pad(i) = cmplx(senal(i) - media, 0.0d0, kind=8)
    end do

    call fft_radix2(x_pad, n_fft)

    k_max = n_fft / 2 + 1
    df = 1.0d0 / (dble(n_fft) * dt)

    do i = 1, k_max
      freqs(i) = dble(i - 1) * df
      amplitudes(i) = abs(x_pad(i)) * dt
    end do
  end subroutine calcular_espectro

end module espectral_mod
