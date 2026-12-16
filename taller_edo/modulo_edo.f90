! ============================================================
! Módulo:    edo
! Propósito: resolver ecuaciones diferenciales ordinarias de
!            primer orden (caída con arrastre del aire)
!            mediante Euler, RK2 y RK4.
! ============================================================
module edo
  implicit none
  real(8), parameter :: g = 9.81d0      ! aceleración de la gravedad [m/s^2]
  real(8), parameter :: vt = 50.0d0     ! velocidad terminal [m/s]

contains

  ! f: tasa de cambio dv/dt = g * (1 - v^2 / vt^2)
  function f(t, v) result(dvdt)
    real(8), intent(in) :: t, v
    real(8) :: dvdt

    dvdt = g * (1.0d0 - (v**2) / (vt**2))
  end function f

  ! paso: avanza un paso h desde (t, v) según el método elegido
  ! metodo = 1: Euler | 2: RK2 (punto medio) | 3: RK4
  function paso(metodo, t, v, h) result(v_nuevo)
    integer, intent(in) :: metodo
    real(8), intent(in) :: t, v, h
    real(8) :: v_nuevo, k1, k2, k3, k4

    if (metodo == 1) then
       ! Euler
       v_nuevo = v + h * f(t, v)

    else if (metodo == 2) then
       ! Runge-Kutta de orden 2 (punto medio)
       k1 = f(t, v)
       k2 = f(t + 0.5d0 * h, v + 0.5d0 * h * k1)
       v_nuevo = v + h * k2

    else if (metodo == 3) then
       ! Runge-Kutta de orden 4
       k1 = f(t, v)
       k2 = f(t + 0.5d0 * h, v + 0.5d0 * h * k1)
       k3 = f(t + 0.5d0 * h, v + 0.5d0 * h * k2)
       k4 = f(t + h, v + h * k3)
       v_nuevo = v + (h / 6.0d0) * (k1 + 2.0d0 * k2 + 2.0d0 * k3 + k4)

    else
       v_nuevo = v
    end if
  end function paso

  ! resolver: aplica n pasos desde t = 0 y v(0) = v0
  subroutine resolver(metodo, h, n, v0, t, v)
    integer, intent(in) :: metodo, n
    real(8), intent(in) :: h, v0
    real(8), intent(out) :: t(n + 1), v(n + 1)
    integer :: i

    t(1) = 0.0d0
    v(1) = v0

    do i = 1, n
       v(i + 1) = paso(metodo, t(i), v(i), h)
       t(i + 1) = t(i) + h
    end do
  end subroutine resolver

end module edo
