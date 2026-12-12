! ==============================================================================
! Módulo: edificio_mod
! Asignatura: Física Computacional (106018C) - Proyecto 2
! Descripción: Núcleo numérico en Fortran 90 para modelar la respuesta dinámica
!              de edificios de cortante uniformes de N pisos sometidos a
!              excitación sísmica en la base. Implementa:
!                1. Operador tridiagonal de rigidez K*u (base fija y techo libre).
!                2. Cálculo de la energía mecánica total del sistema.
!                3. Sistema de 2N EDOs de primer orden con amortiguamiento
!                   proporcional a la rigidez (C = beta * K).
!                4. Integrador temporal Runge-Kutta de 4to orden (RK4) con
!                   interpolación lineal de la aceleración del suelo en t + dt/2.
!                5. Solucionador directo tridiagonal (algoritmo de Thomas / TDMA)
!                   para la verificación de equilibrio estático K*u = F.
! Autor: Erick Alexander Muñoz Orozco
! Fecha: 11/12/2026
! ==============================================================================
module edificio_mod
  implicit none

contains

  ! ----------------------------------------------------------------------------
  ! Subrutina: multiplicar_K
  ! Entradas: N (número de pisos del edificio) [integer]
  !           k (rigidez de entrepiso uniforme) [real(8), N/m]
  !           u (vector de desplazamientos relativos por piso) [real(8)(N), m]
  ! Salida:   fk (vector resultante del producto matriz-vector K * u) [real(8)(N), N]
  ! Descripción: Evalúa de forma matricialmente libre (O(N)) la acción de la
  !              matriz tridiagonal de rigidez K sobre un vector u, imponiendo
  !              condición de base fija en el primer piso (j = 1) y techo libre
  !              en el último piso (j = N).
  ! ----------------------------------------------------------------------------
  subroutine multiplicar_K(N, k, u, fk)
    integer, intent(in) :: N
    real(8), intent(in) :: k
    real(8), intent(in) :: u(N)
    real(8), intent(out) :: fk(N)
    integer :: j

    if (N == 1) then
      fk(1) = k * u(1)
      return
    end if

    fk(1) = k * (2.0d0 * u(1) - u(2))
    do j = 2, N - 1
      fk(j) = k * (-u(j - 1) + 2.0d0 * u(j) - u(j + 1))
    end do
    fk(N) = k * (-u(N - 1) + u(N))
  end subroutine multiplicar_K

  ! ----------------------------------------------------------------------------
  ! Subrutina: calcular_energia
  ! Entradas: N (número de pisos) [integer]
  !           m (masa uniforme por piso) [real(8), kg]
  !           k (rigidez uniforme de entrepiso) [real(8), N/m]
  !           u (vector de desplazamientos por piso) [real(8)(N), m]
  !           v (vector de velocidades por piso) [real(8)(N), m/s]
  ! Salida:   E_total (energía mecánica total E_cin + E_pot) [real(8), J]
  ! Descripción: Calcula la energía cinética 0.5*m*(v^T v) y la energía potencial
  !              elástica 0.5*(u^T K u) para monitorear la conservación de energía
  !              en vibraciones libres no amortiguadas.
  ! ----------------------------------------------------------------------------
  subroutine calcular_energia(N, m, k, u, v, E_total)
    integer, intent(in) :: N
    real(8), intent(in) :: m, k
    real(8), intent(in) :: u(N), v(N)
    real(8), intent(out) :: E_total
    real(8) :: fk(N), E_cin, E_pot

    call multiplicar_K(N, k, u, fk)
    E_cin = 0.5d0 * m * dot_product(v, v)
    E_pot = 0.5d0 * dot_product(u, fk)
    E_total = E_cin + E_pot
  end subroutine calcular_energia

  ! ----------------------------------------------------------------------------
  ! Subrutina: derivadas
  ! Entradas: N (número de pisos) [integer]
  !           m (masa por piso) [real(8), kg]
  !           k (rigidez de entrepiso) [real(8), N/m]
  !           beta (coeficiente de amortiguamiento C = beta * K) [real(8), s]
  !           ag_val (aceleración del suelo en el instante evaluado) [real(8), m/s^2]
  !           f_ext (vector de fuerzas externas por piso) [real(8)(N), N]
  !           y (vector de estado [u(1:N), v(1:N)]) [real(8)(2*N)]
  ! Salida:   dydt (derivada temporal del vector de estado) [real(8)(2*N)]
  ! Descripción: Reduce el sistema acoplado de segundo orden M*u'' + C*u' + K*u =
  !              -M*1*a_g + f_ext a un sistema de 2N EDOs de primer orden.
  ! ----------------------------------------------------------------------------
  subroutine derivadas(N, m, k, beta, ag_val, f_ext, y, dydt)
    integer, intent(in) :: N
    real(8), intent(in) :: m, k, beta, ag_val
    real(8), intent(in) :: f_ext(N)
    real(8), intent(in) :: y(2*N)
    real(8), intent(out) :: dydt(2*N)
    real(8) :: fk_u(N), fk_v(N)
    integer :: j

    call multiplicar_K(N, k, y(1:N), fk_u)
    call multiplicar_K(N, k, y(N+1:2*N), fk_v)

    do j = 1, N
      dydt(j) = y(N + j)
      dydt(N + j) = -(fk_u(j) + beta * fk_v(j)) / m - ag_val + f_ext(j) / m
    end do
  end subroutine derivadas

  ! ----------------------------------------------------------------------------
  ! Subrutina: simular_edificio
  ! Entradas: N (número de pisos) [integer]
  !           n_pasos (número total de muestras temporales) [integer]
  !           dt (paso de integración temporal) [real(8), s]
  !           m (masa por piso) [real(8), kg]
  !           k (rigidez de entrepiso) [real(8), N/m]
  !           beta (parámetro de amortiguamiento proporcional) [real(8), s]
  !           ag (serie temporal de aceleración del suelo) [real(8)(n_pasos), m/s^2]
  !           f_ext (vector de fuerzas externas constantes) [real(8)(N), N]
  !           u0 (desplazamientos iniciales por piso) [real(8)(N), m]
  !           v0 (velocidades iniciales por piso) [real(8)(N), m/s]
  ! Salidas:  u_hist (historial de desplazamientos por piso) [real(8)(n_pasos, N), m]
  !           v_hist (historial de velocidades por piso) [real(8)(n_pasos, N), m/s]
  !           energia (evolución temporal de la energía total) [real(8)(n_pasos), J]
  !           u_max (desplazamiento máximo absoluto por piso) [real(8)(N), m]
  ! Descripción: Integra en el tiempo la respuesta dinámica del edificio mediante
  !              Runge-Kutta clásico de cuarto orden (RK4). Estima la aceleración
  !              del suelo en los puntos intermedios t + dt/2 promediando las
  !              muestras consecutivas ag(i) y ag(i+1).
  ! ----------------------------------------------------------------------------
  subroutine simular_edificio(N, n_pasos, dt, m, k, beta, ag, f_ext, u0, v0, u_hist, v_hist, energia, u_max)
    integer, intent(in) :: N, n_pasos
    real(8), intent(in) :: dt, m, k, beta
    real(8), intent(in) :: ag(n_pasos)
    real(8), intent(in) :: f_ext(N), u0(N), v0(N)
    real(8), intent(out) :: u_hist(n_pasos, N)
    real(8), intent(out) :: v_hist(n_pasos, N)
    real(8), intent(out) :: energia(n_pasos)
    real(8), intent(out) :: u_max(N)

    real(8) :: y(2*N), k1(2*N), k2(2*N), k3(2*N), k4(2*N), y_tmp(2*N)
    real(8) :: ag_mid
    integer :: i, j

    ! Inicialización del vector de estado y registro en t = 0
    y(1:N) = u0
    y(N+1:2*N) = v0

    u_hist(1, :) = y(1:N)
    v_hist(1, :) = y(N+1:2*N)
    call calcular_energia(N, m, k, y(1:N), y(N+1:2*N), energia(1))
    u_max = abs(u0)

    ! Bucle temporal RK4
    do i = 1, n_pasos - 1
      ! Interpolación lineal de la aceleración del suelo en t + dt/2
      ag_mid = 0.5d0 * (ag(i) + ag(i + 1))

      call derivadas(N, m, k, beta, ag(i), f_ext, y, k1)
      y_tmp = y + 0.5d0 * dt * k1

      call derivadas(N, m, k, beta, ag_mid, f_ext, y_tmp, k2)
      y_tmp = y + 0.5d0 * dt * k2

      call derivadas(N, m, k, beta, ag_mid, f_ext, y_tmp, k3)
      y_tmp = y + dt * k3

      call derivadas(N, m, k, beta, ag(i + 1), f_ext, y_tmp, k4)

      y = y + (dt / 6.0d0) * (k1 + 2.0d0 * k2 + 2.0d0 * k3 + k4)

      ! Almacenamiento del estado, energía total y actualización de máximos por piso
      u_hist(i + 1, :) = y(1:N)
      v_hist(i + 1, :) = y(N+1:2*N)
      call calcular_energia(N, m, k, y(1:N), y(N+1:2*N), energia(i + 1))

      do j = 1, N
        if (abs(y(j)) > u_max(j)) then
          u_max(j) = abs(y(j))
        end if
      end do
    end do
  end subroutine simular_edificio

  ! ----------------------------------------------------------------------------
  ! Subrutina: resolver_estatico
  ! Entradas: N (número de pisos) [integer]
  !           k (rigidez uniforme de entrepiso) [real(8), N/m]
  !           f_ext (vector de cargas laterales aplicadas) [real(8)(N), N]
  ! Salida:   u_est (vector de desplazamientos de equilibrio estático) [real(8)(N), m]
  ! Descripción: Resuelve exactamente el sistema lineal tridiagonal K * u_est = f_ext
  !              en O(N) operaciones mediante el algoritmo de Thomas (TDMA) para
  !              validar la solución estacionaria del integrador dinámico.
  ! ----------------------------------------------------------------------------
  subroutine resolver_estatico(N, k, f_ext, u_est)
    integer, intent(in) :: N
    real(8), intent(in) :: k
    real(8), intent(in) :: f_ext(N)
    real(8), intent(out) :: u_est(N)
    real(8) :: c_prime(N), d_prime(N), diag, sub_diag, sup_diag, denom
    integer :: j

    if (N == 1) then
      u_est(1) = f_ext(1) / k
      return
    end if

    sub_diag = -k
    sup_diag = -k

    ! Barrido hacia adelante (eliminación de la subdiagonal)
    diag = 2.0d0 * k
    c_prime(1) = sup_diag / diag
    d_prime(1) = f_ext(1) / diag

    do j = 2, N
      if (j < N) then
        diag = 2.0d0 * k
      else
        ! Última fila: condición de techo libre (rigidez diagonal = k)
        diag = k
      end if
      denom = diag - sub_diag * c_prime(j - 1)
      if (j < N) then
        c_prime(j) = sup_diag / denom
      else
        c_prime(j) = 0.0d0
      end if
      d_prime(j) = (f_ext(j) - sub_diag * d_prime(j - 1)) / denom
    end do

    ! Sustitución hacia atrás
    u_est(N) = d_prime(N)
    do j = N - 1, 1, -1
      u_est(j) = d_prime(j) - c_prime(j) * u_est(j + 1)
    end do
  end subroutine resolver_estatico

end module edificio_mod
