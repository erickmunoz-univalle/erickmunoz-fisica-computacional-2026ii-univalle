module edificio_mod
  implicit none

contains

  !-------------------------------------------------------------------------
  ! 1. Producto matriz-vector tridiagonal: f_k = K * u
  !    Implementa base fija (j=1) y techo libre (j=N)
  !-------------------------------------------------------------------------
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

  !-------------------------------------------------------------------------
  ! 2. Cálculo de energía mecánica total: E = 0.5 * v^T M v + 0.5 * u^T K u
  !-------------------------------------------------------------------------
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

  !-------------------------------------------------------------------------
  ! 3. Sistema de 2N EDOs de primer orden: dy/dt = f(t, y)
  !    y(1:N) = desplazamientos u, y(N+1:2N) = velocidades v
  !-------------------------------------------------------------------------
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

  !-------------------------------------------------------------------------
  ! 4. Integrador Runge-Kutta de 4to orden (RK4) con interpolación lineal
  !    de ag(t) en t + dt/2
  !-------------------------------------------------------------------------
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

    ! Condiciones iniciales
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

      ! Guardar estado, energía y máximos por piso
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

  !-------------------------------------------------------------------------
  ! 5. Solucionador exacto de Ku = F mediante algoritmo de Thomas (TDMA)
  !    Para la prueba estática PASS/FAIL sin depender de librerías externas
  !-------------------------------------------------------------------------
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

    ! Barrido hacia adelante
    diag = 2.0d0 * k
    c_prime(1) = sup_diag / diag
    d_prime(1) = f_ext(1) / diag

    do j = 2, N
      if (j < N) then
        diag = 2.0d0 * k
      else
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
