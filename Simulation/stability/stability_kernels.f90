! Hot kernels for dynamical-stability diagnostics (VACF / pulse metrics).
! Compile: gfortran -O3 -fopenmp -march=native -shared -fPIC stability_kernels.f90 -o libstability.so
module stability_kernels
  use iso_c_binding, only: c_double, c_int
  implicit none
contains

  subroutine vacf_kernel(v, m, nt, nd, maxlag, c) bind(C, name="vacf_kernel")
    integer(c_int), value :: nt, nd, maxlag
    real(c_double), intent(in) :: v(nt, nd), m(nd)
    real(c_double), intent(out) :: c(maxlag+1)
    integer :: tau, t, j, n
    real(c_double) :: s, acc
    !$omp parallel do default(shared) private(tau,t,j,n,s,acc) schedule(dynamic)
    do tau = 0, maxlag
      s = 0.0d0
      n = nt - tau
      do t = 1, n
        acc = 0.0d0
        !$omp simd reduction(+:acc)
        do j = 1, nd
          acc = acc + m(j) * v(t+tau, j) * v(t, j)
        end do
        s = s + acc
      end do
      c(tau+1) = s / (dble(n) * dble(nd))
    end do
    !$omp end parallel do
  end subroutine vacf_kernel

  subroutine pulse_metrics(z, e, n, zlo, zhi, peak, fwhm, center, energy) bind(C, name="pulse_metrics")
    integer(c_int), value :: n
    real(c_double), intent(in) :: z(n), e(n)
    real(c_double), value :: zlo, zhi
    real(c_double), intent(out) :: peak, fwhm, center, energy
    integer :: i, i0, i1
    real(c_double) :: thr, dz, wsum, csum, esum, ee
    peak = 0.0d0; wsum = 0.0d0; csum = 0.0d0; esum = 0.0d0
    i0 = -1; i1 = -1
    do i = 1, n
      if (z(i) >= zlo .and. z(i) <= zhi) then
        ee = abs(e(i))
        if (ee > peak) peak = ee
      end if
    end do
    thr = 0.5d0 * peak
    do i = 1, n
      if (z(i) >= zlo .and. z(i) <= zhi) then
        ee = abs(e(i))
        esum = esum + e(i)*e(i)
        wsum = wsum + ee*ee
        csum = csum + z(i)*ee*ee
        if (ee >= thr) then
          if (i0 < 0) i0 = i
          i1 = i
        end if
      end if
    end do
    dz = 0.0d0
    if (n > 1) dz = z(2)-z(1)
    if (i0 > 0 .and. i1 > 0) then
      fwhm = z(i1) - z(i0)
    else
      fwhm = -1.0d0
    end if
    if (wsum > 0.0d0) then
      center = csum / wsum
    else
      center = 0.0d0
    end if
    energy = esum * dz
  end subroutine pulse_metrics

end module stability_kernels
