! Vegas (Lepage) integration over the unit hypercube, after the Fortran 77 version of Numerical Recipes, with its
! random number generator ran1.
module mod_random
  use mod_types
  implicit none
  private
  public :: random_real, init_rand, get_rand_stat
  integer, parameter :: ia = 16807, im = 2147483647, iq = 127773, ir = 2836, ntab = 32
  integer, parameter :: ndiv = int(1 + (im - 1._dp) / ntab)
  real(dp), parameter :: am = 1.0_dp / im, rnmx = 1.0_dp - 3.0E-16_dp
  integer, save :: idum, iv(ntab) = 0, iy = 0
contains

  subroutine random_real(harvest)
    real(dp), intent(out) :: harvest
    integer :: j, k, l
    k = idum / iq
    l = mod(idum, iq)
    idum = ia * l - ir * k
    if (idum .lt. 0) idum = idum + im
    j = 1 + iy / ndiv
    iy = iv(j)
    iv(j) = idum
    harvest = min(am * real(iy, kind = dp), rnmx)
  end subroutine random_real

  !-- seed <= 0: default 19
  subroutine init_rand(seed)
    integer, intent(in) :: seed
    integer :: j, k, l
    idum = 19
    if (seed .gt. 0) idum = seed
    do j = ntab + 8, 1, -1
       k = idum / iq
       l = mod(idum, iq)
       idum = ia * l - ir * k
       if (idum .lt. 0) idum = idum + im
       if (j .le. ntab) iv(j) = idum
    end do
    iy = iv(1)
  end subroutine init_rand

  subroutine get_rand_stat(idum_out, iy_out, iv_out)
    integer, intent(out) :: idum_out, iy_out, iv_out(ntab)
    idum_out = idum
    iy_out = iy
    iv_out = iv
  end subroutine get_rand_stat

end module mod_random

module mod_vegas
  use mod_types
  use mod_random
  use mod_params, only: vegasIt0, vegasNc0, vegasIt1, vegasNc1, seed, gridfile, writegrid, readgrid
  implicit none
  private
  public :: vegas_integrate
  integer, parameter :: mxdim = 32, ndmx = 50
  real(dp), parameter :: alph = 1.5_dp
  !-- grid and cumulative sums, kept between the warm-up and the final run
  real(dp), save :: grid(ndmx,mxdim), si, si2, swgt, schi
  integer, save :: ndo
  !-- every iteration so far had zero variance (constant integrand, e.g. LO at a fixed point): the result is exact
  logical, save :: exact

  abstract interface
     function integrand_t(x) result(f)
       import :: dp
       real(dp), intent(in) :: x(:)
       real(dp) :: f
     end function integrand_t
  end interface

contains

  !-- warm-up (-vegasIt0, -vegasNc0) and final run (-vegasIt1, -vegasNc1) with the same random sequence;
  !-- -writegrid writes the grid after the warm-up, -readgrid starts the final run from it.
  !-- ndim = 0 (LO at fixed Q2 and xr): one evaluation, exact.
  subroutine vegas_integrate(ndim, integrand, res, err, chi2)
    integer, intent(in) :: ndim
    procedure(integrand_t) :: integrand
    real(dp), intent(out) :: res, err, chi2
    real(dp) :: x0(0)
    if (ndim .eq. 0) then
       write(6,*) '# no integration variables: one evaluation, no integration error'
       res = integrand(x0)
       err = 0.0_dp
       chi2 = 0.0_dp
       return
    endif
    call init_rand(seed)
    if (readgrid) then
       write(6,*) '# reading in vegas grid'
       call vegas(1, ndim, vegasNc1, vegasIt1, integrand, res, err, chi2, gridin=gridfile)
       return
    endif
    if (writegrid) write(6,*) '# writing out vegas grid'
    call vegas(0, ndim, vegasNc0, vegasIt0, integrand, res, err, chi2)
    if (writegrid) call write_grid(ndim, gridfile)
    call init_rand(seed)
    call vegas(1, ndim, vegasNc1, vegasIt1, integrand, res, err, chi2)
  end subroutine vegas_integrate

  !-- init = 0: new grid; init = 1: keep the grid, reset the cumulative sums
  subroutine vegas(init, ndim, ncall, itmx, integrand, avgi, sd, chi2a, gridin)
    integer, intent(in) :: init, ndim, ncall, itmx
    procedure(integrand_t) :: integrand
    real(dp), intent(out) :: avgi, sd, chi2a
    character(*), intent(in), optional :: gridin
    integer :: nd, ng, k, ndm, npg, modus, it, i, j, icube, kg(mxdim), ia(mxdim), idum, iy, iv(32)
    real(dp) :: calls, xjacc, xnd, dxg, dv2g, xin(ndmx), dr, xn, rc, xo, r(ndmx), lxo, weight, wgt
    real(dp) :: dt(mxdim), d(ndmx,mxdim), di(ndmx,mxdim), ti, ti2, tsi, eps, x, xx(mxdim), f, fb, f2b

    if (ndim .gt. mxdim) stop 'vegas: too many dimensions'
    eps = 1.0e-300_dp
    if (init .eq. 0) then
       ndo = 1
       grid(1,1:ndim) = 1.0_dp
    end if
    si = 0.0_dp; si2 = 0.0_dp; swgt = 0.0_dp; schi = 0.0_dp
    exact = .true.

    !-- stratification: ng^ndim hypercubes with npg points each, nd grid bins per axis
    nd = ndmx
    ng = int((dble(ncall) / 2d0)**(1d0 / dble(ndim)))
    modus = 1
    if ((2 * ng - ndmx) .ge. 0) then
       modus = -1
       npg = ng / ndmx + 1
       nd = ng / npg
       ng = npg * nd
    end if
    k = ng**ndim
    npg = ncall / k
    if (npg .lt. 2) npg = 2
    calls = dble(npg*k)
    dxg = 1.0_dp / ng
    dv2g = (calls * dxg**ndim)**2
    dv2g = dv2g / dble(npg) / dble(npg) / dble(npg - 1.0_dp)
    xnd = dble(nd)
    ndm = nd - 1
    dxg = dxg * xnd
    xjacc = 1.0_dp / calls

    if (present(gridin)) then
       write(6,'(/,a,a)') 'load grid from ', gridin
       open(unit = 11, file = gridin, status = 'old')
       read(11,204) idum, iy, iv
       do j = 1, ndim
          read(11,203) (grid(i,j), i = 1, nd)
       end do
       close(11)
       ndo = nd
    endif
    if (nd .ne. ndo) then
       call rebin(ndim, nd, ndo / xnd)
       ndo = nd
    end if
    write(6,200) ndim, calls, itmx, modus, nd

    do it = 1, itmx
       !-- one iteration: all hypercubes in order, npg points each
       ti = 0.0_dp; tsi = 0.0_dp
       d(1:nd,1:ndim) = 0.0_dp; di(1:nd,1:ndim) = 0.0_dp
       kg(1:ndim) = 1
       do icube = 1, k
          fb = 0.0_dp; f2b = 0.0_dp
          do i = 1, npg
             wgt = xjacc
             do j = 1, ndim
                call random_real(x)
                xn = (dble(kg(j)) - x) * dxg + 1.0_dp
                ia(j) = int(xn)
                if (ia(j) .gt. 1) then
                   xo = grid(ia(j),j) - grid(ia(j) - 1,j)
                   rc = grid(ia(j) - 1,j) + (xn - dble(ia(j))) * xo
                else
                   xo = grid(ia(j),j)
                   rc = (xn - dble(ia(j))) * xo
                end if
                xx(j) = rc
                wgt = wgt * xo * xnd
             end do
             f = wgt * integrand(xx(1:ndim))
             fb = fb + f
             f2b = f2b + f**2
             do j = 1, ndim
                di(ia(j),j) = di(ia(j),j) + f
                if (modus .ge. 0) d(ia(j),j) = d(ia(j),j) + f**2
             end do
          end do
          f2b = sqrt(f2b * npg)
          f2b = (f2b - fb) * (f2b + fb)
          ti = ti + fb
          tsi = tsi + f2b
          if (modus .lt. 0) then
             do j = 1, ndim
                d(ia(j),j) = d(ia(j),j) + f2b
             end do
          end if
          call increment(ng, kg(1:ndim))
       end do

       !-- results of this iteration; a constant integrand (vanishing variance) gets weight 1
       tsi = tsi * dv2g
       ti2 = ti**2
       if (tsi .le. max(eps, epsilon(1.0_dp) * ti2)) then
          weight = 1.0_dp
       else
          weight = ti2 / tsi
          exact = .false.
       endif
       si = si + ti * weight
       si2 = si2 + ti2
       swgt = swgt + weight
       schi = schi + ti2 * weight
       avgi = si / swgt
       if (si2 .le. eps .or. exact) then
          sd = 0.0_dp
          chi2a = 0.0_dp
       else
          sd = swgt * dble(it) / si2
          chi2a = sd * (schi / swgt - avgi * avgi) / (dble(it) - .999d0)
          sd = dsqrt(1d0/ sd)
       endif
       write(6,201) it, ti, avgi, dsqrt(max(tsi,0.0_dp)), sd, chi2a
       call flush(6)

       !-- refine the grid
       do j = 1, ndim
          xo = d(1,j)
          xn = d(2,j)
          d(1,j) = (xo + xn) / 2.0_dp
          dt(j) = d(1,j)
          do i = 2, ndm
             d(i,j) = xo + xn
             xo = xn
             xn = d(i+1,j)
             d(i,j) = (d(i,j) + xn) / 3.0_dp
             dt(j) = dt(j) + d(i,j)
          end do
          d(nd,j) = (xn + xo) / 2.0_dp
          dt(j) = dt(j) + d(nd,j)
       end do
       do j = 1, ndim
          rc = 0.0_dp
          do i = 1, nd
             r(i) = 0.0_dp
             if (d(i,j) .gt. 0.0_dp) then
                xo = dt(j) / d(i,j)
                lxo = dlog(xo)
                if (dabs(lxo) .le. 1.0e-14_dp) then
                   r(i) = 1.0_dp
                else
                   r(i) = ((xo-1.0_dp) / xo / lxo)**alph
                endif
             end if
             rc = rc + r(i)
          end do
          rc = rc / xnd
          if (rc .le. eps) then   !-- flat: keep a uniform grid
             do i = 1, ndm
                grid(i,j) = dble(i) / xnd
             end do
             grid(nd,j) = 1.0_dp
             cycle
          endif
          k = 0
          xn = 0.0_dp
          dr = xn
          i = k
25        k = k+1
          if (k .ge. nd) then   !-- rounding can push k past nd for a near-uniform r
             k = nd
             dr = rc
          else
             dr = dr + r(k)
          endif
          xo = xn
          xn = grid(k,j)
26        if (rc .gt. dr) goto 25
          i = i+1
          dr = dr - rc
          if (r(k) .gt. 0.0_dp) then
             xin(i) = xn - (xn-xo)*dr/r(k)
          else
             xin(i) = xn
          endif
          if (i .lt. ndm) goto 26
          grid(1:ndm,j) = xin(1:ndm)
          grid(nd,j) = 1.0_dp
       end do
       k = ng**ndim
    end do

200 format(/ 1X,' Input parameters for vegas:  ndim=',i3,'   ncall=',f10.0/28x,'  itmx=',i5/28x,'  modus=',i3, &
         '     nd=',i4)
201 format(/'************* Integration by Vegas (iteration ',i3, &
         ') **************' / '*',63x,'*'/, &
         '*  integral  = ',g14.8,2x, &
         ' accum. integral = ',g14.8,'*'/, &
         '*  std. dev. = ',g14.8,2x, &
         ' accum. std. dev = ',g14.8,'*'/,'*',63x,'*'/, &
         '**************   chi**2/iteration = ', &
         g10.4,'   ****************' /)
203 format(/(5z16))
204 format(/(5z16.16))
  end subroutine vegas

  subroutine write_grid(ndim, file)
    integer, intent(in) :: ndim
    character(*), intent(in) :: file
    integer :: i, j, idum, iy, iv(32)
    open(unit = 11, file = file, status = 'unknown')
    write(6,'(/,a,a)') 'write grid to ', file
    call get_rand_stat(idum, iy, iv)
    write(11,'(/(5z16.16))') idum, iy, iv
    do j = 1, ndim
       write(11,'(/(5z16))') (grid(i,j), i = 1, ndo)
    enddo
    close(11)
  end subroutine write_grid

  !-- new number of bins, preserving the bin density
  subroutine rebin(ndim, nd, rc)
    integer, intent(in) :: ndim, nd
    real(dp), intent(in) :: rc
    integer :: j, i, k
    real(dp) :: dr, xo, xn, xin(ndmx)
    do j = 1, ndim
       k = 1
       dr = 1.0_dp
       xo = 0.0_dp
       xn = grid(k,j)
       do i = 1, nd - 1
          do while (rc .gt. dr)
             k = k + 1
             dr = dr + 1.0_dp
             xo = xn
             xn = grid(k,j)
          end do
          dr = dr - rc
          xin(i) = xn - (xn - xo) * dr
       end do
       grid(1:nd-1,j) = xin(1:nd-1)
       grid(nd,j) = 1.0_dp
    end do
  end subroutine rebin

  !-- next hypercube: kg is a number with digits 1..base, last digit fastest
  subroutine increment(base, number)
    integer, intent(in) :: base
    integer, intent(inout) :: number(:)
    integer :: n
    do n = size(number,1), 1, -1
       number(n) = number(n) + 1
       if (number(n) .le. base) return
       number(n) = 1
    end do
  end subroutine increment

end module mod_vegas
