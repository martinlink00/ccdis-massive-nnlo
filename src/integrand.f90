! The integrand: sampling of Q2 and x, the scales, the coefficient functions (mod_coeff_fcts) combined into
! F2/FL/F3 or the reduced cross section, PDFs and luminosities, alpha_s and the prefactor.
module mod_integrand
  use mod_types
  use mod_consts_dp
  use mod_util
  use mod_params
  use mod_coeff_fcts
  implicit none
  private
  public :: xsect_ci, init_alphas_scheme

  !-- internal two-loop alpha_s (-alphas_from_pdf 0, 2), matched to the PDF's alpha_s(mZ) as in POWHEG
  real(dp), save :: lam5 = zero, lam3_fixed = zero, b4, bp4, b3, bp3, bpp3, c45
  real(dp), parameter :: mz_ref = 91.1876_dp

contains

  !-- Vegas integrand. x(1..3) are Q2 (unless fixed), xr (unless fixed) and xrh, the partonic variable of the
  !-- plus and regular pieces (NLO and NNLO). kin(1) is the delta term plus the endpoint subtraction of the plus
  !-- distribution (PDF at xr), kin(2) the regular and plus terms with the PDF at xr/xrh (zero for xrh < xr); xrh
  !-- runs over all of (0,1) so that the subtraction int f(xrh) (g(xrh) Theta(xrh-xr) - g(1)) is complete.
  function xsect_ci(x) result(f)
    real(dp), intent(in) :: x(:)
    real(dp) :: f
    integer :: ii
    real(dp) :: xx(3), kin(2), mur, muf, pref
    real(dp) :: xr, xrmin, xrh, Q2, jac, wgt, wgt_reg, wgt_plus, zfact, sh_bound, mu
    real(dp) :: c2(-1:1,1,nlumi), cL(-1:1,1,nlumi), c3(-1:1,1,nlumi), myint(0:2,1,nlumi)

    xx = zero
    xx(1:size(x)) = buff + onet*x
    ii = 1
    if (fixQ2) then
       Q2 = myQ2
       wgt = one
    else
       call get_Q2(xx(ii),Q2,jac)
       wgt = jac
       ii = ii+1
    endif

    !-- xr = x (1 + msq_eff/Q2), with x >= Q2/(s - mp^2) (s with -cgl_mp_consistent false)
    sh_bound = sh
    if (cgl_mp_consistent) sh_bound = sh - mp_proton**2
    zfact = (one+msq_eff/Q2)
    xrmin = Q2/sh_bound*zfact
    if (fixxr .or. fixxbj) then
       if (fixxbj) then
          xr = myxbj*zfact
       else
          xr = myxr
       endif
       if (xr.lt.xrmin) then
          print *, 'xr too small', xr
          stop
       endif
    else
       call get_xr(xx(ii),xrmin,xr,jac)
       wgt = wgt*jac
       ii = ii+1
    endif

    !-- partonic variable
    wgt_plus = zero
    if (doPSreg) then
       xrh = xx(ii)
       jac = one/xrh
       wgt_reg  = wgt*jac
       wgt_plus = jac*xrh
    else
       xrh = one
    endif

    !-- scales mu*xmuR, mu*xmuF (at least mc), mu = sqrt(Q2) or sqrt(Q2 + mc^2)
    mu = sqrt(Q2)
    if (scale_choice.eq.1) mu = sqrt(Q2+mc**2)
    mur = max(mc,mu*xmur)
    muf = max(mc,mu*xmuf)

    !-- no Q2min cut here: it is the lower limit of the Q2 integration (get_Q2) and does not apply to -myQ2
    kin = zero
    call get_ci(my_iord,proc_id,xrh,Q2,1,[mur],c2,cL,c3)
    call get_myint(imode,xr,Q2,c2,cL,c3,myint)
    pref = prefactor(mur, my_iord)
    if (imode.le.3 .and. imode_with_as.eq.0) pref = one
    !-- delta term and plus-distribution endpoint subtraction
    if (doPSreg) then
       kin(1) = pref*respdf(muf,xr,myint(0,1,:)+myint(2,1,:)*wgt_plus)*wgt
    else
       kin(1) = pref*respdf(muf,xr,myint(0,1,:))*wgt
    endif
    !-- regular and plus terms
    if (doPSreg .and. xrh.ge.xr) kin(2) = pref*respdf(muf,xr/xrh,myint(1,1,:))*wgt_reg

    f = sum(kin(1:2))
    if (is_nan(f)) then
       print *, 'NaN in the integrand at x, xr, xrh, Q2 =', x, xr, xrh, Q2, '; pieces', kin
       stop
    endif
  end function xsect_ci

  !-- the observable. Coefficient functions c(-1:1): -1 delta, 0 regular + plus, 1 plus alone.
  !-- myint(0:2): 0 delta, 1 regular + plus, 2 minus the plus part (endpoint subtraction).
  !-- F2/FL/F3 carry the factor 2 of the neutrino-DIS convention (LO quark coefficient 2 delta), i.e. they are
  !-- twice the values plotted in arXiv:2606.21702.
  !-- Antineutrino (W-): the PDFs are charge-conjugated in get_pdf and F3 changes sign, F3^{W-} = -F3^{W+}(q <-> qbar)
  !-- (Eqs. (6.4)-(6.10) of arXiv:2606.21702). In the reduced cross section this sign cancels against the lepton-side
  !-- sign of the y(2-y) x F3 term, Eq. (2.13), so the xsec formula is the same for both beams.
  subroutine get_myint(imode,xr,Q2,c2,cL,c3,myint)
    integer, intent(in) :: imode
    real(dp), intent(in) :: xr,Q2,c2(-1:1,1,nlumi),cL(-1:1,1,nlumi),c3(-1:1,1,nlumi)
    real(dp), intent(out) :: myint(0:2,1,nlumi)
    real(dp) :: y,xbj,mpterm,myint_tmp(-1:1,1,nlumi)
    select case(imode)
    case(1) !-- F2
       myint_tmp = two * xr * c2
       units = one
    case(2) !-- FL
       myint_tmp = two * xr * cL
       units = one
    case(3) !-- F3
       myint_tmp = two * xr * beam_sign * c3
       units = one
    case(4) !-- reduced cross section; y = Q2/(x (s - mp^2)) (s with -cgl_mp_consistent false)
       if (cgl_mp_consistent) then
          y = (msq_eff+Q2)/(sh - mp_proton**2)/xr
       else
          y = (msq_eff+Q2)/sh/xr
       end if
       !-- target-mass term of Y+, Eq. (2.2) of arXiv:2009.00014, with x = xr Q2/(Q2+msq_eff)
       xbj = xr*Q2/(Q2+msq_eff)
       mpterm = two*mp_proton**2*xbj**2*y**2/Q2
       myint_tmp = one/(Q2+mwsq)**2
       myint_tmp = myint_tmp*xr*(fact2L*((one+(one-y)**2-mpterm)*c2-y**2*cL)+fact3*two*y*(two-y)*c3)
    end select
    myint(0,:,:) =  myint_tmp(-1,:,:)
    myint(1,:,:) =  myint_tmp( 0,:,:)
    myint(2,:,:) = -myint_tmp( 1,:,:)
  end subroutine get_myint

  !-- Q2 in [Q2min, Q2max], Q2max = s - mp^2 - msq_eff (s with -cgl_mp_consistent false)
  subroutine get_Q2(xx,Q2,jac)
    real(dp), intent(in)  :: xx
    real(dp), intent(out) :: Q2,jac
    real(dp) :: Q2max,sh_bound
    sh_bound = sh
    if (cgl_mp_consistent) sh_bound = sh - mp_proton**2
    Q2max = sh_bound*(one-msq_eff/sh_bound)
    Q2    = Q2min + (Q2max-Q2min)*xx
    jac   = Q2max-Q2min
  end subroutine get_Q2

  !-- xr in [xr_min, 1], logarithmic sampling
  subroutine get_xr(xx,xr_min,xr,jac)
    real(dp), intent(in)  :: xx,xr_min
    real(dp), intent(out) :: xr,jac
    xr  = exp(log(xr_min)*(1-xx**2))
    jac = abs(log(xr_min))*2*xx
  end subroutine get_xr

  !-- PDFs f(x)/x from LHAPDF; optional isospin average over target_Z protons and target_A - target_Z neutrons;
  !-- q <-> qbar for an incoming antineutrino, so that the luminosities of respdf become their charge conjugates
  subroutine get_pdf(muf,xi,f)
    real(dp), intent(in)  :: muf,xi
    real(dp), intent(out) :: f(-6:6)
    real(dp) :: fu,fd,fub,fdb
    call evolvePDF(xi,muf,f)
    f = f/xi
    if (isoscalar_correction) then
       fu = f(2); fd = f(1); fub = f(-2); fdb = f(-1)
       f(1)  = (target_Z*fd  + (target_A-target_Z)*fu )/target_A
       f(2)  = (target_Z*fu  + (target_A-target_Z)*fd )/target_A
       f(-1) = (target_Z*fdb + (target_A-target_Z)*fub)/target_A
       f(-2) = (target_Z*fub + (target_A-target_Z)*fdb)/target_A
    endif
    if (ibeam.eq.2) f = f(6:-6:-1)
    f = max(f, zero)
  end subroutine get_pdf

  !-- (alpha_s/2pi)^order times the unit conversion
  function prefactor(mur, iord) result(pref)
    real(dp), intent(in) :: mur
    integer, intent(in) :: iord
    real(dp) :: pref
    pref = (get_alphas(mur)/twopi)**iord * units
  end function prefactor

  !-- coefficient functions res(1:nlumi) times the luminosities at momentum fraction xi (as labelled here for a
  !-- neutrino; for an antineutrino get_pdf has swapped q and qbar)
  function respdf(muf,xi,res)
    real(dp), intent(in) :: muf, xi, res(nlumi)
    real(dp) :: respdf, f(-6:6), lumi(nlumi), ckm2
    call get_pdf(muf,xi,f)
    ckm2 = costh_c**2+sinth_c**2
    lumi = zero
    lumi(1) = f(1)*costh_c**2 + f(3)*sinth_c**2        !-- d + s
    lumi(2) = f(-2)                                    !-- ubar
    lumi(3) = lumi(1)
    lumi(4) = lumi(2)
    lumi(5:6) = f(0)                                   !-- gluon
    lumi(7) = f(3)*costh_c**2 + f(1)*sinth_c**2        !-- s + d
    lumi(8) = f(-3)*costh_c**2 + f(-1)*sinth_c**2      !-- sbar + dbar
    !-- pure singlet: (|Vcd|^2+|Vcs|^2) [(u+ubar)+(d+dbar)+(s+sbar)], Eq. (6.11) of arXiv:2606.21702;
    !-- get_ci returns the same coefficient for the quark (9) and antiquark (10) luminosity
    lumi(9)  = ckm2*(f(3) + f(1) + f(2))
    lumi(10) = ckm2*(f(-3) + f(-1) + f(-2))
    respdf = dot_product(res, lumi)
  end function respdf

  subroutine init_alphas_scheme()
    real(dp) :: asmz, alphasPDF, lam, xlc, xlb, b5, bp5
    if (alphas_from_pdf.eq.1) return
    asmz = alphasPDF(mz_ref)
    lam5 = lambda_nlo(asmz,mz_ref,5)
    if (alphas_from_pdf.eq.2) then
       lam3_fixed = lambda_nnlo(asmz,mz_ref,3)
    else
       lam3_fixed = lambda_nlo(asmz,mz_ref,3)
    endif
    b5  = (33.0_dp-2.0_dp*5.0_dp)/(pi*12.0_dp)
    bp5 = (153.0_dp-19.0_dp*5.0_dp)/(pi*2.0_dp*(33.0_dp-2.0_dp*5.0_dp))
    b4  = (33.0_dp-2.0_dp*4.0_dp)/(pi*12.0_dp)
    bp4 = (153.0_dp-19.0_dp*4.0_dp)/(pi*2.0_dp*(33.0_dp-2.0_dp*4.0_dp))
    b3  = (33.0_dp-2.0_dp*3.0_dp)/(pi*12.0_dp)
    bp3 = (153.0_dp-19.0_dp*3.0_dp)/(pi*2.0_dp*(33.0_dp-2.0_dp*3.0_dp))
    bpp3 = (2857.0_dp/2.0_dp - 5033.0_dp*3.0_dp/18.0_dp + 325.0_dp*3.0_dp**2/54.0_dp)/(16.0_dp*pi**2*((33.0_dp - 2.0_dp*3.0_dp)/3.0_dp))
    !-- nf = 4 running, matched to nf = 5 at mb (POWHEG prescription)
    lam = lam5
    xlb = 2.0_dp*log(mb/lam)
    xlc = log(xlb)
    c45 = 1.0_dp/(1.0_dp/(b5*xlb) - bp5*xlc/(b5*xlb)**2) - 1.0_dp/(1.0_dp/(b4*xlb) - bp4*xlc/(b4*xlb)**2)
  end subroutine init_alphas_scheme

  !-- alpha_s(mu): LHAPDF (-alphas_from_pdf 1), internal two-loop nf = 4 matched to nf = 5 (0), or NNLO nf = 3 (2)
  function get_alphas(mu) result(asval)
    real(dp), intent(in) :: mu
    real(dp) :: asval, alphasPDF, q, xlq, xllq, inva, lamref
    if (alphas_from_pdf.eq.1) then
       asval = alphasPDF(mu)
       return
    endif
    lamref = lam5
    if (alphas_from_pdf.eq.2) lamref = lam3_fixed
    q = max(mu,lamref*(one+1.0e-12_dp))
    xlq = 2.0_dp*log(q/lamref)
    if (xlq.le.zero) then
       asval = huge(one)
       return
    endif
    xllq = log(xlq)
    if (alphas_from_pdf.eq.2) then
       asval = 1.0_dp/(b3*xlq) - bp3*xllq/(b3*xlq)**2
       asval = asval + (bp3**2*(xllq**2 - xllq - 1.0_dp) + bpp3)/(b3*xlq)**3
    else
       inva = 1.0_dp/(b4*xlq) - bp4*xllq/(b4*xlq)**2
       asval = 1.0_dp/(1.0_dp/inva + c45)
    endif
  end function get_alphas

  !-- Lambda from alpha_s(q) by Newton iteration, two-loop and three-loop running
  function lambda_nlo(as,q,nf) result(xlam)
    real(dp), intent(in) :: as, q
    integer, intent(in) :: nf
    real(dp) :: xlam, b, bp, t, ot, xlt, as0, as1
    b  = (33.0_dp-2.0_dp*nf)/(pi*12.0_dp)
    bp = (153.0_dp-19.0_dp*nf)/(pi*2.0_dp*(33.0_dp-2.0_dp*nf))
    t  = 1.0_dp/(b*as)
    do
       xlt = log(t)
       ot = t
       as0 = 1.0_dp/(b*t) - bp*xlt/(b*t)**2
       as1 = -1.0_dp/(b*t**2) - bp*(1.0_dp-2.0_dp*xlt)/(b**2*t**3)
       t = t + (as-as0)/as1
       if (abs(ot-t)/ot.le.1.0e-8_dp) exit
    enddo
    xlam = q/exp(t/2.0_dp)
  end function lambda_nlo

  function lambda_nnlo(as,q,nf) result(xlam)
    real(dp), intent(in) :: as, q
    integer, intent(in) :: nf
    real(dp) :: xlam, b, bp, bpp, beta0, beta2, t, ot, xlt, as0, as1, num
    beta0 = (33.0_dp - 2.0_dp*nf)/3.0_dp
    beta2 = 2857.0_dp/2.0_dp - 5033.0_dp*real(nf,dp)/18.0_dp + 325.0_dp*real(nf,dp)**2/54.0_dp
    b   = beta0/(4.0_dp*pi)
    bp  = (153.0_dp - 19.0_dp*real(nf,dp))/(pi*2.0_dp*(33.0_dp - 2.0_dp*real(nf,dp)))
    bpp = beta2/(16.0_dp*pi**2*beta0)
    t = 1.0_dp/(b*as)
    do
      xlt = log(t)
      ot = t
      num = bp**2*(xlt**2 - xlt - 1.0_dp) + bpp
      as0 = 1.0_dp/(b*t) - bp*xlt/(b*t)**2 + num/(b*t)**3
      as1 = -1.0_dp/(b*t**2) - bp*(1.0_dp - 2.0_dp*xlt)/(b**2*t**3) + (bp**2*(2.0_dp*xlt - 1.0_dp) - 3.0_dp*num)/(b**3*t**4)
      t = t + (as - as0)/as1
      if (abs(ot-t)/ot.le.1.0e-8_dp) exit
    enddo
    xlam = q/exp(t/2.0_dp)
  end function lambda_nnlo

end module mod_integrand
