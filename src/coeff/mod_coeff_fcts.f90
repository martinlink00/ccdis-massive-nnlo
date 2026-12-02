! get_ci: the coefficient functions of a process at a given order, per luminosity (see respdf in integrand.f90:
! 1 d+s, 2 ubar, 5 gluon, 7 s+d, 8 sbar+dbar, 9/10 pure singlet quark/antiquark), at the scales murs.
! c(-1:1,:,lumi): -1 delta, 0 regular + plus, 1 plus alone. c3 flips sign from quark to antiquark.
module mod_coeff_fcts
  use mod_types
  use mod_consts_dp
  use mod_params
  implicit none
  private
  public :: get_ci
contains

  subroutine get_ci(iord,proc,xr,Q2,nmur,murs,c2,cL,c3)
    use mod_gpls
    use mod_cis_lo_1
    use mod_cis_nlo_1
    use mod_cis_nnlo_0
    use mod_cis_nnlo_1
    use mod_cis_nnlo_2
    use mod_cis_nnlo_3
    use mod_cis_bluemlein
    integer, intent(in) :: iord,proc,nmur
    real(dp), intent(in) :: xr,Q2,murs(nmur)
    real(dp), intent(out) :: c2(-1:1,nmur,nlumi),cL(-1:1,nmur,nlumi),c3(-1:1,nmur,nlumi)
    real(dp) :: c2tmp(3,nmur),cLtmp(3,nmur),c3tmp(3,nmur)
    real(dp) :: H2tmp(3,nmur),HLtmp(3,nmur),H3tmp(3,nmur)
    real(dp) :: H2tmp2(3,nmur),HLtmp2(3,nmur),H3tmp2(3,nmur)
    real(dp) :: z,GPLs(nGPLs),LL(nmur)
    logical  :: use_g,use_nsq,use_nsqb,use_ps,split

    z = mq**2/Q2
    c2 = zero
    cL = zero
    c3 = zero
    !-- 0m and the Bluemlein L-type coefficients start at NNLO
    if ((proc.eq.1 .or. proc.eq.3) .and. iord.lt.2) return

    use_nsq   = any(isolate_channel == [0,1,5])
    use_nsqb  = any(isolate_channel == [0,2,5])
    use_ps    = any(isolate_channel == [0,3,5])
    use_g     = any(isolate_channel == [0,4])
    LL = log(murs**2/Q2)

    !-- NNLO 1m with one channel isolated: only that channel's GPLs (get_GPLs_nnlo_1_split), else all at once
    split = iord.eq.2 .and. proc.eq.4 .and. any(isolate_channel == [1,2,3,4])
    if (proc.ne.2 .and. proc.ne.3 .and. .not. split) call get_GPLs(iord,imass,xr,z,GPLs)

    select case(iord)
    case(0)
       if (proc.eq.2 .and. use_nsq) then
          call H_q_ns_0_WpW(xr,z,nmur,H2tmp,HLtmp,H3tmp)
          call set_lumi(nmur,half*two*H2tmp,half*two*HLtmp,half*two*H3tmp,7,c2,cL,c3)
       elseif (proc.eq.4 .and. use_nsq) then
          call ci_q_1_lo(nmur,z,c2tmp,cLtmp,c3tmp)
          call set_lumi(nmur,c2tmp,cLtmp,c3tmp,7,c2,cL,c3)
       endif

    case(1)
       if (proc.eq.2) then
          if (use_nsq) then
             call H_q_ns_1_WpW(xr,z,nmur,LL,H2tmp,HLtmp,H3tmp)
             call set_lumi(nmur,half**2*(two*H2tmp),half**2*(two*HLtmp),half**2*(two*H3tmp),7,c2,cL,c3)
          endif
          if (use_g) then
             call H_g_1(xr,z,nmur,LL,H2tmp,HLtmp,H3tmp)
             call set_lumi(nmur,half*H2tmp,half*HLtmp,half*H3tmp,5,c2,cL,c3)
          endif
       elseif (proc.eq.4) then
          if (use_nsq) then
             call ci_q_1_nlo(nmur,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,7,c2,cL,c3)
          endif
          if (use_g) then
             call ci_g_1_nlo(nmur,1,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,5,c2,cL,c3)
          endif
       endif

    case(2)
       select case(proc)
       case(1)   !-- heavy-quark loop corrections to massless CC DIS
          if (use_nsq) then
             call ci_q_0_nnlo_HQ_ns(nmur,three,one,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,-c3tmp,2,c2,cL,c3)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,1,c2,cL,c3)
          endif
          if (use_g) then
             call ci_g_0_nnlo_HQ(nmur,three,one,1,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,5,c2,cL,c3)
          endif
       case(2)   !-- Bluemlein H-type (1m + 3m at leading power)
          if (use_nsq .or. use_nsqb) then
             call H_q_ns_2_WpW(xr,z,nmur,three,one,LL,H2tmp,HLtmp,H3tmp)
             call H_q_ns_2_WmW(xr,z,nmur,three,one,LL,H2tmp2,HLtmp2,H3tmp2)
             if (use_nsq)  call set_lumi(nmur,half**3*(H2tmp+H2tmp2),half**3*(HLtmp+HLtmp2),half**3*(H3tmp+H3tmp2),7,c2,cL,c3)
             if (use_nsqb) call set_lumi(nmur,half**3*(H2tmp-H2tmp2),half**3*(HLtmp-HLtmp2),half**3*(H3tmp-H3tmp2),8,c2,cL,c3)
          endif
          if (use_ps) then
             call H_q_ps_2(xr,z,nmur,three,one,LL,H2tmp,HLtmp,H3tmp)
             call set_lumi(nmur,half**2*H2tmp,half**2*HLtmp,half**2*H3tmp,9,c2,cL,c3)
             call set_lumi(nmur,half**2*H2tmp,half**2*HLtmp,half**2*H3tmp,10,c2,cL,c3)
          endif
          if (use_g) then
             call H_g_2(xr,z,nmur,three,one,LL,H2tmp,HLtmp,H3tmp)
             call set_lumi(nmur,half**2*H2tmp,half**2*HLtmp,half**2*H3tmp,5,c2,cL,c3)
          endif
       case(3)   !-- Bluemlein L-type (0m + 2m at leading power)
          if (use_nsq) then
             call L_q_ns_2_WpW(xr,z,nmur,three,one,LL,H2tmp,HLtmp,H3tmp)
             call set_lumi(nmur,half**2*H2tmp,half**2*HLtmp,-half**2*H3tmp,2,c2,cL,c3)
             call set_lumi(nmur,half**2*H2tmp,half**2*HLtmp,half**2*H3tmp,1,c2,cL,c3)
          endif
          if (use_g) then
             call L_g_2(xr,z,nmur,LL,H2tmp,HLtmp,H3tmp)
             call set_lumi(nmur,half**2*H2tmp,half**2*HLtmp,half**2*H3tmp,5,c2,cL,c3)
          endif
       case(4)   !-- 1m
          if (use_nsq) then
             if (split) call get_GPLs_nnlo_1_split(1,xr,z,GPLs)
             call ci_q_1_nnlo_ns_C(nmur,three,nh_eval,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,7,c2,cL,c3)
          endif
          if (use_nsqb) then
             if (split) call get_GPLs_nnlo_1_split(2,xr,z,GPLs)
             call ci_q_1_nnlo_ns_Cb(nmur,three,nh_eval,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,8,c2,cL,c3)
          endif
          if (use_ps) then
             if (split) call get_GPLs_nnlo_1_split(3,xr,z,GPLs)
             call ci_q_1_nnlo_ps_C(nmur,three,nh_eval,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,9,c2,cL,c3)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,10,c2,cL,c3)
          endif
          if (use_g) then
             if (split) call get_GPLs_nnlo_1_split(4,xr,z,GPLs)
             call ci_g_1_nnlo(nmur,three,nh_eval,1,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,5,c2,cL,c3)
          endif
       case(5)   !-- 2m
          if (use_nsq) then
             call ci_q_2_nnlo_CCb(nmur,three,one,LL,GPLs,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,-c3tmp,2,c2,cL,c3)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,1,c2,cL,c3)
          endif
       case(6)   !-- 3m
          if (use_nsq) then
             call ci_q_3_nnlo_CCCb(xr,z,nmur,three,one,LL,c2tmp,cLtmp,c3tmp)
             call set_lumi(nmur,c2tmp,cLtmp,c3tmp,7,c2,cL,c3)
          endif
       end select
    end select
  end subroutine get_ci

  !-- one luminosity: input c?m(1:3,:) = delta, plus, regular; output c?f(-1:1,:,lumi) = delta, regular + plus,
  !-- plus alone (the last for the endpoint subtraction in xsect_ci)
  subroutine set_lumi(nmur,c2m,cLm,c3m,whichlumi,c2f,cLf,c3f)
    integer, intent(in)  :: nmur,whichlumi
    real(dp), intent(in) :: c2m(3,nmur),cLm(3,nmur),c3m(3,nmur)
    real(dp) :: c2f(-1:1,nmur,nlumi),cLf(-1:1,nmur,nlumi),c3f(-1:1,nmur,nlumi)
    c2f(-1,:,whichlumi) = c2m(1,:)
    c2f(0 ,:,whichlumi) = c2m(2,:) + c2m(3,:)
    c2f( 1,:,whichlumi) = c2m(2,:)
    cLf(-1,:,whichlumi) = cLm(1,:)
    cLf(0 ,:,whichlumi) = cLm(2,:) + cLm(3,:)
    cLf( 1,:,whichlumi) = cLm(2,:)
    c3f(-1,:,whichlumi) = c3m(1,:)
    c3f(0 ,:,whichlumi) = c3m(2,:) + c3m(3,:)
    c3f( 1,:,whichlumi) = c3m(2,:)
  end subroutine set_lumi

end module mod_coeff_fcts
