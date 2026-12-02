! Evaluates every coefficient-function routine at the points of a file (default points.txt; xr z per line, xr the
! rescaled partonic variable of the respective process, x(1 + n^2 z) for n masses) and at LL = log(mu^2/Q2) = 0,
! +log 4, -log 4. Output per line: label xr z LL  c2(delta plus regular) cL(...) c3(...)
! The NNLO 1m routines are also called through the single-channel path (get_GPLs_nnlo_1_split, label *_split).
program coeff_eval
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_gpls
  use mod_cis_lo_1
  use mod_cis_nlo_1
  use mod_cis_nnlo_0
  use mod_cis_nnlo_1
  use mod_cis_nnlo_2
  use mod_cis_nnlo_3
  implicit none
  real(dp) :: xr, z, LL(1), GP(nGPLs), c2(3,1), cL(3,1), c3(3,1), Lv(3)
  integer :: io, k, ch
  character(400) :: pfile
  Lv = [zero, log(four), -log(four)]
  call get_params()
  call set_params()   ! sets onet = 1 - 2 buff (the 3m routine clamps xr3 to [buff, onet])
  pfile = 'points.txt'
  if (command_argument_count() > 0) call get_command_argument(1, pfile)
  open(10, file=trim(pfile), status='old')
  do
     read(10,*,iostat=io) xr, z
     if (io /= 0) exit
     do k = 1, 3
        LL = Lv(k)
        call ci_q_1_lo(1, z, c2, cL, c3);                         call out('LO_q1')
        call get_GPLs(1, 1, xr, z, GP)
        call ci_q_1_nlo(1, LL, GP, c2, cL, c3);                   call out('NLO_q1')
        call ci_g_1_nlo(1, 1, LL, GP, c2, cL, c3);                call out('NLO_g1')
        call get_GPLs(2, 0, xr, z, GP)
        call ci_q_0_nnlo_HQ_ns(1, three, one, LL, GP, c2, cL, c3); call out('NNLO_q0')
        call ci_g_0_nnlo_HQ(1, three, one, 1, LL, GP, c2, cL, c3); call out('NNLO_g0')
        call get_GPLs(2, 1, xr, z, GP)
        call ci_q_1_nnlo_ns_C(1, three, one, LL, GP, c2, cL, c3);  call out('NNLO_q1_ns')
        call ci_q_1_nnlo_ns_Cb(1, three, one, LL, GP, c2, cL, c3); call out('NNLO_q1_nsb')
        call ci_q_1_nnlo_ps_C(1, three, one, LL, GP, c2, cL, c3);  call out('NNLO_q1_ps')
        call ci_g_1_nnlo(1, three, one, 1, LL, GP, c2, cL, c3);    call out('NNLO_g1')
        !-- the single-channel path (-isolate_channel) must give the same numbers
        do ch = 1, 4
           call get_GPLs_nnlo_1_split(ch, xr, z, GP)
           select case(ch)
           case(1); call ci_q_1_nnlo_ns_C(1, three, one, LL, GP, c2, cL, c3);  call out('NNLO_q1_ns_split')
           case(2); call ci_q_1_nnlo_ns_Cb(1, three, one, LL, GP, c2, cL, c3); call out('NNLO_q1_nsb_split')
           case(3); call ci_q_1_nnlo_ps_C(1, three, one, LL, GP, c2, cL, c3);  call out('NNLO_q1_ps_split')
           case(4); call ci_g_1_nnlo(1, three, one, 1, LL, GP, c2, cL, c3);    call out('NNLO_g1_split')
           end select
        enddo
        call get_GPLs(2, 2, xr, z, GP)
        call ci_q_2_nnlo_CCb(1, three, one, LL, GP, c2, cL, c3);   call out('NNLO_q2')
        call ci_q_3_nnlo_CCCb(xr, z, 1, three, one, LL, c2, cL, c3); call out('NNLO_q3')
     enddo
  enddo
contains
  subroutine out(lab)
    character(*), intent(in) :: lab
    write(*,'(a,1x,3es26.17e3,9es26.17e3)') lab, xr, z, LL(1), c2(:,1), cL(:,1), c3(:,1)
  end subroutine out
end program coeff_eval
