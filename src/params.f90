! All command-line flags and the parameters derived from them.
module mod_params
  use mod_types
  use mod_consts_dp
  use mod_parser
  implicit none
  private

  !-- masses and electroweak inputs (G_mu scheme)
  real(dp), public, save :: mb, mc, mw, mz, Gf, aem, sw, mwsq

  !-- QCD
  integer,  public, parameter :: nf = 3
  real(dp), public, parameter :: Cf = four/three
  real(dp), public, parameter :: Ca = three
  real(dp), public, parameter :: tr = half
  real(dp), public, save :: Cf_col = Cf
  real(dp), public, save :: Ca_col = Ca
  real(dp), public, save :: tr_col = tr
  real(dp), public, parameter :: xn = 3.0_dp

  !-- process
  integer, public, save :: proc_id, imass, withCKM, imode, imode_with_as
  !-- names of -process (proc_id 1..6) and -observable (imode 1..4)
  character(7), parameter, public :: process_name(6) = ['0m     ','lp_1m3m','lp_0m2m','1m     ','2m     ','3m     ']
  character(4), parameter, public :: observable_name(4) = ['F2  ','FL  ','F3  ','xsec']
  !-- -beam: incoming neutrino (W+ exchange) or antineutrino (W-); beam_sign = +1 or -1
  character(5), parameter, public :: beam_name(2) = ['nu   ','nubar']
  integer, public, save :: ibeam
  real(dp), public, save :: beam_sign
  integer, public, save :: alphas_from_pdf, isolate_channel, my_iord
  character(30), public, save :: corr
  real(dp), public, save :: costh_c, sinth_c, sinth_c_in
  real(dp), public, save :: mq, msq_eff, fact2L, fact3
  real(dp), public, save :: myQ2, myxr, myxbj
  logical, public, save :: fixQ2, fixxr, fixxbj, doPSreg
  logical, public, save :: cgl_mp_consistent, isoscalar_correction
  real(dp), public, save :: nh_eval, target_Z, target_A
  integer, public, parameter :: nlumi = 10
  integer, public, parameter :: nGPLs = 256

  !-- collider energy and scales
  real(dp), public, save :: sh, xmuR, xmuF
  integer, public, save :: scale_choice

  !-- cuts, PDFs, output
  real(dp), public, save :: Q2min
  character(strlen), public, save :: pdfset
  integer, public, save :: pdfmem
  real(dp), public, save :: units
  real(dp), public, save :: buff, onet

  !-- Vegas
  integer, public, save :: vegasNc0, vegasNc1, vegasIt0, vegasIt1, seed
  character(strlen), public :: gridfile
  logical, public, save :: writegrid, readgrid

  public :: get_params, set_params, set_gridfile, help_params, print_params

contains

  subroutine get_params()
    character(30) :: str_units
    real(dp) :: ecoll
    integer :: i
    !-- masses and electroweak inputs
    mb = real_val_opt('-mb',5._dp)
    mc = real_val_opt('-mc',1.5_dp)
    mz = real_val_opt('-mz',91.1876_dp)
    mw = real_val_opt('-mw',80.419_dp)
    Gf = real_val_opt('-Gf',1.16639E-5_dp)
    !-- process
    corr     = trim(string_val_opt('-corr','lo'))
    proc_id = name_index(string_val_opt('-process','1m'),process_name,'-process')
    i = int_val_opt('-proc_id',0)          !-- old numeric form
    if (i.ne.0) proc_id = i
    imode = name_index(string_val_opt('-observable','xsec'),observable_name,'-observable')
    i = int_val_opt('-imode',0)            !-- old numeric form
    if (i.ne.0) imode = i
    ibeam = name_index(string_val_opt('-beam','nu'),beam_name,'-beam')
    withCKM  = int_val_opt('-withCKM',1)
    imode_with_as = int_val_opt('-imode_with_as',0)
    myQ2  = real_val_opt('-myQ2',-1._dp)
    myxr  = real_val_opt('-myxr',-1._dp)
    myxbj = real_val_opt('-myxbj',-1._dp)
    costh_c    = real_val_opt('-costh_c', 0.97462_dp)
    sinth_c_in = real_val_opt('-sinth_c', -one)
    ecoll = real_val_opt('-ecoll',43.3323_dp)
    sh = ecoll**2
    xmuR = real_val_opt('-xmuR',one)
    xmuF = real_val_opt('-xmuF',one)
    scale_choice = int_val_opt('-scale_choice',0)
    if (scale_choice.ne.0 .and. scale_choice.ne.1) then
       write(6,*) 'invalid -scale_choice option: ', scale_choice, ' (use 0 or 1)'
       stop
    endif
    pdfset = trim(string_val_opt('-pdf','NNPDF31_nlo_as_0118'))
    pdfmem = int_val_opt('-pdfmem',0)
    alphas_from_pdf = int_val_opt('-alphas_from_pdf',0)
    cgl_mp_consistent = log_val_opt_witharg('-cgl_mp_consistent',.true.)
    nh_eval = real_val_opt('-nh_eval',one)
    isoscalar_correction = log_val_opt('-isoscalar_correction',.false.)
    target_Z = real_val_opt('-target_Z',one)
    target_A = real_val_opt('-target_A',one)
    if (isoscalar_correction .and. target_A.le.zero) then
       write(6,*) 'invalid -target_A option: ', target_A, ' (must be > 0)'
       stop
    endif
    select case(trim(string_val_opt('-isolate_channel','all')))
    case('all');   isolate_channel = 0
    case('nsq');   isolate_channel = 1
    case('nsqb');  isolate_channel = 2
    case('ps');    isolate_channel = 3
    case('gluon'); isolate_channel = 4
    case('quark'); isolate_channel = 5
    case default
       write(6,*) 'invalid -isolate_channel option (use all/nsq/nsqb/ps/gluon/quark)'
       stop
    end select
    !-- cuts, output
    Q2min = real_val_opt('-Q2min',1._dp)
    str_units = trim(string_val_opt('-units','pb'))
    if (str_units=='fb') then
       units = GeVtoFb
    elseif (str_units=='pb') then
       units = GeVtoPb
    elseif (str_units=='nb') then
       units = GeVtoNb
    else
       print *, 'units not implemented'
       stop
    endif
    buff = real_val_opt('-buff',1E-8_dp)
    !-- Vegas
    vegasIt0 = int_val_opt('-vegasIt0',5)
    vegasNc0 = int_val_opt('-vegasNc0',10000)
    vegasIt1 = int_val_opt('-vegasIt1',10)
    vegasNc1 = int_val_opt('-vegasNc1',50000)
    seed = int_val_opt('-seed',0)
    gridfile  = trim(string_val_opt('-gridfile','auto'))
    writegrid = log_val_opt('-writegrid',.false.)
    readgrid  = log_val_opt('-readgrid',.false.)
    if (writegrid .and. readgrid) then
       print *, 'cannot both write and read grid'
       stop
    endif
  end subroutine get_params

  !-- derived parameters
  subroutine set_params()
    real(dp) :: c_cv,c_ca,calN2L,calN3
    complex(dp) :: cmw2,cmz2,csw2
    !-- G_mu scheme (complex arithmetic kept: it fixes the rounding of earlier versions)
    cmz2 = mz**2
    cmw2 = mw**2
    mwsq = mw**2
    csw2 = one - cmw2/cmz2
    aem = sqrt2*Gf*abs(cmw2*csw2)/pi
    sw = real(sqrt(csw2),dp)

    onet = 1._dp - 2._dp * buff
    if (withCKM .eq. 1) then
       if (sinth_c_in.ge.zero) then
          sinth_c = sinth_c_in
       else
          sinth_c = sqrt(one-costh_c**2)
       endif
    else
       costh_c = one
       sinth_c = zero
    endif

    fixQ2  = myQ2.ge.zero
    fixxr  = myxr.ge.zero
    fixxbj = myxbj.ge.zero
    if (fixxr .and. fixxbj) then
       write(6,*) 'both -myxr and -myxbj set: choose only one'
       stop
    endif

    !-- the plus/regular pieces (integral over the partonic variable) from NLO on
    select case(corr)
    case('lo');   my_iord = 0; doPSreg = .false.
    case('nlo');  my_iord = 1; doPSreg = .true.
    case('nnlo'); my_iord = 2; doPSreg = .true.
    case default
       print *, 'wrong -corr (use lo, nlo, nnlo)'
       stop
    end select

    !-- number of massive quarks in the coefficient functions
    select case(proc_id)
    case(1,2,3); imass = 0
    case(4); imass = 1
    case(5); imass = 2
    case(6); imass = 3
    case default
       print *, 'wrong -proc_id (use 1..6)'
       stop
    end select
    if (imode.lt.1 .or. imode.gt.4) then
       print *, 'wrong -imode (use 1..4)'
       stop
    endif
    mq      = mc
    msq_eff = (imass*mq)**2
    beam_sign = one
    if (ibeam.eq.2) beam_sign = -one

    !-- normalisation of the reduced cross section (incoming (anti)neutrino, N_pol = 1)
    c_cv = sqrt2/four/sw
    c_ca = c_cv
    calN2L = c_cv**2+c_ca**2
    calN3  = two*c_cv*c_ca
    fact2L = fourpi*aem**2*(c_cv**2+c_ca**2)*calN2L
    fact3  = fourpi*aem**2*c_cv*c_ca*calN3
  end subroutine set_params

  !-- -gridfile auto: grid/dis_<process>_<order>_<observable>_..._.grid from the process and the kinematics
  subroutine set_gridfile()
    character(strlen) :: tmpfile
    character(16) :: chs
    tmpfile = 'dis'
    tmpfile = trim(tmpfile)//'_'//trim(process_name(proc_id))//'_'//trim(corr)//'_'//trim(observable_name(imode))
    if (ibeam.eq.2) tmpfile = trim(tmpfile)//'_nubar'
    if (isolate_channel.ne.0) then
       write(chs,'(I0)') isolate_channel
       tmpfile = trim(tmpfile)//'_ch'//trim(chs)
    endif
    write(chs,'(F0.2)') sqrt(sh)
    tmpfile = trim(tmpfile)//'_ecoll'//trim(chs)
    if (fixQ2) then
       write(chs,'(ES10.3)') myQ2
       tmpfile = trim(tmpfile)//'_Q2_'//trim(adjustl(chs))
    endif
    if (fixxbj) then
       write(chs,'(ES10.3)') myxbj
       tmpfile = trim(tmpfile)//'_xbj_'//trim(adjustl(chs))
    endif
    if (fixxr) then
       write(chs,'(ES10.3)') myxr
       tmpfile = trim(tmpfile)//'_xr_'//trim(adjustl(chs))
    endif
    if (gridfile .eq. 'auto') gridfile = tmpfile
    gridfile = './grid/'//trim(gridfile)//'.grid'
  end subroutine set_gridfile

  subroutine help_params(idev)
    integer, intent(in) :: idev
    write(idev,*) 'Process and order'
    write(idev,*) ' -process 1m     1m: nu N -> c + X, massive charm, nf=3 (main process)'
    write(idev,*) '                 0m: massive-quark virtual correction to massless CC DIS (nf=4)'
    write(idev,*) '                 2m, 3m: NNLO 2-mass / 3-mass contributions'
    write(idev,*) '                 lp_1m3m, lp_0m2m: Bluemlein leading-power NNLO coefficients (H-type, L-type)'
    write(idev,*) ' -beam nu        nu: incoming neutrino (W+ exchange), nubar: antineutrino (W-), all processes'
    write(idev,*) ' -corr lo        lo, nlo or nnlo: the correction of that order alone'
    write(idev,*) ' -observable xsec  F2, FL, F3 or xsec (reduced cross section)'
    write(idev,*) ' -imode_with_as 0  F2/FL/F3: 1 multiplies by (as/2pi)^order'
    write(idev,*) ' -isolate_channel all  all, nsq, nsqb, ps, gluon, quark (= nsq+nsqb+ps)'
    write(idev,*) ' -nh_eval 1      weight of the heavy-quark-loop (nh) NNLO pieces'
    write(idev,*) ''
    write(idev,*) 'Kinematics'
    write(idev,*) ' -ecoll 43.3323  sqrt(s) = sqrt(mp^2 + me^2 + 2 mp E)'
    write(idev,*) ' -myQ2 -1        fixed Q2 (integrated over if < 0)'
    write(idev,*) ' -myxbj -1       fixed Bjorken x; internally xr = xbj*(1+mc^2/Q2)'
    write(idev,*) ' -myxr -1        fixed xr (alternative to -myxbj)'
    write(idev,*) ' -Q2min 1        lower limit of the Q2 integration (not used with -myQ2)'
    write(idev,*) ' -cgl_mp_consistent true  s - mp^2 instead of s in y, xr_min and Q2max (xsec)'
    write(idev,*) ' -buff 1e-8      distance of the integration variables from 0 and 1'
    write(idev,*) ''
    write(idev,*) 'Scales, PDFs, couplings'
    write(idev,*) ' -scale_choice 0  0: mu = sqrt(Q2), 1: mu = sqrt(Q2+mc^2)'
    write(idev,*) ' -xmuR 1 -xmuF 1  scale factors'
    write(idev,*) ' -pdf NNPDF31_nlo_as_0118 -pdfmem 0  LHAPDF set and member'
    write(idev,*) ' -alphas_from_pdf 0  0: internal two-loop alpha_s matched to the PDF at mZ,'
    write(idev,*) '                     1: LHAPDF alpha_s, 2: internal fixed nf=3'
    write(idev,*) ' -isoscalar_correction  isospin average with -target_Z 1 -target_A 1'
    write(idev,*) ' -withCKM 1 -costh_c 0.97462 -sinth_c -1  CKM (sinth_c < 0: unitarity)'
    write(idev,*) ' -mc 1.5 -mb 5   charm mass; bottom mass (internal alpha_s only)'
    write(idev,*) ' -Gf 1.16639e-5 -mw 80.419 -mz 91.1876  electroweak inputs (G_mu scheme)'
    write(idev,*) ''
    write(idev,*) 'Integration'
    write(idev,*) ' -vegasIt0 5 -vegasNc0 10000  warm-up iterations and points'
    write(idev,*) ' -vegasIt1 10 -vegasNc1 50000  final iterations and points'
    write(idev,*) ' -seed 0 -gridfile auto -writegrid -readgrid'
    write(idev,*) ' -units pb       fb, pb or nb (xsec)'
    write(idev,*) ' -f file         read further options from file'
    write(idev,*) ''
    write(idev,*) 'The old numeric forms -proc_id 1..6 (0m, lp_1m3m, lp_0m2m, 1m, 2m, 3m) and -imode 1..4'
    write(idev,*) '(F2, FL, F3, xsec) are still accepted.'
  end subroutine help_params

  subroutine print_params(outdev)
    integer, intent(in) :: outdev
    write(outdev,*) '# process = ', trim(process_name(proc_id)), '  corr = ', trim(corr), &
         '  observable = ', trim(observable_name(imode)), '  beam = ', trim(beam_name(ibeam))
    write(outdev,*) '# imode_with_as = ', imode_with_as, '  isolate_channel = ', isolate_channel
    write(outdev,*) '# sqrt(s) = ', sqrt(sh), '  Q2min = ', Q2min, '  cgl_mp_consistent = ', cgl_mp_consistent
    write(outdev,*) '# mc = ', mc, '  scale_choice = ', scale_choice, '  xmuR = ', xmuR, '  xmuF = ', xmuF
    write(outdev,*) '# pdf = ', trim(adjustl(pdfset)), '  member = ', pdfmem, '  alphas_from_pdf = ', alphas_from_pdf
    write(outdev,*) '# withCKM = ', withCKM, '  costh_c = ', costh_c, '  sinth_c = ', sinth_c
    write(outdev,*) '# nh_eval = ', nh_eval, '  isoscalar_correction = ', isoscalar_correction, &
         '  target_Z = ', target_Z, '  target_A = ', target_A
    write(outdev,*) '# Gf = ', Gf, '  mw = ', mw, '  mz = ', mz
    write(outdev,*) '# vegas: It0 = ', vegasIt0, ' Nc0 = ', vegasNc0, ' It1 = ', vegasIt1, ' Nc1 = ', vegasNc1, ' seed = ', seed
    write(outdev,*) '# buff = ', buff
    write(outdev,*) '#'
  end subroutine print_params

  !-- position of a flag value in a list of names (case-insensitive)
  function name_index(val,names,flag) result(k)
    character(*), intent(in) :: val, names(:), flag
    integer :: k
    do k = 1, size(names)
       if (lower(trim(adjustl(val))) == lower(trim(names(k)))) return
    enddo
    write(6,*) 'invalid ', flag, ' option ', trim(val), '; use one of: ', (trim(names(k))//' ', k = 1, size(names))
    stop
  end function name_index

  function lower(s) result(t)
    character(*), intent(in) :: s
    character(len(s)) :: t
    integer :: j
    t = s
    do j = 1, len(s)
       if (s(j:j) >= 'A' .and. s(j:j) <= 'Z') t(j:j) = achar(iachar(s(j:j)) + 32)
    enddo
  end function lower

end module mod_params
