! dis.ex: reads the flags, initialises LHAPDF, runs Vegas over the integrand and prints the result.
program main
  use mod_types
  use mod_consts_dp
  use mod_parser
  use mod_params
  use mod_integrand
  use mod_vegas
  implicit none
  character(strlen) :: input_file
  integer, parameter :: infile_dev = 77, outdev = 6
  real(dp) :: vg_result, vg_error, vg_chi2
  integer :: ndim
  real :: start, finish

  print *, '#################################################'
  print *, '#      Massive charged-current DIS at NNLO      #'
  print *, '#               arXiv:2606.21702                #'
  print *, '#################################################'
  call cpu_time(start)

  if (log_val_opt('-h') .or. log_val_opt('--help')) then
     write(outdev,*) 'Usage: dis.ex -flag value ...   (logical flags: -flag on the command line, -flag true in a file)'
     write(outdev,*) ''
     call help_params(outdev)
     stop
  endif
  write(outdev,*) '# ', adjustl(trim(command_line()))
  write(outdev,*) '# '

  !-- flags (optionally from a file, overruled by the command line)
  input_file = trim(string_val_opt('-f',''))
  if (input_file .ne. '') call parse_file(input_file,infile_dev,outdev)
  call get_params()
  if (.not. ta_CheckAllArgsUsed(outdev)) then
     print *, 'problem with command line'
     stop
  endif

  !-- PDFs and alpha_s, derived parameters
  call InitPDFset(pdfset)
  call InitPDF(pdfmem)
  call init_alphas_scheme()
  call set_params()
  call set_gridfile()
  write(outdev,*) '#'
  call print_params(outdev)

  !-- integration dimension: Q2 unless fixed, xr unless fixed by -myxr (with -myxbj the xr dimension is sampled
  !-- but not used, which keeps the random-number sequence of earlier versions), the partonic variable from NLO on
  ndim = 0
  if (doPSreg) ndim = ndim+1
  if (.not. fixQ2) ndim = ndim+1
  if (.not. fixxr) ndim = ndim+1
  call vegas_integrate(ndim,xsect_ci,vg_result,vg_error,vg_chi2)

  !-- final printout
  write(outdev,*) '################################################### '
  write(outdev,*) '#'
  write(outdev,*) '# ', adjustl(trim(command_line()))
  write(outdev,*) '# '
#if defined(GIT_VERSION)
  write(outdev,'(A,A)') " # Git version: ", GIT_VERSION
#endif
  write(outdev,*) '# '
  call print_params(outdev)
  write(outdev,*) '################################################### '
  write(outdev,*) '# '
  write(outdev,*) '# Result:         ', vg_result, unit_label()
  write(outdev,*) '# Error:          ', vg_error, unit_label()
  write(outdev,*) '# Chi2/Iteration: ', vg_chi2
  write(outdev,*) '# '
  write(outdev,*) '################################################### '
  call cpu_time(finish)
  print *, '# Time = ',finish-start

contains

  function unit_label() result(s)
    character(2) :: s
    s = '  '
    if (units==GeVtoFb) s = 'fb'
    if (units==GeVtoPb) s = 'pb'
    if (units==GeVtoNb) s = 'nb'
  end function unit_label

end program main
