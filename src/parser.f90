! Command-line options -flag value (or -flag / -noflag for logicals), optionally from a file (-f file, one
! "-flag value" per line, # comments) that the command line overrides. Every command-line argument must be used.
! A value longer than strlen characters is an error, never truncated.
module mod_parser
  use mod_types
  use mod_consts_dp, only: strlen
  implicit none
  private
  public :: command_line, log_val_opt, string_val_opt, int_val_opt, real_val_opt, log_val_opt_witharg
  public :: ta_CheckAllArgsUsed, parse_file
  integer, parameter :: max_arg_len = strlen, max_line_len = 600, max_args = 100
  logical, allocatable, save :: argsused(:)
  character(max_arg_len), save :: file_name(max_args), file_value(max_args)
  integer, save :: nfile = 0
contains

  function command_line()
    character(len=max_line_len) :: command_line
    character(len=max_arg_len) :: s
    integer :: i
    call get_command_argument(0, command_line)
    do i = 1, command_argument_count()
       call get_command_argument(i, s)
       command_line = trim(command_line)//' '//trim(s)
    end do
  end function command_line

  !-- position of opt on the command line (first occurrence, marked as used), 0 if absent
  integer function argpos(opt)
    character(len=*), intent(in) :: opt
    character(len=max_arg_len) :: s
    integer :: i
    if (.not. allocated(argsused)) then
       allocate(argsused(command_argument_count()))
       argsused = .false.
    endif
    argpos = 0
    do i = 1, command_argument_count()
       call get_command_argument(i, s)
       if (trim(s) == trim(opt)) then
          argpos = i
          argsused(i) = .true.
          return
       endif
    end do
  end function argpos

  !-- the value of -opt: command line, else file, else found = .false.
  subroutine lookup(opt, val, found)
    character(len=*), intent(in) :: opt
    character(len=max_arg_len), intent(out) :: val
    logical, intent(out) :: found
    integer :: i, n
    found = .false.
    i = argpos(opt)
    if (i > 0) then
       if (i == command_argument_count()) stop 'option without value: '//trim(opt)
       call get_command_argument(i+1, val, n)
       if (n > max_arg_len) stop 'value too long (more than 200 characters): '//trim(opt)
       argsused(i+1) = .true.
       found = .true.
       return
    endif
    do i = 1, nfile
       if (trim(file_name(i)) == trim(opt)) then
          val = file_value(i)
          found = .true.
       endif
    end do
  end subroutine lookup

  !-- -opt / -noopt on the command line (no value), or "-opt true|false" in the file
  logical function log_val_opt(opt, default_val)
    character(len=*), intent(in) :: opt
    logical, intent(in), optional :: default_val
    integer :: i, j, k
    log_val_opt = .false.
    if (present(default_val)) log_val_opt = default_val
    do k = 1, nfile
       if (trim(file_name(k)) == trim(opt)) read(file_value(k),*) log_val_opt
    end do
    i = argpos(opt)
    j = argpos(opt(1:1)//'no'//trim(opt(2:)))
    if ((i > 0) .neqv. (j > 0)) log_val_opt = (i > 0)
  end function log_val_opt

  function string_val_opt(opt, default_val)
    character(len=max_arg_len) :: string_val_opt
    character(len=*), intent(in) :: opt, default_val
    logical :: found
    call lookup(opt, string_val_opt, found)
    if (.not. found) string_val_opt = default_val
  end function string_val_opt

  integer function int_val_opt(opt, default_val)
    character(len=*), intent(in) :: opt
    integer, intent(in) :: default_val
    character(len=max_arg_len) :: s
    logical :: found
    call lookup(opt, s, found)
    int_val_opt = default_val
    if (found) read(s,*,err=1) int_val_opt
    return
1   stop 'cannot read the value of '//trim(opt)
  end function int_val_opt

  real(dp) function real_val_opt(opt, default_val)
    character(len=*), intent(in) :: opt
    real(dp), intent(in) :: default_val
    character(len=max_arg_len) :: s
    logical :: found
    call lookup(opt, s, found)
    real_val_opt = default_val
    if (found) read(s,*,err=1) real_val_opt
    return
1   stop 'cannot read the value of '//trim(opt)
  end function real_val_opt

  !-- logical with a value: -opt true|false
  logical function log_val_opt_witharg(opt, default_val)
    character(len=*), intent(in) :: opt
    logical, intent(in) :: default_val
    character(len=max_arg_len) :: s
    logical :: found
    call lookup(opt, s, found)
    log_val_opt_witharg = default_val
    if (found) read(s,*,err=1) log_val_opt_witharg
    return
1   stop 'cannot read the value of '//trim(opt)
  end function log_val_opt_witharg

  !-- all command-line arguments used; otherwise list the others and stop
  logical function ta_CheckAllArgsUsed(errdev)
    integer, intent(in) :: errdev
    character(len=max_arg_len) :: s
    integer :: i
    ta_CheckAllArgsUsed = .true.
    if (command_argument_count() == 0) return
    if (.not. allocated(argsused)) stop 'problem with command line; run with -h to see the options'
    if (all(argsused)) return
    write(errdev,*) 'ERROR: the following args were not recognized'
    do i = 1, size(argsused)
       if (.not. argsused(i)) then
          call get_command_argument(i, s)
          write(errdev,*) trim(s)
       end if
    end do
    stop
  end function ta_CheckAllArgsUsed

  subroutine parse_file(filename, idev, outdev)
    character(*), intent(in) :: filename
    integer, intent(in) :: idev, outdev
    character(max_line_len) :: line
    integer :: io, k
    open(unit=idev, file=filename, status='old', iostat=io)
    if (io /= 0) stop 'cannot open the options file'
    nfile = 0
    do
       read(idev,'(A)',iostat=io) line
       if (io /= 0) exit
       if (len_trim(line) == max_line_len) stop 'line too long in the options file'
       line = adjustl(line)
       if (line(1:1) == '#' .or. line == '') cycle
       nfile = nfile+1
       if (nfile > max_args) stop 'too many lines in the options file'
       k = scan(line,' ')
       file_name(nfile) = line(1:k-1)
       if (len_trim(adjustl(line(k+1:))) > max_arg_len) stop 'value too long (more than 200 characters) in the options file'
       file_value(nfile) = adjustl(line(k+1:))
       k = scan(file_value(nfile),'#')
       if (k > 0) file_value(nfile) = file_value(nfile)(1:k-1)
       if (file_value(nfile) == '') then
          write(outdev,*) 'no value for ', trim(file_name(nfile)), ' in ', trim(filename)
          stop
       endif
    enddo
    close(idev)
  end subroutine parse_file

end module mod_parser
