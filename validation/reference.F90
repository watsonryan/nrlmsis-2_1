! 2026-12-25: Independent NRLMSIS 2.1 validation driver, legacy input and output units.
!> @file reference.F90
!! @brief Run the original NRL atmosphere model on legacy point records.
!! @author Watson

!> @brief Read a year and day code followed by fourteen real inputs per record.
!! Supply one whitespace-separated record per line.
!! Choose daily or storm as the first argument. Write ten density fields in
!! legacy CGS order and temperature in kelvin, preserving missing species.
!! @return Normal termination at end of input. An invalid mode or record causes an error stop.
program reference
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use msis_constants, only : rp, dmissing
  use msis_init, only : msisinit
  use msis_calc, only : msiscalc
  implicit none
  integer :: iyd, ios, parsed  !< Year and day code, input and parsing status.
  integer :: i, n, fields  !< Column, chunk length and number of input fields.
  character(512) :: chunk  !< Characters from one nonadvancing read.
  character(:), allocatable :: line  !< One complete input record.
  character :: previous  !< Previous character, normalizing whitespace to a space.
  character(16) :: mode  !< Geomagnetic mode selected by the caller.
  real(4) :: sw(25)  !< Legacy switches, as required by MSISINIT.
  real(kind=rp) :: u(14), t, dn(10)  !< Inputs in MSISCALC precision, temperature in K and densities before CGS conversion.
  call get_command_argument(1, mode)
  if (mode /= "daily" .and. mode /= "storm") error stop "Invalid Ap mode"
  sw = 1.0
  if (mode == "storm") sw(9) = -1.0
  call msisinit(switch_legacy=sw)
  ios = 0
  do while (.not. is_iostat_end(ios))
    ! A list-directed read from stdin can span records, silently discard extra
    ! fields or reuse prior values on a null item or '/' terminator.
    line = ''
    do
      read(*,'(A)',advance='no',iostat=ios,size=n) chunk
      if (is_iostat_end(ios)) exit
      if (ios > 0) error stop "Unreadable driver record"
      line = line // chunk(:n)
      if (is_iostat_eor(ios)) exit
    end do
    if (is_iostat_end(ios) .and. len(line) == 0) exit
    if (verify(line, '0123456789.+-Ee '//achar(9)) /= 0) error stop "Invalid driver character"
    fields = 0
    previous = ' '
    do i = 1,len(line)
      if (line(i:i) == ' ' .or. line(i:i) == achar(9)) then
        previous = ' '
        cycle
      end if
      if (previous == ' ') then
        fields = fields + 1
      else if (index('+-',line(i:i)) /= 0 .and. index('Ee',previous) == 0) then
        error stop "Missing field separator"
      end if
      previous = line(i:i)
    end do
    if (fields /= 15) error stop "Expected 15 driver fields"
    read(line,*,iostat=parsed) iyd,u
    if (parsed /= 0) error stop "Invalid driver record"
    if (.not. all(ieee_is_finite(u))) error stop "Nonfinite driver record"
    call msiscalc(real(mod(iyd,1000),rp),u(1),u(2),u(3),u(4),u(6),u(7),u(8:14),t,dn)
    where (dn /= dmissing) dn = dn*1.0e-6_rp
    if (dn(1) /= dmissing) dn(1) = dn(1)*1.0e3_rp
    write(*,'(11(1X,ES24.16E3))') dn(5),dn(4),dn(2),dn(3),dn(7),dn(1),dn(6),dn(8),dn(9),dn(10),t
  end do
end program
