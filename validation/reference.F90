! 2026-12-25: Independent NRLMSIS 2.1 validation driver, legacy input and output units.
!> @file reference.F90
!! @brief Run the original NRL atmosphere model on legacy point records.
!! @author Watson

!> @brief Read a year and day code followed by fourteen real inputs per record.
!! Choose daily or storm as the first argument. Write ten density fields in
!! legacy CGS order and temperature in kelvin, preserving missing species.
!! @return Normal termination at end of input. An invalid mode or record causes an error stop.
program reference
  use msis_constants, only : rp, dmissing
  use msis_init, only : msisinit
  use msis_calc, only : msiscalc
  implicit none
  integer :: iyd, ios  !< Year and day code and input status.
  character(16) :: mode  !< Geomagnetic mode selected by the caller.
  real(4) :: sw(25), x(14)  !< Legacy switches and single-precision input fields.
  real(kind=rp) :: u(14), t, dn(10)  !< Promoted inputs, temperature in K and model densities before CGS conversion.
  call get_command_argument(1, mode)
  if (mode /= "daily" .and. mode /= "storm") error stop "Invalid Ap mode"
  sw = 1.0
  if (mode == "storm") sw(9) = -1.0
  call msisinit(switch_legacy=sw)
  do
    read(*,*,iostat=ios) iyd,x
    if (ios<0) exit
    if (ios>0) error stop "Invalid driver record"
    u=x
    call msiscalc(real(mod(iyd,1000),rp),u(1),u(2),u(3),u(4),u(6),u(7),u(8:14),t,dn)
    where (dn /= dmissing) dn = dn*1.0e-6_rp
    if (dn(1) /= dmissing) dn(1) = dn(1)*1.0e3_rp
    write(*,'(11(1X,ES24.16E3))') dn(5),dn(4),dn(2),dn(3),dn(7),dn(1),dn(6),dn(8),dn(9),dn(10),t
  end do
end program
