module mod_cis_lo_1
  use mod_types
  use mod_consts_dp
  use mod_params
  implicit none
  private

  public :: ci_q_1_lo

contains

  subroutine ci_q_1_lo(nmur,z,c2_S_lo_C,cL_S_lo_C,c3_S_lo_C)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: z
    real(dp), intent(out) :: c2_S_lo_C(3,nmur),cL_S_lo_C(3,nmur),c3_S_lo_C(3,nmur)
    real(dp) :: inv

    ! S -> C (Sb -> Cb)

    inv = ((one + z)**(-1))

    c2_S_lo_C = spread([ one, zero, zero ],2,nmur)
    cL_S_lo_C = spread([ inv*z, zero ,zero ],2,nmur)
    c3_S_lo_C = spread([ inv, zero ,zero ],2,nmur)

  end subroutine ci_q_1_lo

end module mod_cis_lo_1
