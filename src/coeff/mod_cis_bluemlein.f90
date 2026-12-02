module mod_cis_bluemlein
  use mod_types
  use mod_consts_dp
  use mod_params
  use mod_hpl
  implicit none
  private

  public :: L_q_ns_2_WpW, H_q_ns_2_WpW, H_q_ns_2_WmW, H_q_ps_2, H_g_2, L_g_2, H_g_1, H_q_ns_0_WpW, H_q_ns_1_WpW

contains

  subroutine H_g_1(x,z,nmur,LL,H2,HL,H3)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: H2(3,nmur),HL(3,nmur),H3(3,nmur)
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2(1,:) = zero
    H2(2,:) = zero
    H2(3,:) = 2*(-1 + 8*x - 8*x**2 - (1 - 2*x + 2*x**2)*h1(1)) + (2 - 4*x + 4*x**2)*h1(2) + (-1 + 2*x - 2*x**2)*log(z)

    ! LL^1 piece (c2 = c3, cL = 0); x2 because get_ci maps H_g_1 with a factor 1/2
    H2(3,:) = H2(3,:) + 2*LL*tr_col*(-1+2*x-2*x**2)

    HL(1,:) = zero
    HL(2,:) = zero
    HL(3,:) = -8*(-1 + x)*x

    H3(1,:) = zero
    H3(2,:) = zero
    H3(3,:) = (1 - 2*x + 2*x**2)*log(z)

    ! LL^1 piece (identical to H2's)
    H3(3,:) = H3(3,:) + 2*LL*tr_col*(-1+2*x-2*x**2)

  end subroutine H_g_1

  subroutine H_q_ns_1_WpW(x,z,nmur,LL,H2,HL,H3)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: H2(3,nmur),HL(3,nmur),H3(3,nmur)
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2(1,:) = -15.57973626739291_dp*Cf_col
    H2(2,:) = Cf_col*(3/(-1 + x) - (4*h1(2))/(-1 + x))
    H2(3,:) = (-0.3333333333333333_dp*Cf_col*(18 - 6*x - 12*x**2 - 6*(1 + x**2)*h1(1) + 6*(-1 + x**2)*h1(2)))/(-1 + x)

    ! LL^1 pieces (c2 = c3); x2 because get_ci maps H_q_ns_1_WpW with a factor 1/2
    H2(1,:) = H2(1,:) + 2*LL*Cf_col*(-1.5_dp)
    H2(2,:) = H2(2,:) + 2*LL*Cf_col*(-2._dp)/(1-x)
    H2(3,:) = H2(3,:) + 2*LL*Cf_col*(1+x)

    HL(1,:) = zero

    HL(2,:) = zero

    HL(3,:) = 4*Cf_col*x

    H3(1,:) = -15.57973626739291_dp*Cf_col

    H3(2,:) = Cf_col*(3/(-1 + x) - (4*h1(2))/(-1 + x))

    H3(3,:) = (-0.3333333333333333_dp*Cf_col*(12 - 6*x - 6*x**2 - 6*(1 + x**2)*h1(1) + 6*(-1 + x**2)*h1(2)))/(-1 + x)

    ! LL^1 pieces (identical to H2's)
    H3(1,:) = H3(1,:) + 2*LL*Cf_col*(-1.5_dp)
    H3(2,:) = H3(2,:) + 2*LL*Cf_col*(-2._dp)/(1-x)
    H3(3,:) = H3(3,:) + 2*LL*Cf_col*(1+x)

  end subroutine H_q_ns_1_WpW

  subroutine H_q_ns_0_WpW(x,z,nmur,H2,HL,H3)
    integer, intent(in) :: nmur
    real(dp), intent(out) :: H2(3,nmur),HL(3,nmur),H3(3,nmur)
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2(1,:)  = one
    H2(2,:) = zero
    H2(3,:) = zero
    HL = zero
    H3(1,:) = one
    H3(2,:) = zero
    H3(3,:) = zero

  end subroutine H_q_ns_0_WpW

  subroutine L_g_2(x,z,nmur,LL,L2_g_2,LL_g_2,L3_g_2)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: L2_g_2(3,nmur),LL_g_2(3,nmur),L3_g_2(3,nmur)
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    L2_g_2(1,:) = zero

    L2_g_2(2,:) = zero

    L2_g_2(3,:) = half**2*log(z)*32.0_dp/three*((-x**2 + x - half)*(hx(2)-hx(1)) - 4*x**2+4*x-half)

    LL_g_2(1,:) = zero

    LL_g_2(2,:) = zero

    LL_g_2(3,:) = -16.0_dp/three * x * (-1+x) * log(z)

    L3_g_2(:,:) = zero

  end subroutine L_g_2

  subroutine L_q_ns_2_WpW(x,z,nmur,nn_f,nn_h,LL,L2_q_ns_2_WpW,LL_q_ns_2_WpW,L3_q_ns_2_WpW)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: L2_q_ns_2_WpW(3,nmur),LL_q_ns_2_WpW(3,nmur),L3_q_ns_2_WpW(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    L2_q_ns_2_WpW(1,:) = Cf_col*half*(29.44444444444444_dp + 0.666666666666667_dp*log(z) + 2*log(z)**2)

    ! LL^2 delta piece (c2 = c3), from the 0m heavy-quark loop (2m has no LL terms); x4 for the factor 1/4 in get_ci
    L2_q_ns_2_WpW(1,:) = L2_q_ns_2_WpW(1,:) + 4*LL**2*Cf_col*nn_h*tr_col

    ! LL^1 delta piece (c2 = c3)
    L2_q_ns_2_WpW(1,:) = L2_q_ns_2_WpW(1,:) + 4*LL*Cf_col*nn_h*tr_col*(3._dp + 2._dp*Pi**2/9._dp - log(z))

    L2_q_ns_2_WpW(2,:) = Cf_col*half*(9.04662921287818_dp/(1 - x) + (29.77777777777778_dp*hx(2))/(1 - x) + (8*hx(2)**2)/(1 - x) - (12.88888888888889_dp*hx(1))/(1 - x) - &
     &  (5.33333333333333_dp*hx(2)*hx(1))/(1 - x) + (2.666666666666667_dp*hx(1)**2)/(1 - x) - (5.33333333333333_dp*hx(5))/(1 - x) + &
     &  (8.88888888888889_dp/(1 - x) + (5.33333333333333_dp*hx(2))/(1 - x))*log(z) + (2.666666666666667_dp*log(z)**2)/(1 - x))

    ! LL^2 plus piece (c2=c3)
    L2_q_ns_2_WpW(2,:) = L2_q_ns_2_WpW(2,:) + 4*LL**2*Cf_col*nn_h*tr_col*(4._dp/3._dp)/(1-x)

    ! LL^1 plus piece (c2=c3)
    L2_q_ns_2_WpW(2,:) = L2_q_ns_2_WpW(2,:) + 4*LL*Cf_col*nn_h*tr_col*( &
         -(4._dp/3._dp)*hx(1)/(1-x) + (1._dp - (4._dp/3._dp)*log(z))/(1-x) )

    L2_q_ns_2_WpW(3,:) = Cf_col*half*(-10.07407407407407_dp - 46.0740740740741_dp*x + 8.77298168985721_dp*(1 + x) - 0.888888888888889_dp*(19 + 34*x)*hx(2) - (4 + 4*x)*hx(2)**2 + &
     &  0.888888888888889_dp*(8 + 17*x)*hx(1) + 2.666666666666667_dp*(1 + x)*hx(2)*hx(1) - 1.333333333333333_dp*(1 + x)*hx(1)**2 + &
     &  2.666666666666667_dp*(1 + x)*hx(5) + (0.888888888888889_dp - 9.77777777777778_dp*x - 2.666666666666667_dp*(1 + x)*hx(2))*log(z) + (- &
     & 1.333333333333333_dp - 1.333333333333333_dp*x)*log(z)**2)

    ! LL^2 regular piece for c2
    L2_q_ns_2_WpW(3,:) = L2_q_ns_2_WpW(3,:) + 4*LL**2*Cf_col*nn_h*tr_col*(-2._dp/3._dp)*(1+x)

    ! LL^1 regular piece for c2
    L2_q_ns_2_WpW(3,:) = L2_q_ns_2_WpW(3,:) + 4*LL*Cf_col*nn_h*tr_col*( &
         -(2._dp*(-3+x+2*x**2+(1+x**2)*hx(2)-(-1+x**2)*hx(1)))/(3._dp*(-1+x)) &
         + 2._dp*(1+x)*log(z)/3._dp )

    LL_q_ns_2_WpW(1,:) = zero

    LL_q_ns_2_WpW(2,:) = zero

    LL_q_ns_2_WpW(3,:) = Cf_col*(-0.4444444444444444_dp*(-6 + 25*x + 12*x*hx(2) - 6*x*hx(1)) - 2.666666666666667_dp*x*log(z) + 5.33333333333333_dp*half*x*log(z))

    ! LL^1 piece for cL (the LL^2 piece vanishes; all LL terms come from the 0m heavy-quark loop); x4 as above
    LL_q_ns_2_WpW(3,:) = LL_q_ns_2_WpW(3,:) - 4*LL*(4._dp/3._dp)*Cf_col*nn_h*tr_col*x

    L3_q_ns_2_WpW(1,:) = Cf_col*half*(29.44444444444444_dp + 0.666666666666667_dp*log(z) + 2*log(z)**2)

    ! LL^2 and LL^1 delta piece (identical to L2's)
    L3_q_ns_2_WpW(1,:) = L3_q_ns_2_WpW(1,:) + 4*LL**2*Cf_col*nn_h*tr_col
    L3_q_ns_2_WpW(1,:) = L3_q_ns_2_WpW(1,:) + 4*LL*Cf_col*nn_h*tr_col*(3._dp + 2._dp*Pi**2/9._dp - log(z))

    L3_q_ns_2_WpW(2,:) = Cf_col*half*(9.04662921287818_dp/(1 - x) + (29.77777777777778_dp*hx(2))/(1 - x) + (8*hx(2)**2)/(1 - x) - (12.88888888888889_dp*hx(1))/(1 - x) - &
     &  (5.33333333333333_dp*hx(2)*hx(1))/(1 - x) + (2.666666666666667_dp*hx(1)**2)/(1 - x) - (5.33333333333333_dp*hx(5))/(1 - x) + &
     &  (8.88888888888889_dp/(1 - x) + (5.33333333333333_dp*hx(2))/(1 - x))*log(z) + (2.666666666666667_dp*log(z)**2)/(1 - x))

    ! LL^2 and LL^1 plus piece (identical to L2's)
    L3_q_ns_2_WpW(2,:) = L3_q_ns_2_WpW(2,:) + 4*LL**2*Cf_col*nn_h*tr_col*(4._dp/3._dp)/(1-x)
    L3_q_ns_2_WpW(2,:) = L3_q_ns_2_WpW(2,:) + 4*LL*Cf_col*nn_h*tr_col*( &
         -(4._dp/3._dp)*hx(1)/(1-x) + (1._dp - (4._dp/3._dp)*log(z))/(1-x) )

    L3_q_ns_2_WpW(3,:) = Cf_col*half*(-6.96296296296296_dp - 32.2962962962963_dp*x + 1.644934066848226_dp*(5.33333333333333_dp + 5.33333333333333_dp*x) + (-11.55555555555556_dp - &
     &  24.88888888888889_dp*x)*hx(2) + (-4 - 4*x)*hx(2)**2 - (-4.444444444444444_dp - 12.44444444444444_dp*x)*hx(1) - (-2.666666666666667_dp - &
     &  2.666666666666667_dp*x)*hx(2)*hx(1) + (-1.333333333333333_dp - 1.333333333333333_dp*x)*hx(1)**2 + 2.666666666666667_dp*(1 + x)*hx(5) + &
     &  (0.888888888888889_dp - 9.77777777777778_dp*x + (-2.666666666666667_dp - 2.666666666666667_dp*x)*hx(2))*log(z) + (-1.333333333333333_dp - &
     &  1.333333333333333_dp*x)*log(z)**2)

    ! LL^2 regular piece for c3 (identical to c2's)
    L3_q_ns_2_WpW(3,:) = L3_q_ns_2_WpW(3,:) + 4*LL**2*Cf_col*nn_h*tr_col*(-2._dp/3._dp)*(1+x)

    ! LL^1 regular piece for c3 (differs from c2's polynomial numerator)
    L3_q_ns_2_WpW(3,:) = L3_q_ns_2_WpW(3,:) + 4*LL*Cf_col*nn_h*tr_col*( &
         -(2._dp*(-2+x+x**2+(1+x**2)*hx(2)-(-1+x**2)*hx(1)))/(3._dp*(-1+x)) &
         + 2._dp*(1+x)*log(z)/3._dp )

  end subroutine L_q_ns_2_WpW

  subroutine H_q_ns_2_WpW(x,z,nmur,nn_f,nn_h,LL,H2_q_ns_2_WpW,HL_q_ns_2_WpW,H3_q_ns_2_WpW)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: H2_q_ns_2_WpW(3,nmur),HL_q_ns_2_WpW(3,nmur),H3_q_ns_2_WpW(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
    real(dp), intent(in) :: x,z 
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2_q_ns_2_WpW(1,:) = Cf_col**2*(89.1688160135422_dp - 72*zeta3) + Cf_col*(14.72222222222222_dp + 12.69444444444444_dp*nn_f + Ca_col*(-99.7996857845489_dp + 54*zeta3) + &
     &  0.3333333333333333_dp*log(z) + log(z)**2)

    ! LL^2 + LL^1 delta piece (c2 = c3; the nsqb LL terms vanish, so Hp and Hm get the same)
    H2_q_ns_2_WpW(1,:) = H2_q_ns_2_WpW(1,:) + 4*LL**2*( Cf_col**2*(9._dp/8._dp - Pi**2/3._dp) &
         + Cf_col*(-11._dp/8._dp*Ca_col + nn_f*tr_col/2._dp + nn_h*tr_col) )
    H2_q_ns_2_WpW(1,:) = H2_q_ns_2_WpW(1,:) + 4*LL*( Cf_col**2*(51._dp/8._dp + Pi**2/2._dp - 10._dp*zeta3) &
         + Cf_col*nn_f*tr_col*(19._dp/6._dp + 4._dp*Pi**2/9._dp) &
         + Cf_col*nn_h*tr_col*(3._dp + 2._dp*Pi**2/9._dp - log(z)) &
         + Cf_col*Ca_col*(-215._dp/24._dp - 11._dp*Pi**2/9._dp + 3._dp*zeta3) )

    H2_q_ns_2_WpW(2,:) = Cf_col*((0.5_dp*(80 + 48*hx(2))*log(z))/(9 - 9*x) + (4*log(z)**2)/(3 - 3*x) - (0.01851851851851852_dp*(718 - 48*Pi**2 - 348*hx(1) + 72* &
     & hx(1)**2 + 12*(67 - 12*hx(1))*hx(2) + 216*hx(2)**2 - 144*hx(5)))/(-1 + x) + (0.03703703703703704_dp*nn_f*(-247 + 24*Pi**2 + &
     &  174*hx(1) - 36*hx(1)**2 - 18*(19 - 4*hx(1))*hx(2) - 90*hx(2)**2 + 72*hx(5)))/(-1 + x) + (0.01851851851851852_dp*Ca_col* &
     & (3155 - 264*Pi**2 - 216*zeta3 - 2202*hx(1) + 216*Pi**2*hx(1) + 396*hx(1)**2 + 18*(55 - 24*hx(1))*hx(2)**2 + 108*hx(2)**3 - &
     &  18*hx(2)*(-239 + 4*Pi**2 + 44*hx(1) + 12*hx(1)**2 - 72*hx(9) - 48*hx(5)) - 792*hx(5) + 864*hx(1)* &
     & hx(5) - 1296*hx(17) - 2592*hx(18) - 1296*hx(19)))/(-1 + x)) - (0.1666666666666667_dp*Cf_col**2*(153 + 24* &
     & Pi**2 + 384*zeta3 - 162*hx(1) - 16*Pi**2*hx(1) - 108*hx(1)**2 + 48*hx(1)**3 - 18*(1 - 4*hx(1))*hx(2)**2 - 16*hx(2)**3 - &
     &  72*hx(5) + 96*hx(1)*hx(5) + 6*hx(2)*(61 + 8*Pi**2 + 36*hx(1) - 32*hx(1)**2 + 48*hx(9) + 24*hx(5)) - 144*hx(17) - 576*hx(18) - 144*hx(19)))/(-1 + x)

    ! LL^2 + LL^1 plus piece (c2 = c3)
    H2_q_ns_2_WpW(2,:) = H2_q_ns_2_WpW(2,:) + 4*LL**2*( (3*Cf_col**2 + Cf_col*(-11._dp/6._dp*Ca_col + 2._dp/3._dp*nn_f*tr_col + 4._dp/3._dp*nn_h*tr_col))/(1-x) &
         + 4*Cf_col**2*log(1-x)/(1-x) )
    H2_q_ns_2_WpW(2,:) = H2_q_ns_2_WpW(2,:) + 4*LL*( (3*Cf_col**2 + Cf_col*(11._dp/3._dp*Ca_col - 4._dp/3._dp*nn_f*tr_col - 4._dp/3._dp*nn_h*tr_col))*log(1-x)/(1-x) &
         - 6._dp*Cf_col**2*log(1-x)**2/(1-x) &
         + ( Cf_col**2*(45._dp/4._dp + 4._dp*Pi**2/3._dp) &
             + Cf_col*(Ca_col*(-367._dp/36._dp + Pi**2/3._dp) + 29._dp/9._dp*nn_f*tr_col + nn_h*tr_col*(1._dp - 4._dp*log(z)/3._dp)) )/(1-x) )

    H2_q_ns_2_WpW(3,:) = 0.00740740740740741_dp*Cf_col**2*(-3348 - 720*Pi**2 + 432/x - 12447*x - 180*Pi**2*x + 3888*x**2 - 648*Pi**2*x**3 - 8640*zeta3 + 9720*x*zeta3 + (7560* &
     & zeta3)/(1 + x) + 540*Pi**2*hx(7) - 1620*Pi**2*x*hx(7) - (1440*Pi**2*hx(7))/(1 + x) - 2160*hx(1) + 360*Pi**2*hx(1) + 9180*x* &
     & hx(1) - 720*Pi**2*x*hx(1) + 1890*hx(1)**2 + 2430*x*hx(1)**2 - 540*hx(1)**3 - 540*x*hx(1)**3 - 3564*hx(2) - 900*Pi**2* &
     & hx(2) - (432*hx(2))/x - 13554*x*hx(2) - 540*Pi**2*x*hx(2) + 3888*x**2*hx(2) - (2160*hx(2))/(1 + x) + (360*Pi**2*hx(2))/(1 + x) + 9720*hx(7)*hx(2) + (432*hx(7)*hx(2))/x**2 + 5400*x*hx(7)*hx(2) - 3888*x**3*hx(7)*hx(2) + 1080* &
     & hx(7)**2*hx(2) - 7560*x*hx(7)**2*hx(2) - (4320*hx(7)**2*hx(2))/(1 + x) - 4320*hx(1)*hx(2) - 4320*x*hx(1)* &
     & hx(2) + 2160*hx(1)**2*hx(2) + 2160*x*hx(1)**2*hx(2) + 1620*hx(2)**2 - 270*x*hx(2)**2 + 1944*x**3*hx(2)**2 - &
     &  2160*hx(7)*hx(2)**2 + 5400*x*hx(7)*hx(2)**2 + (5400*hx(7)*hx(2)**2)/(1 + x) - 1350*hx(1)*hx(2)**2 + 1890*x* &
     & hx(1)*hx(2)**2 + 675*hx(2)**3 + 135*x*hx(2)**3 - (540*hx(2)**3)/(1 + x) - 9720*hx(9) - (432*hx(9))/x**2 - &
     &  5400*x*hx(9) + 3888*x**3*hx(9) - 2160*hx(7)*hx(9) + 15120*x*hx(7)*hx(9) + (8640*hx(7)*hx(9))/(1 + x) - 10800*x*hx(2)*hx(9) - (4320*hx(2)*hx(9))/(1 + x) - 2160*x*hx(5) + 2160*hx(7)*hx(5) - 2160*x*hx(7)*hx(5) - (4320*hx(7)*hx(5))/(1 + x) - 1080*hx(1)*hx(5) - 1080*x*hx(1)*hx(5) - 1080*hx(2)*hx(5) - 7560*x*hx(2)*hx(5) + 2160*hx(13) - 15120*x*hx(13) - (8640*hx(13))/(1 + x) - 2160*hx(14) + 2160*x*hx(14) + (4320*hx(14))/(1 + x) - 2160*hx(16) + 2160*x* &
     & hx(16) + (4320*hx(16))/(1 + x) + 2160*hx(17) + 2160*x*hx(17) + (2160*(1 + 7*x + 5*x**2)*hx(18))/(1 + x) - 540*hx(19) + 8100*x*hx(19) + (2160*hx(19))/(1 + x)) + Cf_col*(0.00740740740740741_dp*nn_f*(- &
     & 790 + 60*Pi**2 - 2440*x + 60*Pi**2*x + 480*hx(1) + 1020*x*hx(1) - 90*hx(1)**2 - 90*x*hx(1)**2 - 1170*hx(2) - 1710*x*hx(2) + &
     &  180*hx(1)*hx(2) + 180*x*hx(1)*hx(2) - 225*hx(2)**2 - 225*x*hx(2)**2 + 180*hx(5) + 180*x*hx(5)) + &
     &  0.00740740740740741_dp*(-680 + 60*Pi**2 - 3110*x + 60*Pi**2*x + 480*hx(1) + 1020*x*hx(1) - 90*hx(1)**2 - 90*x*hx(1)**2 - 1140* &
     & hx(2) - 2040*x*hx(2) + 180*hx(1)*hx(2) + 180*x*hx(1)*hx(2) - 270*hx(2)**2 - 270*x*hx(2)**2 - 7.5_dp*(-8 + 88*x + &
     &  24*(1 + x)*hx(2))*log(z) - 22.5_dp*(4 + 4*x)*log(z)**2 + 180*hx(5) + 180*x*hx(5)) + 0.00740740740740741_dp*Ca_col*(3709 - &
     &  330*Pi**2 - 216/x + 17626*x - 780*Pi**2*x - 1944*x**2 + 324*Pi**2*x**3 + 1620*zeta3 - 7560*x*zeta3 - (3780*zeta3)/(1 + x) - 270*Pi**2*hx(7) + &
     &  810*Pi**2*x*hx(7) + (720*Pi**2*hx(7))/(1 + x) - 840*hx(1) + 180*Pi**2*hx(1) - 10020*x*hx(1) + 720*Pi**2*x*hx(1) + 495* &
     & hx(1)**2 + 495*x*hx(1)**2 + 5247*hx(2) + (216*hx(2))/x + 15237*x*hx(2) - 180*Pi**2*x*hx(2) - 1944*x**2*hx(2) + (1080* &
     & hx(2))/(1 + x) - (180*Pi**2*hx(2))/(1 + x) - 4860*hx(7)*hx(2) - (216*hx(7)*hx(2))/x**2 - 2700*x*hx(7)*hx(2) + &
     &  1944*x**3*hx(7)*hx(2) - 540*hx(7)**2*hx(2) + 3780*x*hx(7)**2*hx(2) + (2160*hx(7)**2*hx(2))/(1 + x) - 990* &
     & hx(1)*hx(2) - 990*x*hx(1)*hx(2) - 270*hx(1)**2*hx(2) - 270*x*hx(1)**2*hx(2) + 1237.5_dp*hx(2)**2 + 2587.5_dp* &
     & x*hx(2)**2 - 972*x**3*hx(2)**2 + 1080*hx(7)*hx(2)**2 - 2700*x*hx(7)*hx(2)**2 - (2700*hx(7)*hx(2)**2)/(1 + x) - &
     &  270*hx(1)*hx(2)**2 - 1890*x*hx(1)*hx(2)**2 + 270*x*hx(2)**3 + (270*hx(2)**3)/(1 + x) + 4860*hx(9) + (216* &
     & hx(9))/x**2 + 2700*x*hx(9) - 1944*x**3*hx(9) + 1080*hx(7)*hx(9) - 7560*x*hx(7)*hx(9) - &
     &  (4320*hx(7)*hx(9))/(1 + x) + 5400*x*hx(2)*hx(9) + (2160*hx(2)*hx(9))/(1 + x) - 990*hx(5) - 990* &
     & x*hx(5) - 1080*hx(7)*hx(5) + 1080*x*hx(7)*hx(5) + (2160*hx(7)*hx(5))/(1 + x) + 1080*hx(1)* &
     & hx(5) + 1080*x*hx(1)*hx(5) + 540*hx(2)*hx(5) + 3780*x*hx(2)*hx(5) - 1080*hx(13) + &
     &  7560*x*hx(13) + (4320*hx(13))/(1 + x) + 1080*hx(14) - 1080*x*hx(14) - (2160*hx(14))/(1 + x) + 1080*hx(16) - 1080*x*hx(16) - (2160*hx(16))/(1 + x) - 1620*hx(17) - 1620*x*hx(17) - (1080*(1 + 7*x + 5*x**2)*hx(18))/(1 + x) - 540*hx(19) - 4860*x*hx(19) - (1080*hx(19))/(1 + x)))

    ! LL^2 regular piece (c2 = c3)
    H2_q_ns_2_WpW(3,:) = H2_q_ns_2_WpW(3,:) + 4*LL**2*( Cf_col*(nn_f*tr_col*(-1-x)/3._dp + 11._dp/12._dp*Ca_col*(1+x) - 2._dp/3._dp*nn_h*tr_col*(1+x)) &
         - Cf_col**2*(-5+4*x+x**2+4*(-1+x**2)*h1(2) - (1+3*x**2)*h1(1)) / (2._dp*(-1._dp+x)) )

    ! LL^1 regular piece for c2 (WpW)
    H2_q_ns_2_WpW(3,:) = H2_q_ns_2_WpW(3,:) + 4*LL*( &
         Cf_col**2*( 33+4*Pi**2+33*x-66*x**2-4*Pi**2*x**2 &
              + 12*(2+x-3*x**2)*h1(2) + 36*h1(2)**2 &
              + 6*(-5-4*x+6*x**2)*h1(1) - 108*h1(6) + 36*x**2*h1(6) &
              - 36*h1(5) - 36*x**2*h1(5) &
              - 30*h1(4) - 42*x**2*h1(4) + 24*x**2*h1(3) ) / (6._dp*(-1._dp+x)) &
         + Cf_col*( 2._dp*nn_h*tr_col*( 3-x-2*x**2 + (-1+x**2)*h1(2) + (-1+x**2)*log(z) &
                       - h1(1) - x**2*h1(1) ) / (3._dp*(-1._dp+x)) &
              + 2._dp*nn_f*tr_col*( 8+9*x-17*x**2 + 3*(-1+x**2)*h1(2) - 6*(1+x**2)*h1(1) ) / (9._dp*(-1._dp+x)) &
              + Ca_col*( -46+3*Pi**2-207*x+253*x**2-3*Pi**2*x**2 &
                       - 33*(-1+x**2)*h1(2) + 12*(7+4*x**2)*h1(1) &
                       + 18*h1(3) + 18*x**2*h1(3) ) / (18._dp*(-1._dp+x)) ) )

    ! nsqb LL^1 c2 piece (Hp gets +4 Cb, Hm gets -4 Cb)
    H2_q_ns_2_WpW(3,:) = H2_q_ns_2_WpW(3,:) + 4*LL*Cf_col*(Ca_col-2._dp*Cf_col)*( &
         2._dp*(1-x) - Pi**2/6._dp*(1+x**2)/(1+x) + (1+x)*log(x) &
         - 2._dp*(1+x**2)*hx(8)/(1+x) + (1+x**2)*hx(6)/(1+x) )

    HL_q_ns_2_WpW(1,:) = zero

    HL_q_ns_2_WpW(2,:) = zero

    HL_q_ns_2_WpW(3,:) = (-0.04444444444444444_dp*Cf_col**2*(-288*x - 198*x**2 + 1683*x**3 - 30*Pi**2*x**3 - 432*x**4 + 72*Pi**2*x**5 - 1440*x**3*zeta3 - 180*x**2*hx(1) - 630* &
     & x**3*hx(1) + 120*Pi**2*x**3*hx(1) + 288*x*hx(2) + 36*x**2*hx(2) + 936*x**3*hx(2) - 432*x**4*hx(2) + 2160*x**5*hx(1)* &
     & hx(2) + 720*x**3*hx(1)**2*hx(2) - 36*x**3*(x*(10 + 33*x) + 20*hx(1))*hx(2)**2 + 24*hx(7)*(5*Pi**2*x**3 + 3*(-2 - 5*x - 10* &
     & x**2 + 10*x**4 + 3*x**5)*hx(2)) - 144*hx(8) + 360*x*hx(8) - 720*x**2*hx(8) - 720*x**3*hx(8) - 720*x**4* &
     & hx(8) + 216*x**5*hx(8) - 360*x**3*hx(3) + 360*x**3*hx(4) - 2160*x**5*hx(4) - 720*x**3*hx(1)*hx(4) + 144*hx(9) + 360*x*hx(9) + 720*x**2*hx(9) - 720*x**4*hx(9) - 216*x**5*hx(9) + 720*x**3* &
     & hx(2)*hx(9) + 540*x**3*hx(5) - 2160*x**5*hx(5) - 720*x**3*hx(1)*hx(5) + 1440*x**3*hx(2)*hx(5) + 360*x**3*hx(6) + 720*x**4*hx(6) + 1944*x**5*hx(6) + 1440*x**3*hx(10) - 720*x**3*hx(11) + 720*x**3*hx(12) - 720*x**3*hx(15) - 1440*x**3*hx(18) - 1440*x**3*hx(19)))/x**2 + Cf_col* &
     & ((-0.04444444444444444_dp*(-60*x**2 + 250*x**3 - 60*x**3*hx(1) + 120*x**3*hx(2)))/x**2 - (0.04444444444444444_dp*nn_f*(-60*x**2 + 250*x**3 - &
     &  60*x**3*hx(1) + 120*x**3*hx(2)))/x**2 - (0.04444444444444444_dp*Ca_col*(144*x + 294*x**2 - 1729*x**3 + 60*Pi**2*x**3 + 216*x**4 - 36*Pi**2*x** &
     & 5 + 720*x**3*zeta3 + 690*x**3*hx(1) - 60*Pi**2*x**3*hx(1) - 144*x*hx(2) + 72*x**2*hx(2) - 1128*x**3*hx(2) + 216*x**4*hx(2) - 1080*x**5*hx(1)*hx(2) - 360*x**3*hx(1)**2*hx(2) + 18*x**3*(x*(10 + 33*x) + 20*hx(1))*hx(2)**2 - 12*hx(7)*(5*Pi** &
     & 2*x**3 + 3*(-2 - 5*x - 10*x**2 + 10*x**4 + 3*x**5)*hx(2)) + 72*hx(8) - 180*x*hx(8) + 360*x**2*hx(8) + 360*x**3*hx(8) + 360*x**4*hx(8) - 108*x**5*hx(8) + 1080*x**5*hx(4) + 360*x**3*hx(1)*hx(4) - 72*hx(9) - 180*x*hx(9) - 360*x**2*hx(9) + 360*x**4*hx(9) + 108*x**5*hx(9) - 360*x**3*hx(2)*hx(9) + &
     &  1080*x**5*hx(5) + 360*x**3*hx(1)*hx(5) - 720*x**3*hx(2)*hx(5) - 360*x**3*hx(6) - 360*x**4*hx(6) - 972*x**5*hx(6) - 720*x**3*hx(10) + 360*x**3*hx(11) - 360*x**3*hx(12) + 360*x**3*hx(15) + 720*x**3*hx(18) + 720*x**3*hx(19)))/x**2)

    ! LL^1 piece for cL (regular only)
    HL_q_ns_2_WpW(3,:) = HL_q_ns_2_WpW(3,:) + 4*LL*(1._dp/3._dp)*Cf_col*( &
         -6._dp*Cf_col + 11._dp*Ca_col*x - 3._dp*Cf_col*x - 4._dp*nn_f*tr_col*x - 4._dp*nn_h*tr_col*x &
         + 6._dp*Cf_col*x*hx(2) - 12._dp*Cf_col*x*hx(1) )

    H3_q_ns_2_WpW(1,:) = Cf_col**2*(89.1688160135422_dp - 72*zeta3) + Cf_col*(14.72222222222222_dp + 12.69444444444444_dp*nn_f + Ca_col*(-99.7996857845489_dp + 54*zeta3) + &
     &  0.3333333333333333_dp*log(z) + log(z)**2)

    ! LL^2 + LL^1 delta piece (c2 = c3; the nsqb LL terms vanish, so Hp and Hm get the same)
    H3_q_ns_2_WpW(1,:) = H3_q_ns_2_WpW(1,:) + 4*LL**2*( Cf_col**2*(9._dp/8._dp - Pi**2/3._dp) &
         + Cf_col*(-11._dp/8._dp*Ca_col + nn_f*tr_col/2._dp + nn_h*tr_col) )
    H3_q_ns_2_WpW(1,:) = H3_q_ns_2_WpW(1,:) + 4*LL*( Cf_col**2*(51._dp/8._dp + Pi**2/2._dp - 10._dp*zeta3) &
         + Cf_col*nn_f*tr_col*(19._dp/6._dp + 4._dp*Pi**2/9._dp) &
         + Cf_col*nn_h*tr_col*(3._dp + 2._dp*Pi**2/9._dp - log(z)) &
         + Cf_col*Ca_col*(-215._dp/24._dp - 11._dp*Pi**2/9._dp + 3._dp*zeta3) )

    H3_q_ns_2_WpW(2,:) = (0.1666666666666667_dp*Cf_col**2*(-48*hx(1)**3 + 18*hx(2)**2 + 16*hx(2)**3 + 12*hx(1)**2*(9 + 16*hx(2)) + 2*hx(1)*(81 + 8*Pi** &
     & 2 - 108*hx(2) - 36*hx(2)**2 - 48*hx(5)) - 6*hx(2)*(61 + 8*Pi**2 + 48*hx(9) + 24*hx(5)) + 3*(-51 - 8*Pi**2 - &
     &  128*zeta3 + 24*hx(5) + 48*hx(17) + 192*hx(18) + 48*hx(19))))/(-1 + x) + Cf_col*((-0.03703703703703704_dp* &
     & (359 - 24*Pi**2 + 36*hx(1)**2 + 108*hx(2)**2 - 6*hx(1)*(29 + 12*hx(2)) + 120*log(z) + 36*log(z)**2 + 6*hx(2)*(67 + 12* &
     & log(z)) - 72*hx(5)))/(-1 + x) + (0.03703703703703704_dp*nn_f*(-247 + 24*Pi**2 - 36*hx(1)**2 - 342*hx(2) - 90*hx(2)**2 + 6* &
     & hx(1)*(29 + 12*hx(2)) + 72*hx(5)))/(-1 + x) - (0.01851851851851852_dp*Ca_col*(-3155 + 264*Pi**2 + 216*zeta3 - 990*hx(2)**2 - 108* &
     & hx(2)**3 + 36*hx(1)**2*(-11 + 6*hx(2)) + 18*hx(2)*(-239 + 4*Pi**2 - 72*hx(9) - 48*hx(5)) + 792*hx(5) - &
     &  6*hx(1)*(-367 + 36*Pi**2 - 132*hx(2) - 72*hx(2)**2 + 144*hx(5)) + 1296*hx(17) + 2592*hx(18) + 1296* &
     & hx(19)))/(-1 + x))

    ! LL^2 + LL^1 plus piece (c2 = c3)
    H3_q_ns_2_WpW(2,:) = H3_q_ns_2_WpW(2,:) + 4*LL**2*( (3*Cf_col**2 + Cf_col*(-11._dp/6._dp*Ca_col + 2._dp/3._dp*nn_f*tr_col + 4._dp/3._dp*nn_h*tr_col))/(1-x) &
         + 4*Cf_col**2*log(1-x)/(1-x) )
    H3_q_ns_2_WpW(2,:) = H3_q_ns_2_WpW(2,:) + 4*LL*( (3*Cf_col**2 + Cf_col*(11._dp/3._dp*Ca_col - 4._dp/3._dp*nn_f*tr_col - 4._dp/3._dp*nn_h*tr_col))*log(1-x)/(1-x) &
         - 6._dp*Cf_col**2*log(1-x)**2/(1-x) &
         + ( Cf_col**2*(45._dp/4._dp + 4._dp*Pi**2/3._dp) &
             + Cf_col*(Ca_col*(-367._dp/36._dp + Pi**2/3._dp) + 29._dp/9._dp*nn_f*tr_col + nn_h*tr_col*(1._dp - 4._dp*log(z)/3._dp)) )/(1-x) )

    H3_q_ns_2_WpW(3,:) =  (-0.3333333333333333_dp*Cf_col**2*(213*x + 22*Pi**2*x + 153*x**2 + 48*Pi**2*x**2 - 60*x**3 + 34*Pi**2*x**3 + 8*Pi**2*x**4 + 144*x*zeta3 + 168*x**2*zeta3 + &
     &  192*x**3*zeta3 + 12*x*(1 + x)**2*hx(1)**3 + 72*x*hx(2) + 20*Pi**2*x*hx(2) + 306*x**2*hx(2) + 32*Pi**2*x**2*hx(2) + 186*x**3* &
     & hx(2) + 20*Pi**2*x**3*hx(2) - 24*(-1 + x)**2*x*hx(7)**2*hx(2) - 72*x*hx(2)**2 - 150*x**2*hx(2)**2 - 102*x**3*hx(2)**2 - 24*x**4*hx(2)**2 - 15*x*hx(2)**3 - 18*x**2*hx(2)**3 - 15*x**3*hx(2)**3 - 6*x*(1 + x)*hx(1)**2*(5 + 7*x + 8*(1 + x)* &
     & hx(2)) - 48*hx(9) - 72*x*hx(9) - 48*x**2*hx(9) - 72*x**3*hx(9) - 48*x**4*hx(9) + 48*x*hx(2)*hx(9) + 144*x**2*hx(2)*hx(9) + 36*x*hx(5) + 120*x**2*hx(5) + 84*x**3*hx(5) + 72*x*hx(2)* &
     & hx(5) + 96*x**2*hx(2)*hx(5) + 24*x**3*hx(2)*hx(5) - 2*x*(1 + x)*hx(1)*(-9 + 33*x + 4*Pi**2*x - 36*(1 + x)* &
     & hx(2) - 3*(1 + 5*x)*hx(2)**2 - 12*(1 + x)*hx(5)) - 4*hx(7)*(-6*(1 + x)**2*(2 - x + 2*x**2)*hx(2) - 6*x*(2 - x + 2*x**2)* &
     & hx(2)**2 + x*(Pi**2*(3 - 2*x + 3*x**2) - 12*(-1 + x)**2*hx(9) + 12*(1 + x**2)*hx(5))) - 48*x*hx(13) + 96*x**2* &
     & hx(13) - 48*x**3*hx(13) + 48*x*hx(14) + 48*x**3*hx(14) + 48*x*hx(16) + 48*x**3* &
     & hx(16) - 48*x*hx(17) - 96*x**2*hx(17) - 48*x**3*hx(17) - 192*x*hx(18) - 240*x**2* &
     & hx(18) - 96*x**3*hx(18) - 36*x*hx(19) - 72*x**2*hx(19) + 12*x**3*hx(19)))/(x*(1 + &
     &  x)) + Cf_col*(0.0740740740740741_dp*(-47 + 6*Pi**2 - 218*x + 6*Pi**2*x - 9*(1 + x)*hx(1)**2 - 27*(1 + x)*hx(2)**2 + 6*hx(1)*(5 + 14*x + 3* &
     & (1 + x)*hx(2)) + 6*log(z) - 66*x*log(z) - 9*log(z)**2 - 9*x*log(z)**2 - 6*hx(2)*(13 + 28*x + 3*(1 + x)*log(z)) + 18* &
     & hx(5) + 18*x*hx(5)) + 0.03703703703703704_dp*nn_f*(-18*(1 + x)*hx(1)**2 - 54*(3 + 5*x)*hx(2) - 45*(1 + x)*hx(2)**2 + 12* &
     & hx(1)*(5 + 14*x + 3*(1 + x)*hx(2)) + 2*(-58 - 151*x + 6*Pi**2*(1 + x) + 18*(1 + x)*hx(5))) + (0.01851851851851852_dp*Ca_col*(2260*x - &
     &  24*Pi**2*x + 5090*x**2 - 84*Pi**2*x**2 + 2830*x**3 + 12*Pi**2*x**3 + 72*Pi**2*x**4 + 216*x*zeta3 - 648*x**2*zeta3 + 648*x**3*zeta3 + 1674*x*hx(2) + 6480*x**2*hx(2) - 72*Pi**2*x**2*hx(2) + 4374*x**3*hx(2) - 216*(-1 + x)**2*x*hx(7)**2*hx(2) + 63*x*hx(2)**2 + 234* &
     & x**2*hx(2)**2 - 45*x**3*hx(2)**2 - 216*x**4*hx(2)**2 + 108*x**2*hx(2)**3 - 18*x*(1 + x)**2*hx(1)**2*(-11 + 6*hx(2)) - &
     &  432*hx(9) - 648*x*hx(9) - 432*x**2*hx(9) - 648*x**3*hx(9) - 432*x**4*hx(9) + 432*x*hx(2)* &
     & hx(9) + 1296*x**2*hx(2)*hx(9) + 36*x*hx(5) + 72*x**2*hx(5) + 36*x**3*hx(5) + 648*x*hx(2)* &
     & hx(5) + 864*x**2*hx(2)*hx(5) + 216*x**3*hx(2)*hx(5) + 12*x*(1 + x)*hx(1)*(-31 + 12*Pi**2 - 193*x + 6*Pi**2* &
     & x - 33*(1 + x)*hx(2) - 9*(3 + x)*hx(2)**2 + 36*(1 + x)*hx(5)) - 36*hx(7)*(-6*(1 + x)**2*(2 - x + 2*x**2)*hx(2) - 6*x*(2 - &
     &  x + 2*x**2)*hx(2)**2 + x*(Pi**2*(3 - 2*x + 3*x**2) - 12*(-1 + x)**2*hx(9) + 12*(1 + x**2)*hx(5))) - 432*x*hx(13) + 864*x**2*hx(13) - 432*x**3*hx(13) + 432*x*hx(14) + 432*x**3*hx(14) + 432*x*hx(16) + 432*x**3*hx(16) - 648*x*hx(17) - 1296*x**2*hx(17) - 648*x**3*hx(17) - 1728*x*hx(18) - 2160*x**2*hx(18) - 864*x**3*hx(18) - 648*x*hx(19) - 1296*x**2*hx(19) - 216*x**3* &
     & hx(19)))/(x*(1 + x)))

    ! LL^2 regular piece (c2 = c3)
    H3_q_ns_2_WpW(3,:) = H3_q_ns_2_WpW(3,:) + 4*LL**2*( Cf_col*(nn_f*tr_col*(-1-x)/3._dp + 11._dp/12._dp*Ca_col*(1+x) - 2._dp/3._dp*nn_h*tr_col*(1+x)) &
         - Cf_col**2*(-5+4*x+x**2+4*(-1+x**2)*h1(2) - (1+3*x**2)*h1(1)) / (2._dp*(-1._dp+x)) )

    ! LL^1 regular piece for c3 (WpW)
    H3_q_ns_2_WpW(3,:) = H3_q_ns_2_WpW(3,:) + 4*LL*( &
         Cf_col**2*( 24+4*Pi**2+33*x-57*x**2-4*Pi**2*x**2 &
              + 12*(1+x-2*x**2)*h1(2) + 36*h1(2)**2 &
              + 6*(-4-4*x+5*x**2)*h1(1) - 108*h1(6) + 36*x**2*h1(6) &
              - 36*h1(5) - 36*x**2*h1(5) &
              - 30*h1(4) - 42*x**2*h1(4) + 24*x**2*h1(3) ) / (6._dp*(-1._dp+x)) &
         + Cf_col*( 2._dp*nn_h*tr_col*( 2-x-x**2 + (-1+x**2)*h1(2) + (-1+x**2)*log(z) &
                       - h1(1) - x**2*h1(1) ) / (3._dp*(-1._dp+x)) &
              + 2._dp*nn_f*tr_col*( 5+9*x-14*x**2 + 3*(-1+x**2)*h1(2) - 6*(1+x**2)*h1(1) ) / (9._dp*(-1._dp+x)) &
              + Ca_col*( -13+3*Pi**2-207*x+220*x**2-3*Pi**2*x**2 &
                       - 33*(-1+x**2)*h1(2) + 12*(7+4*x**2)*h1(1) &
                       + 18*h1(3) + 18*x**2*h1(3) ) / (18._dp*(-1._dp+x)) ) )

    ! nsqb LL^1 c3 piece = - c2 piece
    H3_q_ns_2_WpW(3,:) = H3_q_ns_2_WpW(3,:) - 4*LL*Cf_col*(Ca_col-2._dp*Cf_col)*( &
         2._dp*(1-x) - Pi**2/6._dp*(1+x**2)/(1+x) + (1+x)*log(x) &
         - 2._dp*(1+x**2)*hx(8)/(1+x) + (1+x**2)*hx(6)/(1+x) )

  end subroutine H_q_ns_2_WpW

  subroutine H_q_ns_2_WmW(x,z,nmur,nn_f,nn_h,LL,H2_q_ns_2_WmW,HL_q_ns_2_WmW,H3_q_ns_2_WmW)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: H2_q_ns_2_WmW(3,nmur),HL_q_ns_2_WmW(3,nmur),H3_q_ns_2_WmW(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2_q_ns_2_WmW(1,:) = Cf_col**2*(89.1688160135422_dp - 72*zeta3) + Cf_col*(14.72222222222222_dp + 12.69444444444444_dp*nn_f + Ca_col*(-99.7996857845489_dp + 54*zeta3) + &
     &  0.3333333333333333_dp*log(z) + log(z)**2)

    ! LL^2 + LL^1 delta piece (c2 = c3; the nsqb LL terms vanish, so Hp and Hm get the same)
    H2_q_ns_2_WmW(1,:) = H2_q_ns_2_WmW(1,:) + 4*LL**2*( Cf_col**2*(9._dp/8._dp - Pi**2/3._dp) &
         + Cf_col*(-11._dp/8._dp*Ca_col + nn_f*tr_col/2._dp + nn_h*tr_col) )
    H2_q_ns_2_WmW(1,:) = H2_q_ns_2_WmW(1,:) + 4*LL*( Cf_col**2*(51._dp/8._dp + Pi**2/2._dp - 10._dp*zeta3) &
         + Cf_col*nn_f*tr_col*(19._dp/6._dp + 4._dp*Pi**2/9._dp) &
         + Cf_col*nn_h*tr_col*(3._dp + 2._dp*Pi**2/9._dp - log(z)) &
         + Cf_col*Ca_col*(-215._dp/24._dp - 11._dp*Pi**2/9._dp + 3._dp*zeta3) )

    H2_q_ns_2_WmW(2,:) = (0.1666666666666667_dp*Cf_col**2*(-48*hx(1)**3 + 18*hx(2)**2 + 16*hx(2)**3 + 12*hx(1)**2*(9 + 16*hx(2)) + 2*hx(1)*(81 + 8*Pi** &
     & 2 - 108*hx(2) - 36*hx(2)**2 - 48*hx(5)) - 6*hx(2)*(61 + 8*Pi**2 + 48*hx(9) + 24*hx(5)) + 3*(-51 - 8*Pi**2 - &
     &  128*zeta3 + 24*hx(5) + 48*hx(17) + 192*hx(18) + 48*hx(19))))/(-1 + x) + Cf_col*((-0.03703703703703704_dp* &
     & (359 - 24*Pi**2 + 36*hx(1)**2 + 108*hx(2)**2 - 6*hx(1)*(29 + 12*hx(2)) + 120*log(z) + 36*log(z)**2 + 6*hx(2)*(67 + 12* &
     & log(z)) - 72*hx(5)))/(-1 + x) + (0.03703703703703704_dp*nn_f*(-247 + 24*Pi**2 - 36*hx(1)**2 - 342*hx(2) - 90*hx(2)**2 + 6* &
     & hx(1)*(29 + 12*hx(2)) + 72*hx(5)))/(-1 + x) - (0.01851851851851852_dp*Ca_col*(-3155 + 264*Pi**2 + 216*zeta3 - 990*hx(2)**2 - 108* &
     & hx(2)**3 + 36*hx(1)**2*(-11 + 6*hx(2)) + 18*hx(2)*(-239 + 4*Pi**2 - 72*hx(9) - 48*hx(5)) + 792*hx(5) - &
     &  6*hx(1)*(-367 + 36*Pi**2 - 132*hx(2) - 72*hx(2)**2 + 144*hx(5)) + 1296*hx(17) + 2592*hx(18) + 1296* &
     & hx(19)))/(-1 + x))

    ! LL^2 + LL^1 plus piece (c2 = c3)
    H2_q_ns_2_WmW(2,:) = H2_q_ns_2_WmW(2,:) + 4*LL**2*( (3*Cf_col**2 + Cf_col*(-11._dp/6._dp*Ca_col + 2._dp/3._dp*nn_f*tr_col + 4._dp/3._dp*nn_h*tr_col))/(1-x) &
         + 4*Cf_col**2*log(1-x)/(1-x) )
    H2_q_ns_2_WmW(2,:) = H2_q_ns_2_WmW(2,:) + 4*LL*( (3*Cf_col**2 + Cf_col*(11._dp/3._dp*Ca_col - 4._dp/3._dp*nn_f*tr_col - 4._dp/3._dp*nn_h*tr_col))*log(1-x)/(1-x) &
         - 6._dp*Cf_col**2*log(1-x)**2/(1-x) &
         + ( Cf_col**2*(45._dp/4._dp + 4._dp*Pi**2/3._dp) &
             + Cf_col*(Ca_col*(-367._dp/36._dp + Pi**2/3._dp) + 29._dp/9._dp*nn_f*tr_col + nn_h*tr_col*(1._dp - 4._dp*log(z)/3._dp)) )/(1-x) )

    H2_q_ns_2_WmW(3,:) = (-0.3333333333333333_dp*Cf_col**2*(-120 + 20*Pi**2 + 255*x + 52*Pi**2*x + 375*x**2 + 80*Pi**2*x**2 + 48*Pi**2*x**3 + 240*zeta3 + 264*x*zeta3 + 192*x**2* &
     & zeta3 + 12*(1 + x)**2*hx(1)**3 + 48*hx(2) + 20*Pi**2*hx(2) + 222*x*hx(2) + 32*Pi**2*x*hx(2) + 126*x**2*hx(2) + 20*Pi**2* &
     & x**2*hx(2) - 24*(3 + 6*x + 7*x**2)*hx(7)**2*hx(2) - 60*hx(2)**2 - 150*x*hx(2)**2 - 234*x**2*hx(2)**2 - 144*x**3*hx(2)**2 - 15*hx(2)**3 - 18*x*hx(2)**3 - 15*x**2*hx(2)**3 - 6*(1 + x)*hx(1)**2*(7 + 9*x + 8*(1 + x)*hx(2)) + 24*hx(9) - &
     &  48*x*hx(9) - 360*x**2*hx(9) - 288*x**3*hx(9) + 240*x*hx(2)*hx(9) + 144*x**2*hx(2)*hx(9) + &
     &  48*hx(5) + 144*x*hx(5) + 96*x**2*hx(5) + 24*hx(2)*hx(5) + 192*x*hx(2)*hx(5) + 168*x**2* &
     & hx(2)*hx(5) - 4*hx(7)*(5*Pi**2 + 6*Pi**2*x + 9*Pi**2*x**2 - 6*(-1 + 2*x + 15*x**2 + 12*x**3)*hx(2) - 6*(3 + 3*x + 5*x**2)* &
     & hx(2)**2 - 12*(3 + 6*x + 7*x**2)*hx(9) + 12*hx(5) + 12*x**2*hx(5)) + 2*(1 + x)*hx(1)*(72 - 4*Pi**2 - 150*x + 8* &
     & Pi**2*x + 48*(1 + x)*hx(2) - 3*(-5 + 7*x)*hx(2)**2 + 12*(1 + x)*hx(5)) - 144*hx(13) - 288*x*hx(13) - &
     &  336*x**2*hx(13) + 48*hx(14) + 48*x**2*hx(14) + 48*hx(16) + 48*x**2*hx(16) - 48* &
     & hx(17) - 96*x*hx(17) - 48*x**2*hx(17) - 144*hx(18) - 624*x*hx(18) - 528*x**2*hx(18) + 12*hx(19) - 168*x*hx(19) - 132*x**2*hx(19)))/(1 + x) + Cf_col*(0.0740740740740741_dp*(-68 + 6*Pi** &
     & 2 - 311*x + 6*Pi**2*x - 9*(1 + x)*hx(1)**2 - 27*(1 + x)*hx(2)**2 + 6*hx(1)*(8 + 17*x + 3*(1 + x)*hx(2)) + 6*log(z) - 66*x* &
     & log(z) - 9*log(z)**2 - 9*x*log(z)**2 - 6*hx(2)*(19 + 34*x + 3*(1 + x)*log(z)) + 18*hx(5) + 18*x*hx(5)) + &
     &  0.03703703703703704_dp*nn_f*(-18*(1 + x)*hx(1)**2 - 18*(13 + 19*x)*hx(2) - 45*(1 + x)*hx(2)**2 + 12*hx(1)*(8 + 17*x + 3*(1 + x)* &
     & hx(2)) + 2*(-79 - 244*x + 6*Pi**2*(1 + x) + 18*(1 + x)*hx(5))) + (0.01851851851851852_dp*Ca_col*(-266 - 96*Pi**2 + 7670*x - 156*Pi**2*x + &
     &  7936*x**2 + 372*Pi**2*x**2 + 432*Pi**2*x**3 + 1080*zeta3 + 216*x*zeta3 + 648*x**2*zeta3 + 1818*hx(2) + 6768*x*hx(2) - 72*Pi**2*x*hx(2) + 4518*x**2*hx(2) - 216*(3 + 6*x + 7*x**2)*hx(7)**2*hx(2) + 279*hx(2)**2 + 450*x*hx(2)**2 - 1125*x**2*hx(2)**2 - &
     &  1296*x**3*hx(2)**2 + 108*x*hx(2)**3 - 18*(1 + x)**2*hx(1)**2*(-11 + 6*hx(2)) + 216*hx(9) - 432*x*hx(9) - 3240* &
     & x**2*hx(9) - 2592*x**3*hx(9) + 2160*x*hx(2)*hx(9) + 1296*x**2*hx(2)*hx(9) + 36*hx(5) + 72* &
     & x*hx(5) + 36*x**2*hx(5) + 216*hx(2)*hx(5) + 1728*x*hx(2)*hx(5) + 1512*x**2*hx(2)*hx(5) - &
     &  36*hx(7)*(5*Pi**2 + 6*Pi**2*x + 9*Pi**2*x**2 - 6*(-1 + 2*x + 15*x**2 + 12*x**3)*hx(2) - 6*(3 + 3*x + 5*x**2)*hx(2)**2 - 12*(3 + 6*x + &
     &  7*x**2)*hx(9) + 12*hx(5) + 12*x**2*hx(5)) + 12*(1 + x)*hx(1)*(44 + 6*Pi**2 - 406*x + 24*Pi**2*x - 33*(1 + x)*hx(2) - 9*(1 + 7*x)*hx(2)**2 + 36*(1 + x)*hx(5)) - 1296*hx(13) - 2592*x*hx(13) - 3024*x**2*hx(13) + 432*hx(14) + 432*x**2*hx(14) + 432*hx(16) + 432*x**2*hx(16) - 648*hx(17) - 1296* &
     & x*hx(17) - 648*x**2*hx(17) - 1296*hx(18) - 5616*x*hx(18) - 4752*x**2*hx(18) - 216* &
     & hx(19) - 2160*x*hx(19) - 1512*x**2*hx(19)))/(1 + x))

    ! LL^2 regular piece (c2 = c3)
    H2_q_ns_2_WmW(3,:) = H2_q_ns_2_WmW(3,:) + 4*LL**2*( Cf_col*(nn_f*tr_col*(-1-x)/3._dp + 11._dp/12._dp*Ca_col*(1+x) - 2._dp/3._dp*nn_h*tr_col*(1+x)) &
         - Cf_col**2*(-5+4*x+x**2+4*(-1+x**2)*h1(2) - (1+3*x**2)*h1(1)) / (2._dp*(-1._dp+x)) )

    ! LL^1 regular piece for c2 (WmW)
    H2_q_ns_2_WmW(3,:) = H2_q_ns_2_WmW(3,:) + 4*LL*( &
         Cf_col**2*( 33+4*Pi**2+33*x-66*x**2-4*Pi**2*x**2 &
              + 12*(2+x-3*x**2)*h1(2) + 36*h1(2)**2 &
              + 6*(-5-4*x+6*x**2)*h1(1) - 108*h1(6) + 36*x**2*h1(6) &
              - 36*h1(5) - 36*x**2*h1(5) &
              - 30*h1(4) - 42*x**2*h1(4) + 24*x**2*h1(3) ) / (6._dp*(-1._dp+x)) &
         + Cf_col*( 2._dp*nn_h*tr_col*( 3-x-2*x**2 + (-1+x**2)*h1(2) + (-1+x**2)*log(z) &
                       - h1(1) - x**2*h1(1) ) / (3._dp*(-1._dp+x)) &
              + 2._dp*nn_f*tr_col*( 8+9*x-17*x**2 + 3*(-1+x**2)*h1(2) - 6*(1+x**2)*h1(1) ) / (9._dp*(-1._dp+x)) &
              + Ca_col*( -46+3*Pi**2-207*x+253*x**2-3*Pi**2*x**2 &
                       - 33*(-1+x**2)*h1(2) + 12*(7+4*x**2)*h1(1) &
                       + 18*h1(3) + 18*x**2*h1(3) ) / (18._dp*(-1._dp+x)) ) )

    ! nsqb LL^1 c2 piece (Hm gets -4 Cb)
    H2_q_ns_2_WmW(3,:) = H2_q_ns_2_WmW(3,:) - 4*LL*Cf_col*(Ca_col-2._dp*Cf_col)*( &
         2._dp*(1-x) - Pi**2/6._dp*(1+x**2)/(1+x) + (1+x)*log(x) &
         - 2._dp*(1+x**2)*hx(8)/(1+x) + (1+x**2)*hx(6)/(1+x) )

    HL_q_ns_2_WmW(1,:) = zero

    HL_q_ns_2_WmW(2,:) = zero

    HL_q_ns_2_WmW(3,:) = Cf_col**2*(92 - 126*x - 4*Pi**2*x - 105.2757802782865_dp*x**2 - 8*hx(2) + 48*x*hx(2) - 32*x*hx(1)**2*hx(2) + 16*x**2*hx(2)**2 + &
     &  52.8_dp*x**3*hx(2)**2 + (1.066666666666667_dp*hx(7)*(5*Pi**2*x**3 + (6 + 15*x + 30*x**2 - 30*x**4 - 9*x**5)*hx(2)))/x**2 - 32*hx(8) - (6.4_dp*hx(8))/x**2 + (16*hx(8))/x - 32*x*hx(8) - 32*x**2*hx(8) + 9.6_dp*x**3*hx(8) + 16* &
     & x*hx(3) - 16*x*hx(4) + 96*x**3*hx(4) - 32*hx(9) - (6.4_dp*hx(9))/x**2 - (16*hx(9))/x + 32*x** &
     & 2*hx(9) + 9.6_dp*x**3*hx(9) - 32*x*hx(2)*hx(9) - 24*x*hx(5) + 96*x**3*hx(5) - 64*x*hx(2)* &
     & hx(5) + hx(1)*(8 - 24.6378901391432_dp*x - 96*x**3*hx(2) + 32*x*hx(2)**2 + 32*x*hx(4) + 32*x*hx(5)) + 16*x* &
     & hx(6) + 32*x**2*hx(6) - 105.6_dp*x**3*hx(6) + 64*x*hx(10) - 32*x*hx(11) - 32*x*hx(12) - 32*x*hx(15) + 64*x*hx(18) + 64*x*hx(19)) + Cf_col*(0.4444444444444444_dp*(6 - 25*x + 6*x*hx(1) - &
     &  12*x*hx(2)) + 0.4444444444444444_dp*nn_f*(6 - 25*x + 6*x*hx(1) - 12*x*hx(2)) + Ca_col*(-54.6666666666667_dp + 102.4444444444444_dp*x + &
     &  52.6378901391432_dp*x**2 + 5.33333333333333_dp*x*hx(2) + 16*x*hx(1)**2*hx(2) - 8*x**2*hx(2)**2 - 26.4_dp*x**3*hx(2)**2 - &
     &  (0.533333333333333_dp*hx(7)*(5*Pi**2*x**3 + (6 + 15*x + 30*x**2 - 30*x**4 - 9*x**5)*hx(2)))/x**2 + 16*hx(8) + (3.2_dp*hx(8))/x**2 - (8*hx(8))/x + 16*x*hx(8) + 16*x**2*hx(8) - 4.8_dp*x**3*hx(8) - 48*x**3*hx(4) + 16* &
     & hx(9) + (3.2_dp*hx(9))/x**2 + (8*hx(9))/x - 16*x**2*hx(9) - 4.8_dp*x**3*hx(9) + 16*x*hx(2)* &
     & hx(9) + 1.333333333333333_dp*x*hx(1)*(-23 + 2*Pi**2 + 36*x**2*hx(2) - 12*hx(2)**2 - 12*hx(4) - 12*hx(5)) - &
     &  48*x**3*hx(5) + 32*x*hx(2)*hx(5) - 16*x**2*hx(6) + 52.8_dp*x**3*hx(6) - 32*x*hx(10) + 16*x* &
     & hx(11) + 16*x*hx(12) + 16*x*hx(15) - 32*x*hx(18) - 32*x*hx(19)))

    ! LL^1 piece for cL (identical to WpW's)
    HL_q_ns_2_WmW(3,:) = HL_q_ns_2_WmW(3,:) + 4*LL*(1._dp/3._dp)*Cf_col*( &
         -6._dp*Cf_col + 11._dp*Ca_col*x - 3._dp*Cf_col*x - 4._dp*nn_f*tr_col*x - 4._dp*nn_h*tr_col*x &
         + 6._dp*Cf_col*x*hx(2) - 12._dp*Cf_col*x*hx(1) )

    H3_q_ns_2_WmW(1,:) = Cf_col**2*(89.1688160135422_dp - 72*zeta3) + Cf_col*(14.72222222222222_dp + 12.69444444444444_dp*nn_f + Ca_col*(-99.7996857845489_dp + 54*zeta3) + &
     &  0.3333333333333333_dp*log(z) + log(z)**2)

    ! LL^2 + LL^1 delta piece (c2 = c3; the nsqb LL terms vanish, so Hp and Hm get the same)
    H3_q_ns_2_WmW(1,:) = H3_q_ns_2_WmW(1,:) + 4*LL**2*( Cf_col**2*(9._dp/8._dp - Pi**2/3._dp) &
         + Cf_col*(-11._dp/8._dp*Ca_col + nn_f*tr_col/2._dp + nn_h*tr_col) )
    H3_q_ns_2_WmW(1,:) = H3_q_ns_2_WmW(1,:) + 4*LL*( Cf_col**2*(51._dp/8._dp + Pi**2/2._dp - 10._dp*zeta3) &
         + Cf_col*nn_f*tr_col*(19._dp/6._dp + 4._dp*Pi**2/9._dp) &
         + Cf_col*nn_h*tr_col*(3._dp + 2._dp*Pi**2/9._dp - log(z)) &
         + Cf_col*Ca_col*(-215._dp/24._dp - 11._dp*Pi**2/9._dp + 3._dp*zeta3) )

    H3_q_ns_2_WmW(2,:) = (0.1666666666666667_dp*Cf_col**2*(-48*hx(1)**3 + 18*hx(2)**2 + 16*hx(2)**3 + 12*hx(1)**2*(9 + 16*hx(2)) + 2*hx(1)*(81 + 8*Pi** &
     & 2 - 108*hx(2) - 36*hx(2)**2 - 48*hx(5)) - 6*hx(2)*(61 + 8*Pi**2 + 48*hx(9) + 24*hx(5)) + 3*(-51 - 8*Pi**2 - &
     &  128*zeta3 + 24*hx(5) + 48*hx(17) + 192*hx(18) + 48*hx(19))))/(-1 + x) + Cf_col*((-0.03703703703703704_dp* &
     & (359 - 24*Pi**2 + 36*hx(1)**2 + 108*hx(2)**2 - 6*hx(1)*(29 + 12*hx(2)) + 120*log(z) + 36*log(z)**2 + 6*hx(2)*(67 + 12* &
     & log(z)) - 72*hx(5)))/(-1 + x) + (0.03703703703703704_dp*nn_f*(-247 + 24*Pi**2 - 36*hx(1)**2 - 342*hx(2) - 90*hx(2)**2 + 6* &
     & hx(1)*(29 + 12*hx(2)) + 72*hx(5)))/(-1 + x) - (0.01851851851851852_dp*Ca_col*(-3155 + 264*Pi**2 + 216*zeta3 - 990*hx(2)**2 - 108* &
     & hx(2)**3 + 36*hx(1)**2*(-11 + 6*hx(2)) + 18*hx(2)*(-239 + 4*Pi**2 - 72*hx(9) - 48*hx(5)) + 792*hx(5) - &
     &  6*hx(1)*(-367 + 36*Pi**2 - 132*hx(2) - 72*hx(2)**2 + 144*hx(5)) + 1296*hx(17) + 2592*hx(18) + 1296* &
     & hx(19)))/(-1 + x))

    ! LL^2 + LL^1 plus piece (c2 = c3)
    H3_q_ns_2_WmW(2,:) = H3_q_ns_2_WmW(2,:) + 4*LL**2*( (3*Cf_col**2 + Cf_col*(-11._dp/6._dp*Ca_col + 2._dp/3._dp*nn_f*tr_col + 4._dp/3._dp*nn_h*tr_col))/(1-x) &
         + 4*Cf_col**2*log(1-x)/(1-x) )
    H3_q_ns_2_WmW(2,:) = H3_q_ns_2_WmW(2,:) + 4*LL*( (3*Cf_col**2 + Cf_col*(11._dp/3._dp*Ca_col - 4._dp/3._dp*nn_f*tr_col - 4._dp/3._dp*nn_h*tr_col))*log(1-x)/(1-x) &
         - 6._dp*Cf_col**2*log(1-x)**2/(1-x) &
         + ( Cf_col**2*(45._dp/4._dp + 4._dp*Pi**2/3._dp) &
             + Cf_col*(Ca_col*(-367._dp/36._dp + Pi**2/3._dp) + 29._dp/9._dp*nn_f*tr_col + nn_h*tr_col*(1._dp - 4._dp*log(z)/3._dp)) )/(1-x) )

    H3_q_ns_2_WmW(3,:) =  (-0.3333333333333333_dp*Cf_col**2*(33 + 10*Pi**2 + 153*x + 32*Pi**2*x + 120*x**2 + 22*Pi**2*x**2 + 24*zeta3 + 264*x*zeta3 + 72*x**2*zeta3 + 12*(1 + x)**2* &
     & hx(1)**3 + 84*hx(2) + 12*Pi**2*hx(2) + 42*x*hx(2) + 32*Pi**2*x*hx(2) + 6*x**2*hx(2) + 12*Pi**2*x**2*hx(2) + 24*(-1 + &
     &  x)**2*hx(7)**2*hx(2) - 24*hx(2)**2 - 78*x*hx(2)**2 - 54*x**2*hx(2)**2 - 3*hx(2)**3 - 18*x*hx(2)**3 - 3*x**2* &
     & hx(2)**3 - 6*(1 + x)*hx(1)**2*(5 + 7*x + 8*(1 + x)*hx(2)) - 24*hx(9) - 48*x*hx(9) - 24*x**2*hx(9) + 144* &
     & hx(2)*hx(9) + 144*x*hx(2)*hx(9) + 96*x**2*hx(2)*hx(9) - 12*hx(5) + 24*x*hx(5) + 36*x** &
     & 2*hx(5) + 72*hx(2)*hx(5) + 96*x*hx(2)*hx(5) + 24*x**2*hx(2)*hx(5) + 4*hx(7)*(3*Pi**2 - 2*Pi** &
     & 2*x + 3*Pi**2*x**2 + 6*(1 + x)**2*hx(2) - 6*(2 - x + 2*x**2)*hx(2)**2 - 12*(-1 + x)**2*hx(9) + 12*hx(5) + 12*x**2* &
     & hx(5)) - 2*(1 + x)*hx(1)*(39 - 15*x + 4*Pi**2*x - 36*(1 + x)*hx(2) - 3*(1 + 5*x)*hx(2)**2 - 12*(1 + x)*hx(5)) + 48* &
     & hx(13) - 96*x*hx(13) + 48*x**2*hx(13) - 48*hx(14) - 48*x**2*hx(14) - 48*hx(16) - 48*x**2*hx(16) - 48*hx(17) - 96*x*hx(17) - 48*x**2*hx(17) - 192*hx(18) - &
     &  336*x*hx(18) - 96*x**2*hx(18) - 84*hx(19) - 72*x*hx(19) - 36*x**2*hx(19)))/(1 + &
     &  x) + Cf_col*(0.0740740740740741_dp*(-47 + 6*Pi**2 - 218*x + 6*Pi**2*x - 9*(1 + x)*hx(1)**2 - 27*(1 + x)*hx(2)**2 + 6*hx(1)*(5 + 14*x + 3* &
     & (1 + x)*hx(2)) + 6*log(z) - 66*x*log(z) - 9*log(z)**2 - 9*x*log(z)**2 - 6*hx(2)*(13 + 28*x + 3*(1 + x)*log(z)) + 18* &
     & hx(5) + 18*x*hx(5)) + 0.03703703703703704_dp*nn_f*(-18*(1 + x)*hx(1)**2 - 54*(3 + 5*x)*hx(2) - 45*(1 + x)*hx(2)**2 + 12* &
     & hx(1)*(5 + 14*x + 3*(1 + x)*hx(2)) + 2*(-58 - 151*x + 6*Pi**2*(1 + x) + 18*(1 + x)*hx(5))) - (0.01851851851851852_dp*Ca_col*(-640 + 132* &
     & Pi**2 - 5090*x + 228*Pi**2*x - 4450*x**2 + 96*Pi**2*x**2 + 864*zeta3 - 216*x*zeta3 + 432*x**2*zeta3 - 1782*hx(2) + 72*Pi**2*hx(2) - 4104*x* &
     & hx(2) + 72*Pi**2*x*hx(2) - 2754*x**2*hx(2) + 72*Pi**2*x**2*hx(2) - 216*(-1 + x)**2*hx(7)**2*hx(2) - 495*hx(2)**2 - &
     &  882*x*hx(2)**2 - 387*x**2*hx(2)**2 - 108*hx(2)**3 - 108*x*hx(2)**3 - 108*x**2*hx(2)**3 + 18*(1 + x)**2*hx(1)**2*(-11 + &
     &  6*hx(2)) + 216*hx(9) + 432*x*hx(9) + 216*x**2*hx(9) - 1296*hx(2)*hx(9) - 1296*x*hx(2)*hx(9) - 864*x**2*hx(2)*hx(9) + 396*hx(5) + 792*x*hx(5) + 396*x**2*hx(5) - 648*hx(2)*hx(5) - &
     &  864*x*hx(2)*hx(5) - 216*x**2*hx(2)*hx(5) - 36*hx(7)*(3*Pi**2 - 2*Pi**2*x + 3*Pi**2*x**2 + 6*(1 + x)**2*hx(2) - &
     &  6*(2 - x + 2*x**2)*hx(2)**2 - 12*(-1 + x)**2*hx(9) + 12*hx(5) + 12*x**2*hx(5)) - 12*(1 + x)*hx(1)*(-103 + 12* &
     & Pi**2 - 121*x + 6*Pi**2*x - 33*(1 + x)*hx(2) - 9*(3 + x)*hx(2)**2 + 36*(1 + x)*hx(5)) - 432*hx(13) + 864*x*hx(13) - 432*x**2*hx(13) + 432*hx(14) + 432*x**2*hx(14) + 432*hx(16) + 432*x**2*hx(16) + 648*hx(17) + 1296*x*hx(17) + 648*x**2*hx(17) + 1728*hx(18) + 3024*x*hx(18) + &
     &  864*x**2*hx(18) + 1080*hx(19) + 1296*x*hx(19) + 648*x**2*hx(19)))/(1 + x))

    ! LL^2 regular piece (c2 = c3)
    H3_q_ns_2_WmW(3,:) = H3_q_ns_2_WmW(3,:) + 4*LL**2*( Cf_col*(nn_f*tr_col*(-1-x)/3._dp + 11._dp/12._dp*Ca_col*(1+x) - 2._dp/3._dp*nn_h*tr_col*(1+x)) &
         - Cf_col**2*(-5+4*x+x**2+4*(-1+x**2)*h1(2) - (1+3*x**2)*h1(1)) / (2._dp*(-1._dp+x)) )

    ! LL^1 regular piece for c3 (WmW)
    H3_q_ns_2_WmW(3,:) = H3_q_ns_2_WmW(3,:) + 4*LL*( &
         Cf_col**2*( 24+4*Pi**2+33*x-57*x**2-4*Pi**2*x**2 &
              + 12*(1+x-2*x**2)*h1(2) + 36*h1(2)**2 &
              + 6*(-4-4*x+5*x**2)*h1(1) - 108*h1(6) + 36*x**2*h1(6) &
              - 36*h1(5) - 36*x**2*h1(5) &
              - 30*h1(4) - 42*x**2*h1(4) + 24*x**2*h1(3) ) / (6._dp*(-1._dp+x)) &
         + Cf_col*( 2._dp*nn_h*tr_col*( 2-x-x**2 + (-1+x**2)*h1(2) + (-1+x**2)*log(z) &
                       - h1(1) - x**2*h1(1) ) / (3._dp*(-1._dp+x)) &
              + 2._dp*nn_f*tr_col*( 5+9*x-14*x**2 + 3*(-1+x**2)*h1(2) - 6*(1+x**2)*h1(1) ) / (9._dp*(-1._dp+x)) &
              + Ca_col*( -13+3*Pi**2-207*x+220*x**2-3*Pi**2*x**2 &
                       - 33*(-1+x**2)*h1(2) + 12*(7+4*x**2)*h1(1) &
                       + 18*h1(3) + 18*x**2*h1(3) ) / (18._dp*(-1._dp+x)) ) )

    ! nsqb LL^1 c3 piece = - c2 piece
    H3_q_ns_2_WmW(3,:) = H3_q_ns_2_WmW(3,:) + 4*LL*Cf_col*(Ca_col-2._dp*Cf_col)*( &
         2._dp*(1-x) - Pi**2/6._dp*(1+x**2)/(1+x) + (1+x)*log(x) &
         - 2._dp*(1+x**2)*hx(8)/(1+x) + (1+x**2)*hx(6)/(1+x) )

  end subroutine H_q_ns_2_WmW

  subroutine H_q_ps_2(x,z,nmur,nn_f,nn_h,LL,H2_q_ps_2,HL_q_ps_2,H3_q_ps_2)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: H2_q_ps_2(3,nmur),HL_q_ps_2(3,nmur),H3_q_ps_2(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2_q_ps_2(1,:) = zero
    H2_q_ps_2(2,:) = zero
    H2_q_ps_2(3,:) = Cf_col*half*((0.03703703703703704_dp*(464 - 48*pi**2 + 930*x - 3090*x**2 - 144*pi**2*x**2 + 1696*x**3 + 144*pi**2*x**3 + 2772*x*hx(2) - 144*pi**2*x*hx(2) - 1980*x**2*hx(2) - 144*pi**2*x**2*hx(2) - 1440*x**3*hx(2) - 288*(1 + x)**3*hx(7)*hx(2) - 27*x*hx(2)**2 + 945*x**2*hx(2)**2 - 504* &
     & x**3*hx(2)**2 + 162*x*(1 + x)*hx(2)**3 - 48*(-13 + 39*x - 30*x**2 + 4*x**3)*hx(1) + 108*(-4 - 3*x + 3*x**2 + 4*x**3)*hx(2)*hx(1) - 36*(-4 - &
     &  3*x + 3*x**2 + 4*x**3)*hx(1)**2 + 288*(1 + x)**3*hx(9) + 108*(4 + 3*x - 3*x**2 + 4*x**3)*hx(5) - 648*x*(1 + x)*hx(2)*hx(5) + 432*x* &
     & hx(19) + 432*x**2*hx(19) + 432*x*hx(17) + 432*x**2*hx(17)))/x + (0.03703703703703704_dp*(-240 + 216*x - 648*x**2 + 672*x**3 - 36* &
     & x*(3 + 15*x + 8*x**2)*hx(2) + 108*x*(1 + x)*hx(2)**2)*log(z))/x + (0.03703703703703704_dp*(-72 - 54*x + 54*x**2 + 72*x**3 - 108*x*(1 + x)*hx(2))*log(z)**2)/x)

    ! LL^2 piece (c2 = c3, cL = 0); x4 for the factor 1/4 in get_ci
    H2_q_ps_2(3,:) = H2_q_ps_2(3,:) + 4*LL**2*Cf_col*tr_col*( &
         (4+3*x-3*x**2-4*x**3)/(6._dp*x) + (1+x)*hx(2) )

    ! LL^1 piece for c2
    H2_q_ps_2(3,:) = H2_q_ps_2(3,:) - 4*LL*(1._dp/9._dp)*Cf_col*tr_col*( &
         32 - 138*x + 6*Pi**2*x + 66*x**2 + 6*Pi**2*x**2 + 40*x**3 &
         - 9*x*hx(2) - 45*x**2*hx(2) + 48*x**3*hx(2) &
         - 12*log(z) - 9*x*log(z) + 9*x**2*log(z) + 12*x**3*log(z) &
         - 18*x*hx(2)*log(z) - 18*x**2*hx(2)*log(z) &
         + 24*hx(1) + 18*x*hx(1) - 18*x**2*hx(1) - 24*x**3*hx(1) &
         - 54*x*hx(6) - 54*x**2*hx(6) &
         + 36*x*hx(5) + 36*x**2*hx(5) &
         ) / x

    HL_q_ps_2(1,:) = zero

    HL_q_ps_2(2,:) = zero
    
    HL_q_ps_2(3,:) = Cf_col*half*(10.66666666666667_dp - 3.555555555555556_dp/x - 95.3045568058099_dp*x + 35.55555555555556_dp*x**2 - 32*hx(1) + (10.66666666666667_dp* &
     & hx(1))/x + 21.33333333333333_dp*x**2*hx(1) + 32*hx(2) - 32*x*hx(2) - 64*x**2*hx(2) - 32*x*hx(5) + 64*x*hx(6))

    ! LL^1 piece for cL (LL^2 is exactly zero)
    HL_q_ps_2(3,:) = HL_q_ps_2(3,:) - 4*LL*(8._dp/3._dp)*Cf_col*tr_col*( &
         1 - 3*x + 2*x**3 - 3*x**2*hx(2) ) / x

    H3_q_ps_2(1,:) = zero
    H3_q_ps_2(2,:) = zero
    H3_q_ps_2(3,:) = Cf_col*half*(0.03703703703703704_dp*(18 + 224/x + 558*x - 800*x**2 - 432*(1 + x)*zeta3 + 12*(21 + 33*x + 56*x**2)*hx(2) - 9*(3 + 15*x + 8*x**2)*hx(2)** &
     & 2 + 18*(1 + x)*hx(2)**3 - (36*(-4 - 3*x + 3*x**2 + 4*x**3)*hx(2)*hx(1))/x - 36*(3 + 4/x - 3*x - 4*x**2)*hx(5) + 216*(1 + x)*hx(2)*hx(5) - 432*(1 + x)*hx(19)) + 0.4444444444444444_dp*(-18 + 20/x + 54*x - 56*x**2 + 3*(3 + 15*x + 8*x**2)*hx(2) - 9*(1 + x)*hx(2)**2)*log(z) + &
     &  (2 + 2.666666666666667_dp/x - 2*x - 2.666666666666667_dp*x**2 + 4*(1 + x)*hx(2))*log(z)**2)

    ! LL^2 piece (identical to c2's)
    H3_q_ps_2(3,:) = H3_q_ps_2(3,:) + 4*LL**2*Cf_col*tr_col*( &
         (4+3*x-3*x**2-4*x**3)/(6._dp*x) + (1+x)*hx(2) )

    ! LL^1 piece for c3
    H3_q_ps_2(3,:) = H3_q_ps_2(3,:) + 4*LL*(1._dp/9._dp)*Cf_col*tr_col*( &
         -20 + 18*x - 54*x**2 + 56*x**3 &
         - 9*x*hx(2) - 45*x**2*hx(2) - 24*x**3*hx(2) &
         - 12*log(z) - 9*x*log(z) + 9*x**2*log(z) + 12*x**3*log(z) &
         - 18*x*hx(2)*log(z) - 18*x**2*hx(2)*log(z) &
         + 18*x*hx(6) + 18*x**2*hx(6) &
         ) / x

  end subroutine H_q_ps_2

  subroutine H_g_2(x,z,nmur,nn_f,nn_h,LL,H2_g_2,HL_g_2,H3_g_2)
    integer, intent(in) :: nmur
    real(dp), intent(in) :: LL(nmur)
    real(dp), intent(out) :: H2_g_2(3,nmur),HL_g_2(3,nmur),H3_g_2(3,nmur)
    real(dp), intent(in) :: nn_f,nn_h
    real(dp), intent(in) :: x,z
    real(dp) :: hx(nhpl), h1(nhpl)
    call hpl_all(x, hx)
    call hpl_all(one - x, h1)

    H2_g_2(1,:)  = zero
    H2_g_2(2,:)  = zero
    H2_g_2(3,:) = half**2*(-5.33333333333333_dp*(1 - 8*x + 8*x**2 + (1 - 2*x + 2*x**2)*hx(2) - (1 - 2*x + 2*x**2)*hx(1))*log(z) + (-2.666666666666667_dp + &
     &  5.33333333333333_dp*x - 5.33333333333333_dp*x**2)*log(z)**2) + Cf_col*half*(-73.2666666666667_dp + 1.066666666666667_dp/x + 54.6_dp*x + 25.6_dp*x**2 + &
     &  0.4386490844928604_dp*(105 - 350*x + 585*x**2 + 144*x**3) + 4*(15 + 2*x + 38*x**2)*zeta3 - 52.6378901391432_dp*(1 + x)**2*hx(7) + &
     &  52.6378901391432_dp*(1 - 2*x + 3*x**2)*hx(2) - (0.0666666666666667_dp*(16 + 592*x - 543*x**2 + 1656*x**3)*hx(2))/x + (1.066666666666667_dp*(1 + &
     &  90*x**2 + 40*x**3 + 36*x**5)*hx(7)*hx(2))/x**2 - 32*(1 + x)**2*hx(7)**2*hx(2) + (-3.5_dp + 8.66666666666667_dp*x - 62*x**2 - 19.2_dp*x**3)* &
     & hx(2)**2 + 16*(1 + x)**2*hx(7)*hx(2)**2 - 3*(1 - 2*x + 4*x**2)*hx(2)**3 - 26.31894506957162_dp*(1 - 2*x + 4*x**2)*hx(1) + 2*(14 - 53*x + &
     &  36*x**2)*hx(1) + 2*(25 - 68*x + 62*x**2)*hx(2)*hx(1) - (-2 + 4*x - 20*x**2)*hx(2)**2*hx(1) - 6*(4 - 14*x + 13*x**2)*hx(1)**2 - 16*(1 - 2* &
     & x + 2*x**2)*hx(2)*hx(1)**2 + 7.33333333333333_dp*(1 - 2*x + 2*x**2)*hx(1)**3 - (1.066666666666667_dp*(1 + 90*x**2 + 40*x**3 + 36*x**5)*hx(9))/x**2 + 64*(1 + x)**2*hx(7)*hx(9) + 32*(-1 + x)**2*hx(2)*hx(9) - (22 - 32*x**2)*hx(5) + 24*(-1 + x)**2*hx(2)*hx(5) - 16* &
     & (1 - 2*x + 2*x**2)*hx(1)*hx(5) - 64*(1 + x)**2*hx(13) - 32*(3 - 2*x + 3*x**2)*hx(18) + 4*(-5 + 10*x + 2*x**2)*hx(19) + 4*(7 - &
     &  14*x + 10*x**2)*hx(17) + 0.666666666666667_dp*(-27 + 3*pi**2 + 51*x - 6*pi**2*x - 12*x**2 + 8*pi**2*x**2 - 6*(1 - 2*x + 4*x**2)*hx(2)**2 + 3* &
     & (7 - 24*x + 20*x**2)*hx(1) - 12*(1 - 2*x + 2*x**2)*hx(1)**2 - 6*hx(2)*(1 - 6*x + 10*x**2 - (4 - 8*x + 8*x**2)*hx(1)) - 6*hx(5) + 12*x* &
     & hx(5))*log(z) + (-1 + 4*x - 2*hx(2) + 4*x*hx(2) - 8*x**2*hx(2) + 4*(1 - 2*x + 2*x**2)*hx(1))*log(z)**2) + half*(Ca_col*(52.4444444444444_dp + &
     &  17.18518518518519_dp/x + 133.5555555555556_dp*x - 215.1851851851852_dp*x**2 + 1.644934066848226_dp*(16 - 10.66666666666667_dp/x - 280*x + 294*x**2) + &
     &  8*(3 - 5*x + 6*x**2)*zeta3 - 6.57973626739291_dp*(3 + 6*x + 10*x**2)*hx(7) + 26.31894506957162_dp*(-1 - 8*x + 2*x**2)*hx(2) - &
     &  0.666666666666667_dp*(-160 - 541*x + 830*x**2)*hx(2) + (2.666666666666667_dp*(-4 - 18*x + 3*x**2 + 23*x**3)*hx(7)*hx(2))/x + (4 + 8*x - 8*x** &
     & 2)*hx(7)**2*hx(2) + (-1 + 180*x - 121.6666666666667_dp*x**2)*hx(2)**2 + 2*(5 + 10*x + 14*x**2)*hx(7)*hx(2)**2 + (6 + 17.33333333333333_dp* &
     & x)*hx(2)**3 - 26.31894506957162_dp*(-1 + x)**2*hx(1) + (0.2222222222222222_dp*(104 - 177*x - 1326*x**2 + 1534*x**3)*hx(1))/x - (-2 + 16/x + 192* &
     & x - 222*x**2)*hx(2)*hx(1) + 4*(3 - 6*x + 4*x**2)*hx(2)**2*hx(1) + (-5 + 5.33333333333333_dp/x + 68*x - 76.3333333333333_dp*x**2)*hx(1)**2 - &
     &  14*(1 - 2*x + 2*x**2)*hx(2)*hx(1)**2 + 0.666666666666667_dp*(1 - 2*x + 2*x**2)*hx(1)**3 + 2.666666666666667_dp*(18 + 4/x - 3*x - 23*x**2)*hx(9) + 8*(-1 - 2*x + 2*x**2)*hx(7)*hx(9) - 4*(5 + 10*x + 6*x**2)*hx(2)*hx(9) - (-14 - 16/x + 96*x - 72*x**2)*hx(5) - 16*(1 + 2*x + &
     &  2*x**2)*hx(7)*hx(5) - 16*(2 + 5*x)*hx(2)*hx(5) + 16*(1 - 2*x + 2*x**2)*hx(1)*hx(5) + (8 + 16*x - 16*x**2)*hx(13) + 16*(1 + &
     &  2*x + 2*x**2)*hx(14) + (20 + 40*x - 8*x**2)*hx(18) + 8*(3 + 10*x)*hx(19) + 16*(1 + 2*x + 2*x**2)*hx(16) - 4*(1 - 26*x + 10*x** &
     & 2)*hx(17)) + Ca_col*(8 - 8.88888888888889_dp/x - 73.68105493042838_dp*x + 96.8888888888889_dp*x**2 - 1.333333333333333_dp*(3 + 24*x + 44*x**2)*hx(2) + 8*(1 + 2*x + 2*x**2)*hx(7)*hx(2) + (4 + 8*x)*hx(2)**2 - 16*(-1 + x)*x*hx(1) + (4 - 8*x + 8*x**2)*hx(1)**2 - 8*(1 + 2*x + 2*x**2)*hx(9))*log(z) + (-2*Ca_col - (2.666666666666667_dp*Ca_col)/x - 16*Ca_col*x + 20.66666666666667_dp*Ca_col*x**2 - 4*Ca_col*hx(2) - 16*Ca_col*x*hx(2) - 4*Ca_col*(1 - 2*x + 2*x** &
     & 2)*hx(1))*log(z)**2)

    ! LL^2 piece (c2 = c3, cL = 0)
    H2_g_2(3,:) = H2_g_2(3,:) + 4*LL**2*( &
         nn_h*(1-2*x+2*x**2)/6._dp &
         + Ca_col*( -(1._dp/12._dp)*(x-1)*(4+7*x+31*x**2)/x + (1+4*x)*hx(2)/2._dp + (1-2*x+2*x**2)*hx(1)/2._dp ) &
         + Cf_col*( (-1+4*x)/8._dp + (-1+2*x-4*x**2)*hx(2)/4._dp + (1-2*x+2*x**2)*hx(1)/2._dp ) &
         )

    ! LL^1 piece; x4 for the factor 1/4 in get_ci
    H2_g_2(3,:) = H2_g_2(3,:) + 4*LL*( &
         -64._dp*Ca_col + 294._dp*Ca_col*x - 81._dp*Cf_col*x + 12._dp*nn_h*x + 9._dp*Cf_col*Pi**2*x + 1002._dp*Ca_col*x**2 + 153._dp*Cf_col*x**2 - 96._dp*nn_h*x**2 - 60._dp*Ca_col*Pi**2*x**2 - 18._dp*Cf_col*Pi**2*x**2 - 1250._dp*Ca_col*x**3 - 36._dp*Cf_col*x**3 + 96._dp*nn_h*x**3 + 24._dp*Ca_col*Pi**2*x**3 + 24._dp*Cf_col*Pi**2*x**3 &
         + 18._dp*Ca_col*x*hx(2) - 18._dp*Cf_col*x*hx(2) + 12._dp*nn_h*x*hx(2) + 1008._dp*Ca_col*x**2*hx(2) + 108._dp*Cf_col*x**2*hx(2) - 24._dp*nn_h*x**2*hx(2) - 636._dp*Ca_col*x**3*hx(2) - 180._dp*Cf_col*x**3*hx(2) + 24._dp*nn_h*x**3*hx(2) &
         + 24._dp*Ca_col*log(z) + 18._dp*Ca_col*x*log(z) + 144._dp*Ca_col*x**2*log(z) - 186._dp*Ca_col*x**3*log(z) &
         + 36._dp*Ca_col*x*hx(2)*log(z) + 144._dp*Ca_col*x**2*hx(2)*log(z) &
         - 48._dp*Ca_col*hx(1) + 36._dp*Ca_col*x*hx(1) + 63._dp*Cf_col*x*hx(1) - 12._dp*nn_h*x*hx(1) - 792._dp*Ca_col*x**2*hx(1) - 216._dp*Cf_col*x**2*hx(1) + 24._dp*nn_h*x**2*hx(1) + 876._dp*Ca_col*x**3*hx(1) + 180._dp*Cf_col*x**3*hx(1) - 24._dp*nn_h*x**3*hx(1) &
         + 36._dp*Ca_col*x*log(z)*hx(1) - 72._dp*Ca_col*x**2*log(z)*hx(1) + 72._dp*Ca_col*x**3*log(z)*hx(1) &
         + 36._dp*Ca_col*x*hx(8) + 72._dp*Ca_col*x**2*hx(8) + 72._dp*Ca_col*x**3*hx(8) &
         + 108._dp*Ca_col*x*hx(6) - 36._dp*Cf_col*x*hx(6) + 360._dp*Ca_col*x**2*hx(6) + 72._dp*Cf_col*x**2*hx(6) - 144._dp*Cf_col*x**3*hx(6) &
         + 54._dp*Cf_col*x*hx(5) - 432._dp*Ca_col*x**2*hx(5) - 108._dp*Cf_col*x**2*hx(5) + 144._dp*Ca_col*x**3*hx(5) + 144._dp*Cf_col*x**3*hx(5) &
         + 72._dp*Ca_col*x*hx(4) + 72._dp*Cf_col*x*hx(4) - 144._dp*Ca_col*x**2*hx(4) - 144._dp*Cf_col*x**2*hx(4) + 144._dp*Ca_col*x**3*hx(4) + 144._dp*Cf_col*x**3*hx(4) &
         - 108._dp*Ca_col*x*hx(3) - 72._dp*Cf_col*x*hx(3) + 216._dp*Ca_col*x**2*hx(3) + 144._dp*Cf_col*x**2*hx(3) - 216._dp*Ca_col*x**3*hx(3) - 144._dp*Cf_col*x**3*hx(3) &
         ) / (36._dp*x)

    HL_g_2(1,:) = zero

    HL_g_2(2,:) = zero

    HL_g_2(3,:) = 5.33333333333333_dp*x*log(z) - 5.33333333333333_dp*x**2*log(z) + Ca_col*(5.33333333333333_dp - 1.777777777777778_dp/x - 14.6091136116198_dp*x - &
     &  41.584332083079_dp*x**2 - 16*hx(1) + (5.33333333333333_dp*hx(1))/x - 144*x*hx(1) + 154.6666666666667_dp*x**2*hx(1) + 16*hx(2) + &
     &  128*x*hx(2) - 208*x**2*hx(2) + 32*x*hx(8) + 32*x**2*hx(8) + 32*x*hx(3) - 32*x**2*hx(3) - 32*x*hx(4) + 32*x**2*hx(4) - 96*x*hx(5) + 32*x**2*hx(5) + 96*x*hx(6)) + Cf_col*(-8.53333333333333_dp + &
     &  2.133333333333333_dp/x - 52.0270183101428_dp*x + 67.2_dp*x**2 + 21.0551560556573_dp*x**3 + 8*hx(1) + 24*x*hx(1) - 32*x**2*hx(1) - &
     &  6.93333333333333_dp*hx(2) - (2.133333333333333_dp*hx(2))/x - 41.6_dp*x*hx(2) + 19.2_dp*x**2*hx(2) + one*(- 4*log(z) - 4*x*log(z) + 8*x**2*log(z) - 8*x*hx(2)*log(z)) + (2.133333333333333_dp*hx(8))/x**2 - 10.66666666666667_dp*x*hx(8) + 12.8_dp* &
     & x**3*hx(8) + 16*x*hx(5) - 21.33333333333333_dp*x*hx(6) - 12.8_dp*x**3*hx(6))

    ! LL^1 piece for cL
    HL_g_2(3,:) = HL_g_2(3,:) + 4*LL*( &
         -4._dp*Ca_col + 12._dp*Ca_col*x - 3._dp*Cf_col*x + 60._dp*Ca_col*x**2 - 3._dp*Cf_col*x**2 - 4._dp*nn_h*x**2 - 68._dp*Ca_col*x**3 + 6._dp*Cf_col*x**3 + 4._dp*nn_h*x**3 &
         + 48._dp*Ca_col*x**2*hx(2) - 6._dp*Cf_col*x**2*hx(2) - 24._dp*Ca_col*x**2*hx(1) + 24._dp*Ca_col*x**3*hx(1) &
         ) / (3._dp*x)

    H3_g_2(1,:) = zero
    H3_g_2(2,:) = zero
    H3_g_2(3,:) = half**2*(2.666666666666667_dp - 5.33333333333333_dp*x + 5.33333333333333_dp*x**2)*log(z)**2 + Cf_col*half*(-13 + 41*x - 40*x**2 - 6.57973626739291_dp*(-1 - 6* &
     & x + 3*x**2) + (4 - 8*x - 8*x**2)*zeta3 + (8 + 9*x + 24*x**2)*hx(2) + (0.5_dp + 6*x - 10*x**2)*hx(2)**2 - 0.3333333333333333_dp*(1 - 2*x + 4*x**2)* &
     & hx(2)**3 - 2*x*(-13 + 12*x)*hx(1) - (-2 + 24*x - 20*x**2)*hx(2)*hx(1) - (-2 + 4*x - 4*x**2)*hx(2)**2*hx(1) + (-2 - 4*x + 6*x**2)*hx(1)** &
     & 2 - 0.666666666666667_dp*(1 - 2*x + 2*x**2)*hx(1)**3 - (-2 - 48*x + 32*x**2)*hx(5) - 8*(-1 + x)**2*hx(2)*hx(5) + 4*(3 - 6*x + 2*x**2)* &
     & hx(19) + (4 - 8*x + 8*x**2)*hx(17) + (-18 - 46*x + 20*x**2 - 6.57973626739291_dp*(3 - 6*x + 8*x**2) + 8*(1 - 4*x + 5*x**2)*hx(2) + 4*(1 - &
     &  2*x + 4*x**2)*hx(2)**2 - 2*(3*(1 - x)*x - (1 - 2*x)*hx(2)) - 2*(3*(-6 - x + x**2) + (1 - 2*x)*hx(2)) - 2*(7 - 24*x + 20*x**2)*hx(1) - 16*(1 - &
     &  2*x + 2*x**2)*hx(2)*hx(1) + 8*(1 - 2*x + 2*x**2)*hx(1)**2 - (-4 + 8*x)*hx(5))*log(z) + (1 - 4*x + 2*hx(2) - 4*x*hx(2) + 8*x**2*hx(2) - 4*(1 - 2*x + 2*x**2)*hx(1))*log(z)**2) + half*(Ca_col*(0.666666666666667_dp + 8.2962962962963_dp/x + 104.6666666666667_dp*x + 3.289868133696453_dp*(- &
     & 4 + x)*x - 117.6296296296296_dp*x**2 - 8*(2 + 7*x)*zeta3 + 6.57973626739291_dp*(1 + 2*x + 2*x**2)*hx(7) + 0.2222222222222222_dp*(42 + 129*x + 400* &
     & x**2)*hx(2) - 8*x*(1 + x)*hx(7)*hx(2) + (4 + 8*x + 8*x**2)*hx(7)**2*hx(2) - 0.3333333333333333_dp*(3 + 12*x + 23*x**2)*hx(2)**2 - 2*(1 + &
     &  2*x + 2*x**2)*hx(7)*hx(2)**2 + 0.666666666666667_dp*(1 + 2*x)*hx(2)**3 - (2 + 8*x - 8*x**2)*hx(1) - (0.666666666666667_dp*(-8 - 9*x - 48*x** &
     & 2 + 65*x**3)*hx(2)*hx(1))/x + (1 + 4*x - 5*x**2)*hx(1)**2 + (2 - 4*x + 4*x**2)*hx(2)*hx(1)**2 + 0.666666666666667_dp*(1 - 2*x + 2*x**2)* &
     & hx(1)**3 + 8*x*(1 + x)*hx(9) - 8*(1 + 2*x + 2*x**2)*hx(7)*hx(9) + (4 + 8*x + 8*x**2)*hx(2)*hx(9) - 0.666666666666667_dp*(9 + &
     &  8/x + 48*x - 68*x**2)*hx(5) + 8*(1 + 4*x)*hx(2)*hx(5) + 8*(1 + 2*x + 2*x**2)*hx(13) - 4*(1 + 2*x + 2*x**2)*hx(18) - 16*(1 + 4* &
     & x)*hx(19) + (-4 + 8*x - 8*x**2)*hx(17)) + Ca_col*(-8 + 8.88888888888889_dp/x + 73.68105493042838_dp*x - 96.8888888888889_dp*x**2 + &
     &  1.333333333333333_dp*(3 + 24*x + 44*x**2)*hx(2) - 8*(1 + 2*x + 2*x**2)*hx(7)*hx(2) - 4*(1 + 2*x)*hx(2)**2 + 16*(-1 + x)*x*hx(1) + (-4 + 8* &
     & x - 8*x**2)*hx(1)**2 + 8*(1 + 2*x + 2*x**2)*hx(9))*log(z) + (2*Ca_col + (2.666666666666667_dp*Ca_col)/x + 16*Ca_col*x - 20.66666666666667_dp*Ca_col*x**2 + 4* &
     & Ca_col*hx(2) + 16*Ca_col*x*hx(2) + 4*Ca_col*(1 - 2*x + 2*x**2)*hx(1))*log(z)**2)

    ! LL^2 piece (identical to c2's)
    H3_g_2(3,:) = H3_g_2(3,:) + 4*LL**2*( &
         nn_h*(1-2*x+2*x**2)/6._dp &
         + Ca_col*( -(1._dp/12._dp)*(x-1)*(4+7*x+31*x**2)/x + (1+4*x)*hx(2)/2._dp + (1-2*x+2*x**2)*hx(1)/2._dp ) &
         + Cf_col*( (-1+4*x)/8._dp + (-1+2*x-4*x**2)*hx(2)/4._dp + (1-2*x+2*x**2)*hx(1)/2._dp ) &
         )

    ! LL^1 piece for c3
    H3_g_2(3,:) = H3_g_2(3,:) + 4*LL*( &
         -40._dp*Ca_col + 36._dp*Ca_col*x - 81._dp*Cf_col*x + 9._dp*Cf_col*Pi**2*x - 450._dp*Ca_col*x**2 + 207._dp*Cf_col*x**2 + 12._dp*Ca_col*Pi**2*x**2 - 18._dp*Cf_col*Pi**2*x**2 + 436._dp*Ca_col*x**3 - 90._dp*Cf_col*x**3 + 24._dp*Cf_col*Pi**2*x**3 &
         - 18._dp*Ca_col*x*hx(2) - 36._dp*Cf_col*x*hx(2) - 144._dp*Ca_col*x**2*hx(2) + 144._dp*Cf_col*x**2*hx(2) - 264._dp*Ca_col*x**3*hx(2) - 180._dp*Cf_col*x**3*hx(2) &
         - 24._dp*Ca_col*log(z) - 18._dp*Ca_col*x*log(z) - 12._dp*nn_h*x*log(z) - 144._dp*Ca_col*x**2*log(z) + 24._dp*nn_h*x**2*log(z) + 186._dp*Ca_col*x**3*log(z) - 24._dp*nn_h*x**3*log(z) &
         - 36._dp*Ca_col*x*hx(2)*log(z) - 144._dp*Ca_col*x**2*hx(2)*log(z) &
         + 63._dp*Cf_col*x*hx(1) + 72._dp*Ca_col*x**2*hx(1) - 216._dp*Cf_col*x**2*hx(1) - 72._dp*Ca_col*x**3*hx(1) + 180._dp*Cf_col*x**3*hx(1) &
         - 36._dp*Ca_col*x*log(z)*hx(1) + 72._dp*Ca_col*x**2*log(z)*hx(1) - 72._dp*Ca_col*x**3*log(z)*hx(1) &
         + 36._dp*Ca_col*x*hx(8) + 72._dp*Ca_col*x**2*hx(8) + 72._dp*Ca_col*x**3*hx(8) &
         + 36._dp*Ca_col*x*hx(6) - 36._dp*Cf_col*x*hx(6) + 72._dp*Ca_col*x**2*hx(6) + 72._dp*Cf_col*x**2*hx(6) - 144._dp*Cf_col*x**3*hx(6) &
         + 54._dp*Cf_col*x*hx(5) - 108._dp*Cf_col*x**2*hx(5) + 144._dp*Cf_col*x**3*hx(5) &
         + 72._dp*Cf_col*x*hx(4) - 144._dp*Cf_col*x**2*hx(4) + 144._dp*Cf_col*x**3*hx(4) &
         + 36._dp*Ca_col*x*hx(3) - 72._dp*Cf_col*x*hx(3) - 72._dp*Ca_col*x**2*hx(3) + 144._dp*Cf_col*x**2*hx(3) + 72._dp*Ca_col*x**3*hx(3) - 144._dp*Cf_col*x**3*hx(3) &
         ) / (36._dp*x)

  end subroutine H_g_2

end module mod_cis_bluemlein
