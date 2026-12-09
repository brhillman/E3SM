! Generate reference cloud optics from EAM's Fortran, for the EAMxx unit test
! rrtmgp_test_eam_cloud_optics (see README.md in this directory).
!
! The table interpolation is EAM's own code, compiled unmodified:
!   components/eam/src/control/interpolate_data.F90
!   components/eam/src/physics/rrtmgp/cloud_rad_props.F90
! The few lines that live in EAM modules that cannot be compiled standalone are
! reproduced here, with references:
!   - low-cloud-fraction defaults:   components/eam/src/physics/p3/eam/micro_p3_interface.F90
!   - liquid + ice combination:      components/eam/src/physics/rrtmgp/cam_optics.F90 (get_cloud_optics_sw/lw, no snow)
!   - RRTMG -> RRTMGP SW band order: components/eam/src/physics/rrtmgp/radiation.F90 (reordered, rrtmg_to_rrtmgp_swbands)
!
! Usage: gen_eam_cloud_optics_ref <liquid optics file> <ice optics file> > eam_cloud_optics_ref.hpp
program gen_eam_cloud_optics_ref
  use shr_kind_mod,     only: r8 => shr_kind_r8
  use radconstants,     only: nswbands, nlwbands, rrtmg_to_rrtmgp_swbands
  use rad_constituents, only: iceopticsfile, liqopticsfile
  use cloud_rad_props,  only: cloud_rad_props_init, mitchell_ice_optics_sw, mitchell_ice_optics_lw, &
                              gammadist_liq_optics_sw, gammadist_liq_optics_lw
  implicit none

  ! micro_p3_interface.F90
  real(r8), parameter :: dcon = 25.e-6_r8, mucon = 5.3_r8, deicon = 50._r8

  integer, parameter :: nspecial = 12, nrand = 28, npts = nspecial + nrand
  ! Inputs: cloud fraction, mu, lambda [1/m], rei [um], in-cloud lwp, iwp [g/m2]
  real(r8) :: cld(npts), mu_in(npts), lam_in(npts), rei(npts), lwp(npts), iwp(npts)
  ! EAM state after the low-cloud-fraction limiter
  real(r8) :: mu(npts,1), lamc(npts,1), dei(npts,1), iclwp(npts,1), iciwp(npts,1)

  real(r8), dimension(nswbands,npts,1) :: liq_tau, liq_tau_ssa, liq_tau_ssa_g, liq_tau_ssa_f, &
                                          ice_tau, ice_tau_ssa, ice_tau_ssa_g, ice_tau_ssa_f
  real(r8), dimension(nlwbands,npts,1) :: liq_abs, ice_abs
  real(r8) :: cld_tau, cld_tau_ssa, cld_tau_ssa_g
  real(r8) :: tau_sw(npts,nswbands), ssa_sw(npts,nswbands), g_sw(npts,nswbands), tau_lw(npts,nlwbands)
  real(r8) :: tmp(nswbands)
  integer :: i, b, ib
  integer(8) :: seed
  character(len=512) :: arg

  call get_command_argument(1, arg); liqopticsfile = trim(arg)
  call get_command_argument(2, arg); iceopticsfile = trim(arg)
  call cloud_rad_props_init()

  ! ---- Inputs. Table ranges: mu 2..15; lambda ~6e4..1.5e6 at mu=2 up to ~3.2e5..8e6 at mu=15;
  !      ice d_eff 1.37..746.75 um (rei 0.685..373.4).
  !            cld      mu        lambda              rei      lwp      iwp
  call setp( 1, 0.8_r8,   3.0_r8,   4.0e5_r8,          20._r8,  50._r8,  10._r8)  ! interior, liquid+ice
  call setp( 2, 0.5_r8,  10.5_r8,   1.2e6_r8,          60._r8, 120._r8,   0._r8)  ! liquid only
  call setp( 3, 0.5_r8,   0._r8,    0._r8,             80._r8,   0._r8,  30._r8)  ! ice only, lambda=0 (no liquid)
  call setp( 4, 1.0_r8,   1.0_r8,   5.0e6_r8,          0.5_r8,  10._r8,   5._r8)  ! mu below grid, lambda above, dei below
  call setp( 5, 1.0_r8,  25._r8,    1.0e4_r8,         500._r8, 200._r8,  80._r8)  ! mu above grid, lambda below, dei above
  call setp( 6, 5.e-5_r8, 2.0_r8,   3.0e5_r8,          30._r8,  15._r8,   4._r8)  ! cld < 1e-4: EAM defaults
  call setp( 7, 0.3_r8,   3.3986721714880987_r8, 1140243.8031643226_r8, 39.61_r8, 25._r8, 7._r8) ! on grid nodes
  call setp( 8, 0.9_r8,   7.3_r8,   6.5e5_r8,          37.2_r8, 1.e-81_r8, 1.e-81_r8) ! paths below threshold: zero
  call setp( 9, 0.7_r8,   2.0_r8,   6.0e4_r8,          0.685_r8, 5._r8,   2._r8)  ! lower table corners
  call setp(10, 0.7_r8,  15._r8,    8.0e6_r8,         373.375_r8, 5._r8,  2._r8)  ! upper table corners
  call setp(11, 1.e-4_r8, 4.4_r8,   9.0e5_r8,          12._r8,   1._r8,   1._r8)  ! cld exactly at threshold: not limited
  call setp(12, 0.2_r8,   5.5_r8,   0._r8,             0._r8,   40._r8,  40._r8)  ! no lambda, no rei: zero optics
  ! Deterministic pseudo-random points over (and slightly beyond) the tables
  seed = 12345_8
  do i = nspecial+1, npts
     cld(i)    = 0.05_r8 + 0.95_r8*rnd()
     mu_in(i)  = 1.5_r8 + 14._r8*rnd()
     lam_in(i) = exp(log(4.e4_r8) + (log(1.e7_r8) - log(4.e4_r8))*rnd())
     rei(i)    = exp(log(0.5_r8)  + (log(400._r8) - log(0.5_r8))*rnd())
     lwp(i)    = 300._r8*rnd()**2
     iwp(i)    = 200._r8*rnd()**2
  end do

  ! ---- EAM state: micro_p3_interface.F90 (dei = 2*rei; low cloud fraction limiter)
  do i = 1, npts
     mu(i,1) = mu_in(i); lamc(i,1) = lam_in(i); dei(i,1) = 2._r8*rei(i)
     if (cld(i) < 1.e-4_r8) then
        mu(i,1)   = mucon
        lamc(i,1) = (mucon + 1._r8)/dcon
        dei(i,1)  = deicon
     end if
     iclwp(i,1) = lwp(i)*1.e-3_r8   ! EAM water paths are kg/m2
     iciwp(i,1) = iwp(i)*1.e-3_r8
  end do

  ! ---- EAM optics (cloud_rad_props.F90), RRTMG band order
  call mitchell_ice_optics_sw(npts, 1, iciwp, dei, ice_tau, ice_tau_ssa, ice_tau_ssa_g, ice_tau_ssa_f)
  call gammadist_liq_optics_sw(npts, 1, iclwp, lamc, mu, liq_tau, liq_tau_ssa, liq_tau_ssa_g, liq_tau_ssa_f)
  call mitchell_ice_optics_lw(npts, 1, iciwp, dei, ice_abs)
  call gammadist_liq_optics_lw(npts, 1, iclwp, lamc, mu, liq_abs)

  ! ---- Combine (cam_optics.F90, no snow) and reorder SW bands (radiation.F90)
  do i = 1, npts
     do b = 1, nswbands
        cld_tau       = ice_tau(b,i,1)       + liq_tau(b,i,1)
        cld_tau_ssa   = ice_tau_ssa(b,i,1)   + liq_tau_ssa(b,i,1)
        cld_tau_ssa_g = ice_tau_ssa_g(b,i,1) + liq_tau_ssa_g(b,i,1)
        tau_sw(i,b) = cld_tau
        if (cld_tau > 0) then
           ssa_sw(i,b) = cld_tau_ssa / cld_tau
        else
           ssa_sw(i,b) = 1._r8
        end if
        if (cld_tau_ssa > 0) then
           g_sw(i,b) = cld_tau_ssa_g / cld_tau_ssa
        else
           g_sw(i,b) = 0._r8
        end if
     end do
     tmp = tau_sw(i,:); do ib = 1, nswbands; tau_sw(i,ib) = tmp(rrtmg_to_rrtmgp_swbands(ib)); end do
     tmp = ssa_sw(i,:); do ib = 1, nswbands; ssa_sw(i,ib) = tmp(rrtmg_to_rrtmgp_swbands(ib)); end do
     tmp = g_sw(i,:);   do ib = 1, nswbands; g_sw(i,ib)   = tmp(rrtmg_to_rrtmgp_swbands(ib)); end do
     do b = 1, nlwbands
        tau_lw(i,b) = liq_abs(b,i,1) + ice_abs(b,i,1)
     end do
  end do

  ! ---- Write C++ header
  write(*,'(a)') '// Generated by gen_eam_cloud_optics_ref.F90 from EAM''s Fortran cloud optics; do not edit.'
  write(*,'(a)') '// See README.md in this directory for how to regenerate.'
  write(*,'(a)') '#ifndef EAMXX_EAM_CLOUD_OPTICS_REF_HPP'
  write(*,'(a)') '#define EAMXX_EAM_CLOUD_OPTICS_REF_HPP'
  write(*,'(a)') 'namespace eam_cloud_optics_ref {'
  write(*,'(a,i0,a)') 'constexpr int npts = ', npts, ';'
  write(*,'(a,i0,a)') 'constexpr int nswbands = ', nswbands, ';'
  write(*,'(a,i0,a)') 'constexpr int nlwbands = ', nlwbands, ';'
  write(*,'(a)') '// inputs: cloud fraction, mu, lambda [1/m], rei [um], in-cloud lwp and iwp [g/m2]'
  call w1('cld', cld); call w1('mu', mu_in); call w1('lamc', lam_in)
  call w1('rei', rei); call w1('lwp', lwp); call w1('iwp', iwp)
  write(*,'(a)') '// outputs, RRTMGP band order: SW tau, ssa, g; LW absorption optical depth'
  call w2('tau_sw', tau_sw, nswbands); call w2('ssa_sw', ssa_sw, nswbands); call w2('g_sw', g_sw, nswbands)
  call w2('tau_lw', tau_lw, nlwbands)
  write(*,'(a)') '} // namespace eam_cloud_optics_ref'
  write(*,'(a)') '#endif'

contains

  subroutine setp(i, c, m, l, r, lw, iw)
    integer, intent(in) :: i
    real(r8), intent(in) :: c, m, l, r, lw, iw
    cld(i) = c; mu_in(i) = m; lam_in(i) = l; rei(i) = r; lwp(i) = lw; iwp(i) = iw
  end subroutine setp

  real(r8) function rnd()
    ! 64-bit LCG (Knuth MMIX), top 53 bits
    seed = seed*6364136223846793005_8 + 1442695040888963407_8
    rnd = real(ishft(seed, -11), r8) / 9007199254740992._r8
  end function rnd

  subroutine w1(name, a)
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: a(:)
    integer :: k
    write(*,'(3a)') 'constexpr double ', name, '[npts] = {'
    do k = 1, size(a)
       write(*,'(2x,es25.17e3,a)') a(k), ','
    end do
    write(*,'(a)') '};'
  end subroutine w1

  subroutine w2(name, a, nb)
    character(len=*), intent(in) :: name
    integer, intent(in) :: nb
    real(r8), intent(in) :: a(:,:)
    integer :: k, j
    write(*,'(3a,i0,a)') 'constexpr double ', name, '[npts][', nb, '] = {'
    do k = 1, size(a,1)
       write(*,'(a)', advance='no') '  {'
       do j = 1, nb
          write(*,'(es25.17e3)', advance='no') a(k,j)
          if (j < nb) write(*,'(a)', advance='no') ','
       end do
       write(*,'(a)') '},'
    end do
    write(*,'(a)') '};'
  end subroutine w2

end program gen_eam_cloud_optics_ref
