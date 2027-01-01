program test_sidewall_sgs_and_wall_loss
    ! Unit tests for the reverse-ported pi-chamber-sim `free_fall_v2` stochastic
    ! sidewall-plume + lateral-LSC dipole SGS closure and mechanistic aerosol
    ! wall-loss modes 0..8 in `special_effects`.
    use globals, only: dp, i4, N, H, Tref, pres, namelist_path, &
                       budget_sidewall_delta_T, budget_sidewall_delta_WV, Tice
    use microphysics, only: saturation_mixing_ratio
    use special_effects, only: initialize_special_effects, derive_special_effects_state, &
                               run_special_effects, convective_velocity_scale_ffv2, &
                               particle_wall_loss_rate, wall_loss_active, apply_lsc_decorr_dipoles, &
                               do_sidewalls, area_sw, area_bot, C_sw, T_sw, RH_sw, P_sw, &
                               sw_nudging_time, sw_plume_gamma, sw_plume_length_frac, &
                               lsc_decorr_amp, c_wall_loss, wall_loss_mode, wall_loss_param
    implicit none

    integer :: n_passed = 0, n_failed = 0

    call test_ffv2_velocity_scale()
    call test_legacy_namelist_backward_compat()
    call test_plumes_mean_preserving_and_variance()
    call test_lsc_dipoles_exact_conservation()
    call test_wall_loss_modes_0_to_8()

    write(*,'(a,i0,a,i0,a)') ' Results: ', n_passed, ' passed, ', n_failed, ' failed'
    if (n_failed > 0) stop 1

contains

    subroutine check_true(label, cond)
        character(*), intent(in) :: label
        logical, intent(in) :: cond
        if (cond) then
            write(*,'(a,a)') '   PASS  ', label
            n_passed = n_passed + 1
        else
            write(*,'(a,a)') '   FAIL  ', label
            n_failed = n_failed + 1
        end if
    end subroutine check_true

    subroutine check_close(label, got, expected, rtol)
        character(*), intent(in) :: label
        real(dp), intent(in) :: got, expected, rtol
        if (abs(got - expected) <= rtol * max(abs(expected), 1.0e-30_dp)) then
            write(*,'(a,a)') '   PASS  ', label
            n_passed = n_passed + 1
        else
            write(*,'(a,a)') '   FAIL  ', label
            write(*,'(a,es14.6,a,es14.6)') '         got ', got, '  expected ', expected
            n_failed = n_failed + 1
        end if
    end subroutine check_close

    subroutine test_ffv2_velocity_scale()
        real(dp) :: w6, w12
        w6  = convective_velocity_scale_ffv2(1.0_dp, 293.15_dp, 287.15_dp, 1.0e5_dp)
        w12 = convective_velocity_scale_ffv2(1.0_dp, 294.00_dp, 282.00_dp, 1.0e5_dp)
        call check_true("free_fall_v2 w_star(6 K) > 0.4 m/s", w6 > 0.40_dp .and. w6 < 0.70_dp)
        call check_true("free_fall_v2 w_star(12 K) > w_star(6 K)", w12 > w6)
    end subroutine test_ffv2_velocity_scale

    subroutine test_legacy_namelist_backward_compat()
        integer :: u
        character(128) :: tmp_nml
        tmp_nml = '/tmp/test_legacy_special_effects.nml'
        open(newunit=u, file=trim(tmp_nml), status='replace', action='write')
        write(u,'(a)') '&SPECIALEFFECTS'
        write(u,'(a)') 'do_sidewalls = .true.'
        write(u,'(a)') 'area_sw = 8.0'
        write(u,'(a)') 'area_bot = 4.0'
        write(u,'(a)') 'C_sw = 0.42'
        write(u,'(a)') 'T_sw = 14.0'
        write(u,'(a)') 'RH_sw = 0.965'
        write(u,'(a)') 'P_sw = 1.0'
        write(u,'(a)') 'sw_nudging_time = 0.1'
        write(u,'(a)') 'do_random_fallout = .false.'
        write(u,'(a)') 'random_fallout_rate = 1.0'
        write(u,'(a)') '/'
        close(u)

        N = 200
        H = 1.0_dp
        Tref = 290.15_dp
        pres = 1.0e5_dp
        namelist_path = tmp_nml
        call initialize_special_effects(1.0e8_dp, 6.0_dp)

        call check_close("legacy namelist sw_plume_gamma == 0", sw_plume_gamma, 0.0_dp, 1.0e-12_dp)
        call check_close("legacy namelist lsc_decorr_amp == 0", lsc_decorr_amp, 0.0_dp, 1.0e-12_dp)
        call check_true("legacy namelist wall_loss_active is false", .not. wall_loss_active())
    end subroutine test_legacy_namelist_backward_compat

    subroutine test_plumes_mean_preserving_and_variance()
        real(dp), allocatable :: T_unif(:), WV_unif(:), T_plm(:), WV_plm(:)
        real(dp) :: qv0, qv_unif_mean, qv_plm_acc, var_plm, b_wv_before
        integer :: k, rep, n_rep
        integer, allocatable :: seed_arr(:)
        integer :: sz

        call random_seed(size=sz)
        allocate(seed_arr(sz))
        seed_arr = 202706
        call random_seed(put=seed_arr)
        deallocate(seed_arr)

        N = 200
        H = 1.0_dp
        Tref = 293.15_dp
        pres = 1.0e5_dp
        allocate(T_unif(N), WV_unif(N), T_plm(N), WV_plm(N))

        qv0 = saturation_mixing_ratio(288.15_dp, pres)

        ! 1. Uniform sidewall relaxation (sw_plume_gamma = 0)
        do_sidewalls = .true.
        area_sw = 8.0_dp; area_bot = 4.0_dp; C_sw = 0.42_dp
        T_sw = 15.0_dp; RH_sw = 0.88_dp; P_sw = 2.0_dp
        sw_nudging_time = 0.05_dp
        sw_plume_gamma = 0.0_dp
        lsc_decorr_amp = 0.0_dp
        call derive_special_effects_state(2.0e8_dp, 10.0_dp)

        T_unif = 288.15_dp
        WV_unif = qv0
        do k = 1, 20
            call run_special_effects(T_unif, WV_unif, 0.05_dp)
        end do
        qv_unif_mean = sum(WV_unif(2:N-1)) / real(N - 2, dp)
        call check_true("uniform sidewall keeps interior spatial variance zero", &
                        maxval(WV_unif(2:N-1)) - minval(WV_unif(2:N-1)) < 1.0e-15_dp)

        ! 2. Stochastic sidewall plumes (sw_plume_gamma = 0.25, Dv/kT Le-scaled)
        T_sw = 15.0_dp; RH_sw = 0.88_dp; P_sw = 2.0_dp * (1.96e-5_dp / 2.2705e-5_dp)
        sw_plume_gamma = 0.25_dp
        sw_plume_length_frac = 0.12_dp
        call derive_special_effects_state(2.0e8_dp, 10.0_dp)

        n_rep = 80
        qv_plm_acc = 0.0_dp
        var_plm = 0.0_dp
        do rep = 1, n_rep
            T_plm = 288.15_dp
            WV_plm = qv0
            budget_sidewall_delta_WV = 0.0_dp
            b_wv_before = sum(WV_plm)
            do k = 1, 20
                call run_special_effects(T_plm, WV_plm, 0.05_dp)
            end do
            if (rep == 1) then
                call check_close("sidewall plume WV budget exact", &
                                 budget_sidewall_delta_WV, sum(WV_plm) - b_wv_before, 1.0e-12_dp)
            end if
            qv_plm_acc = qv_plm_acc + sum(WV_plm(2:N-1)) / real(N - 2, dp)
            var_plm = var_plm + sum((WV_plm(2:N-1) - sum(WV_plm(2:N-1))/real(N-2,dp))**2) / real(N-2,dp)
        end do
        qv_plm_acc = qv_plm_acc / real(n_rep, dp)
        var_plm = var_plm / real(n_rep, dp)

        call check_close("stochastic plumes preserve ensemble mean WV", qv_plm_acc, qv_unif_mean, 1.5e-2_dp)
        call check_true("stochastic plumes generate positive spatial WV variance", var_plm > 1.0e-10_dp)

        deallocate(T_unif, WV_unif, T_plm, WV_plm)
    end subroutine test_plumes_mean_preserving_and_variance

    subroutine test_lsc_dipoles_exact_conservation()
        real(dp), allocatable :: Tarr(:), WVarr(:)
        real(dp) :: t_sum0, wv_sum0
        integer :: step

        N = 300
        H = 1.0_dp
        Tref = 294.0_dp
        pres = 1.0e5_dp
        do_sidewalls = .false.
        T_sw = 15.0_dp; RH_sw = 1.0_dp; P_sw = 1.0_dp; area_sw = 8.0_dp; area_bot = 4.0_dp; C_sw = 0.42_dp
        sw_plume_gamma = 0.0_dp
        lsc_decorr_amp = 0.015_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)

        allocate(Tarr(N), WVarr(N))
        Tarr = 288.0_dp
        WVarr = 0.010_dp
        t_sum0 = sum(Tarr)
        wv_sum0 = sum(WVarr)

        do step = 1, 60
            call apply_lsc_decorr_dipoles(Tarr, WVarr, 0.1_dp)
        end do

        call check_true("LSC dipoles conserve sum(T) to < 1e-10", abs(sum(Tarr) - t_sum0) < 1.0e-10_dp)
        call check_true("LSC dipoles conserve sum(WV) to < 1e-13", abs(sum(WVarr) - wv_sum0) < 1.0e-13_dp)
        call check_true("LSC dipoles keep WV strictly positive", minval(WVarr) > 0.0_dp)
        call check_true("LSC dipoles create interior T variance", maxval(Tarr) - minval(Tarr) > 1.0e-3_dp)
        deallocate(Tarr, WVarr)
    end subroutine test_lsc_dipoles_exact_conservation

    subroutine test_wall_loss_modes_0_to_8()
        real(dp) :: k_m0_off, k_m1_small, k_m1_mid, k_m1_big
        real(dp) :: k_m2, k_m3_big, k_m4_big, k_m7_a, k_m7_b, k_m8_small, k_m8_big1, k_m8_big2

        N = 200; H = 1.0_dp; Tref = 294.0_dp; pres = 1.0e5_dp
        area_sw = 8.0_dp; area_bot = 4.0_dp; C_sw = 0.42_dp
        T_sw = 15.0_dp; RH_sw = 0.96_dp; P_sw = 1.0_dp

        wall_loss_mode = 0; c_wall_loss = 0.0_dp; wall_loss_param = 1.0_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m0_off = particle_wall_loss_rate(1.0e-6_dp)
        call check_close("mode 0 with c_wall_loss=0 gives zero rate", k_m0_off, 0.0_dp, 1.0e-15_dp)

        T_sw = 15.0_dp
        wall_loss_mode = 1; c_wall_loss = 0.35_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m1_small = particle_wall_loss_rate(0.03e-6_dp)
        k_m1_mid   = particle_wall_loss_rate(0.50e-6_dp)
        k_m1_big   = particle_wall_loss_rate(10.0e-6_dp)
        call check_true("mode 1 Brownian decreases monotonically with radius", &
                        k_m1_small > k_m1_mid .and. k_m1_mid > k_m1_big .and. k_m1_big > 0.0_dp)

        T_sw = 15.0_dp
        wall_loss_mode = 2; wall_loss_param = 1.0_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m2 = particle_wall_loss_rate(0.50e-6_dp)
        call check_true("mode 2 phoretic exceeds pure Brownian", k_m2 > k_m1_mid)

        T_sw = 15.0_dp
        wall_loss_mode = 3; wall_loss_param = 2.0_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m3_big = particle_wall_loss_rate(12.0e-6_dp)

        T_sw = 15.0_dp
        wall_loss_mode = 4; wall_loss_param = 2.0_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m4_big = particle_wall_loss_rate(12.0e-6_dp)
        call check_true("mode 4 rough-wall turbophoresis exceeds mode 3 smooth-wall", k_m4_big > k_m3_big)

        T_sw = 15.0_dp
        wall_loss_mode = 7; c_wall_loss = 0.35_dp; wall_loss_param = 1.0_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m7_a = particle_wall_loss_rate(0.50e-6_dp) - k_m1_mid
        k_m7_b = particle_wall_loss_rate(1.00e-6_dp)
        ! Subtract mode 1 at 1.0 um
        T_sw = 15.0_dp; wall_loss_mode = 1
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m7_b = k_m7_b - particle_wall_loss_rate(1.00e-6_dp)
        call check_close("mode 7 non-Brownian component is linear in diameter", k_m7_b, 2.0_dp * k_m7_a, 1.0e-10_dp)

        T_sw = 15.0_dp
        wall_loss_mode = 8; c_wall_loss = 0.35_dp; wall_loss_param = 1.3_dp
        call derive_special_effects_state(5.0e8_dp, 12.0_dp)
        k_m8_small = particle_wall_loss_rate(0.10e-6_dp)
        k_m8_big1  = particle_wall_loss_rate(10.0e-6_dp)
        k_m8_big2  = particle_wall_loss_rate(20.0e-6_dp)
        call check_true("mode 8 saturates at large cloud radii", &
                        k_m8_big1 > k_m8_small .and. abs(k_m8_big2 - k_m8_big1) / k_m8_big1 < 1.0e-2_dp)
    end subroutine test_wall_loss_modes_0_to_8

end program test_sidewall_sgs_and_wall_loss
