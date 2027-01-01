! Optional chamber boundary-layer & wall-deposition effects layered onto core physics:
!   1. Sidewalls (`do_sidewalls`):
!      - Default (`sw_plume_gamma = 0`): uniform interior bulk nudging toward `(T_sw, WV_sw)`
!        at Nusselt-Rayleigh rate `tau_sw` (Bois et al., 2026).
!      - Stochastic sidewall plumes (`sw_plume_gamma > 0`, reverse-ported from `pi-chamber-sim`
!        `free_fall_v2`): mean-preserving intermittent sidewall-plume mixing respecting
!        `Le = kT / Dv != 1`, recovering 3D LES core supersaturation variance `sigma_S` under
!        subsaturated sidewalls without biasing mean `T` or `WV`.
!   2. Zero-mean 3D lateral-LSC decorrelation dipoles (`lsc_decorr_amp > 0`):
!      - Strictly heat- and vapor-conserving paired interior fluctuations scaled by the
!        contrast-based moist free-fall velocity `w_star = sqrt(g * H * Delta_B)`.
!   3. Mechanistic aerosol/droplet wall-loss closures (`wall_loss_mode = 0..8`, `c_wall_loss`):
!      - Modes 0 (legacy Phase 1B), 1 (Brownian), 2 (thermo/diffusiophoretic), 3 (smooth-wall
!        turbophoresis), 4 (rough-wall Wood/Guha turbophoresis), 5 (LSC plume sweeping),
!        6 (hybrid sweep + rough turbophoresis), 7 (linear-D^1), and 8 (Track-2 DNS saturating
!        protruding fibrous wall liner `1 - exp(-D / D_sat)`).
!   4. Legacy stochastic bottom-plate re-injection (`do_random_fallout`).
module special_effects
    use globals
    use microphysics, only: saturation_mixing_ratio, virtual_temp, update_supersat
    implicit none

    private

    ! Legacy sidewall & fallout namelist parameters
    logical, public :: do_sidewalls = .false.
    real(dp), public :: area_sw = 8.0_dp
    real(dp), public :: area_bot = 4.0_dp
    real(dp), public :: C_sw = 0.42_dp
    real(dp), public :: T_sw = 15.0_dp
    real(dp), public :: RH_sw = 1.0_dp
    real(dp), public :: P_sw = 1.0_dp
    real(dp), public :: sw_nudging_time = 0.1_dp
    logical, public :: do_random_fallout = .false.
    real(dp), public :: random_fallout_rate = 1.0_dp

    ! Reverse-ported `free_fall_v2` 5-parameter sidewall-plume SGS & wall-loss modes 0..8
    ! Defaults keep all new mechanisms OFF so legacy namelists run bit-for-bit identically.
    real(dp), public :: sw_plume_gamma = 0.0_dp
    real(dp), public :: sw_plume_length_frac = 0.12_dp
    real(dp), public :: lsc_decorr_amp = 0.0_dp
    real(dp), public :: c_wall_loss = 0.0_dp
    integer(i4), public :: wall_loss_mode = 0
    real(dp), public :: wall_loss_param = 1.0_dp

    ! Derived state
    real(dp) :: WV_sw = 0.0_dp
    real(dp) :: T_sw_kelvin = 288.15_dp
    real(dp) :: Ra = 1.0e8_dp
    real(dp) :: Nuss = 1.0_dp
    real(dp) :: tau_sw = 0.0_dp
    real(dp) :: tau_sw_qv = 0.0_dp
    real(dp) :: sw_iter = 0.0_dp

    real(dp) :: t_bot_ch = 293.15_dp
    real(dp) :: t_top_ch = 283.15_dp
    real(dp) :: t0_mean_ch = 288.15_dp
    real(dp) :: dt_plates_k = 10.0_dp
    real(dp) :: qv_bot_ch = 0.0_dp
    real(dp) :: qv_top_ch = 0.0_dp
    real(dp) :: qv_sat_t0 = 0.0_dp
    real(dp) :: qv_sat_sw = 0.0_dp
    real(dp) :: w_star_ch = 0.5_dp
    real(dp) :: a_sw_over_v = 2.0_dp
    real(dp) :: mu_air_ch = 1.8e-5_dp
    real(dp) :: nu_air_ch = 1.5e-5_dp
    real(dp) :: lam_air_ch = 6.5e-8_dp

    real(dp), parameter :: k_boltz_si = 1.380649e-23_dp

    public :: initialize_special_effects, derive_special_effects_state, run_special_effects
    public :: convective_velocity_scale_ffv2, particle_wall_loss_rate, wall_loss_active
    public :: apply_lsc_decorr_dipoles

contains

    pure function convective_velocity_scale_ffv2(height_m, t_bot_k, t_top_k, pres_pa) result(w_star)
        ! Contrast-based moist free-fall velocity scale w_* = sqrt(g * H * Delta_B) [m/s].
        real(dp), intent(in) :: height_m, t_bot_k, t_top_k, pres_pa
        real(dp) :: w_star
        real(dp) :: t0, dt_k, qv_b, qv_t, buoy_qv, delta_b

        t0 = 0.5_dp * (t_bot_k + t_top_k)
        dt_k = max(0.0_dp, t_bot_k - t_top_k)
        delta_b = dt_k / max(t0, 1.0_dp)

        qv_b = saturation_mixing_ratio(t_bot_k, pres_pa)
        qv_t = saturation_mixing_ratio(t_top_k, pres_pa)
        buoy_qv = (1.0_dp / eps) - 1.0_dp
        delta_b = delta_b + buoy_qv * max(0.0_dp, qv_b - qv_t)

        w_star = sqrt(g * max(height_m, 0.0_dp) * max(delta_b, 0.0_dp))
    end function convective_velocity_scale_ffv2


    pure logical function wall_loss_active()
        wall_loss_active = (wall_loss_mode == 0 .and. c_wall_loss > 0.0_dp) .or. (wall_loss_mode > 0)
    end function wall_loss_active


    subroutine initialize_special_effects(rayleigh, t_diff_opt)
        real(dp), intent(in) :: rayleigh
        real(dp), intent(in), optional :: t_diff_opt

        integer :: nml_unit, ierr
        character(256) :: io_emsg

        namelist /SPECIALEFFECTS/ do_sidewalls, area_sw, area_bot, C_sw, T_sw, RH_sw, P_sw, &
            sw_nudging_time, do_random_fallout, random_fallout_rate, &
            sw_plume_gamma, sw_plume_length_frac, lsc_decorr_amp, &
            c_wall_loss, wall_loss_mode, wall_loss_param

        ! Reset optional closure defaults prior to reading namelist so omitted keys stay clean
        sw_plume_gamma = 0.0_dp
        sw_plume_length_frac = 0.12_dp
        lsc_decorr_amp = 0.0_dp
        c_wall_loss = 0.0_dp
        wall_loss_mode = 0
        wall_loss_param = 1.0_dp

        write(*,*) 'Initializing Special Effects...'
        open(newunit=nml_unit, file=trim(namelist_path), iostat=ierr, iomsg=io_emsg, action='read', status='old')
        if (ierr /= 0) then
            write(error_unit,*) io_emsg
            call exit(1)
        end if
        read(nml=SPECIALEFFECTS, unit=nml_unit, iostat=ierr)
        if (ierr /= 0) call namelist_read_error(nml_unit, 'SPECIALEFFECTS')
        close(nml_unit)

        if (wall_loss_mode < 0 .or. wall_loss_mode > 8) then
            write(error_unit,*) 'ERROR: wall_loss_mode must be in 0..8, got: ', wall_loss_mode
            call exit(1)
        end if

        call derive_special_effects_state(rayleigh, t_diff_opt)

    end subroutine initialize_special_effects


    subroutine derive_special_effects_state(rayleigh, t_diff_opt)
        ! Derives sidewall relaxation rates, `free_fall_v2` convective velocity scale,
        ! and chamber transport properties from current module parameters. Separated
        ! from namelist I/O so unit tests can exercise all closures directly.
        real(dp), intent(in) :: rayleigh
        real(dp), intent(in), optional :: t_diff_opt
        real(dp) :: velocity_bot, rho_air_loc

        sw_iter = 0.0_dp
        Ra = max(1.0e4_dp, rayleigh)
        Nuss = 0.124_dp * (Ra ** 0.309_dp)

        if (T_sw < 150.0_dp) then
            T_sw_kelvin = T_sw + Tice
        else
            T_sw_kelvin = T_sw
        end if
        T_sw = T_sw_kelvin

        t_bot_ch = Tref
        if (present(t_diff_opt)) then
            dt_plates_k = max(0.0_dp, t_diff_opt)
        else
            dt_plates_k = max(0.0_dp, 2.0_dp * (Tref - T_sw_kelvin))
        end if
        t_top_ch = t_bot_ch - dt_plates_k
        t0_mean_ch = 0.5_dp * (t_bot_ch + t_top_ch)

        qv_bot_ch = saturation_mixing_ratio(t_bot_ch, pres)
        qv_top_ch = saturation_mixing_ratio(t_top_ch, pres)
        qv_sat_t0 = saturation_mixing_ratio(t0_mean_ch, pres)
        qv_sat_sw = saturation_mixing_ratio(T_sw_kelvin, pres)
        WV_sw = RH_sw * qv_sat_sw

        w_star_ch = convective_velocity_scale_ffv2(H, t_bot_ch, t_top_ch, pres)
        a_sw_over_v = area_sw / max(area_bot * H, 1.0e-6_dp)

        mu_air_ch = 1.716e-5_dp * ((t0_mean_ch / 273.15_dp) ** 1.5_dp) &
                  * (273.15_dp + 110.4_dp) / (t0_mean_ch + 110.4_dp)
        rho_air_loc = pres / (Rd * max(t0_mean_ch, 150.0_dp))
        nu_air_ch = mu_air_ch / rho_air_loc
        lam_air_ch = (2.0_dp * mu_air_ch / pres) * sqrt(pi * Rd * t0_mean_ch / 8.0_dp)

        if (do_sidewalls) then
            velocity_bot = P_sw * Nuss * kT / H
            tau_sw = (C_sw * velocity_bot) / ((H * area_bot) / area_sw)
            tau_sw_qv = tau_sw * (Dv / kT)
        else
            tau_sw = 0.0_dp
            tau_sw_qv = 0.0_dp
        end if

    end subroutine derive_special_effects_state


    subroutine run_special_effects(Tarr, WVarr, delta_t)
        real(dp), intent(in) :: delta_t
        real(dp), intent(inout) :: Tarr(:), WVarr(:)
        logical :: modified
        integer :: k

        modified = .false.

        if (do_sidewalls) then
            sw_iter = sw_iter + delta_t
            if (sw_iter >= sw_nudging_time) then
                if (sw_plume_gamma > 0.0_dp) then
                    call sidewall_plume_fluxes(Tarr, WVarr, sw_iter)
                else
                    call sidewall_fluxes(Tarr, WVarr, sw_iter)
                end if
                sw_iter = 0.0_dp
                modified = .true.
            end if
        end if

        if (lsc_decorr_amp > 0.0_dp .and. delta_t > 0.0_dp) then
            call apply_lsc_decorr_dipoles(Tarr, WVarr, delta_t)
            modified = .true.
        end if

        ! Keep virtual temperature and supersaturation synchronized with updated T and WV
        if (modified .and. allocated(Tv) .and. allocated(SS)) then
            if (size(Tv) == size(Tarr) .and. size(SS) == size(Tarr)) then
                do concurrent (k = 1:size(Tarr))
                    Tv(k) = virtual_temp(Tarr(k), WVarr(k))
                end do
                call update_supersat(Tarr, WVarr, SS, pres)
            end if
        end if

    end subroutine run_special_effects


    subroutine sidewall_fluxes(Tarr, WVarr, delta_t)
        ! Legacy uniform interior nudging (sw_plume_gamma == 0).
        real(dp), intent(inout) :: Tarr(:), WVarr(:)
        real(dp), intent(in) :: delta_t
        real(dp) :: time_ratio, T_sum_before, WV_sum_before
        integer :: k, n_loc

        n_loc = size(Tarr)
        T_sum_before = sum(Tarr)
        WV_sum_before = sum(WVarr)

        time_ratio = min(1.0_dp, delta_t * tau_sw)

        do concurrent (k = 2:n_loc-1)
            Tarr(k) = Tarr(k) + (T_sw_kelvin - Tarr(k)) * time_ratio
            WVarr(k) = max(0.0_dp, WVarr(k) + (WV_sw - WVarr(k)) * time_ratio)
        end do

        budget_sidewall_delta_T = budget_sidewall_delta_T + (sum(Tarr) - T_sum_before)
        budget_sidewall_delta_WV = budget_sidewall_delta_WV + (sum(WVarr) - WV_sum_before)

    end subroutine sidewall_fluxes


    subroutine sidewall_plume_fluxes(Tarr, WVarr, delta_t)
        ! Mean-preserving stochastic sidewall-plume entrainment (sw_plume_gamma > 0).
        ! Every interior cell k in 2..N-1 is hit with marginal rate tau_sw_qv / gamma_qv
        ! and mixed by fraction gamma_qv (vapor) and gamma_t = gamma_qv * (kT / Dv) (heat),
        ! preserving exact ensemble-mean sidewall fluxes while generating realistic sigma_S.
        real(dp), intent(inout) :: Tarr(:), WVarr(:)
        real(dp), intent(in) :: delta_t
        real(dp) :: gamma_qv, gamma_t, lam_plume, u_pos, T_sum_before, WV_sum_before
        integer :: n_loc, n_int, m_sw, n_offsets, n_plumes, p_i, s_off, lo_k, hi_k, k

        n_loc = size(Tarr)
        n_int = n_loc - 2
        if (n_int < 2 .or. tau_sw_qv <= 0.0_dp) return

        T_sum_before = sum(Tarr)
        WV_sum_before = sum(WVarr)

        m_sw = max(4, min(n_int, nint(sw_plume_length_frac * real(n_int, dp))))
        gamma_qv = min(0.85_dp, max(1.0e-4_dp, sw_plume_gamma))
        gamma_t  = min(0.85_dp, gamma_qv * (kT / Dv))

        n_offsets = n_int + m_sw - 1
        lam_plume = (real(n_offsets, dp) * tau_sw_qv) / (real(m_sw, dp) * gamma_qv)
        n_plumes = sample_poisson(lam_plume * delta_t)

        do p_i = 1, n_plumes
            call random_number(u_pos)
            ! Uniform integer offset in [-(m_sw - 1), n_int - 1] over interior 1..n_int
            s_off = -(m_sw - 1) + min(n_offsets - 1, int(u_pos * real(n_offsets, dp)))
            lo_k = 2 + max(0, s_off)
            hi_k = 1 + min(n_int, s_off + m_sw)
            do k = lo_k, hi_k
                Tarr(k)  = Tarr(k) + gamma_t * (T_sw_kelvin - Tarr(k))
                WVarr(k) = max(0.0_dp, WVarr(k) + gamma_qv * (WV_sw - WVarr(k)))
            end do
        end do

        budget_sidewall_delta_T = budget_sidewall_delta_T + (sum(Tarr) - T_sum_before)
        budget_sidewall_delta_WV = budget_sidewall_delta_WV + (sum(WVarr) - WV_sum_before)

    end subroutine sidewall_plume_fluxes


    subroutine apply_lsc_decorr_dipoles(Tarr, WVarr, delta_t)
        ! Zero-mean strictly heat- and vapor-conserving 3D lateral-LSC dipole eddies.
        real(dp), intent(inout) :: Tarr(:), WVarr(:)
        real(dp), intent(in) :: delta_t
        integer :: n_loc, m_lsc, c_bl, n_starts, max_start, n_lsc, ev, a0, b0, j, tries
        real(dp) :: lam_lsc, u_a, u_b, z1, z2, dt_dip, dqv_dip, dqv_span, dqv_exc, min_a, min_b

        n_loc = size(Tarr)
        if (n_loc < 20 .or. lsc_decorr_amp <= 0.0_dp) return

        m_lsc = max(4, min(n_loc / 4, nint(0.12_dp * real(n_loc, dp))))
        c_bl = max(2, int(0.05_dp * real(n_loc, dp)))
        max_start = n_loc - c_bl - m_lsc + 1
        if (max_start <= c_bl + m_lsc) return
        n_starts = max_start - c_bl + 1

        lam_lsc = w_star_ch / max(H, 1.0e-3_dp)
        n_lsc = sample_poisson(lam_lsc * delta_t)
        dqv_span = max(0.0_dp, qv_bot_ch - qv_top_ch)
        dqv_exc  = max(0.0_dp, 0.5_dp * (qv_bot_ch + qv_top_ch) - qv_sat_t0)

        do ev = 1, n_lsc
            a0 = c_bl
            b0 = c_bl
            do tries = 1, 8
                call random_number(u_a)
                call random_number(u_b)
                a0 = c_bl + min(n_starts - 1, int(u_a * real(n_starts, dp)))
                b0 = c_bl + min(n_starts - 1, int(u_b * real(n_starts, dp)))
                if (abs(a0 - b0) >= m_lsc) exit
            end do
            if (abs(a0 - b0) < m_lsc) cycle

            z1 = sample_standard_normal()
            z2 = sample_standard_normal()
            dt_dip  = lsc_decorr_amp * dt_plates_k * z1
            dqv_dip = lsc_decorr_amp * (dqv_span * z1 + dqv_exc * z2)

            min_a = minval(WVarr(a0 : a0 + m_lsc - 1))
            min_b = minval(WVarr(b0 : b0 + m_lsc - 1))
            if (dqv_dip > 0.0_dp) then
                dqv_dip = min(dqv_dip, 0.9_dp * min_b)
            else
                dqv_dip = max(dqv_dip, -0.9_dp * min_a)
            end if

            do j = 0, m_lsc - 1
                Tarr(a0 + j)  = Tarr(a0 + j)  + dt_dip
                Tarr(b0 + j)  = Tarr(b0 + j)  - dt_dip
                WVarr(a0 + j) = WVarr(a0 + j) + dqv_dip
                WVarr(b0 + j) = WVarr(b0 + j) - dqv_dip
            end do
        end do

    end subroutine apply_lsc_decorr_dipoles


    pure function particle_wall_loss_rate(r_p) result(k_wall)
        ! Compute particle wall-loss rate k_wall(r_p) [s^-1] for physical mechanism 0..8,
        ! matching `pi_chamber_sim/closures/wall_loss_models.py` verbatim.
        real(dp), intent(in) :: r_p
        real(dp) :: k_wall
        real(dp) :: r_eff, kn, cc, d_p, sc_inv_23, a_tot_over_v, u_tau, sc, v_brown
        real(dp) :: k_ratio, c_s, c_t, c_m, k_th, grad_t_top, v_th_top, delta_rh_eff, dxv_dy, v_dp_sw
        real(dp) :: tau_p, u_tau_eff, delta_nu, tau_p_plus, k_plus, r_plus
        real(dp) :: v_plus_turb, v_plus_rough, v_dep_inert, v_sweep, v_lin_raw, v_lin, d_sat_m

        r_eff = max(r_p, 1.0e-9_dp)
        kn = lam_air_ch / r_eff
        cc = 1.0_dp + kn * (1.142_dp + 0.558_dp * exp(-0.999_dp / max(kn, 1.0e-12_dp)))

        if (wall_loss_mode == 0) then
            if (c_wall_loss <= 0.0_dp) then
                k_wall = 0.0_dp
                return
            end if
            d_p = (k_boltz_si * t0_mean_ch * cc) / (6.0_dp * pi * mu_air_ch * r_eff)
            sc_inv_23 = (d_p / max(nu_air_ch, 1.0e-12_dp)) ** (2.0_dp / 3.0_dp)
            k_wall = a_sw_over_v * c_wall_loss * w_star_ch * (sc_inv_23 + 1.0e-3_dp)
            return
        end if

        a_tot_over_v = a_sw_over_v + 2.0_dp / max(H, 1.0e-3_dp)
        u_tau = max(1.0e-4_dp, 0.025_dp * max(w_star_ch, 0.05_dp))
        d_p = (k_boltz_si * t0_mean_ch * cc) / (6.0_dp * pi * mu_air_ch * r_eff)
        sc = max(nu_air_ch / max(d_p, 1.0e-20_dp), 1.0_dp)
        v_brown = 0.084_dp * u_tau * (sc ** (-2.0_dp / 3.0_dp))

        if (wall_loss_mode == 1) then
            k_wall = a_tot_over_v * v_brown
            return
        end if

        if (wall_loss_mode == 2) then
            k_ratio = 0.043_dp; c_s = 1.17_dp; c_t = 2.18_dp; c_m = 1.14_dp
            k_th = (2.0_dp * c_s * (k_ratio + c_t * kn) * cc) &
                 / ((1.0_dp + 3.0_dp * c_m * kn) * (1.0_dp + 2.0_dp * k_ratio + 2.0_dp * c_t * kn))
            grad_t_top = max(0.0_dp, 0.5_dp * dt_plates_k) / 0.01_dp
            v_th_top = k_th * (nu_air_ch / max(t0_mean_ch, 200.0_dp)) * grad_t_top
            delta_rh_eff = max(0.05_dp, 1.0_dp - min(RH_sw, 1.0_dp))
            dxv_dy = 1.608_dp * qv_sat_sw * delta_rh_eff / 0.01_dp
            v_dp_sw = 0.9_dp * Dv * dxv_dy
            k_wall = a_tot_over_v * v_brown &
                   + max(0.0_dp, wall_loss_param) * ((1.0_dp / max(H, 1.0e-3_dp)) * v_th_top + a_sw_over_v * v_dp_sw)
            return
        end if

        tau_p = (2.0_dp * rho_l * r_eff * r_eff * cc) / (9.0_dp * mu_air_ch)

        if (wall_loss_mode == 3) then
            u_tau_eff = u_tau * max(0.1_dp, wall_loss_param)
            tau_p_plus = tau_p * (u_tau_eff * u_tau_eff) / max(nu_air_ch, 1.0e-12_dp)
            v_plus_turb = min(0.14_dp, 6.0e-4_dp * tau_p_plus * tau_p_plus)
            k_wall = a_tot_over_v * (v_brown + u_tau_eff * v_plus_turb)
            return
        end if

        if (wall_loss_mode == 4) then
            u_tau_eff = u_tau * max(0.1_dp, wall_loss_param)
            delta_nu = max(nu_air_ch / u_tau_eff, 1.0e-9_dp)
            tau_p_plus = tau_p * (u_tau_eff * u_tau_eff) / max(nu_air_ch, 1.0e-12_dp)
            k_plus = 1.0e-3_dp / delta_nu
            r_plus = r_eff / delta_nu
            v_plus_turb = 6.0e-4_dp * (tau_p_plus * tau_p_plus)
            v_plus_rough = 4.5e-4_dp * (r_plus * r_plus) * (1.0_dp + k_plus) + 2.0e-3_dp * tau_p_plus * k_plus
            v_dep_inert = u_tau_eff * min(0.14_dp, v_plus_turb + v_plus_rough)
            k_wall = a_tot_over_v * (v_brown + v_dep_inert)
            return
        end if

        if (wall_loss_mode == 5) then
            v_sweep = max(0.0_dp, c_wall_loss) * 1.0e-3_dp * max(w_star_ch, 0.05_dp) * max(0.0_dp, wall_loss_param)
            k_wall = a_tot_over_v * (v_brown + v_sweep)
            return
        end if

        if (wall_loss_mode == 6) then
            v_sweep = max(0.0_dp, c_wall_loss) * 1.0e-3_dp * max(w_star_ch, 0.05_dp)
            u_tau_eff = u_tau * max(0.1_dp, wall_loss_param)
            delta_nu = max(nu_air_ch / u_tau_eff, 1.0e-9_dp)
            tau_p_plus = tau_p * (u_tau_eff * u_tau_eff) / max(nu_air_ch, 1.0e-12_dp)
            k_plus = 1.0e-3_dp / delta_nu
            r_plus = r_eff / delta_nu
            v_plus_turb = 6.0e-4_dp * (tau_p_plus * tau_p_plus)
            v_plus_rough = 4.5e-4_dp * (r_plus * r_plus) * (1.0_dp + k_plus) + 2.0e-3_dp * tau_p_plus * k_plus
            v_dep_inert = u_tau_eff * min(0.14_dp, v_plus_turb + v_plus_rough)
            k_wall = a_tot_over_v * (v_brown + v_sweep + v_dep_inert)
            return
        end if

        if (wall_loss_mode == 7) then
            v_lin_raw = max(0.0_dp, c_wall_loss) * 1.0e-3_dp * max(w_star_ch, 0.05_dp) &
                      * (r_eff / 0.5e-6_dp) * max(0.0_dp, wall_loss_param)
            v_lin = min(0.05_dp * max(w_star_ch, 0.05_dp), v_lin_raw)
            k_wall = a_tot_over_v * (v_brown + v_lin)
            return
        end if

        if (wall_loss_mode == 8) then
            v_sweep = max(0.0_dp, c_wall_loss) * 1.0e-3_dp * max(w_star_ch, 0.05_dp)
            d_sat_m = max(wall_loss_param, 0.1_dp) * 1.0e-6_dp
            k_wall = a_tot_over_v * (v_brown + v_sweep * (1.0_dp - exp(-(2.0_dp * r_eff) / d_sat_m)))
            return
        end if

        k_wall = 0.0_dp
    end function particle_wall_loss_rate


    integer function sample_poisson(lam) result(k_out)
        real(dp), intent(in) :: lam
        real(dp) :: l_lim, prod, u, z_n

        if (lam <= 0.0_dp) then
            k_out = 0
            return
        end if

        if (lam < 30.0_dp) then
            l_lim = exp(-lam)
            k_out = 0
            prod = 1.0_dp
            do
                k_out = k_out + 1
                call random_number(u)
                prod = prod * max(u, 1.0e-16_dp)
                if (prod <= l_lim) exit
            end do
            k_out = k_out - 1
        else
            z_n = sample_standard_normal()
            k_out = max(0, nint(lam + sqrt(lam) * z_n))
        end if
    end function sample_poisson


    real(dp) function sample_standard_normal() result(z_val)
        real(dp) :: u1, u2
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-15_dp)
        z_val = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * pi * u2)
    end function sample_standard_normal

end module special_effects
