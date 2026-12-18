!@descr: CTF-related math routines
module simple_math_ctf
use simple_memoize_ft_maps, only: ft_map_astigang, ft_map_spaFreqSq
use simple_defs,            only: dp, PI, DPI
implicit none

public :: ft_map_ctf_kernel, electron_wavelength, electron_interaction_constant, electron_scale_link
private

real(dp), parameter :: PLANCK            = 6.62607015e-34_dp
real(dp), parameter :: ELECTRON_MASS     = 9.1093837139e-31_dp
real(dp), parameter :: ELEMENTARY_CHARGE = 1.602176634e-19_dp
real(dp), parameter :: LIGHT_SPEED       = 2.99792458e8_dp

interface electron_wavelength
    module procedure electron_wavelength_sp, electron_wavelength_dp
end interface

contains

    ! local fast CTF kernel (numerically equivalent refactor)
    pure elemental real function ft_map_ctf_kernel( h, k, sum_df, diff_df, angast, phshift, &
        &amp_contr_const, wl, half_wl2_cs ) result( tval )
        integer, intent(in) :: h, k
        real,    intent(in) :: sum_df, diff_df, angast, phshift, amp_contr_const, wl, half_wl2_cs
        ! phshift is canonical radians in [0,2pi); canonicalize once before entering this hot kernel.
        real :: df, PhSh, cterm, pi_wl_s2
        ! Defocus term: exactly the same expression as eval_df,
        ! but factored the sum & difference terms are memoized
        cterm   = cos( 2.0 * (ft_map_astigang(h,k) - angast) )
        df      = 0.5 * ( sum_df + cterm * diff_df )
        ! Phase shift term: preserve the same evaluation structure
        pi_wl_s2 = PI * wl * ft_map_spaFreqSq(h,k)
        PhSh     = pi_wl_s2 * (df - half_wl2_cs * ft_map_spaFreqSq(h,k))
        tval     = sin( PhSh + phshift + amp_contr_const )
    end function ft_map_ctf_kernel

    elemental real function electron_wavelength_sp( kv ) result( wavelength )
        real, intent(in) :: kv
        wavelength = real(electron_wavelength_dp(real(kv,dp)))
    end function electron_wavelength_sp

    ! Relativistic de Broglie wavelength (A), with kinetic and rest energies in eV
    elemental real(dp) function electron_wavelength_dp( kv ) result( wavelength )
        real(dp), intent(in) :: kv
        real(dp), parameter :: HC          = PLANCK * LIGHT_SPEED / ELEMENTARY_CHARGE * 1.0e10_dp
        real(dp), parameter :: REST_ENERGY = ELECTRON_MASS * LIGHT_SPEED**2 / ELEMENTARY_CHARGE
        real(dp) :: energy
        energy = 1000.0_dp * kv
        wavelength = HC / sqrt(energy * (energy + 2.0_dp * REST_ENERGY))
    end function electron_wavelength_dp

    ! Interaction constant sigma (rad / (V A)) at kv: the phase a potential of one volt imparts
    ! over one angstrom, 2 pi m e lambda / h^2 with the relativistic mass (Kirkland, eq. 5.6)
    elemental real function electron_interaction_constant( kv ) result( sigma )
        real, intent(in) :: kv
        real(dp) :: voltage, wavelength_m, relativistic_mass
        voltage           = 1000.0_dp * real(kv,dp)
        wavelength_m      = 1.0e-10_dp * electron_wavelength(real(kv,dp))
        relativistic_mass = ELECTRON_MASS * (1.0_dp + ELEMENTARY_CHARGE * voltage / (ELECTRON_MASS * LIGHT_SPEED**2))
        sigma = real(2.0_dp * DPI * relativistic_mass * ELEMENTARY_CHARGE * wavelength_m / PLANCK**2 * 1.0e-10_dp)
    end function electron_interaction_constant

    ! The scale link kappa = 2 g sigma a N: a SIMPLE map is kappa times the potential in volts, with the
    ! gain g = sqrt(total_dose) a (electrons per A^2, kV, A per pixel, box in pixels)
    elemental real function electron_scale_link( total_dose, kv, smpd, box ) result( kappa )
        real,    intent(in) :: total_dose, kv, smpd
        integer, intent(in) :: box
        kappa = 2.0 * (sqrt(total_dose) * smpd) * electron_interaction_constant(kv) * smpd * real(box)
    end function electron_scale_link

end module simple_math_ctf
