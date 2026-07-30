"""
radiation_stress.py
====================
Computes wave radiation stresses (Sxx, Syy, Sxy) from wave parameters.

Radiation stress is the excess flux of momentum due to ocean surface waves.
It drives wave-induced currents, setup/setdown of the mean water level,
and longshore sediment transport in the nearshore zone.

Reference: Longuet-Higgins & Stewart (1964), Deep-Sea Research.

Author: Akanksha Gupta, Ph.D.
        Scripps Institution of Oceanography, UC San Diego
        akg004@ucsd.edu
"""

import numpy as np
import matplotlib.pyplot as plt


def radiation_stress(Hs, theta, Lwave, h):
    """
    Compute wave radiation stresses from wave parameters.

    Parameters
    ----------
    Hs : float or array-like
        Significant wave height (m)
    theta : float or array-like
        Mean or peak wave direction (degrees, oceanographic convention)
    Lwave : float or array-like
        Wavelength (m)
    h : float or array-like
        Local water depth (m)

    Returns
    -------
    Sxx : float or ndarray
        Cross-shore radiation stress (N/m or J/m^2)
    Syy : float or ndarray
        Alongshore radiation stress (N/m or J/m^2)
    Sxy : float or ndarray
        Off-diagonal radiation stress (N/m or J/m^2)
    Sxy_m2 : float or ndarray
        Off-diagonal radiation stress in m^2 units (for comparison with MOP data)

    Notes
    -----
    - Assumes shallow water approximation: n = cg/cp = 1
      (valid when kh << 1, i.e., depth << wavelength/2pi)
    - Shore normal angle set to 0 (can be adjusted for local coastline orientation)
    - Seawater density: rho = 1025 kg/m^3
    - Gravitational acceleration: g = 9.81 m/s^2
    """

    # --- Constants ---
    rho = 1025.0    # seawater density (kg/m^3)
    g   = 9.81      # gravitational acceleration (m/s^2)

    # --- Convert inputs to numpy arrays ---
    Hs    = np.asarray(Hs,    dtype=float)
    theta = np.asarray(theta, dtype=float)
    Lwave = np.asarray(Lwave, dtype=float)
    h     = np.asarray(h,     dtype=float)

    # --- Convert wave direction to radians ---
    theta_rad = np.deg2rad(theta)

    # --- Wavenumber ---
    k = 2 * np.pi / Lwave      # (m^-1)

    # --- Wave energy per unit surface area ---
    E    = (-1.0 / 16.0) * rho * g * Hs**2    # (J/m^2)
    E_m2 = (-1.0 / 16.0) * Hs**2              # (m^2) — for comparison with MOP line

    # --- Group-velocity factor n = cg / cp ---
    # Shallow water approximation: n = 1 (cg = cp)
    # Deep water: n = 0.5; intermediate: n = 0.5*(1 + 2kh/sinh(2kh))
    kh = k * h
    n  = 1.0    # shallow water limit

    # --- Shore normal angle ---
    # Set to 0 for coast-aligned coordinates.
    # Adjust for local coastline (e.g., Imperial Beach: ~267-272 degrees)
    sn = 0.0    # shore normal angle (radians)

    # --- Trigonometric factors ---
    cth = np.cos(theta_rad - sn)    # cosine of angle relative to shore normal
    sth = np.sin(theta_rad - sn)    # sine of angle relative to shore normal

    # --- Radiation stresses ---
    Sxx    = E * (n * cth**2 + n - 0.5)    # cross-shore component
    Syy    = E * (n * sth**2 + n - 0.5)    # alongshore component
    Sxy    = E * n * sth * cth             # off-diagonal (wave-driven longshore thrust)
    Sxy_m2 = E_m2 * n * sth * cth         # Sxy in m^2 units

    return Sxx, Syy, Sxy, Sxy_m2


# =============================================================================
# Example usage and visualization
# =============================================================================

if __name__ == "__main__":

    # --- Example: vary wave height and direction ---
    Hs    = np.linspace(0.5, 3.0, 50)   # wave heights from 0.5 to 3 m
    theta = 270.0                         # wave direction (degrees) — shore-normal incidence
    T     = 12.0                          # wave period (s)
    h     = 10.0                          # water depth (m)

    # Wavelength from linear dispersion relation (shallow water approximation)
    g = 9.81
    Lwave = T * np.sqrt(g * h)            # L = T * sqrt(gh) in shallow water

    # Compute radiation stresses
    Sxx, Syy, Sxy, Sxy_m2 = radiation_stress(Hs, theta, Lwave, h)

    # --- Plot ---
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))

    axes[0].plot(Hs, Sxx, 'b-', linewidth=2)
    axes[0].set_xlabel('Significant Wave Height Hs (m)')
    axes[0].set_ylabel('Sxx (J/m²)')
    axes[0].set_title('Cross-shore Radiation Stress')
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(Hs, Syy, 'r-', linewidth=2)
    axes[1].set_xlabel('Significant Wave Height Hs (m)')
    axes[1].set_ylabel('Syy (J/m²)')
    axes[1].set_title('Alongshore Radiation Stress')
    axes[1].grid(True, alpha=0.3)

    axes[2].plot(Hs, Sxy, 'g-', linewidth=2)
    axes[2].set_xlabel('Significant Wave Height Hs (m)')
    axes[2].set_ylabel('Sxy (J/m²)')
    axes[2].set_title('Off-diagonal Radiation Stress')
    axes[2].grid(True, alpha=0.3)

    plt.suptitle(f'Wave Radiation Stresses  |  θ = {theta}°, h = {h} m, T = {T} s',
                 fontsize=12, fontweight='bold')
    plt.tight_layout()
    plt.savefig('radiation_stress_example.png', dpi=150, bbox_inches='tight')
    plt.show()

    print("Radiation Stress Summary")
    print("=" * 40)
    print(f"Wave direction:  {theta}°")
    print(f"Water depth:     {h} m")
    print(f"Wave period:     {T} s")
    print(f"Wavelength:      {Lwave:.1f} m")
    print()
    print(f"{'Hs (m)':<10} {'Sxx':>12} {'Syy':>12} {'Sxy':>12}")
    print("-" * 46)
    for i in range(0, len(Hs), 10):
        print(f"{Hs[i]:<10.2f} {Sxx[i]:>12.2f} {Syy[i]:>12.2f} {Sxy[i]:>12.2f}")
