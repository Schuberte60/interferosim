# src/interferosim/observation/__init__.py -- sub-package interferosim.observation
"""Observation: hour angle and elevation (sidereal and solar day), uv-coverage, visibilities with noise, adding/multiplying correlator, fringe rate and delay.

Version 0.1.0: empty skeleton, filled in the migration steps.
Version 0.4.0 (2026-10-31): module geometry (GMST, source direction in ECEF,
geometric delay and rate, uvw, elevation) for the signal simulation.
Version 0.5.0 (2026-10-31): Observation, UVCoverage, VisibilitySimulator,
TransitSimulator (module obs); position of the Sun (module sun).
Version 0.8.1 (2026-10-31): the Sun as a target (module solar): sun_flux_jy,
solar_transit_mjd, SolarTransitSimulator, disc_amplitude, fit_disc_diameter.
Version 0.9.0 (2026-11-01): Doppler correction to the LSR (module doppler),
SpectralVisibilitySimulator (module spectral).
Version 0.9.4 (2026-11-01): lst_deg, azimuth_elevation_deg,
parallactic_angle_deg, precess_deg (module geometry; theory notebook E).
"""

from .doppler import (
    lsr_velocity_from_topocentric,
    observer_velocity_kms,
    regrid_to_lsr,
    topocentric_frequency_hz,
    v_lsr_correction_kms,
)
from .geometry import (
    SIDEREAL_DEG_PER_S,
    azimuth_elevation_deg,
    delay_rate,
    direction,
    elevation_deg,
    geometric_delay,
    gha_deg,
    gmst_deg,
    lst_deg,
    parallactic_angle_deg,
    precess_deg,
    sky_basis,
    uvw,
)
from .obs import Observation, TransitSimulator, UVCoverage, VisibilitySimulator
from .solar import (
    SolarTransitSimulator,
    disc_amplitude,
    fit_disc_diameter,
    solar_transit_mjd,
    sun_flux_jy,
)
from .spectral import SpectralVisibilitySimulator
from .sun import mjd_from_iso, sun_radec_deg

__all__: list[str] = [
    "SIDEREAL_DEG_PER_S",
    "Observation",
    "SolarTransitSimulator",
    "SpectralVisibilitySimulator",
    "TransitSimulator",
    "UVCoverage",
    "VisibilitySimulator",
    "azimuth_elevation_deg",
    "delay_rate",
    "direction",
    "disc_amplitude",
    "elevation_deg",
    "fit_disc_diameter",
    "geometric_delay",
    "gha_deg",
    "gmst_deg",
    "lsr_velocity_from_topocentric",
    "lst_deg",
    "mjd_from_iso",
    "observer_velocity_kms",
    "parallactic_angle_deg",
    "precess_deg",
    "regrid_to_lsr",
    "sky_basis",
    "solar_transit_mjd",
    "sun_flux_jy",
    "sun_radec_deg",
    "topocentric_frequency_hz",
    "uvw",
    "v_lsr_correction_kms",
]
