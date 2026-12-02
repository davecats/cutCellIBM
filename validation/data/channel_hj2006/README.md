# Turbulent channel DNS, Re_tau = 2003 (Hoyas & Jiménez)

`Re2000.prof`: mean profiles in wall units (normalisation u_tau, nu/u_tau), 317 points from the wall
to the centreline; columns (header): y/h, y+, U+, u'+, v'+, w'+ (rms), -Om_z+, om_x'+, om_y'+,
om_z'+, uv'+, uw'+, vw'+ (covariances), pr'+, ps'+, psto'+, p'. Downloaded 2026-12-02 from
https://torroja.dmt.upm.es/channels/data/statistics/Re2000/profiles/Re2000.prof (unchanged).

The integral of U+ over y/h is U_b+ = 21.748 (trapezoidal on the 317 points), so with U_b = 1, h = 1:
u_tau = 0.04598, nu = u_tau/Re_tau = 2.296e-5 (Re_b = U_b h/nu = 43 560). The parameter table of the
data index page (1/nu = 48500, u_tau = 0.0413) is in another velocity scale (0.0413 = 1/U_c+ to
0.3 %): do not use it with U_b = 1.

Cite: S. Hoyas, J. Jiménez, Scaling of velocity fluctuations in turbulent channels up to
Re_tau = 2000, Phys. Fluids 18, 011702 (2006); Reynolds number effects on the Reynolds-stress
budgets in turbulent channels, Phys. Fluids 20, 101511 (2008).

Used by V17 (IDDES channel, doc/iddesPlan.md §14).
