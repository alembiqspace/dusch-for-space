# Earth Geometry, Gravity & Standard Atmosphere Modeling

A modular Python library for aerospace, ballistics, and trajectory simulation tasks. It provides coordinate system transformations, gravitational acceleration models (from uniform fields to $J_2$/$J_4$ zonal harmonics and Sikharulidze approximations), and the GOST 4401-81 standard atmosphere model with boundary clamping and validity reporting.

---

## Project Structure

* **`constants_and_models.py`** — Physical constants (WGS-84 ellipsoid parameters, gravitational parameter $\mu$, gas constants), configuration dataclasses (`EarthModel`, `Launchpad`, `EarthSettings`, `AirSettings`), result containers, and enums (`CoordinateSystem`, `EarthFormMode`, `EarthGravityMode`, `AirMode`, `ValidityCode`).
* **`coordinates.py`** — Earth surface radius calculations (flat, spherical, ellipsoidal) and 3D vector/position transformations between:
  * **GEO**: Geodetic coordinates `(height [m], lat [rad], lon [rad])`
  * **ECEF**: Earth-Centered, Earth-Fixed coordinates `[x, y, z]`
  * **ECI**: Earth-Centered Inertial coordinates `[x, y, z]` accounting for Earth rotation $\omega \cdot t$
  * **LAUNCH**: Local launchpad frame (`X` along launch azimuth, `Y` local vertical up, `Z` right-handed)
* **`gravity.py`** — Computes the gravitational acceleration vector $\mathbf{g}_{xyz}$ directly in the user-selected coordinate frame alongside its scalar magnitude $|\mathbf{g}|$ and local Earth surface radius.
* **`atmosphere.py`** — Computes atmospheric pressure $p$, temperature $T$, density $\rho$, speed of sound $a$, dynamic viscosity $\mu$, kinematic viscosity $\nu$, and thermal conductivity $\kappa$ using sea-level conditions or **GOST 4401-81** tabular layers (`-2,000 m` to `250,000 m`).
* **`main.py`** — Interactive command-line interface (CLI) that prompts for the target coordinate system first, requests frame-specific inputs, and prints all computed parameters.

---

## Requirements

* Python 3.10+
* `numpy`

Install dependencies:

```bash
python -m pip install numpy
```

---

## Quick Start

### 1. Interactive CLI Mode

Run `main.py` to select a coordinate system and enter parameters interactively (angles are entered in degrees and converted to radians internally):

```bash
python main.py
```

### 2. Programmatic Usage

```python
import math
import numpy as np
from constants_and_models import (
    AirMode,
    AirSettings,
    CoordinateSystem,
    EarthFormMode,
    EarthGravityMode,
    EarthSettings,
    Launchpad,
)
from gravity import compute_gravity
from atmosphere import compute_atmosphere

# Define launchpad and geodetic coordinates (height [m], lat [rad], lon [rad])
launchpad = Launchpad(
    lat0=math.radians(45.92),
    lon0=math.radians(63.34),
    az0=math.radians(65.0),
)
coords_geo = np.array([10_000.0, math.radians(45.92), math.radians(63.34)])

# Compute gravity vector in the chosen coordinate frame and its magnitude
r_surface, g_xyz, g_mag = compute_gravity(
    coords=coords_geo,
    cs=CoordinateSystem.GEO,
    grav_mode=EarthGravityMode.ZONAL_J4,
    form_mode=EarthFormMode.ELLIPSOIDAL,
    time_s=60.0,
    launchpad=launchpad,
    settings=EarthSettings(dg_percent=0.0, dr_meters=0.0),
)

print(f"Surface radius R: {r_surface:,.2f} m")
print(f"Gravity vector:   {g_xyz} m/s²")
print(f"Gravity |g|:      {g_mag:.6f} m/s²")

# Compute standard atmosphere parameters (GOST 4401-81)
atm = compute_atmosphere(
    height_m=10_000.0,
    mode=AirMode.GOST_4401_81,
    settings=AirSettings(dt_kelvin=0.0, dro_percent=0.0),
)

print(f"Status: {atm.validity.value} ({atm.note})")
print(f"P = {atm.p:.2f} Pa, T = {atm.t:.2f} K, rho = {atm.ro:.5f} kg/m³, a = {atm.a:.2f} m/s")
```

---

## Supported Models & Modes

### Coordinate Systems (`CoordinateSystem`)
| Enum Value | Description | Input Format |
| :--- | :--- | :--- |
| `GEO` | Geodetic coordinates | `[height_m, lat_rad, lon_rad]` |
| `ECEF` | Earth-Centered, Earth-Fixed | `[x_m, y_m, z_m]` |
| `ECI` | Earth-Centered Inertial (at `time_s`) | `[x_m, y_m, z_m]` |
| `LAUNCH` | Launchpad-fixed frame (`X` azimuth, `Y` up, `Z` right) | `[x_m, y_m, z_m]` |

### Gravity Models (`EarthGravityMode`)
* `UNIFORM_STANDARD` / `UNIFORM_LATITUDE` — Constant surface gravity ($g_0$ or Somigliana latitude-dependent formula).
* `NEWTON_STANDARD` / `NEWTON_LATITUDE` — Inverse-square altitude decay $g_0 \left(\frac{R}{R + H}\right)^2$.
* `ZONAL_J2` / `ZONAL_J4` — Non-central gravitational attraction incorporating 2nd and 4th zonal harmonics in inertial space, transformed into the target frame.
* `SIKHARULIDZE_J2` — Approximate oblate-Earth gravitational model with $J_2$ perturbation projected into the launchpad frame.

### Atmosphere Boundary Handling (`ValidityCode`)
When querying `GOST_4401_81` outside its valid table bounds (`-2,000 m` to `250,000 m`), the altitude is clamped to the nearest boundary layer rather than returning zeros or crashing, and an explicit status code is returned:
* `ValidityCode.OK` — Altitude is within `[-2,000 m, 250,000 m]`.
* `ValidityCode.BELOW_MIN_ALT` — Altitude `< -2,000 m` (clamped to `-2,000 m`).
* `ValidityCode.ABOVE_MAX_ALT` — Altitude `> 250,000 m` (clamped to `250,000 m`).