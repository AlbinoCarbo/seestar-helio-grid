# Seestar Helio Grid

An interactive Python GUI tool for astrometric solar analysis, heliographic coordinate grid overlay (Stonyhurst/Carrington), and sunspot drift tracking, specifically designed for full-disk solar images captured with alt-azimuth smart telescopes such as the **ZWO Seestar S50 / S50 Pro**.

## Overview

Alt-azimuth mounts introduce field rotation relative to the celestial meridian, while the Sun's rotation axis tilts seasonally relative to Earth's line of sight. **Seestar Helio Grid** computes the exact parallactic angle ($q$), solar axis position angle ($P$), heliographic latitude of disk center ($B_0$), and Carrington central meridian longitude ($L_0$) at the UTC epoch of observation to project a calibrated 3D heliographic grid onto 2D solar images.

## Screenshots

### Heliographic Grid Overlay & Sunspot Measurement
![Seestar Helio Grid GUI](assets/gui_grid_preview.png)

### Maunder Butterfly Diagram (Latitude Drift)
![Maunder Butterfly Diagram](assets/butterfly_diagram_preview.png)

## Key Features

* **Sub-Pixel Solar Limb Detection:** Automatically masks out the bottom Seestar watermark banner and detects the true photospheric limb via radial intensity gradient analysis (immune to limb darkening) paired with an algebraic least-squares circle fit (Kasa's method) and iterative outlier rejection.
* **Multi-Tier UTC Metadata Extraction:** Automatically retrieves the observation timestamp by scanning standard EXIF tags, the `ExifIFD` (`0x8769`) sub-block, raw/XMP header bytes, and filename patterns, falling back to manual UTC entry when metadata are stripped.
* **Interactive View Zoom & Calibration:** Includes a 100%–300% framing zoom centered on the solar disk alongside fine-tuning sliders for grid radius ($R$) and center offsets ($\Delta X, \Delta Y$).
* **Heliographic Grid & Cardinal Labels:** Highlights the solar Equator ($0^\circ$) and Central Meridian ($0^\circ$) in white, renders secondary latitude/longitude lines in cyan, and dynamically aligns cardinal markers (**N, S, E, W**) along the rotated solar axes.
* **Direct Sunspot Astrometry & Historical Logging:** Clicking any sunspot computes its sequential ID (`#N`), heliographic latitude ($B$), and true Carrington longitude ($L$), automatically appending `(N, JD, Long_Carr, Lat)` to `macchie_solari_log.txt`.
* **Maunder Butterfly Diagram Generator:** Built-in plotting tool (`Plot`) that visualizes sunspot latitude drift against Julian Date (with a synchronized top axis showing UTC calendar dates) and exports publication-ready figures (`PNG`, `JPG`, `PDF`).

## Installation

1. Clone this repository or download the source files:
   ```bash
   git clone [https://github.com/AlbinoCarbo/seestar-helio-grid.git](https://github.com/AlbinoCarbo/seestar-helio-grid.git)
   cd seestar-helio-grid

```

2. Install the required dependencies:
```bash
pip install -r requirements.txt

```


*(Note: `tkinter` is included with standard Python installations on Windows and macOS. On Linux/Debian-based systems, install it via `sudo apt-get install python3-tk` if missing.)*

## Usage

1. Run the application:
```bash
python seestar_solar_grid.py

```


2. **Load Image:** Select a solar `JPG` or `PNG` file taken in alt-azimuth mode. Verify or enter the **UTC** observation time and observer geographic coordinates (`Lat`, `Lon`).
3. **Compute & Overlay Grid:** Generates the calibrated Stonyhurst/Carrington grid. Use the **Zoom View** and calibration sliders if minor optical adjustments are needed.
4. **Measure Sunspots:** Click directly on any sunspot on the solar disk to display its heliographic coordinates and log the measurement automatically to `Sunspot_log.txt` (a second click clears the visual marker without deleting the saved record).
5. **Analyze & Export:** Click **Plot (Butterfly Diagram)** to inspect and export the latitude drift diagram, or **3. Save Butterfly Diagram** to export the annotated solar disk.

## Quick Test with Sample Data

A sample solar image captured with a Seestar S50 Pro is included in the [`examples/`](examples/) directory (`examples/sample_sun_seestar.jpg`) so you can test the limb detection, grid calibration, and coordinate readout right away.

## Output Data Format

Measurements are saved automatically in tab-delimited format inside `Sunspot_log.txt` in the script's directory:

```text
# N	JD		Long_Carr(deg)	Lat(deg)
1	2461365.97153	142.35		-14.20
2	2461365.97153	138.90		-15.05

```

* **`N`**: Sequential sunspot measurement ID
* **`JD`**: Geocentric Julian Date of the observation (UTC)
* **`Long_Carr(deg)`**: True Carrington heliographic longitude ($0^\circ\text{–}360^\circ$)
* **`Lat(deg)`**: Heliographic latitude ($-90^\circ$ South to $+90^\circ$ North)

## Astronomical & Geometric Algorithm

1. **Solar Ephemerides:** Uses `astropy` and `sunpy` to compute geocentric solar coordinates, Julian Date (`JD`), position angle ($P$, measured eastward from Celestial North), disk-center latitude ($B_0$), central meridian longitude ($L_0$), and synodic Carrington rotation number.
2. **Parallactic Angle Correction:** Computes Local Sidereal Time ($\text{LST}$) and solar Hour Angle ($\text{HA}$) from the observer's coordinates to derive the parallactic angle $q$ using Meeus's trigonometric formula. Total image roll angle relative to the sensor vertical is given by $q - P$.
3. **3D → 2D Orthographic Projection:** Projects unit-sphere heliographic coordinates $(x_0, y_0, z_0)$ onto the 2D sensor plane via sequential rotation matrices ($B_0$ around the X-axis and $q - P$ in the XY plane), masking far-side points ($z_1 < 0$).
4. **2D → 3D Inverse Readout:** Reconstructs unit-sphere depth $z_2 = \sqrt{1 - x_2^2 - y_2^2}$ upon mouse click, applies the inverse rotations $-(q - P)$ and $-B_0$, and derives heliographic latitude $B$, Central Meridian Distance ($\text{CMD}$), and true Carrington longitude:

$$L = (L_0 + \text{CMD}) \bmod 360^\circ$$



## License

This project is licensed under the MIT License — see the LICENSE file for details.