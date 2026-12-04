# Seestar Helio Grid

[![Python 3.x](https://img.shields.io/badge/python-3.x-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Release](https://img.shields.io/badge/release-v1.2.0-brightgreen.svg)](https://github.com/AlbinoCarbo/seestar-helio-grid/releases)

An interactive Python GUI tool for **solar astrometry, heliographic grid projection (Stonyhurst/Carrington), de-projected sunspot area measurement (MSH), effective sunspot temperature estimation (Stefan-Boltzmann law), and solar activity tracking**, specifically designed for full-disk solar images captured with telescopes in an **alt-azimuth mount configuration** such as the **ZWO Seestar S50 / S50 Pro**.

---

## Screenshots

### Heliographic Grid Overlay & Sunspot Measurement
![Seestar Helio Grid GUI](assets/gui_grid_preview.png)

### Maunder Butterfly Diagram (Latitude Drift)
![Maunder Butterfly Diagram](assets/butterfly_diagram_preview.png)

---

## Key Features

1. **Sub-Pixel Solar Limb Detection (`Kasa` Circle Fit):**
   - Loads JPG/PNG images and automatically masks out the bottom watermark banner.
   - Detects the solar limb using **radial intensity gradient profiles** (immune to limb darkening) followed by an algebraic least-squares circle fit (**Kasa's method**) with iterative outlier rejection.
2. **Multi-Tier UTC Metadata Extraction:**
   - Automatically extracts the observation timestamp from standard EXIF tags, `ExifIFD` (`0x8769`), raw/XMP header bytes, or the filename (`YYYYMMDD_HHMMSS`), falling back to current UTC time with manual override support.
3. **Interactive Framing, Grid Calibration & Spot Threshold:**
   - Includes a **Zoom View (Frame %)** slider (`100%–300%`) centered on the solar disk to facilitate sunspot inspection and pointing, fine-tuning sliders for grid radius (`R`) and translations (`dX`, `dY`), and a **Spot Threshold** slider (`0.50–0.95`, default `0.85`) to adjust segmentation sensitivity between umbra and penumbra.
4. **3D Heliographic Grid & Cardinal Orientation:**
   - Projects Stonyhurst/Carrington parallels and meridians onto the visible hemisphere, highlights the Equator (`0°`) and Central Meridian (`0°`) in white, draws secondary grid lines in cyan, and places `N`, `S`, `E`, `W` labels along the rotated axes.
5. **Sunspot Coordinates, De-Projected Area (MSH), Effective Temperature & Logging:**
   - Clicking a sunspot computes its sequential ID (`#N`), heliographic latitude (`B`), Carrington longitude (`L`), **de-projected true area in Millionths of Solar Hemisphere (MSH)**, and **mean effective temperature (in Kelvin)** calibrated against the quiet photosphere (`5777 K`), while overlaying the segmented spot contour.
   - Appends each measurement (`N`, `JD`, `Long_Carr`, `Lat`, `Area_MSH`, `Temp_K`) to `Sunspot_log.txt` in the script folder (backward-compatible with legacy 4- and 5-column logs; a second click clears the visual overlays without modifying the log).
6. **Butterfly Diagram, Total Area, Mean Temperature & High-Res Export:**
   - The **Plot (Butterfly, Area & Temp)** window renders a synchronized three-panel figure over Julian Date (`JD`) with a top calendar axis in `UTC`:
     1. **Maunder Butterfly Diagram:** Heliographic latitude vs. time.
     2. **Total Sunspot Area (MSH):** Summed de-projected area per observation epoch.
     3. **Mean Sunspot Temperature (K):** Area-weighted average temperature per observation epoch compared against the `5777 K` quiet photosphere reference.
   - Exports both the processed solar image and the three-panel diagram at `300 dpi` (`PNG`, `JPG`, `PDF`).

---

## Astronomical, Geometric & Astrophysical Summary

* **Solar Ephemerides & Alt-Azimuth Correction:** Uses `astropy` and `sunpy` to compute Julian Date (`JD`), solar axis position angle (`P`), disk-center heliographic latitude (`B0`), central meridian Carrington longitude (`L0`), and Carrington rotation number. For an alt-azimuth mount, the parallactic angle (`q`) is computed from Local Sidereal Time (`LST`), solar Hour Angle (`HA`), declination (`dec`), and observer latitude (`Lat`), giving a net grid roll of `q - P`.
* **3D $\rightarrow$ 2D Orthographic Projection:** Unit-sphere grid points `(x0, y0, z0)` are rotated around `X` by `B0`, masked to the visible hemisphere (`z1 >= 0`), rotated in `XY` by `q - P`, scaled by `R` (in pixels), and shifted to `(cx, cy)`.
* **2D $\rightarrow$ 3D Inverse Readout & True Area (MSH):** Clicking inside `r <= 1` reconstructs spherical depth $z_2 = \sqrt{1 - x_2^2 - y_2^2}$, applies the inverse rotations for `-(q - P)` and `-B0`, and derives latitude `B`, `CMD`, and Carrington longitude $L = (L_0 + \text{CMD}) \bmod 360^\circ$. Within a local ROI around the click, quiet-photosphere intensity is estimated from the 85th percentile (mitigating limb darkening), the spot is segmented via 8-connected flood-fill below `threshold * I_phot`, and foreshortening-corrected area is summed in **MSH**:
  $$\text{Area (MSH)} = \frac{10^6}{2\pi R^2} \sum_{i \in \text{spot}} \frac{1}{\mu_i}, \qquad \mu_i = \max\left(0.1,\ \sqrt{1 - r_i^2}\right)$$
* **Stefan-Boltzmann Effective Temperature Estimation:** Standard JPG images apply sRGB gamma compression ($\gamma \approx 2.2$). Pixel intensities are first linearized to estimate relative radiant flux:
  $$E \propto \left(\frac{I}{255}\right)^{2.2}$$
  Comparing the mean flux of the segmented sunspot ($\langle E_m \rangle$) against the surrounding quiet photosphere ($\langle E_f \rangle$) within the same local ROI, the software applies the blackbody Stefan-Boltzmann law ($E = \sigma T^4$) anchored to the solar photospheric temperature $T_f = 5777\text{ K}$:
  $$T_m = 5777 \left(\frac{\langle E_m \rangle}{\langle E_f \rangle}\right)^{1/4}\text{ K}$$
  *(Note: $T_m$ represents a spatially averaged effective temperature across umbra and penumbra in the optical continuum, providing an intuitive astrophysical and educational diagnostic of magnetic suppression of convection).*

---

## Installation

```bash
git clone https://github.com/AlbinoCarbo/seestar-helio-grid.git
cd seestar-helio-grid
pip install -r requirements.txt
```

### Dependencies
* Python 3.x
* `numpy`, `matplotlib`, `pillow`, `astropy`, `sunpy` (`tkinter` is included in standard Python distributions on Windows/macOS)

---

## Usage

1. Run the application:
   ```bash
   python seestar_solar_grid.py
   ```
2. Click **1. Upload JPG Image** (defaults to `examples/` if present) and verify/adjust **Date and Time (UTC)**, **Observer's Latitude**, **Observer Longitude**, and **Grid spacing (degrees)**.
3. Click **2. Calculate and Draw Grid**, then refine **Zoom View (Frame %)**, **Zoom (Radius in pixels)**, **Horizontal/Vertical Translation**, and **Spot Threshold** as needed.
4. Click on a sunspot to display `#N`, `Lat`, `Carr. Lon`, `Area (MSH)`, and `Temp (K)` along with its segmented contour and log the entry to `Sunspot_log.txt`; click again to clear the overlay.
5. Click **Plot (Butterfly, Area & Temp)** to view the three synchronized activity panels, or **3. Save Image** to export the gridded solar frame.

### Optional Desktop Shortcut Icon
An `.ico` icon file is included in `assets/` (e.g., `assets/seestar_helio_grid.ico`) so you can easily create a desktop shortcut pointing to `pythonw.exe seestar_solar_grid.py` without opening a console window.

---

## Repository Structure

```text
seestar-helio-grid/
├── seestar_solar_grid.py       # Main GUI application (v1.2)
├── requirements.txt            # Python dependencies
├── README.md                   # Project documentation
├── LICENSE                     # MIT License
├── CITATION.cff                # Citation metadata
├── assets/                     # Screenshots, desktop icon (.ico), and figures
└── examples/                   # Sample solar image(s)
```

---

## Citation & License

If you use this software in outreach, teaching, or observational notes, please cite it using [`CITATION.cff`](CITATION.cff).

Released under the **MIT License** — see [`LICENSE`](LICENSE) for details.