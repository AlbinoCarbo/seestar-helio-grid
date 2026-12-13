# Seestar Helio Grid

[![Python 3.x](https://img.shields.io/badge/python-3.x-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Release](https://img.shields.io/badge/release-v1.4.1-brightgreen.svg)](https://github.com/AlbinoCarbo/seestar-helio-grid/releases)

An interactive Python GUI tool for **solar astrometry, heliographic grid projection (Stonyhurst/Carrington), global radial limb-darkening modeling, automated full-disk sunspot detection & Wolf Number ($Z$) calculation, de-projected sunspot area measurement (MSH), effective sunspot temperature estimation (Stefan-Boltzmann law), and solar activity tracking**, specifically designed for full-disk solar images captured with telescopes in an **alt-azimuth mount configuration** such as the **ZWO Seestar S50 / S30 Pro** and **DWARF 3**.

---

## Screenshots

### Heliographic Grid Overlay, Automated Wolf Number ($Z$) & Sunspot Measurement
![Seestar Helio Grid GUI](assets/gui_grid_preview.png)

### Radial Solar Disk Intensity Profile & Limb-Darkening Fit
![Solar Radial Intensity Profile](assets/radial_profile_preview.png)

### Maunder Butterfly Diagram, Wolf Number ($Z$), Total Area & Mean Temperature
![Maunder Butterfly Diagram](assets/butterfly_diagram_preview.png)

---

## Key Features

1. **Sub-Pixel Solar Limb Detection (`Kasa` Circle Fit):**
   - Loads JPG/PNG images and automatically masks out the bottom watermark banner.
   - Detects the solar limb using **radial intensity gradient profiles** (immune to limb darkening) followed by an algebraic least-squares circle fit (**Kasa's method**) with iterative outlier rejection.
2. **Multi-Tier UTC Metadata Extraction:**
   - Automatically extracts the observation timestamp from standard EXIF tags, `ExifIFD` (`0x8769`), raw/XMP header bytes, or the filename (`YYYYMMDD_HHMMSS`), falling back to current UTC time with manual override support.
3. **Interactive Framing, Grid Calibration & Spot Threshold:**
   - Includes a **Zoom View (Frame %)** slider (`100%–300%`) centered on the solar disk to facilitate sunspot inspection and pointing, fine-tuning sliders for grid radius (`R`) and translations (`dX`, `dY`), and a **Spot Threshold** slider (`0.50–0.98`, default `0.85`) to adjust segmentation sensitivity across both disk center and limb.
4. **Global Radial Quiet-Photosphere Modeling & Diagnostic Profile:**
   - Measures the azimuthal median intensity across concentric annuli from disk center ($r/R = 0$) to the limb ($r/R = 1$) and fits a cubic limb-darkening model in $\mu = \sqrt{1 - (r/R)^2}$ up to $r/R = 0.98$ with robust MAD outlier rejection.
   - Normalizing pixel intensities by $I_{\text{phot}}(\mu)$ removes limb darkening across the entire solar disk, allowing uniform sunspot segmentation even near the solar limb without false bleeding.
   - The **Plot Radial Intensity Profile** button opens a two-panel diagnostic window showing the measured annular median, $10\text{th}\text{–}90\text{th}$ percentile spread, fitted $I_{\text{phot}}(\mu)$ curve, active spot threshold, and flattened normalized profile $I / I_{\text{phot}}(r)$ (exportable at `300 dpi`).
5. **Dual Measurement Modes (Automated Wolf $Z$ Mode & Educational Manual Mode):**
   - **Automated Full-Disk Detection & Wolf Number ($Z = 10\,G + M$):**
     - Clicking **Auto Detect Spots & Wolf Z** scans the entire calibrated disk ($r/R \le 0.98$), segments all sunspots ($M$) while filtering JPEG/seeing noise, clusters nearby or isolated spots into active groups ($G$) via **3D heliographic angular separation** ($\le 10^\circ$), and computes the Wolf Number $Z = 10\,G + M$.
     - Group labels (`G1`, `G2`, ...) are positioned cleanly above or below each group with thin leader lines so sunspots remain unobstructed while you adjust **Spot Threshold** in real time.
     - Once satisfied with the segmentation, click **Save Auto Detection to Log** to append all detected spots along with $Z$ to `Sunspot_log.txt`.
   - **Manual Educational Mode (Click-to-Measure):**
     - Clicking directly on an individual sunspot computes its sequential ID (`#N`), heliographic latitude (`B`), Carrington longitude (`L`), **de-projected true area in Millionths of Solar Hemisphere (MSH)**, and **mean effective temperature (in Kelvin)**, logging the entry with `Wolf_Z = 0` (zero-area clicks report minimum local $I/I_{\text{phot}}$ without polluting the log; a second click clears the overlays).
6. **4-Panel Historical Activity Plot & High-Res Export:**
   - The **Plot (Butterfly, Wolf Z, Area & Temp)** window renders a synchronized four-panel figure over Julian Date (`JD`) with a top calendar axis in `UTC` (backward-compatible with legacy 4-, 5-, and 6-column `Sunspot_log.txt` files):
     1. **Maunder Butterfly Diagram:** Heliographic latitude drift vs. time.
     2. **Wolf Number ($Z$):** Relative sunspot index $Z = 10\,G + M$ per observation epoch.
     3. **Total Sunspot Area (MSH):** Summed de-projected area per observation epoch.
     4. **Mean Sunspot Temperature (K):** Area-weighted average temperature per observation epoch compared against the `5777 K` quiet photosphere reference.
   - Exports the gridded solar image, the radial intensity diagnostic plot, and the four-panel historical diagram at `300 dpi` (`PNG`, `JPG`, `PDF`).

---

## Astronomical, Geometric & Astrophysical Summary

* **Solar Ephemerides & Alt-Azimuth Correction:** Uses `astropy` and `sunpy` to compute Julian Date (`JD`), solar axis position angle (`P`), disk-center heliographic latitude (`B0`), central meridian Carrington longitude (`L0`), and Carrington rotation number. For an alt-azimuth mount, the parallactic angle (`q`) is computed from Local Sidereal Time (`LST`), solar Hour Angle (`HA`), declination (`dec`), and observer latitude (`Lat`), giving a net grid roll of `q - P`.
* **3D $\rightarrow$ 2D Orthographic Projection:** Unit-sphere grid points `(x0, y0, z0)` are rotated around `X` by `B0`, masked to the visible hemisphere (`z1 >= 0`), rotated in `XY` by `q - P`, scaled by `R` (in pixels), and shifted to `(cx, cy)`.
* **Global Radial Limb-Darkening Model:** Dividing the disk into concentric annuli and taking the azimuthal median suppresses localized sunspots and faculae. The quiet-photosphere brightness profile is modeled as a cubic polynomial in $\mu = \sqrt{1 - (r/R)^2}$:
  $$I_{\text{phot}}(\mu) = c_0 + c_1 \mu + c_2 \mu^2 + c_3 \mu^3$$
  fitted over $r/R \le 0.98$ with Median Absolute Deviation (MAD) outlier rejection. Every pixel on the disk is normalized to $I_{\text{rel}}(x,y) = I(x,y) / I_{\text{phot}}(\mu)$, flattening the quiet photosphere to $\approx 1.00$ from center to limb.
* **2D $\rightarrow$ 3D Inverse Readout, De-Projected Area (MSH) & Wolf Number ($Z$):** Any point inside $r \le 1$ reconstructs spherical depth $z_2 = \sqrt{1 - x_2^2 - y_2^2}$, applies the inverse rotations for `-(q - P)` and `-B0`, and yields heliographic latitude `B`, central meridian distance `CMD`, Carrington longitude $L = (L_0 + \text{CMD}) \bmod 360^\circ$, and 3D heliographic unit vector $\hat{\mathbf{u}} = (x_0, y_0, z_0)$.
  * Foreshortening-corrected area is summed in **Millionths of Solar Hemisphere (MSH)**:
    $$\text{Area (MSH)} = \frac{10^6}{2\pi R^2} \sum_{i \in \text{spot}} \frac{1}{\mu_i}, \qquad \mu_i = \max\left(0.1,\ \sqrt{1 - r_i^2}\right)$$
  * In automated mode, individual segmented spots ($M$) are grouped via single-linkage clustering whenever their 3D heliographic angular separation satisfies $\arccos(\hat{\mathbf{u}}_i \cdot \hat{\mathbf{u}}_j) \le 10^\circ$ (preventing limb-foreshortening artifacts), yielding the group count $G$ and the Wolf Number:
    $$Z = 10\,G + M$$
* **Stefan-Boltzmann Effective Temperature Estimation:** Standard JPG images apply sRGB gamma compression ($\gamma \approx 2.2$). Pixel intensities are first linearized to estimate relative radiant flux:
  $$E \propto \left(\frac{I}{255}\right)^{2.2}$$
  Comparing the mean flux of the segmented sunspot ($\langle E_m \rangle$) against the local radial quiet-photosphere flux ($\langle E_f \rangle$), the software applies the blackbody Stefan-Boltzmann law ($E = \sigma T^4$) anchored to the solar photospheric temperature $T_f = 5777\text{ K}$:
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
3. Click **2. Calculate and Draw Grid**, then refine **Zoom View (Frame %)**, **Zoom (Radius in pixels)**, and **Horizontal/Vertical Translation** if needed. (Optionally click **Plot Radial Intensity Profile** to inspect the limb-darkening fit).
4. **Automated Full-Disk Mode (Recommended):**
   - Click **Auto Detect Spots & Wolf Z** to preview detected spots ($M$), active groups ($G$), and Wolf Number ($Z$).
   - Adjust **Spot Threshold** (`0.50–0.98`) while inspecting the unobstructed spot contours in real time.
   - Click **Save Auto Detection to Log** to record the session in `Sunspot_log.txt`.
5. **Manual Educational Mode (Optional):**
   - Click directly on any individual sunspot to display `#N`, `Lat`, `Carr. Lon`, `Area (MSH)`, and `Temp (K)` along with its contour and log it to `Sunspot_log.txt` (`Wolf_Z = 0`); click again to clear the overlay.
6. Click **Plot (Butterfly, Wolf Z, Area & Temp)** to view the four synchronized solar activity panels, or **3. Save Image** to export the gridded solar frame.

### Optional Desktop Shortcut Icon
An `.ico` icon file is included in `assets/` (e.g., `assets/seestar_helio_grid.ico`) so you can easily create a desktop shortcut pointing to `pythonw.exe seestar_solar_grid.py` without opening a console window.

---

## Repository Structure

```text
seestar-helio-grid/
├── seestar_solar_grid.py       # Main GUI application (v1.4.1)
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