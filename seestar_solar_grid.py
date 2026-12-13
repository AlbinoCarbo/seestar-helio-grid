"""
===============================================================================
PROJECT NAME:      seestar-helio-grid
AUTHOR:      ......Albino Carbognani/Virgil Observatory (IAU M60)
DATE:        ......December 13, 2026
VERSION:    .......1.4.1
===============================================================================

ENGLISH VERSION
PROGRAM DESCRIPTION:
This software provides an interactive graphical user interface (GUI) designed to
overlay a heliographic coordinate grid (Stonyhurst/Carrington) onto full-disk
solar images captured with telescopes in an alt-azimuth mount configuration
(optimized for JPG/PNG files produced by smart telescopes such as ZWO Seestar
S50/S30 Pro and DWARF 3). It supports both an educational manual click-to-measure
mode and an interactive automated full-disk sunspot detection mode with 3D
heliographic group clustering and Wolf Number (Z = 10*G + M) calculation,
real-time threshold preview, explicit log saving, sub-pixel limb detection,
radial limb-darkening modeling, effective temperature estimation via the
Stefan-Boltzmann law, radial profile diagnostics, and a 4-panel historical plot
(Maunder Butterfly Diagram, Wolf Number Z, Total Sunspot Area, and Mean
Sunspot Temperature).

MAIN FEATURES:
1. Image Loading and Sub-Pixel Limb Detection: Imports JPG/PNG images,
   automatically masks out the bottom Seestar watermark banner, and detects
   the true solar disk limb via radial intensity gradient analysis (immune to
   limb darkening) combined with an algebraic least-squares circle fit (Kasa's
   method) with iterative outlier rejection.
2. Multi-Tier UTC Metadata Management: Automatically extracts observation date
   and time by sequentially scanning standard EXIF tags, the ExifIFD sub-block
   (0x8769), raw/XMP metadata in the JPG header, and any timestamp in the
   filename; if unavailable, it defaults to the current system UTC time while
   allowing manual entry or editing.
3. Framing (View Zoom) and Interactive Calibration: Includes a visual zoom
   control (100%–300%) centered on the solar disk to facilitate sunspot
   inspection and pointing, alongside dedicated sliders to fine-tune the grid
   radius (R), translation offsets (dX, dY), and sunspot segmentation
   sensitivity ("Spot Threshold", 0.50–0.98).
4. Global Radial Quiet-Photosphere Modeling: Computes the azimuthal median
   intensity across concentric annuli from disk center (r/R = 0) to the limb
   (r/R = 1) and fits a smooth limb-darkening function in mu = sqrt(1 - (r/R)^2):
   I_phot(mu) = c0 + c1*mu + c2*mu^2 + c3*mu^3 up to r/R = 0.98 with robust
   outlier rejection (MAD).
5. Dual Measurement Modes (Manual Educational Mode & Automatic Wolf Z Mode):
   - Manual Mode (Click on disk): Measures the clicked sunspot's sequential ID
     (#N), heliographic latitude (B), Carrington longitude (L), de-projected
     area (MSH), and mean effective temperature (K), appending the entry to
     `Sunspot_log.txt` with Wolf_Z = 0. Zero-area clicks are not logged.
   - Automatic Preview & Explicit Save ("Auto Detect Spots & Wolf Z" +
     "Save Auto Detection to Log"): Scans the entire calibrated solar disk
     (r/R <= 0.98), segments all sunspots (M), clusters nearby or isolated spots
     into active groups (G) via 3D heliographic angular separation (<= 10 deg),
     and computes Z = 10*G + M. Group labels are offset cleanly above/below
     each group with leader lines so sunspots remain unobstructed while the
     user fine-tunes the "Spot Threshold" slider in real time. Once optimal,
     clicking "Save Auto Detection to Log" records the session in `Sunspot_log.txt`.
6. Diagnostic Radial Profile & 4-Panel Historical Plots: Includes "Plot Radial
   Intensity Profile" and "Plot (Butterfly, Wolf Z, Area & Temp)" (backward-
   compatible with 4-, 5-, and 6-column log files), exportable at high resolution.

REQUIRED DEPENDENCIES:
- Python 3.x
- numpy, matplotlib, pillow (PIL), astropy, sunpy, tkinter

===============================================================================
ITALIAN VERSION
DESCRIZIONE DEL PROGRAMMA:
Questo software fornisce un'interfaccia grafica interattiva (GUI) progettata per
sovrapporre un reticolo di coordinate eliografiche (Stonyhurst/Carrington) ad
immagini a disco intero del Sole riprese con telescopi in configurazione
altazimutale (ottimizzato per file JPG/PNG prodotti da smart telescope come ZWO
Seestar S50/S30 Pro e DWARF 3). Supporta sia la modalità didattica manuale (clic
sulle singole macchie) sia una modalità automatica su tutto il disco con
raggruppamento eliografico 3D, calcolo del Numero di Wolf (Z = 10*G + M),
anteprima interattiva della soglia e salvataggio esplicito nel log.

NOVITÀ PRINCIPALI v1.4.1:
- Etichette dei gruppi (`G1`, `G2`, ...) posizionate sopra o sotto le macchie
  con linea guida sottile in modo da non coprire mai i contorni e permettere
  di valutare visivamente la qualità della segmentazione.
- Aggiornamento in tempo reale della detection automatica mentre si muove lo
  slider "Spot Threshold" per trovare la soglia ottimale.
- Nuovo pulsante dedicato "Save Auto Detection to Log" per salvare i dati
  della rilevazione automatica solo quando l'utente ritiene ottimale il risultato.

DIPENDENZE RICHIESTE:
- Python 3.x
- numpy, matplotlib, pillow (PIL), astropy, sunpy, tkinter
===============================================================================
"""

import locale
import tkinter as tk
from tkinter import filedialog, messagebox
from collections import deque, defaultdict
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
import matplotlib.dates as mdates
from PIL import Image, ExifTags
from datetime import datetime, timezone
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
from sunpy.coordinates import sun
import os
import re
import sys

locale.setlocale(locale.LC_NUMERIC, 'C')


class SolarGridApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Heliographic Grid for Seestar / Smart Telescopes (v1.4.1)")
        self.root.protocol("WM_DELETE_WINDOW", self.exit_app)
        self.root.geometry("1230x950")
        self.root.minsize(1040, 860)

        self.image = None
        self.image_array = None
        self.gray_image = None
        self.cx = 0.0
        self.cy = 0.0
        self.R = 100.0

        # Cache per il modello radiale della fotosfera quieta
        self._radial_cache_key = None
        self._radial_model = None

        # Overlay modalità manuale
        self.marker = None
        self.annotation = None
        self.spot_contour = None

        # Stato e overlay modalità automatica (Wolf Z)
        self.auto_artists = []
        self.auto_preview_active = False
        self.last_auto_result = None

        # File di salvataggio dati nella stessa cartella dello script Python
        script_dir = os.path.dirname(os.path.abspath(__file__))
        self._set_app_icon(script_dir)
        self.data_file = os.path.join(script_dir, "Sunspot_log.txt")
        self.spot_counter = self._get_next_spot_id()

        self.create_widgets()

    def _set_app_icon(self, script_dir):
        """Imposta l'icona .ico dalla cartella assets/ su finestra e barra delle applicazioni."""
        assets_dir = os.path.join(script_dir, "assets")
        if not os.path.isdir(assets_dir):
            return
        ico_files = [f for f in os.listdir(assets_dir) if f.lower().endswith(".ico")]
        if not ico_files:
            return
        chosen = "seestar_helio_grid.ico" if "seestar_helio_grid.ico" in ico_files else ico_files[0]
        icon_path = os.path.join(assets_dir, chosen)
        try:
            self.root.iconbitmap(default=icon_path)
        except Exception:
            pass

    def create_widgets(self):
        # Pannello sinistro per i controlli
        control_frame = tk.Frame(self.root, width=340, padx=10, pady=5)
        control_frame.pack(side=tk.LEFT, fill=tk.Y)

        # Pulsante Exit fissato in fondo al pannello sinistro
        tk.Button(
            control_frame,
            text="Exit",
            command=self.exit_app,
            bg="#ffcccc",
            font=("Arial", 10, "bold")
        ).pack(side=tk.BOTTOM, fill=tk.X, pady=(4, 2))

        tk.Button(control_frame, text="1. Upload JPG Image", command=self.load_image, bg="lightblue").pack(fill=tk.X, pady=3)

        tk.Label(control_frame, text="Date and Time (UTC) [YYYY-MM-DD HH:MM:SS]:").pack(anchor=tk.W)
        self.time_entry = tk.Entry(control_frame)
        self.time_entry.pack(fill=tk.X, pady=(0, 3))

        tk.Label(control_frame, text="Observer's Latitude (e.g. 44.0 for Italy):").pack(anchor=tk.W)
        self.lat_entry = tk.Entry(control_frame)
        self.lat_entry.insert(0, "44.15")
        self.lat_entry.pack(fill=tk.X, pady=(0, 3))

        tk.Label(control_frame, text="Observer Longitude (e.g. 11.0):").pack(anchor=tk.W)
        self.lon_entry = tk.Entry(control_frame)
        self.lon_entry.insert(0, "11.32")
        self.lon_entry.pack(fill=tk.X, pady=(0, 3))

        tk.Label(control_frame, text="Grid spacing (degrees):").pack(anchor=tk.W)
        self.step_entry = tk.Entry(control_frame)
        self.step_entry.insert(0, "15")
        self.step_entry.pack(fill=tk.X, pady=(0, 4))

        self.view_zoom_slider = tk.Scale(
            control_frame, label="Zoom View (Frame %)", from_=100, to=300,
            orient=tk.HORIZONTAL, command=self.update_view_zoom
        )
        self.view_zoom_slider.set(100)
        self.view_zoom_slider.pack(fill=tk.X)

        tk.Button(control_frame, text="2. Calculate and Draw Grid", command=self.calculate_and_draw, bg="lightgreen").pack(fill=tk.X, pady=4)

        # Area risultati calcolati
        self.results_var = tk.StringVar()
        self.results_var.set("Computed values:\nq = --\nP = --\nB0 = --\nL0 = --\nRot = --\nCarrington = --")
        tk.Label(control_frame, textvariable=self.results_var, justify=tk.LEFT, fg="blue").pack(anchor=tk.W, pady=2)

        # Slider per Raggio, Traslazione e Soglia Area Macchie
        tk.Label(control_frame, text="Adjust Size, Position & Spot Threshold:", font=("Arial", 9, "bold")).pack(anchor=tk.W, pady=(2, 0))
        self.radius_slider = tk.Scale(
            control_frame, label="Zoom (Radius in pixels)", from_=100, to=2000,
            resolution=0.5, orient=tk.HORIZONTAL, command=self.update_grid
        )
        self.radius_slider.pack(fill=tk.X)

        self.dx_slider = tk.Scale(
            control_frame, label="Horizontal Translation (X)", from_=-200, to=200,
            resolution=0.5, orient=tk.HORIZONTAL, command=self.update_grid
        )
        self.dx_slider.pack(fill=tk.X)

        self.dy_slider = tk.Scale(
            control_frame, label="Vertical Translation (Y)", from_=-200, to=200,
            resolution=0.5, orient=tk.HORIZONTAL, command=self.update_grid
        )
        self.dy_slider.pack(fill=tk.X)

        self.threshold_slider = tk.Scale(
            control_frame, label="Spot Threshold (Radial Relative)", from_=0.50, to=0.98,
            resolution=0.01, orient=tk.HORIZONTAL, command=self.on_threshold_change
        )
        self.threshold_slider.set(0.85)
        self.threshold_slider.pack(fill=tk.X)

        tk.Button(
            control_frame,
            text="Auto Detect Spots & Wolf Z",
            command=self.toggle_auto_detection,
            bg="#fff0a6",
            font=("Arial", 9, "bold")
        ).pack(fill=tk.X, pady=(5, 2))

        tk.Button(
            control_frame,
            text="Save Auto Detection to Log",
            command=self.save_auto_detection,
            bg="#b7f0b1",
            font=("Arial", 9, "bold")
        ).pack(fill=tk.X, pady=(0, 4))

        tk.Button(control_frame, text="3. Save Image", command=self.save_image, bg="orange").pack(fill=tk.X, pady=3)
        tk.Label(
            control_frame,
            text="💡 Manual mode: click a spot for coords,\narea & temp (Z=0). Click again to clear.",
            fg="gray", justify=tk.LEFT
        ).pack(anchor=tk.W)

        tk.Button(
            control_frame, text="Plot Radial Intensity Profile",
            command=self.plot_radial_profile, bg="#c8e6ff"
        ).pack(fill=tk.X, pady=(4, 3))

        tk.Button(
            control_frame, text="Plot (Butterfly, Wolf Z, Area & Temp)",
            command=self.plot_butterfly_diagram, bg="#d8bfd8"
        ).pack(fill=tk.X, pady=3)

        # Pannello destro per il grafico Matplotlib
        self.fig, self.ax = plt.subplots(figsize=(8, 8))
        self.fig.patch.set_facecolor('black')
        self.ax.set_facecolor('black')
        self.ax.axis('off')

        self.canvas = FigureCanvasTkAgg(self.fig, master=self.root)
        self.canvas.get_tk_widget().pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

        # Associazione dell'evento Clic del mouse (modalità manuale didattica)
        self.canvas.mpl_connect('button_press_event', self.on_click)

    def _clear_spot_overlay(self):
        """Rimuove marcatore, etichetta e contorno della modalità manuale."""
        if self.marker is not None:
            self.marker.remove()
            self.marker = None
        if self.annotation is not None:
            self.annotation.remove()
            self.annotation = None
        if self.spot_contour is not None:
            try:
                self.spot_contour.remove()
            except Exception:
                for c in getattr(self.spot_contour, 'collections', []):
                    c.remove()
            self.spot_contour = None

    def _clear_auto_overlay(self, reset_state=True):
        """Rimuove contorni, etichette dei gruppi e riquadro Wolf Z della modalità automatica."""
        if self.auto_artists:
            for artist in self.auto_artists:
                try:
                    artist.remove()
                except Exception:
                    for c in getattr(artist, 'collections', []):
                        try:
                            c.remove()
                        except Exception:
                            pass
            self.auto_artists = []
        if reset_state:
            self.auto_preview_active = False
            self.last_auto_result = None

    def on_threshold_change(self, val=None):
        """Se la detection automatica è attiva, aggiorna in tempo reale l'anteprima al cambio soglia."""
        if self.auto_preview_active and self.image_array is not None and hasattr(self, 'total_roll'):
            self.run_auto_detection_preview()

    def pixel_to_heliographic(self, X, Y, cx, cy, R):
        """
        Converte una coppia di coordinate immagine (X, Y) in:
          (lat_deg, carr_lon_deg, unit_vec_3d)
        nel sistema eliografico solare (asse Z verso l'osservatore).
        Restituisce None se il punto è fuori dal disco unitario.
        """
        x2 = (X - cx) / R
        y2 = -(Y - cy) / R
        r2 = x2**2 + y2**2
        if r2 > 1.0:
            return None

        z2 = np.sqrt(max(0.0, 1.0 - r2))
        roll = np.radians(self.total_roll)
        B0 = np.radians(self.B0_deg)

        # Inversa della rotazione (roll)
        x1 = x2 * np.cos(roll) - y2 * np.sin(roll)
        y1 = x2 * np.sin(roll) + y2 * np.cos(roll)
        z1 = z2

        # Inversa dell'inclinazione assiale (B0)
        x0 = x1
        y0 = y1 * np.cos(B0) + z1 * np.sin(B0)
        z0 = -y1 * np.sin(B0) + z1 * np.cos(B0)

        lat = float(np.degrees(np.arcsin(np.clip(y0, -1.0, 1.0))))
        lon = float(np.degrees(np.arctan2(x0, z0)))
        carr_lon = float((self.L0_deg + lon) % 360.0)
        vec3d = np.array([x0, y0, z0], dtype=float)
        return lat, carr_lon, vec3d

    def detect_solar_limb(self, img_array):
        """
        Rileva centro (cx, cy) e raggio (R) del disco solare tramite gradiente
        radiale di intensità e fit ai minimi quadrati della circonferenza.
        """
        gray = np.mean(img_array, axis=2) if img_array.ndim == 3 else img_array.astype(float)
        h, w = gray.shape

        # Esclude il 12% inferiore per evitare interferenze dal watermark Seestar
        roi_h = int(h * 0.88)
        roi = gray[:roi_h, :]

        # 1. Stima iniziale grossolana del centro e del raggio
        thresh = np.max(roi) * 0.35
        y_idx, x_idx = np.where(roi > thresh)
        if len(x_idx) == 0:
            return w / 2.0, h / 2.0, min(w, h) / 4.0

        cx_est = np.mean(x_idx)
        cy_est = np.mean(y_idx)
        r_est = (np.max(x_idx) - np.min(x_idx)) / 2.0

        # 2. Campionamento di 360 profili radiali attorno al centro stimato
        angles = np.linspace(0, 2 * np.pi, 360, endpoint=False)
        r_min = max(10, r_est * 0.70)
        r_max = min(r_est * 1.35, cx_est - 2, w - cx_est - 2, cy_est - 2, roi_h - cy_est - 2)
        radii = np.linspace(r_min, r_max, 250)

        edge_x = []
        edge_y = []

        for theta in angles:
            xs = cx_est + radii * np.cos(theta)
            ys = cy_est + radii * np.sin(theta)

            x0 = np.floor(xs).astype(int)
            y0 = np.floor(ys).astype(int)
            dx = xs - x0
            dy = ys - y0

            profile = (
                gray[y0, x0] * (1 - dx) * (1 - dy) +
                gray[y0, x0 + 1] * dx * (1 - dy) +
                gray[y0 + 1, x0] * (1 - dx) * dy +
                gray[y0 + 1, x0 + 1] * dx * dy
            )

            grad = np.gradient(profile)
            idx_limb = np.argmin(grad)

            edge_x.append(xs[idx_limb])
            edge_y.append(ys[idx_limb])

        edge_x = np.array(edge_x)
        edge_y = np.array(edge_y)

        # 3. Fit della circonferenza ai minimi quadrati (metodo di Kasa)
        def fit_circle(x, y):
            A = np.column_stack([2 * x, 2 * y, np.ones_like(x)])
            b = x**2 + y**2
            c, _, _, _ = np.linalg.lstsq(A, b, rcond=None)
            cx = c[0]
            cy = c[1]
            r = np.sqrt(c[2] + cx**2 + cy**2)
            return cx, cy, r

        cx, cy, R = fit_circle(edge_x, edge_y)

        # 4. Raffinamento iterativo: scarta eventuali outlier (> 1.5 sigma) e rifà il fit
        distances = np.sqrt((edge_x - cx)**2 + (edge_y - cy)**2)
        residuals = np.abs(distances - R)
        inliers = residuals < (1.5 * np.std(residuals) + 0.5)

        if np.sum(inliers) > 50:
            cx, cy, R = fit_circle(edge_x[inliers], edge_y[inliers])

        return cx, cy, R

    def eval_radial_photosphere(self, r_norm, coeffs):
        """
        Valuta la funzione radiale della fotosfera quieta I_phot(r) espressa
        come polinomio cubico in mu = sqrt(max(0, 1 - (r/R)^2)):
            I(mu) = c0 + c1*mu + c2*mu^2 + c3*mu^3
        """
        r_arr = np.asarray(r_norm, dtype=float)
        mu = np.sqrt(np.maximum(0.0, 1.0 - r_arr**2))
        val = coeffs[0] + coeffs[1] * mu + coeffs[2] * (mu**2) + coeffs[3] * (mu**3)
        return np.maximum(val, 1.0)

    def compute_radial_photosphere_profile(self, cx, cy, R, fit_max_r=0.98):
        """
        Misura il profilo radiale mediano del disco solare in anelli concentrici
        da r/R = 0 fino a r/R = 1.06 (per diagnostica) e fitta la fotosfera
        quieta su r/R <= fit_max_r (0.98) con un polinomio cubico in
        mu = sqrt(1 - r^2) e reiezione robusta degli outlier (MAD).
        """
        cache_key = (round(float(cx), 2), round(float(cy), 2), round(float(R), 2), round(float(fit_max_r), 3))
        if self._radial_cache_key == cache_key and self._radial_model is not None:
            return self._radial_model

        h, w = self.gray_image.shape
        pad = int(np.ceil(R * 1.06)) + 2
        x0 = max(0, int(np.floor(cx)) - pad)
        x1 = min(w, int(np.ceil(cx)) + pad + 1)
        y0 = max(0, int(np.floor(cy)) - pad)
        y1 = min(h, int(np.ceil(cy)) + pad + 1)

        sub = self.gray_image[y0:y1, x0:x1]
        yy, xx = np.mgrid[y0:y1, x0:x1]
        r_norm = np.sqrt(((xx - cx) / R)**2 + ((yy - cy) / R)**2)

        # 60 anelli interni al disco [0, 1.00] + 6 anelli oltre il bordo [1.00, 1.06]
        edges_in = np.linspace(0.0, 1.00, 61)
        edges_out = np.linspace(1.00, 1.06, 7)[1:]
        edges = np.concatenate([edges_in, edges_out])

        r_centers = []
        i_medians = []
        i_p10 = []
        i_p90 = []

        for k in range(len(edges) - 1):
            r_lo, r_hi = edges[k], edges[k + 1]
            ring_mask = (r_norm >= r_lo) & (r_norm < r_hi)
            if np.count_nonzero(ring_mask) >= 5:
                vals = sub[ring_mask]
                r_centers.append(float(np.mean(r_norm[ring_mask])))
                i_medians.append(float(np.median(vals)))
                i_p10.append(float(np.percentile(vals, 10)))
                i_p90.append(float(np.percentile(vals, 90)))

        r_centers = np.array(r_centers, dtype=float)
        i_medians = np.array(i_medians, dtype=float)
        i_p10 = np.array(i_p10, dtype=float)
        i_p90 = np.array(i_p90, dtype=float)

        fit_mask = r_centers <= fit_max_r
        r_fit = r_centers[fit_mask]
        y_fit = i_medians[fit_mask]

        if len(r_fit) >= 6:
            mu_fit = np.sqrt(np.maximum(0.0, 1.0 - r_fit**2))
            A = np.column_stack([np.ones_like(mu_fit), mu_fit, mu_fit**2, mu_fit**3])
            coeffs, _, _, _ = np.linalg.lstsq(A, y_fit, rcond=None)

            # Raffinamento robusto (1 passo MAD) contro eventuali anelli con gruppi estesi
            pred = A @ coeffs
            resid = y_fit - pred
            mad = float(np.median(np.abs(resid - np.median(resid))))
            sigma = 1.4826 * mad
            if sigma > 0.0:
                inliers = np.abs(resid) <= max(2.5 * sigma, 1.5)
                if np.count_nonzero(inliers) >= 10:
                    coeffs, _, _, _ = np.linalg.lstsq(A[inliers], y_fit[inliers], rcond=None)

            y_pred = self.eval_radial_photosphere(r_fit, coeffs)
            ss_res = float(np.sum((y_fit - y_pred)**2))
            ss_tot = float(np.sum((y_fit - np.mean(y_fit))**2))
            rmse = float(np.sqrt(np.mean((y_fit - y_pred)**2)))
            r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0.0 else 1.0
        else:
            fallback = float(np.median(sub[r_norm <= 0.95])) if np.any(r_norm <= 0.95) else 128.0
            coeffs = np.array([fallback, 0.0, 0.0, 0.0], dtype=float)
            rmse = 0.0
            r2 = 1.0

        model = {
            "coeffs": coeffs,
            "r_centers": r_centers,
            "i_medians": i_medians,
            "i_p10": i_p10,
            "i_p90": i_p90,
            "fit_max_r": fit_max_r,
            "rmse": rmse,
            "r2": r2,
            "cx": float(cx),
            "cy": float(cy),
            "R": float(R),
        }
        self._radial_cache_key = cache_key
        self._radial_model = model
        return model

    def measure_sunspot_properties(self, X, Y, cx, cy, R, threshold_ratio):
        """
        Modalità manuale: segmenta la macchia attorno al clic (X, Y) normalizzando
        ogni pixel della ROI rispetto a I_phot(r) e applicando flood-fill 8-connesso.
        """
        if self.gray_image is None:
            return 0.0, 0.0, None, (0, 0), None

        h, w = self.gray_image.shape
        x_click = int(round(X))
        y_click = int(round(Y))

        radial_model = self.compute_radial_photosphere_profile(cx, cy, R)
        coeffs = radial_model["coeffs"]

        win = max(10, int(R * 0.08))
        x_min = max(0, x_click - win)
        x_max = min(w - 1, x_click + win)
        y_min = max(0, y_click - win)
        y_max = min(h - 1, y_click + win)

        roi = self.gray_image[y_min:y_max + 1, x_min:x_max + 1]
        yy, xx = np.mgrid[y_min:y_max + 1, x_min:x_max + 1]

        r2_norm = ((xx - cx) / R)**2 + ((yy - cy) / R)**2
        r_norm = np.sqrt(r2_norm)
        inside_disk = r2_norm <= 0.985**2
        if not np.any(inside_disk):
            return 0.0, 0.0, None, (x_min, y_min), None

        i_phot_roi = self.eval_radial_photosphere(r_norm, coeffs)
        roi_rel = roi / i_phot_roi

        sx_rel = x_click - x_min
        sy_rel = y_click - y_min
        sr = max(2, min(5, int(round(R * 0.01))))
        sy0 = max(0, sy_rel - sr)
        sy1 = min(roi.shape[0], sy_rel + sr + 1)
        sx0 = max(0, sx_rel - sr)
        sx1 = min(roi.shape[1], sx_rel + sr + 1)

        sub_rel = roi_rel[sy0:sy1, sx0:sx1]
        sub_in = inside_disk[sy0:sy1, sx0:sx1]
        if not np.any(sub_in):
            return 0.0, 0.0, None, (x_min, y_min), None

        masked_sub = np.where(sub_in, sub_rel, np.inf)
        min_idx = np.unravel_index(np.argmin(masked_sub), masked_sub.shape)
        min_rel_val = float(masked_sub[min_idx])
        seed_y = sy0 + min_idx[0]
        seed_x = sx0 + min_idx[1]

        if roi_rel[seed_y, seed_x] >= threshold_ratio or not inside_disk[seed_y, seed_x]:
            return 0.0, 0.0, None, (x_min, y_min), min_rel_val

        mask_spot = np.zeros_like(roi, dtype=bool)
        queue = deque([(seed_y, seed_x)])
        mask_spot[seed_y, seed_x] = True

        roi_h, roi_w = roi.shape
        neighbors = [(-1, -1), (-1, 0), (-1, 1),
                     (0, -1),           (0, 1),
                     (1, -1),  (1, 0),  (1, 1)]

        while queue:
            cy_r, cx_r = queue.popleft()
            for dy, dx in neighbors:
                ny, nx = cy_r + dy, cx_r + dx
                if 0 <= ny < roi_h and 0 <= nx < roi_w:
                    if not mask_spot[ny, nx] and inside_disk[ny, nx] and roi_rel[ny, nx] < threshold_ratio:
                        mask_spot[ny, nx] = True
                        queue.append((ny, nx))

        r2_spot = r2_norm[mask_spot]
        mu = np.maximum(0.1, np.sqrt(np.maximum(0.0, 1.0 - r2_spot)))
        area_msh = (1e6 / (2.0 * np.pi * (R**2))) * np.sum(1.0 / mu)

        max_val = 255.0 if np.max(self.gray_image) <= 255.0 else float(np.max(self.gray_image))
        flux_spot = np.power(np.clip(roi[mask_spot] / max_val, 0.0, 1.0), 2.2)
        flux_phot = np.power(np.clip(i_phot_roi[mask_spot] / max_val, 1e-6, 1.0), 2.2)

        e_spot = float(np.mean(flux_spot))
        e_phot = float(np.mean(flux_phot))
        t_phot = 5777.0
        temp_k = t_phot * ((e_spot / e_phot) ** 0.25) if e_phot > 0.0 else 0.0

        return float(area_msh), float(temp_k), mask_spot, (x_min, y_min), min_rel_val

    def toggle_auto_detection(self):
        """Attiva o disattiva l'anteprima del rilevamento automatico delle macchie e Wolf Z."""
        if self.image_array is None or self.gray_image is None:
            messagebox.showerror("Error", "Upload an image first!")
            return
        if not hasattr(self, 'total_roll'):
            messagebox.showwarning("Grid not calculated", "Click '2. Calculate and Draw Grid' before running auto-detection.")
            return

        if self.auto_preview_active:
            self._clear_auto_overlay(reset_state=True)
            self.canvas.draw()
            return

        self.auto_preview_active = True
        self.run_auto_detection_preview()

    def run_auto_detection_preview(self, max_group_deg=10.0):
        """
        Esegue il rilevamento automatico su tutto il disco solare in modalità anteprima
        (senza salvare automaticamente nel log) e posiziona le etichette dei gruppi
        sopra o sotto le macchie con linee guida in modo da non coprirle.
        """
        self._clear_spot_overlay()
        self._clear_auto_overlay(reset_state=False)

        R = float(self.radius_slider.get())
        cx = self.cx + float(self.dx_slider.get())
        cy = self.cy + float(self.dy_slider.get())
        thresh_ratio = float(self.threshold_slider.get())

        radial_model = self.compute_radial_photosphere_profile(cx, cy, R)
        coeffs = radial_model["coeffs"]

        h, w = self.gray_image.shape
        pad = int(np.ceil(R)) + 2
        x_min = max(0, int(np.floor(cx)) - pad)
        x_max = min(w - 1, int(np.ceil(cx)) + pad)
        y_min = max(0, int(np.floor(cy)) - pad)
        y_max = min(h - 1, int(np.ceil(cy)) + pad)

        sub = self.gray_image[y_min:y_max + 1, x_min:x_max + 1]
        yy, xx = np.mgrid[y_min:y_max + 1, x_min:x_max + 1]
        r2_norm = ((xx - cx) / R)**2 + ((yy - cy) / R)**2
        r_norm = np.sqrt(r2_norm)

        inside_disk = r2_norm <= 0.980**2
        i_phot_sub = self.eval_radial_photosphere(r_norm, coeffs)
        rel_sub = sub / i_phot_sub

        candidate_mask = inside_disk & (rel_sub < thresh_ratio)
        sub_h, sub_w = candidate_mask.shape

        visited = np.zeros_like(candidate_mask, dtype=bool)
        neighbors = [(-1, -1), (-1, 0), (-1, 1),
                     (0, -1),           (0, 1),
                     (1, -1),  (1, 0),  (1, 1)]

        min_pixels = 3 if R < 450 else 4
        min_area_msh = 1.5

        max_val = 255.0 if np.max(self.gray_image) <= 255.0 else float(np.max(self.gray_image))
        t_phot = 5777.0

        spots = []
        ys_cand, xs_cand = np.where(candidate_mask)
        for sy, sx in zip(ys_cand, xs_cand):
            if visited[sy, sx]:
                continue
            comp_ys = []
            comp_xs = []
            queue = deque([(sy, sx)])
            visited[sy, sx] = True

            while queue:
                cy_r, cx_r = queue.popleft()
                comp_ys.append(cy_r)
                comp_xs.append(cx_r)
                for dy, dx in neighbors:
                    ny, nx = cy_r + dy, cx_r + dx
                    if 0 <= ny < sub_h and 0 <= nx < sub_w:
                        if not visited[ny, nx] and candidate_mask[ny, nx]:
                            visited[ny, nx] = True
                            queue.append((ny, nx))

            if len(comp_xs) < min_pixels:
                continue

            cy_arr = np.array(comp_ys, dtype=int)
            cx_arr = np.array(comp_xs, dtype=int)

            weights = np.maximum(1e-4, i_phot_sub[cy_arr, cx_arr] - sub[cy_arr, cx_arr])
            x_cent = float(x_min + np.sum(cx_arr * weights) / np.sum(weights))
            y_cent = float(y_min + np.sum(cy_arr * weights) / np.sum(weights))

            helio = self.pixel_to_heliographic(x_cent, y_cent, cx, cy, R)
            if helio is None:
                continue
            lat, carr_lon, vec3d = helio

            r2_spot = r2_norm[cy_arr, cx_arr]
            mu = np.maximum(0.1, np.sqrt(np.maximum(0.0, 1.0 - r2_spot)))
            area_msh = float((1e6 / (2.0 * np.pi * (R**2))) * np.sum(1.0 / mu))
            if area_msh < min_area_msh:
                continue

            flux_spot = np.power(np.clip(sub[cy_arr, cx_arr] / max_val, 0.0, 1.0), 2.2)
            flux_phot = np.power(np.clip(i_phot_sub[cy_arr, cx_arr] / max_val, 1e-6, 1.0), 2.2)
            e_spot = float(np.mean(flux_spot))
            e_phot = float(np.mean(flux_phot))
            temp_k = float(t_phot * ((e_spot / e_phot) ** 0.25)) if e_phot > 0.0 else 0.0

            spots.append({
                "cy_arr": cy_arr,
                "cx_arr": cx_arr,
                "x_cent": x_cent,
                "y_cent": y_cent,
                "lat": lat,
                "carr_lon": carr_lon,
                "vec3d": vec3d,
                "area_msh": area_msh,
                "temp_k": temp_k,
            })

        M = len(spots)
        jd_val = float(self.obs_time.jd)

        if M == 0:
            self.last_auto_result = {
                "jd": jd_val,
                "spots": [],
                "groups": [],
                "G": 0,
                "M": 0,
                "wolf_z": 0,
                "threshold": thresh_ratio,
                "saved": False,
            }
            banner = self.ax.text(
                0.02, 0.98,
                f"Auto Wolf Z = 0 (G = 0, M = 0)\nThreshold: {thresh_ratio:.2f} — no spots detected",
                transform=self.ax.transAxes,
                color='yellow', fontsize=9.5, fontweight='bold',
                verticalalignment='top',
                bbox=dict(boxstyle='round,pad=0.4', facecolor='black', alpha=0.84, edgecolor='yellow')
            )
            self.auto_artists.append(banner)
            self.canvas.draw()
            return

        # Clustering single-linkage su distanza angolare eliografica 3D (<= max_group_deg)
        cos_thresh = np.cos(np.radians(max_group_deg))
        visited_spot = [False] * M
        groups = []
        for i in range(M):
            if visited_spot[i]:
                continue
            comp = [i]
            visited_spot[i] = True
            q = deque([i])
            while q:
                u_idx = q.popleft()
                v_u = spots[u_idx]["vec3d"]
                for v_idx in range(M):
                    if not visited_spot[v_idx]:
                        dot_val = float(np.clip(np.dot(v_u, spots[v_idx]["vec3d"]), -1.0, 1.0))
                        if dot_val >= cos_thresh:
                            visited_spot[v_idx] = True
                            comp.append(v_idx)
                            q.append(v_idx)
            groups.append(comp)

        # Ordina i gruppi da Est a Ovest (longitudine di Carrington crescente)
        groups.sort(key=lambda idxs: float(np.mean([spots[k]["carr_lon"] for k in idxs])))

        G = len(groups)
        wolf_z = 10 * G + M
        total_area = float(sum(s["area_msh"] for s in spots))
        mean_temp = float(sum(s["temp_k"] * s["area_msh"] for s in spots) / total_area) if total_area > 0 else 0.0

        self.last_auto_result = {
            "jd": jd_val,
            "spots": spots,
            "groups": groups,
            "G": G,
            "M": M,
            "wolf_z": wolf_z,
            "total_area": total_area,
            "mean_temp": mean_temp,
            "threshold": thresh_ratio,
            "saved": False,
        }

        group_colors = ['lime', 'yellow', 'cyan', 'magenta', 'orange', 'deepskyblue', 'springgreen', 'gold']
        for g_idx, member_idxs in enumerate(groups, start=1):
            color = group_colors[(g_idx - 1) % len(group_colors)]
            g_mask = np.zeros((sub_h, sub_w), dtype=float)
            for s_idx in member_idxs:
                sp = spots[s_idx]
                g_mask[sp["cy_arr"], sp["cx_arr"]] = 1.0

            contour_obj = self.ax.contour(
                xx, yy, g_mask, levels=[0.5], colors=[color], linewidths=1.1
            )
            self.auto_artists.append(contour_obj)

            # Bounding box in pixel del gruppo per ancorare l'etichetta fuori dalle macchie
            gx_min = float(np.min([x_min + np.min(spots[k]["cx_arr"]) for k in member_idxs]))
            gx_max = float(np.max([x_min + np.max(spots[k]["cx_arr"]) for k in member_idxs]))
            gy_top = float(np.min([y_min + np.min(spots[k]["cy_arr"]) for k in member_idxs]))
            gy_bot = float(np.max([y_min + np.max(spots[k]["cy_arr"]) for k in member_idxs]))
            gx_mid = 0.5 * (gx_min + gx_max)

            # Se il gruppo è nella metà alta del disco (o vicino al lembo superiore),
            # mette l'etichetta SOTTO le macchie; altrimenti SOPRA le macchie
            place_below = (gy_top < cy - 0.55 * R) or (g_idx % 2 == 0 and abs(gy_top - cy) < 0.25 * R)
            if place_below:
                anchor_y = gy_bot + 2.0
                offset_y = 24
                va_align = 'top'
            else:
                anchor_y = gy_top - 2.0
                offset_y = -24
                va_align = 'bottom'

            g_area = sum(spots[k]["area_msh"] for k in member_idxs)
            lbl = self.ax.annotate(
                f"G{g_idx} ({len(member_idxs)}sp, {g_area:.0f} MSH)",
                xy=(gx_mid, anchor_y),
                xytext=(0, offset_y),
                textcoords="offset points",
                color=color,
                fontsize=8.3,
                fontweight='bold',
                ha='center',
                va=va_align,
                arrowprops=dict(arrowstyle="-", color=color, lw=0.8, alpha=0.85),
                bbox=dict(boxstyle='round,pad=0.18', facecolor='black', alpha=0.72, edgecolor=color, lw=0.7)
            )
            self.auto_artists.append(lbl)

        self._draw_auto_banner(saved=False)
        self.canvas.draw()

    def _draw_auto_banner(self, saved=False):
        """Aggiorna il riquadro riepilogativo in alto a sinistra per la detection automatica."""
        if not self.last_auto_result:
            return
        res = self.last_auto_result
        status_str = "SAVED to log" if saved else "PREVIEW — click 'Save Auto Detection to Log'"
        summary_text = (
            f"Auto Wolf Z = {res['wolf_z']}  (G = {res['G']}, M = {res['M']})\n"
            f"Total Area: {res['total_area']:.1f} MSH | Mean Temp: ~{res['mean_temp']:.0f} K\n"
            f"Threshold: {res['threshold']:.2f} [{status_str}]"
        )
        # Rimuove l'eventuale banner precedente se già presente in fondo ad auto_artists
        if self.auto_artists and isinstance(self.auto_artists[-1], plt.Text) and not hasattr(self.auto_artists[-1], 'xy'):
            try:
                self.auto_artists[-1].remove()
                self.auto_artists.pop()
            except Exception:
                pass

        banner = self.ax.text(
            0.02, 0.98, summary_text,
            transform=self.ax.transAxes,
            color='lime' if saved else 'yellow',
            fontsize=9.2, fontweight='bold',
            verticalalignment='top',
            bbox=dict(
                boxstyle='round,pad=0.4',
                facecolor='black',
                alpha=0.84,
                edgecolor='lime' if saved else 'yellow'
            )
        )
        self.auto_artists.append(banner)

    def save_auto_detection(self):
        """Salva nel log Sunspot_log.txt i dati della detection automatica corrente."""
        if not self.auto_preview_active or not self.last_auto_result:
            messagebox.showinfo(
                "No auto-detection active",
                "First click 'Auto Detect Spots & Wolf Z' and adjust 'Spot Threshold' until satisfied."
            )
            return

        res = self.last_auto_result
        if res["M"] == 0:
            messagebox.showwarning("No spots detected", "No spots were detected with the current threshold; nothing to save.")
            return

        jd_val = res["jd"]
        if self._jd_already_logged(jd_val):
            overwrite = messagebox.askyesno(
                "JD already logged",
                f"Measurements for JD {jd_val:.5f} are already present in Sunspot_log.txt.\n"
                "Do you want to append this new auto-detection anyway?"
            )
            if not overwrite:
                return

        spots = res["spots"]
        groups = res["groups"]
        wolf_z = res["wolf_z"]

        for member_idxs in groups:
            for s_idx in member_idxs:
                sp = spots[s_idx]
                self.save_spot_measurement(
                    self.spot_counter, jd_val, sp["carr_lon"], sp["lat"],
                    sp["area_msh"], sp["temp_k"], wolf_z=wolf_z
                )
                self.spot_counter += 1

        res["saved"] = True
        self._draw_auto_banner(saved=True)
        self.canvas.draw()
        messagebox.showinfo(
            "Saved",
            f"Saved {res['M']} sunspots in {res['G']} group(s) (Wolf Z = {wolf_z})\n"
            f"to:\n{self.data_file}"
        )

    def _jd_already_logged(self, jd_val):
        """Verifica se esistono già misure salvate per la stessa epoca JD (entro 1e-4 giorni)."""
        if not os.path.exists(self.data_file):
            return False
        try:
            with open(self.data_file, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) >= 2:
                        if abs(float(parts[1]) - jd_val) < 1e-4:
                            return True
        except Exception:
            pass
        return False

    def plot_radial_profile(self):
        """
        Apre una finestra diagnostica a due pannelli:
          - Alto: profilo radiale misurato del disco solare (mediana azimutale e
            fascia 10°-90° percentile), funzione radiale fittata I_phot(r) fino
            al bordo (r/R = 1) e curva di soglia attiva (Spot Threshold * I_phot).
          - Basso: profilo normalizzato I(r) / I_phot(r) per verificare la
            rimozione del limb darkening fino al bordo.
        """
        if self.gray_image is None:
            messagebox.showwarning("No image", "Upload a solar image first!")
            return

        R = float(self.radius_slider.get())
        cx = self.cx + float(self.dx_slider.get())
        cy = self.cy + float(self.dy_slider.get())
        thresh_ratio = float(self.threshold_slider.get())

        model = self.compute_radial_photosphere_profile(cx, cy, R)
        coeffs = model["coeffs"]
        r_c = model["r_centers"]
        i_med = model["i_medians"]
        i_p10 = model["i_p10"]
        i_p90 = model["i_p90"]
        fit_max_r = model["fit_max_r"]

        r_dense = np.linspace(0.0, 1.0, 300)
        i_fit_dense = self.eval_radial_photosphere(r_dense, coeffs)
        i_thresh_dense = i_fit_dense * thresh_ratio

        i_center = float(self.eval_radial_photosphere(0.0, coeffs))
        i_limb = float(self.eval_radial_photosphere(1.0, coeffs))
        limb_ratio = i_limb / i_center if i_center > 0 else 0.0

        in_disk = r_c <= 1.00
        r_in = r_c[in_disk]
        i_fit_at_r = self.eval_radial_photosphere(r_in, coeffs)
        norm_med = i_med[in_disk] / i_fit_at_r
        norm_p10 = i_p10[in_disk] / i_fit_at_r
        norm_p90 = i_p90[in_disk] / i_fit_at_r

        plot_win = tk.Toplevel(self.root)
        plot_win.title("Radial Solar Disk Intensity Profile & Limb-Darkening Fit")
        plot_win.geometry("880x720")
        plot_win.protocol("WM_DELETE_WINDOW", lambda: (plt.close(fig), plot_win.destroy()))

        fig, (ax1, ax2) = plt.subplots(
            2, 1, figsize=(8.5, 6.8), dpi=100, sharex=True,
            gridspec_kw={'height_ratios': [1.5, 1.0]}
        )

        # --- PANNELLO 1: INTENSITÀ RADIALE E FIT ---
        ax1.fill_between(r_c, i_p10, i_p90, color='skyblue', alpha=0.30, label="10th–90th percentile (azimuthal spread)")
        used = r_c <= fit_max_r
        outer = r_c > fit_max_r
        ax1.plot(r_c[used], i_med[used], 'o', color='navy', markersize=3.5, label=f"Measured annular median (fit, r/R ≤ {fit_max_r:.2f})")
        if np.any(outer):
            ax1.plot(r_c[outer], i_med[outer], 'o', color='gray', markersize=3.5, alpha=0.8, label=f"Measured annular median (r/R > {fit_max_r:.2f})")

        ax1.plot(r_dense, i_fit_dense, color='crimson', linewidth=2.2, label="Fitted quiet photosphere $I_{\\mathrm{phot}}(\\mu)$")
        ax1.plot(r_dense, i_thresh_dense, color='forestgreen', linestyle='--', linewidth=1.6, label=f"Spot threshold ({thresh_ratio:.2f} × $I_{{\\mathrm{{phot}}}}$)")

        ax1.axvline(1.00, color='black', linestyle='--', linewidth=1.1, label="Calibrated solar limb (r/R = 1.00)")
        ax1.axvline(fit_max_r, color='dimgray', linestyle=':', linewidth=1.0)

        info_text = (
            f"Center: ({cx:.1f}, {cy:.1f}) px | R = {R:.1f} px\n"
            f"I(0) = {i_center:.1f} | I(1) = {i_limb:.1f} | I(1)/I(0) = {limb_ratio:.3f}\n"
            f"Fit RMSE = {model['rmse']:.2f} | R² = {model['r2']:.4f}\n"
            f"I(μ) = {coeffs[0]:.1f} + {coeffs[1]:+.1f}μ + {coeffs[2]:+.1f}μ² + {coeffs[3]:+.1f}μ³"
        )
        ax1.text(
            0.02, 0.05, info_text, transform=ax1.transAxes,
            fontsize=8.5, verticalalignment='bottom',
            bbox=dict(boxstyle='round,pad=0.4', facecolor='white', alpha=0.88, edgecolor='gray')
        )

        ax1.set_ylabel("Grayscale Intensity (ADU)", fontsize=10, fontweight='bold')
        ax1.set_title("Solar Disk Radial Intensity Profile & Limb-Darkening Model (v1.4.1)", fontsize=12, fontweight='bold')
        ax1.set_ylim(bottom=0, top=max(260.0, float(np.max(i_p90)) * 1.08))
        ax1.grid(True, linestyle=':', alpha=0.6)
        ax1.legend(loc="lower left", bbox_to_anchor=(0.0, 0.28), fontsize=8.3, framealpha=0.9)

        # --- PANNELLO 2: PROFILO NORMALIZZATO (LIMB DARKENING RIMOSSO) ---
        ax2.fill_between(r_in, norm_p10, norm_p90, color='lightgreen', alpha=0.25, label="Normalized 10th–90th percentile")
        ax2.plot(r_in, norm_med, 'o-', color='darkgreen', markersize=3.0, linewidth=1.2, label="Normalized median $I / I_{\\mathrm{phot}}(r)$")
        ax2.axhline(1.00, color='crimson', linestyle='-', linewidth=1.2, label="Flat quiet photosphere (1.00)")
        ax2.axhline(thresh_ratio, color='forestgreen', linestyle='--', linewidth=1.5, label=f"Constant spot threshold ({thresh_ratio:.2f})")
        ax2.axvline(1.00, color='black', linestyle='--', linewidth=1.1)
        ax2.axvline(fit_max_r, color='dimgray', linestyle=':', linewidth=1.0)

        ax2.set_xlim(0.0, 1.06)
        ax2.set_ylim(max(0.3, thresh_ratio - 0.25), 1.15)
        ax2.set_xlabel("Normalized Solar Radius (r / R)", fontsize=10, fontweight='bold')
        ax2.set_ylabel("Relative Intensity $I / I_{\\mathrm{phot}}$", fontsize=10, fontweight='bold')
        ax2.grid(True, linestyle=':', alpha=0.6)
        ax2.legend(loc="lower left", fontsize=8.3, framealpha=0.9)

        fig.tight_layout()

        def save_radial_plot():
            file_path = filedialog.asksaveasfilename(
                parent=plot_win,
                defaultextension=".png",
                initialfile="Solar_Radial_Intensity_Profile.png",
                filetypes=[
                    ("PNG image (high resolution)", "*.png"),
                    ("JPEG image", "*.jpg"),
                    ("PDF document", "*.pdf")
                ]
            )
            if file_path:
                fig.savefig(file_path, dpi=300, bbox_inches="tight")
                messagebox.showinfo("Saved", f"Radial profile successfully saved in:\n{file_path}", parent=plot_win)

        btn_frame = tk.Frame(plot_win, pady=6)
        btn_frame.pack(side=tk.BOTTOM, fill=tk.X)

        tk.Button(
            btn_frame,
            text="Save Radial Profile",
            command=save_radial_plot,
            bg="orange",
            font=("Arial", 10, "bold"),
            padx=15,
            pady=4
        ).pack()

        canvas = FigureCanvasTkAgg(fig, master=plot_win)
        canvas.draw()
        canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

    def extract_seestar_metadata(self, file_path, img):
        """
        Attempts to extract date/time and coordinates from:
           1. Standard EXIF tags and sub-IFDs (ExifOffset 0x8769)
           2. Raw metadata / XMP / JPG comments
           3. Filename (e.g., Sun_20261121_...)
        """
        dt_found = None
        lat_found = None
        lon_found = None

        # --- TENTATIVO 1: EXIF completo (incluso ExifIFD) ---
        try:
            exif = img.getexif()
            if exif:
                for tag_id, val in exif.items():
                    tag_name = ExifTags.TAGS.get(tag_id, tag_id)
                    if tag_name in ('DateTimeOriginal', 'DateTime', 'DateTimeDigitized'):
                        dt_found = datetime.strptime(str(val).strip()[:19], "%Y:%m:%d %H:%M:%S")
                        break
                if dt_found is None and 0x8769 in exif:
                    exif_ifd = exif.get_ifd(0x8769)
                    for tag_id, val in exif_ifd.items():
                        tag_name = ExifTags.TAGS.get(tag_id, tag_id)
                        if tag_name in ('DateTimeOriginal', 'DateTimeDigitized'):
                            dt_found = datetime.strptime(str(val).strip()[:19], "%Y:%m:%d %H:%M:%S")
                            break
        except Exception:
            pass

        # --- TENTATIVO 2: Ricerca testuale nei byte grezzi / XMP del file JPG ---
        if dt_found is None:
            try:
                with open(file_path, "rb") as f:
                    raw_header = f.read(65536)
                match = re.search(rb'(20\d{2})[:\-](\d{2})[:\-](\d{2})[T\s](\d{2}):(\d{2})(?::(\d{2}))?', raw_header)
                if match:
                    y, m, d, hh, mm, ss = match.groups()
                    ss = ss if ss else b'00'
                    dt_found = datetime(int(y), int(m), int(d), int(hh), int(mm), int(ss))
            except Exception:
                pass

        # --- TENTATIVO 3: Estrazione dal nome del file ---
        if dt_found is None:
            fname = os.path.basename(file_path)
            m_full = re.search(r'(20\d{2})[-_]?(\d{2})[-_]?(\d{2})[-_\s](\d{2})[-_:]?(\d{2})[-_:]?(\d{2})?', fname)
            m_date = re.search(r'(20\d{2})[-_]?(\d{2})[-_]?(\d{2})', fname)
            if m_full:
                y, m, d, hh, mm, ss = m_full.groups()
                ss = ss if ss else '00'
                dt_found = datetime(int(y), int(m), int(d), int(hh), int(mm), int(ss))
            elif m_date:
                y, m, d = m_date.groups()
                dt_found = datetime(int(y), int(m), int(d), 12, 0, 0)

        return dt_found, lat_found, lon_found

    def load_image(self):
        script_dir = os.path.dirname(os.path.abspath(__file__))
        examples_dir = os.path.join(script_dir, "examples")
        initial_dir = examples_dir if os.path.isdir(examples_dir) else script_dir

        file_path = filedialog.askopenfilename(initialdir=initial_dir, filetypes=[("Image files", "*.jpg *.jpeg *.png")])
        if not file_path:
            return

        self.image = Image.open(file_path)
        self.image_array = np.array(self.image)
        self.gray_image = np.mean(self.image_array, axis=2) if self.image_array.ndim == 3 else self.image_array.astype(float)

        self._radial_cache_key = None
        self._radial_model = None
        self.auto_artists = []
        self.auto_preview_active = False
        self.last_auto_result = None

        exif_time, lat_meta, lon_meta = self.extract_seestar_metadata(file_path, self.image)

        if exif_time is None:
            messagebox.showwarning(
                "Metadata not found",
                "No date/time found in the metadata or filename.\n"
                "The current PC UTC time will be set: please check and adjust if necessary."
            )
            exif_time = datetime.now(timezone.utc)

        self.time_entry.delete(0, tk.END)
        self.time_entry.insert(0, exif_time.strftime("%Y-%m-%d %H:%M:%S"))

        self.cx, self.cy, self.R = self.detect_solar_limb(self.image_array)

        self.radius_slider.config(from_=max(10, self.R * 0.5), to=self.R * 1.5)
        self.radius_slider.set(self.R)
        self.dx_slider.set(0)
        self.dy_slider.set(0)

        self.ax.clear()
        self.ax.imshow(self.image_array)
        self.ax.axis('off')
        self.view_zoom_slider.set(160)
        self.apply_view_limits()
        self.canvas.draw()

    def calculate_and_draw(self):
        if self.image_array is None:
            messagebox.showerror("Error", "Upload an image first!")
            return

        try:
            obs_time = Time(datetime.strptime(self.time_entry.get(), "%Y-%m-%d %H:%M:%S"))
            self.obs_time = obs_time
            lat = float(self.lat_entry.get())
            lon = float(self.lon_entry.get())
            self.step = float(self.step_entry.get())

            loc = EarthLocation(lat=lat * u.deg, lon=lon * u.deg)
            sun_coord = get_sun(obs_time)

            # Angolo Parallattico (q)
            lst = obs_time.sidereal_time('mean', longitude=loc.lon)
            ha = (lst - sun_coord.ra).to(u.rad).value
            dec = sun_coord.dec.to(u.rad).value
            lat_rad = loc.lat.to(u.rad).value

            q_rad = np.arctan2(np.sin(ha), np.tan(lat_rad) * np.cos(dec) - np.sin(dec) * np.cos(ha))
            q_deg = np.degrees(q_rad)

            # Angolo di Posizione (P), Latitudine (B0) e Longitudine Centrale di Carrington (L0)
            P_deg = sun.P(obs_time).to(u.deg).value
            B0_deg = sun.B0(obs_time).to(u.deg).value
            L0_deg = sun.L0(obs_time).to(u.deg).value

            # Numero di Rotazione di Carrington
            cr_num = sun.carrington_rotation_number(obs_time)

            total_roll = q_deg - P_deg

            self.results_var.set(
                f"Computed values:\nq = {q_deg:.2f}°\nP = {P_deg:.2f}°\n"
                f"B0 = {B0_deg:.2f}°\nL0 = {L0_deg:.2f}°\n"
                f"Rot. (q-P) = {total_roll:.2f}°\nCarrington = {int(cr_num)} ({cr_num:.2f})"
            )

            self.B0_deg = B0_deg
            self.L0_deg = L0_deg
            self.total_roll = total_roll

            self.draw_grid()

        except Exception as e:
            messagebox.showerror("Error", f"Check the data you entered. Details: {e}")

    def update_grid(self, val=None):
        if self.image_array is not None and hasattr(self, 'total_roll'):
            was_auto = self.auto_preview_active
            self.draw_grid()
            if was_auto:
                self.auto_preview_active = True
                self.run_auto_detection_preview()

    def apply_view_limits(self):
        if self.image_array is None:
            return
        h, w = self.image_array.shape[:2]
        zoom_factor = float(self.view_zoom_slider.get()) / 100.0

        if zoom_factor <= 1.01:
            self.ax.set_xlim(0, w)
            self.ax.set_ylim(h, 0)
        else:
            cx_eff = self.cx + float(self.dx_slider.get())
            cy_eff = self.cy + float(self.dy_slider.get())
            half_span = (self.R * 2.6) / zoom_factor

            self.ax.set_xlim(cx_eff - half_span, cx_eff + half_span)
            self.ax.set_ylim(cy_eff + half_span, cy_eff - half_span)

    def update_view_zoom(self, val=None):
        if self.image_array is not None:
            self.apply_view_limits()
            self.canvas.draw()

    def draw_grid(self):
        self.marker = None
        self.annotation = None
        self.spot_contour = None
        self.auto_artists = []
        self.auto_preview_active = False
        self.last_auto_result = None
        self.ax.clear()
        self.ax.imshow(self.image_array)
        self.ax.axis('off')

        B0 = np.radians(self.B0_deg)
        roll = np.radians(self.total_roll)

        R = float(self.radius_slider.get())
        cx_eff = self.cx + float(self.dx_slider.get())
        cy_eff = self.cy + float(self.dy_slider.get())

        def plot_curve(lat_arr, lon_arr, color, linewidth, alpha):
            x0 = np.cos(lat_arr) * np.sin(lon_arr)
            y0 = np.sin(lat_arr)
            z0 = np.cos(lat_arr) * np.cos(lon_arr)

            x1 = x0
            y1 = y0 * np.cos(B0) - z0 * np.sin(B0)
            z1 = y0 * np.sin(B0) + z0 * np.cos(B0)

            mask = z1 >= 0

            x2 = x1 * np.cos(roll) + y1 * np.sin(roll)
            y2 = -x1 * np.sin(roll) + y1 * np.cos(roll)

            X = cx_eff + R * x2
            Y = cy_eff - R * y2

            X[~mask] = np.nan
            Y[~mask] = np.nan

            self.ax.plot(X, Y, color=color, linewidth=linewidth, alpha=alpha)

        lon_span = np.radians(np.linspace(-90, 90, 200))
        lat_span = np.radians(np.linspace(-90, 90, 200))

        for lat in np.arange(-90, 91, self.step):
            if not np.isclose(lat, 0.0):
                plot_curve(np.radians(lat) * np.ones_like(lon_span), lon_span, 'cyan', 0.8, 0.7)

        for lon in np.arange(-90, 91, self.step):
            if not np.isclose(lon, 0.0):
                plot_curve(lat_span, np.radians(lon) * np.ones_like(lat_span), 'cyan', 0.8, 0.7)

        plot_curve(np.zeros_like(lon_span), lon_span, 'white', 1.2, 0.95)
        plot_curve(lat_span, np.zeros_like(lat_span), 'white', 1.2, 0.95)

        label_radius = R * 1.06
        cardinals = [
            ('N',  0.0,  1.0),
            ('S',  0.0, -1.0),
            ('E', -1.0,  0.0),
            ('W',  1.0,  0.0),
        ]

        for text, x1, y1 in cardinals:
            x2 = x1 * np.cos(roll) + y1 * np.sin(roll)
            y2 = -x1 * np.sin(roll) + y1 * np.cos(roll)

            lx = cx_eff + label_radius * x2
            ly = cy_eff - label_radius * y2

            self.ax.text(lx, ly, text, color='white', fontsize=11, fontweight='bold',
                         ha='center', va='center')

        self.apply_view_limits()
        self.canvas.draw()

    def on_click(self, event):
        if not event.inaxes or not hasattr(self, 'total_roll'):
            return

        # Se l'etichetta manuale esiste già, il secondo clic la elimina
        if self.marker or self.annotation or self.spot_contour:
            self._clear_spot_overlay()
            self.canvas.draw()
            return

        # Se era attivo l'overlay automatico Wolf Z, puliscilo prima della misura manuale
        if self.auto_artists or self.auto_preview_active:
            self._clear_auto_overlay(reset_state=True)

        X, Y = event.xdata, event.ydata
        R = float(self.radius_slider.get())
        cx = self.cx + float(self.dx_slider.get())
        cy = self.cy + float(self.dy_slider.get())

        helio = self.pixel_to_heliographic(X, Y, cx, cy, R)
        if helio is None:
            return
        lat, carr_lon, _ = helio

        thresh_ratio = float(self.threshold_slider.get())
        area_msh, temp_k, mask_spot, (x_min, y_min), min_rel_val = self.measure_sunspot_properties(
            X, Y, cx, cy, R, thresh_ratio
        )

        # Non salva in Sunspot_log.txt se l'area rilevata è nulla
        if area_msh <= 0.0 or mask_spot is None or not np.any(mask_spot):
            self.marker, = self.ax.plot(X, Y, 'r+', markersize=12, mew=2)
            hint = f"Min I/I_phot: {min_rel_val:.3f} (not logged)" if min_rel_val is not None and np.isfinite(min_rel_val) else "No spot below threshold (not logged)"
            self.annotation = self.ax.annotate(
                f"Lat: {lat:.1f}° | Carr. Lon: {carr_lon:.1f}°\nArea: 0.0 MSH\n{hint}",
                (X, Y), xytext=(15, -15),
                textcoords="offset points", color='orange',
                fontsize=9.5, fontweight='bold', backgroundcolor='black'
            )
            self.canvas.draw()
            return

        jd_val = self.obs_time.jd
        spot_id = self.spot_counter

        # Modalità manuale: salva con Wolf_Z = 0
        self.save_spot_measurement(spot_id, jd_val, carr_lon, lat, area_msh, temp_k, wolf_z=0)
        self.spot_counter += 1

        yy, xx = np.mgrid[y_min:y_min + mask_spot.shape[0], x_min:x_min + mask_spot.shape[1]]
        self.spot_contour = self.ax.contour(xx, yy, mask_spot.astype(float), levels=[0.5], colors='lime', linewidths=1.0)

        self.marker, = self.ax.plot(X, Y, 'r+', markersize=12, mew=2)
        temp_str = f"~{temp_k:.0f} K" if temp_k > 0 else "--"
        text = (
            f"#{spot_id} | Lat: {lat:.1f}°\n"
            f"Carr. Lon: {carr_lon:.1f}°\n"
            f"Area: {area_msh:.1f} MSH\n"
            f"Temp: {temp_str}"
        )
        self.annotation = self.ax.annotate(
            text, (X, Y), xytext=(15, -15),
            textcoords="offset points", color='yellow',
            fontsize=10, fontweight='bold', backgroundcolor='black'
        )
        self.canvas.draw()

    def save_image(self):
        if self.image_array is None:
            return
        file_path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG files", "*.png"), ("JPEG files", "*.jpg")])
        if file_path:
            self.fig.savefig(file_path, bbox_inches='tight', pad_inches=0, facecolor='black', dpi=300)
            messagebox.showinfo("Saved", f"Image successfully saved to:\n{file_path}")

    def exit_app(self):
        plt.close('all')
        self.root.quit()
        self.root.destroy()

    def _get_next_spot_id(self):
        """Legge il file di log esistente per continuare la numerazione progressiva."""
        if not os.path.exists(self.data_file):
            return 1
        last_id = 0
        try:
            with open(self.data_file, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if parts and parts[0].isdigit():
                        last_id = max(last_id, int(parts[0]))
        except Exception:
            pass
        return last_id + 1

    def save_spot_measurement(self, spot_id, jd, carr_lon, lat, area_msh, temp_k, wolf_z=0):
        """Appende la misura al file di testo tabellare nella cartella dello script (7 colonne)."""
        file_exists = os.path.exists(self.data_file)
        with open(self.data_file, "a", encoding="utf-8") as f:
            if not file_exists:
                f.write("# N\tJD\t\tLong_Carr(deg)\tLat(deg)\tArea(MSH)\tTemp(K)\tWolf_Z\n")
            f.write(f"{spot_id}\t{jd:.5f}\t{carr_lon:.2f}\t\t{lat:.2f}\t\t{area_msh:.1f}\t\t{temp_k:.0f}\t{int(wolf_z)}\n")

    def plot_butterfly_diagram(self):
        """
        Apre una finestra con 4 pannelli sincronizzati vs JD:
          1. Diagramma a Farfalla di Maunder (Latitudine eliografica)
          2. Numero di Wolf Z (calcolato in modalità automatica)
          3. Area Totale delle macchie (MSH)
          4. Temperatura Media delle macchie pesata sull'area (K)
        """
        if not os.path.exists(self.data_file):
            messagebox.showinfo("No data", "No measurements saved.\nFirst, measure sunspots to record them.")
            return

        jds = []
        lats = []
        area_by_jd = defaultdict(float)
        temps_by_jd = defaultdict(list)
        wolf_by_jd = {}

        try:
            with open(self.data_file, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) >= 4:
                        jd_val = float(parts[1])
                        lat_val = float(parts[3])
                        area_val = float(parts[4]) if len(parts) >= 5 else 0.0
                        temp_val = float(parts[5]) if len(parts) >= 6 else 0.0
                        wolf_val = int(float(parts[6])) if len(parts) >= 7 else 0

                        jd_key = round(jd_val, 5)
                        jds.append(jd_val)
                        lats.append(lat_val)
                        area_by_jd[jd_key] += area_val
                        if temp_val > 0.0:
                            temps_by_jd[jd_key].append((temp_val, area_val))
                        if wolf_val > 0:
                            wolf_by_jd[jd_key] = max(wolf_by_jd.get(jd_key, 0), wolf_val)
        except Exception as e:
            messagebox.showerror("File read error", f"Unable to read the data file:\n{e}")
            return

        if not jds:
            messagebox.showinfo("Empty file", "The log file does not yet contain any valid measurements.")
            return

        sorted_jds = sorted(area_by_jd.keys())
        total_areas = [area_by_jd[k] for k in sorted_jds]

        wolf_jds = sorted(wolf_by_jd.keys())
        wolf_vals = [wolf_by_jd[k] for k in wolf_jds]

        # Calcola la temperatura media pesata sull'area per ciascuna sessione JD
        temp_jds = []
        mean_temps = []
        for k in sorted_jds:
            if k in temps_by_jd and temps_by_jd[k]:
                entries = temps_by_jd[k]
                tot_a = sum(a for _, a in entries)
                if tot_a > 0.0:
                    w_temp = sum(t * a for t, a in entries) / tot_a
                else:
                    w_temp = float(np.mean([t for t, _ in entries]))
                temp_jds.append(k)
                mean_temps.append(w_temp)

        plot_win = tk.Toplevel(self.root)
        plot_win.title("Butterfly Diagram, Wolf Number Z, Total Sunspot Area & Mean Temperature")
        plot_win.geometry("920x920")
        plot_win.protocol("WM_DELETE_WINDOW", lambda: (plt.close(fig), plot_win.destroy()))

        fig, (ax1, ax2, ax3, ax4) = plt.subplots(
            4, 1, figsize=(9.0, 9.0), dpi=100, sharex=True,
            gridspec_kw={'height_ratios': [1.20, 0.85, 0.85, 0.85]}
        )

        # --- PANNELLO 1: DIAGRAMMA A FARFALLA ---
        ax1.scatter(jds, lats, color='darkorange', edgecolors='black', s=42, alpha=0.85, zorder=3, label="Observed Sunspots")
        ax1.axhline(0, color='black', linestyle='-', linewidth=1.2, label="Solar Equator (0°)")
        ax1.axhline(30, color='gray', linestyle='--', linewidth=0.7, alpha=0.6)
        ax1.axhline(-30, color='gray', linestyle='--', linewidth=0.7, alpha=0.6)

        ax1.set_ylim(-50, 50)
        ax1.set_ylabel("Latitude (°)", fontsize=10, fontweight='bold')
        ax1.set_title("Maunder Butterfly Diagram, Wolf Number Z, Total Area & Mean Temp", fontsize=12.5, fontweight='bold', pad=14)
        ax1.grid(True, linestyle=':', alpha=0.6)
        ax1.legend(loc="upper right", fontsize=8.5)
        ax1.set_xlim(min(jds) - 2, max(jds) + 2)

        def jd_to_mpl(jd_val):
            return np.asarray(jd_val) - 2440587.5

        def mpl_to_jd(mpl_val):
            return np.asarray(mpl_val) + 2440587.5

        ax_top = ax1.secondary_xaxis('top', functions=(jd_to_mpl, mpl_to_jd))
        ax_top.set_xlabel("Observation Date (UTC)", fontsize=10, fontweight='bold', labelpad=8)
        ax_top.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
        ax_top.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=8))
        plt.setp(ax_top.get_xticklabels(), rotation=20, ha='left', fontsize=9)

        # --- PANNELLO 2: NUMERO DI WOLF Z ---
        if wolf_jds:
            ax2.plot(wolf_jds, wolf_vals, color='darkviolet', marker='D', linewidth=1.8, markersize=5, zorder=3, label="Wolf Number Z (10G + M)")
            ax2.fill_between(wolf_jds, wolf_vals, color='darkviolet', alpha=0.14)
            ax2.set_ylim(bottom=0, top=max(wolf_vals) * 1.18 if max(wolf_vals) > 0 else 50)
            ax2.legend(loc="upper right", fontsize=8.5)
        else:
            ax2.set_ylim(0, 100)
            ax2.text(
                0.5, 0.5, "No automatic Wolf Number Z measurements logged yet (v1.4+)",
                transform=ax2.transAxes, ha='center', va='center', color='gray', fontsize=9.5
            )
        ax2.set_ylabel("Wolf Z", fontsize=10, fontweight='bold')
        ax2.grid(True, linestyle=':', alpha=0.6)

        # --- PANNELLO 3: AREA TOTALE DELLE MACCHIE (MSH) ---
        ax3.plot(sorted_jds, total_areas, color='crimson', marker='o', linewidth=1.8, markersize=5, zorder=3, label="Total Sunspot Area (MSH)")
        ax3.fill_between(sorted_jds, total_areas, color='crimson', alpha=0.15)
        ax3.set_ylim(bottom=0, top=max(total_areas) * 1.15 if max(total_areas) > 0 else 100)
        ax3.set_ylabel("Total Area (MSH)", fontsize=10, fontweight='bold')
        ax3.grid(True, linestyle=':', alpha=0.6)
        ax3.legend(loc="upper right", fontsize=8.5)

        # --- PANNELLO 4: TEMPERATURA MEDIA DELLE MACCHIE (K) ---
        ax4.axhline(5777, color='goldenrod', linestyle='--', linewidth=1.1, label="Quiet Photosphere (5777 K)")
        if temp_jds:
            ax4.plot(temp_jds, mean_temps, color='royalblue', marker='s', linewidth=1.8, markersize=5, zorder=3, label="Area-Weighted Mean Spot Temp (K)")
            t_min = min(3500, min(mean_temps) - 200)
            ax4.set_ylim(t_min, 6000)
        else:
            ax4.set_ylim(3500, 6000)
            ax4.text(
                0.5, 0.45, "No temperature measurements logged yet (v1.2+)",
                transform=ax4.transAxes, ha='center', va='center', color='gray', fontsize=9.5
            )
        ax4.set_xlabel("Julian Day (JD)", fontsize=11, fontweight='bold')
        ax4.set_ylabel("Mean Temp (K)", fontsize=10, fontweight='bold')
        ax4.grid(True, linestyle=':', alpha=0.6)
        ax4.ticklabel_format(useOffset=False, style='plain', axis='x')
        ax4.legend(loc="lower right", fontsize=8.5)

        fig.tight_layout()

        def save_butterfly_plot():
            file_path = filedialog.asksaveasfilename(
                parent=plot_win,
                defaultextension=".png",
                initialfile="Butterfly_WolfZ_Area_Temp_Diagram.png",
                filetypes=[
                    ("PNG image (high resolution)", "*.png"),
                    ("JPEG image", "*.jpg"),
                    ("PDF document", "*.pdf")
                ]
            )
            if file_path:
                fig.savefig(file_path, dpi=300, bbox_inches="tight")
                messagebox.showinfo("Saved", f"Diagram successfully saved in:\n{file_path}", parent=plot_win)

        btn_frame = tk.Frame(plot_win, pady=8)
        btn_frame.pack(side=tk.BOTTOM, fill=tk.X)

        tk.Button(
            btn_frame,
            text="Save Diagram",
            command=save_butterfly_plot,
            bg="orange",
            font=("Arial", 10, "bold"),
            padx=15,
            pady=4
        ).pack()

        canvas = FigureCanvasTkAgg(fig, master=plot_win)
        canvas.draw()
        canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)


if __name__ == "__main__":
    if sys.platform.startswith("win"):
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("VirgilObservatory.SeestarHelioGrid.1.4.1")
        except Exception:
            pass
    root = tk.Tk()
    app = SolarGridApp(root)
    root.mainloop()