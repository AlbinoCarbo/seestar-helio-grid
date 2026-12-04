"""
===============================================================================
PROJECT NAME:      seestar-helio-grid
AUTHOR:      ......Albino Carbognani/Virgil Observatory (IAU M60)
DATE:        ......December 2, 2026
VERSION:    .......1.2
===============================================================================

ENGLISH VERSION
PROGRAM DESCRIPTION:
This software provides an interactive graphical user interface (GUI) designed to
overlay a heliographic coordinate grid (Stonyhurst/Carrington) onto full-disk
solar images captured with telescopes in an alt-azimuth mount configuration
(specifically optimized for JPG files produced by the ZWO Seestar S50 Pro). It
enables sub-pixel solar limb detection, geometric grid calibration, direct
astrometric determination of sunspot heliographic coordinates, automatic
de-projected sunspot area measurement (in MSH), effective temperature estimation
via the Stefan-Boltzmann law, historical logging of observations, and the
generation of the Maunder Butterfly Diagram alongside Total Sunspot Area and
Mean Sunspot Temperature time series.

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
   sensitivity ("Spot Threshold").
4. Heliographic Grid and Cardinal Orientation: Highlights the solar Equator
   (0°) and Central Meridian (0°) in white, plots secondary parallels and
   meridians in cyan, and dynamically positions cardinal labels (N, S, E, W)
   along the rotated axes at the edge of the disk.
5. Heliographic Coordinates, Area De-Projection, Effective Temperature & Logging:
   Upon clicking a sunspot, computes and displays its sequential ID (#N),
   heliographic latitude (B), absolute Carrington heliographic longitude (L),
   true de-projected area in Millionths of Solar Hemisphere (MSH), and mean
   effective temperature (in Kelvin, calibrated against the quiet photosphere
   at 5777 K), while overlaying the segmented spot contour. Automatically
   appends each measurement (N, JD, Long_Carr, Lat, Area_MSH, Temp_K) to the
   tab-delimited log file `Sunspot_log.txt` in the script's directory
   (backward-compatible with 4- and 5-column logs; a second click clears the
   visual overlays without altering the log).
6. Butterfly Diagram, Total Area, Mean Temperature & Export: Includes a
   dedicated module ("Plot (Butterfly, Area & Temp)") that reads the
   observation log and generates a synchronized three-panel figure showing the
   Maunder Butterfly Diagram (heliographic latitude vs. Julian Date JD, with a
   synchronized top axis displaying UTC calendar dates), the Total Sunspot Area
   (MSH) summed per observation epoch, and the area-weighted Mean Sunspot
   Temperature (K) over time, exportable at high resolution (PNG, JPG, PDF)
   alongside the processed solar image.

ASTRONOMICAL AND GEOMETRIC ALGORITHM DESCRIPTION:
To accurately project the three-dimensional solar sphere onto the 2D sensor
plane captured in alt-azimuth mode, the algorithm performs the following steps:

1. Solar Ephemerides and Orientation:
   - Uses the `astropy` and `sunpy` libraries to compute the geocentric position
     of the Sun and the Julian Date (JD) at the UTC epoch of observation.
   - Derives the position angle of the solar rotation axis (P, measured eastward
     from Celestial North), the heliographic latitude of the visible disk
     center (B0), and the Carrington heliographic longitude of the central
     meridian (L0).
   - Computes the synodic Carrington rotation number via
     `sunpy.coordinates.sun.carrington_rotation_number`.

2. Alt-Azimuth Correction (Parallactic Angle):
   - In an alt-azimuth exposure, the vertical axis of the image points toward
     the local Zenith rather than the North Celestial Pole.
   - Computes the Local Sidereal Time (LST) and Hour Angle (HA) of the Sun
     based on the observer's geographic coordinates (Lat, Lon).
   - Determines the parallactic angle (q) using Meeus's trigonometric formula,
     which quantifies the angle between the celestial meridian and the vertical
     circle passing through the Zenith.
   - The total rotation angle applied to the grid relative to the sensor's
     vertical axis is given by the difference (q - P).

3. 3D -> 2D Orthographic Projection (Grid Rendering):
   - Generates points along heliographic meridians and parallels in unit
     Cartesian coordinates (x0, y0, z0), with the Z-axis pointing toward the
     observer.
   - Applies a first rotation matrix around the X-axis by angle B0 to simulate
     the axial tilt of the Sun.
   - Filters out and masks points belonging to the far hemisphere (z1 < 0).
   - Applies a second rotation matrix in the XY plane by angle (q - P), scales
     the result by the radius R in pixels, and translates the origin to the
     detected center (cx, cy).

4. 2D -> 3D Inverse Transformation, Carrington Coordinates, True Area, and
   Effective Temperature (Click Readout):
   - Normalizes the clicked pixel coordinates (X, Y) relative to the center and
     radius of the calibrated grid, verifying that the point lies within the
     solar disk (r <= 1).
   - Reconstructs depth on the unit sphere: z2 = sqrt(1 - x2^2 - y2^2).
   - Applies the inverse rotation matrices for -(q - P) and -B0 in reverse
     order, converting the resulting Cartesian vector back into heliographic
     latitude (B) and Central Meridian Distance (CMD) via inverse trigonometric
     functions.
   - Computes the true Carrington heliographic longitude in the solar rotating
     frame: L = (L0 + CMD) mod 360°.
   - Segments the clicked sunspot within a local ROI using a threshold relative
     to the local quiet-photosphere intensity (85th percentile, immune to
     limb darkening) and 8-connected flood-fill, then integrates the
     foreshortening-corrected pixel area in Millionths of Solar Hemisphere
     (MSH): Area_MSH = [10^6 / (2 * pi * R^2)] * sum(1 / mu_i), where
     mu_i = sqrt(1 - r_i^2) (clamped at mu_i >= 0.1 near the extreme limb).
   - Linearizes pixel intensities assuming standard sRGB gamma compression
     (E ~ (I / 255)^2.2) and computes the mean radiant flux of the segmented
     sunspot (<E_m>) relative to the surrounding quiet photosphere (<E_f>)
     inside the local ROI. Applies the Stefan-Boltzmann law (E = sigma * T^4)
     with T_f = 5777 K to estimate the mean effective sunspot temperature
     (umbra + penumbra average): T_m = 5777 * (<E_m> / <E_f>)^(1/4).

REQUIRED DEPENDENCIES:
- Python 3.x
- numpy, matplotlib, pillow (PIL), astropy, sunpy, tkinter

===============================================================================
ITALIAN VERSION
DESCRIZIONE DEL PROGRAMMA:
Questo software fornisce un'interfaccia grafica interattiva (GUI) progettata per
sovrapporre un reticolo di coordinate eliografiche (Stonyhurst/Carrington) ad
immagini a disco intero del Sole riprese con telescopi in configurazione
altazimutale (nello specifico ottimizzato per i file JPG prodotti dal ZWO
Seestar S50 Pro). Consente il rilevamento sub-pixel del lembo solare, la
calibrazione geometrica del reticolo, la determinazione astrometrica diretta
delle coordinate eliografiche delle macchie solari, la misura automatica
dell'area reale de-proiettata delle macchie (in MSH), la stima della
temperatura effettiva media tramite la legge di Stefan-Boltzmann, la
registrazione storica delle osservazioni e la generazione del Diagramma a
Farfalla di Maunder insieme alle serie temporali dell'Area Totale e della
Temperatura Media delle macchie.

FUNZIONALITÀ PRINCIPALI:
1. Caricamento e Rilevamento Sub-Pixel del Lembo: Importa immagini JPG/PNG,
   esclude automaticamente la fascia inferiore del watermark Seestar e
   identifica il bordo reale del disco solare tramite analisi del gradiente
   radiale di intensità (immune all'oscuramento al bordo / limb darkening) e
   fit algebrico della circonferenza ai minimi quadrati (metodo di Kasa) con
   reiezione iterativa degli outlier.
2. Gestione Multi-Livello dei Metadati UTC: Estrae automaticamente data e ora
   di osservazione scansionando in sequenza i tag EXIF standard, il sotto-blocco
   ExifIFD (0x8769), i metadati raw/XMP dell'intestazione JPG e l'eventuale
   timestamp nel nome del file; in caso di assenza, imposta l'ora UTC corrente
   del sistema consentendo l'inserimento o la modifica manuale.
3. Inquadratura (Zoom Vista) e Calibrazione Interattiva: Include un controllo
   di zoom visivo (100%-300%) centrato sul disco solare per agevolare
   l'ispezione delle macchie e la puntatura, oltre a slider dedicati per
   regolare finemente raggio (R), traslazione (dX, dY) e sensibilità di
   segmentazione delle macchie ("Spot Threshold").
4. Griglia Eliografica e Orientamento Cardinale: Evidenzia in bianco l'Equatore
   solare (0°) e il Meridiano Centrale (0°), traccia i paralleli e meridiani
   secondari in ciano e posiziona dinamicamente le etichette cardinali (N, S,
   E, W) lungo gli assi ruotati al bordo del disco.
5. Coordinate Eliografiche, De-Proiezione Area, Temperatura Effettiva e
   Logging: Al clic su una macchia solare, calcola e visualizza il numero
   progressivo (#N), la latitudine eliografica (B), la longitudine eliografica
   assoluta di Carrington (L), l'area reale de-proiettata in milionesimi di
   emisfero solare (MSH) e la temperatura effettiva media (in Kelvin,
   calibrata rispetto alla fotosfera quieta a 5777 K), sovrapponendo il
   contorno della macchia segmentata. Salva automaticamente ogni misura
   (N, JD, Long_Carr, Lat, Area_MSH, Temp_K) nel file di log tabellare
   `Sunspot_log.txt` nella cartella dello script (compatibile con i log a 4 e
   5 colonne; un secondo clic rimuove gli overlay visivi senza alterare il log).
6. Diagramma a Farfalla, Area Totale, Temperatura Media ed Esportazione:
   Include un modulo dedicato ("Plot (Butterfly, Area & Temp)") che legge lo
   storico delle osservazioni e genera una figura sincronizzata a tre pannelli
   con il Diagramma a Farfalla (Latitudine eliografica in funzione del Giorno
   Giuliano JD, con asse superiore sincronizzato alle date di calendario UTC),
   l'Area Totale delle macchie (MSH) sommata per epoca di osservazione e la
   Temperatura Media delle macchie pesata sull'area (K) nel tempo, salvabile
   ad alta risoluzione (PNG, JPG, PDF) insieme all'immagine solare elaborata.

DESCRIZIONE DELL'ALGORITMO ASTRONOMICO E GEOMETRICO:
Per proiettare correttamente la sfera solare tridimensionale sul piano 2D del
sensore ripreso in modalità altazimutale, l'algoritmo esegue i seguenti passaggi:

1. Effemeridi e Orientamento Solare:
   - Utilizza le librerie `astropy` e `sunpy` per calcolare la posizione
     geocentrica del Sole e il Giorno Giuliano (JD) all'epoca UTC di osservazione.
   - Ricava l'angolo di posizione dell'asse di rotazione solare (P, misurato
     dal Nord Celeste verso Est), la latitudine eliografica del centro del
     disco visibile (B0) e la longitudine eliografica del meridiano centrale
     di Carrington (L0).
   - Calcola il numero della rotazione sinodica di Carrington tramite
     `sunpy.coordinates.sun.carrington_rotation_number`.

2. Correzione Altazimutale (Angolo Parallattico):
   - In una ripresa altazimutale, l'asse verticale dell'immagine punta verso lo
     Zenit locale anziché verso il Polo Nord Celeste.
   - Calcola il Tempo Siderale Locale (LST) e l'Angolo Orario (HA) del Sole
     in base alle coordinate geografiche (Lat, Lon) dell'osservatore.
   - Determina l'angolo parallattico (q) tramite la formula trigonometrica di
     Meeus, che quantifica l'angolo tra il meridiano celeste e il cerchio
     verticale passante per lo Zenit.
   - La rotazione complessiva da applicare al reticolo rispetto alla verticale
     del sensore è data dalla differenza (q - P).

3. Proiezione Ortografica 3D -> 2D (Disegno del Reticolo):
   - Genera i punti di meridiani e paralleli eliografici in coordinate
     cartesiane unitarie (x0, y0, z0), con l'asse Z rivolto verso l'osservatore.
   - Applica una prima matrice di rotazione attorno all'asse X dell'angolo B0
     per simulare l'inclinazione assiale del Sole.
   - Filtra ed esclude i punti appartenenti all'emisfero posteriore (z1 < 0).
   - Applica una seconda matrice di rotazione nel piano XY dell'angolo (q - P)
     e scala il risultato per il raggio R in pixel, traslando l'origine sul
     centro rilevato (cx, cy).

4. Trasformazione Inversa 2D -> 3D, Coordinate di Carrington, Area Reale e
   Temperatura Effettiva (Clic):
   - Normalizza le coordinate pixel (X, Y) del clic rispetto al centro e al
     raggio del reticolo calibrato, verificando l'appartenenza al disco (r <= 1).
   - Ricostruisce la profondità sulla sfera unitaria: z2 = sqrt(1 - x2^2 - y2^2).
   - Applica in ordine inverso le matrici di rotazione per -(q - P) e -B0,
     riconvertendo il vettore cartesiano risultante in latitudine eliografica (B)
     e distanza dal meridiano centrale (CMD) tramite funzioni trigonometriche
     inverse.
   - Calcola infine la longitudine eliografica vera di Carrington nel sistema
     rotante solare: L = (L0 + CMD) mod 360°.
   - Segmenta la macchia cliccata in una finestra locale (ROI) tramite una
     soglia relativa all'intensità della fotosfera quieta locale (85° percentile,
     immune al limb darkening) e flood-fill 8-connesso, integrando poi l'area
     dei pixel corretta per l'accorciamento prospettico in milionesimi di
     emisfero solare (MSH): Area_MSH = [10^6 / (2 * pi * R^2)] * sum(1 / mu_i),
     dove mu_i = sqrt(1 - r_i^2) (limitato a mu_i >= 0.1 vicino al lembo estremo).
   - Linearizza le intensità dei pixel assumendo una curva gamma sRGB standard
     (E ~ (I / 255)^2.2) e calcola il flusso radiante medio della macchia
     segmentata (<E_m>) rispetto alla fotosfera quieta circostante (<E_f>)
     nella ROI locale. Applica la legge di Stefan-Boltzmann (E = sigma * T^4)
     con T_f = 5777 K per stimare la temperatura effettiva media della macchia
     (media tra ombra e penombra): T_m = 5777 * (<E_m> / <E_f>)^(1/4).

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
        self.root.title("Heliographic Grid for Seestar S50 Pro (v1.2)")
        self.root.protocol("WM_DELETE_WINDOW", self.exit_app)
        self.root.geometry("1200x880")
        self.root.minsize(1000, 780)

        self.image = None
        self.image_array = None
        self.gray_image = None
        self.cx = 0
        self.cy = 0
        self.R = 100

        # Variabili per l'etichetta e il contorno interattivo
        self.marker = None
        self.annotation = None
        self.spot_contour = None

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
        control_frame = tk.Frame(self.root, width=320, padx=10, pady=5)
        control_frame.pack(side=tk.LEFT, fill=tk.Y)

        # Pulsante Exit fissato in fondo al pannello sinistro
        tk.Button(
            control_frame,
            text="Exit",
            command=self.exit_app,
            bg="#ffcccc",
            font=("Arial", 10, "bold")
        ).pack(side=tk.BOTTOM, fill=tk.X, pady=(6, 2))

        tk.Button(control_frame, text="1. Upload JPG Image", command=self.load_image, bg="lightblue").pack(fill=tk.X, pady=4)

        tk.Label(control_frame, text="Date and Time (UTC) [YYYY-MM-DD HH:MM:SS]:").pack(anchor=tk.W)
        self.time_entry = tk.Entry(control_frame)
        self.time_entry.pack(fill=tk.X, pady=(0, 4))

        tk.Label(control_frame, text="Observer's Latitude (e.g. 44.0 for Italy):").pack(anchor=tk.W)
        self.lat_entry = tk.Entry(control_frame)
        self.lat_entry.insert(0, "44.15")
        self.lat_entry.pack(fill=tk.X, pady=(0, 4))

        tk.Label(control_frame, text="Observer Longitude (e.g. 11.0):").pack(anchor=tk.W)
        self.lon_entry = tk.Entry(control_frame)
        self.lon_entry.insert(0, "11.32")
        self.lon_entry.pack(fill=tk.X, pady=(0, 4))

        tk.Label(control_frame, text="Grid spacing (degrees):").pack(anchor=tk.W)
        self.step_entry = tk.Entry(control_frame)
        self.step_entry.insert(0, "15")
        self.step_entry.pack(fill=tk.X, pady=(0, 6))

        self.view_zoom_slider = tk.Scale(
            control_frame, label="Zoom View (Frame %)", from_=100, to=300,
            orient=tk.HORIZONTAL, command=self.update_view_zoom
        )
        self.view_zoom_slider.set(100)
        self.view_zoom_slider.pack(fill=tk.X)

        tk.Button(control_frame, text="2. Calculate and Draw Grid", command=self.calculate_and_draw, bg="lightgreen").pack(fill=tk.X, pady=6)

        # Area risultati calcolati
        self.results_var = tk.StringVar()
        self.results_var.set("Computed values:\nq = --\nP = --\nB0 = --\nL0 = --\nRot = --\nCarrington = --")
        tk.Label(control_frame, textvariable=self.results_var, justify=tk.LEFT, fg="blue").pack(anchor=tk.W, pady=3)

        # Slider per Raggio, Traslazione e Soglia Area Macchie
        tk.Label(control_frame, text="Adjust Size, Position & Spot Threshold:", font=("Arial", 9, "bold")).pack(anchor=tk.W, pady=(4, 0))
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
            control_frame, label="Spot Threshold (Area & Temp)", from_=0.50, to=0.95,
            resolution=0.01, orient=tk.HORIZONTAL
        )
        self.threshold_slider.set(0.85)
        self.threshold_slider.pack(fill=tk.X)

        tk.Button(control_frame, text="3. Save Image", command=self.save_image, bg="orange").pack(fill=tk.X, pady=8)
        tk.Label(
            control_frame,
            text="💡 Click on a sunspot to measure coords,\narea (MSH) & temp (K). Click again to clear.",
            fg="gray", justify=tk.LEFT
        ).pack(anchor=tk.W)

        tk.Button(
            control_frame, text="Plot (Butterfly, Area & Temp)",
            command=self.plot_butterfly_diagram, bg="#d8bfd8"
        ).pack(fill=tk.X, pady=5)

        # Pannello destro per il grafico Matplotlib
        self.fig, self.ax = plt.subplots(figsize=(8, 8))
        self.fig.patch.set_facecolor('black')
        self.ax.set_facecolor('black')
        self.ax.axis('off')

        self.canvas = FigureCanvasTkAgg(self.fig, master=self.root)
        self.canvas.get_tk_widget().pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

        # Associazione dell'evento Clic del mouse
        self.canvas.mpl_connect('button_press_event', self.on_click)

    def _clear_spot_overlay(self):
        """Rimuove marcatore, etichetta e contorno della macchia selezionata."""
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

            # Interpolazione bilineare rapida sui pixel dell'immagine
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

            # Gradiente di intensità (il lembo è il punto di massima discesa, min(dI/dr))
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

    def measure_sunspot_properties(self, X, Y, cx, cy, R, threshold_ratio):
        """
        Segmenta la macchia solare attorno al clic (X, Y) tramite soglia locale
        relativa alla fotosfera quieta (immune al limb darkening) e flood-fill
        8-connesso. Calcola:
          1) Area reale de-proiettata in MSH (Millionths of Solar Hemisphere).
          2) Temperatura effettiva media (in K) tramite legge di Stefan-Boltzmann
             con linearizzazione sRGB (gamma = 2.2) e Tf = 5777 K.
        """
        if self.gray_image is None:
            return 0.0, 0.0, None, (0, 0)

        h, w = self.gray_image.shape
        x_click = int(round(X))
        y_click = int(round(Y))

        # Finestra locale proporzionale al raggio solare
        win = max(25, int(R * 0.08))
        x_min = max(0, x_click - win)
        x_max = min(w - 1, x_click + win)
        y_min = max(0, y_click - win)
        y_max = min(h - 1, y_click + win)

        roi = self.gray_image[y_min:y_max + 1, x_min:x_max + 1]
        yy, xx = np.mgrid[y_min:y_max + 1, x_min:x_max + 1]

        # Maschera dei pixel strettamente interni al disco solare
        r2_norm = ((xx - cx) / R)**2 + ((yy - cy) / R)**2
        inside_disk = r2_norm <= 0.99**2
        if not np.any(inside_disk):
            return 0.0, 0.0, None, (x_min, y_min)

        # Fotosfera quieta locale (85° percentile dei pixel sul disco nella ROI)
        i_phot = np.percentile(roi[inside_disk], 85)
        thresh = i_phot * threshold_ratio

        # Cerca il pixel più scuro entro 4 pixel dal clic come seme iniziale
        sx_rel = x_click - x_min
        sy_rel = y_click - y_min
        sr = 4
        sy0 = max(0, sy_rel - sr)
        sy1 = min(roi.shape[0], sy_rel + sr + 1)
        sx0 = max(0, sx_rel - sr)
        sx1 = min(roi.shape[1], sx_rel + sr + 1)

        sub = roi[sy0:sy1, sx0:sx1]
        min_idx = np.unravel_index(np.argmin(sub), sub.shape)
        seed_y = sy0 + min_idx[0]
        seed_x = sx0 + min_idx[1]

        if roi[seed_y, seed_x] >= thresh or not inside_disk[seed_y, seed_x]:
            return 0.0, 0.0, None, (x_min, y_min)

        # Flood-fill 8-connesso nella ROI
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
                    if not mask_spot[ny, nx] and inside_disk[ny, nx] and roi[ny, nx] < thresh:
                        mask_spot[ny, nx] = True
                        queue.append((ny, nx))

        # 1. Calcolo area de-proiettata in MSH:
        r2_spot = r2_norm[mask_spot]
        mu = np.maximum(0.1, np.sqrt(np.maximum(0.0, 1.0 - r2_spot)))
        area_msh = (1e6 / (2.0 * np.pi * (R**2))) * np.sum(1.0 / mu)

        # 2. Calcolo temperatura effettiva media (legge di Stefan-Boltzmann):
        # Linearizzazione gamma (sRGB gamma ~ 2.2) per stimare il flusso radiante relativo
        max_val = 255.0 if np.max(self.gray_image) <= 255.0 else float(np.max(self.gray_image))
        flux_roi = np.power(np.clip(roi / max_val, 0.0, 1.0), 2.2)

        # Fotosfera quieta circostante (pixel sul disco sopra la soglia delle macchie)
        quiet_mask = inside_disk & (roi >= thresh)
        if np.any(quiet_mask):
            e_phot = float(np.mean(flux_roi[quiet_mask]))
        else:
            e_phot = float(np.power(np.clip(i_phot / max_val, 0.0, 1.0), 2.2))

        e_spot = float(np.mean(flux_roi[mask_spot]))
        t_phot = 5777.0
        temp_k = t_phot * ((e_spot / e_phot) ** 0.25) if e_phot > 0.0 else 0.0

        return float(area_msh), float(temp_k), mask_spot, (x_min, y_min)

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
            self.draw_grid()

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

        # Se l'etichetta esiste già, il secondo clic la elimina
        if self.marker or self.annotation or self.spot_contour:
            self._clear_spot_overlay()
            self.canvas.draw()
            return

        X, Y = event.xdata, event.ydata
        R = float(self.radius_slider.get())
        cx = self.cx + float(self.dx_slider.get())
        cy = self.cy + float(self.dy_slider.get())

        # Normalizzazione
        x2 = (X - cx) / R
        y2 = -(Y - cy) / R

        if x2**2 + y2**2 > 1:
            return

        z2 = np.sqrt(1 - x2**2 - y2**2)

        roll = np.radians(self.total_roll)
        B0 = np.radians(self.B0_deg)

        # Inversa della rotazione (roll)
        x1 = x2 * np.cos(roll) - y2 * np.sin(roll)
        y1 = x2 * np.sin(roll) + y2 * np.cos(roll)
        z1 = z2

        # Inversa dell'inclinazione (B0)
        x0 = x1
        y0 = y1 * np.cos(B0) + z1 * np.sin(B0)
        z0 = -y1 * np.sin(B0) + z1 * np.cos(B0)

        lat = np.degrees(np.arcsin(y0))
        lon = np.degrees(np.arctan2(x0, z0))
        carr_lon = (self.L0_deg + lon) % 360.0

        # Misura automatica dell'area reale (MSH) e temperatura effettiva (K)
        thresh_ratio = float(self.threshold_slider.get())
        area_msh, temp_k, mask_spot, (x_min, y_min) = self.measure_sunspot_properties(X, Y, cx, cy, R, thresh_ratio)

        jd_val = self.obs_time.jd
        spot_id = self.spot_counter

        # Salva automaticamente la misura (inclusa Area MSH e Temp K) nel file di log
        self.save_spot_measurement(spot_id, jd_val, carr_lon, lat, area_msh, temp_k)
        self.spot_counter += 1

        # Disegna il contorno verde della macchia segmentata
        if mask_spot is not None and np.any(mask_spot):
            yy, xx = np.mgrid[y_min:y_min + mask_spot.shape[0], x_min:x_min + mask_spot.shape[1]]
            self.spot_contour = self.ax.contour(xx, yy, mask_spot.astype(float), levels=[0.5], colors='lime', linewidths=1.0)

        # Disegna il puntatore e il testo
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

    def save_spot_measurement(self, spot_id, jd, carr_lon, lat, area_msh, temp_k):
        """Appende la misura al file di testo tabellare nella cartella dello script."""
        file_exists = os.path.exists(self.data_file)
        with open(self.data_file, "a", encoding="utf-8") as f:
            if not file_exists:
                f.write("# N\tJD\t\tLong_Carr(deg)\tLat(deg)\tArea(MSH)\tTemp(K)\n")
            f.write(f"{spot_id}\t{jd:.5f}\t{carr_lon:.2f}\t\t{lat:.2f}\t\t{area_msh:.1f}\t\t{temp_k:.0f}\n")

    def plot_butterfly_diagram(self):
        """Apre una finestra con Diagramma a Farfalla, Area Totale e Temperatura Media vs JD."""
        if not os.path.exists(self.data_file):
            messagebox.showinfo("No data", "No measurements saved.\nFirst, click on the sunspots to record them.")
            return

        jds = []
        lats = []
        area_by_jd = defaultdict(float)
        temps_by_jd = defaultdict(list)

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

                        jd_key = round(jd_val, 5)
                        jds.append(jd_val)
                        lats.append(lat_val)
                        area_by_jd[jd_key] += area_val
                        if temp_val > 0.0:
                            temps_by_jd[jd_key].append((temp_val, area_val))
        except Exception as e:
            messagebox.showerror("File read error", f"Unable to read the data file:\n{e}")
            return

        if not jds:
            messagebox.showinfo("Empty file", "The log file does not yet contain any valid measurements.")
            return

        sorted_jds = sorted(area_by_jd.keys())
        total_areas = [area_by_jd[k] for k in sorted_jds]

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

        # Finestra separata con tre pannelli sincronizzati
        plot_win = tk.Toplevel(self.root)
        plot_win.title("Butterfly Diagram, Total Sunspot Area & Mean Temperature")
        plot_win.geometry("900x840")
        plot_win.protocol("WM_DELETE_WINDOW", lambda: (plt.close(fig), plot_win.destroy()))

        fig, (ax1, ax2, ax3) = plt.subplots(
            3, 1, figsize=(8.8, 8.2), dpi=100, sharex=True,
            gridspec_kw={'height_ratios': [1.25, 0.95, 0.95]}
        )

        # --- PANNELLO 1 (ALTO): DIAGRAMMA A FARFALLA ---
        ax1.scatter(jds, lats, color='darkorange', edgecolors='black', s=45, alpha=0.85, zorder=3, label="Observed Sunspots")
        ax1.axhline(0, color='black', linestyle='-', linewidth=1.2, label="Solar Equator (0°)")
        ax1.axhline(30, color='gray', linestyle='--', linewidth=0.7, alpha=0.6)
        ax1.axhline(-30, color='gray', linestyle='--', linewidth=0.7, alpha=0.6)

        ax1.set_ylim(-50, 50)
        ax1.set_ylabel("Heliographic Latitude (°)", fontsize=10, fontweight='bold')
        ax1.set_title("Maunder Butterfly Diagram, Total Area & Mean Temperature", fontsize=13, fontweight='bold', pad=14)
        ax1.grid(True, linestyle=':', alpha=0.6)
        ax1.legend(loc="upper right", fontsize=9)
        ax1.set_xlim(min(jds) - 2, max(jds) + 2)

        # Asse superiore: date di calendario UTC sincronizzate con JD
        def jd_to_mpl(jd_val):
            return np.asarray(jd_val) - 2440587.5

        def mpl_to_jd(mpl_val):
            return np.asarray(mpl_val) + 2440587.5

        ax_top = ax1.secondary_xaxis('top', functions=(jd_to_mpl, mpl_to_jd))
        ax_top.set_xlabel("Observation Date (UTC)", fontsize=10, fontweight='bold', labelpad=8)
        ax_top.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
        ax_top.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=8))
        plt.setp(ax_top.get_xticklabels(), rotation=20, ha='left', fontsize=9)

        # --- PANNELLO 2 (CENTRO): AREA TOTALE DELLE MACCHIE (MSH) ---
        ax2.plot(sorted_jds, total_areas, color='crimson', marker='o', linewidth=1.8, markersize=5, zorder=3, label="Total Sunspot Area (MSH)")
        ax2.fill_between(sorted_jds, total_areas, color='crimson', alpha=0.15)
        ax2.set_ylim(bottom=0, top=max(total_areas) * 1.15 if max(total_areas) > 0 else 100)
        ax2.set_ylabel("Total Area (MSH)", fontsize=10, fontweight='bold')
        ax2.grid(True, linestyle=':', alpha=0.6)
        ax2.legend(loc="upper right", fontsize=9)

        # --- PANNELLO 3 (BASSO): TEMPERATURA MEDIA DELLE MACCHIE (K) ---
        ax3.axhline(5777, color='goldenrod', linestyle='--', linewidth=1.1, label="Quiet Photosphere (5777 K)")
        if temp_jds:
            ax3.plot(temp_jds, mean_temps, color='royalblue', marker='s', linewidth=1.8, markersize=5, zorder=3, label="Area-Weighted Mean Spot Temp (K)")
            t_min = min(3500, min(mean_temps) - 200)
            ax3.set_ylim(t_min, 6000)
        else:
            ax3.set_ylim(3500, 6000)
            ax3.text(
                0.5, 0.45, "No temperature measurements logged yet (v1.2+)",
                transform=ax3.transAxes, ha='center', va='center', color='gray', fontsize=10
            )
        ax3.set_xlabel("Julian Day (JD)", fontsize=11, fontweight='bold')
        ax3.set_ylabel("Mean Temp (K)", fontsize=10, fontweight='bold')
        ax3.grid(True, linestyle=':', alpha=0.6)
        ax3.ticklabel_format(useOffset=False, style='plain', axis='x')
        ax3.legend(loc="lower right", fontsize=9)

        fig.tight_layout()

        def save_butterfly_plot():
            file_path = filedialog.asksaveasfilename(
                parent=plot_win,
                defaultextension=".png",
                initialfile="Butterfly_Area_Temp_Diagram.png",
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
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("VirgilObservatory.SeestarHelioGrid.1.2")
        except Exception:
            pass
    root = tk.Tk()
    app = SolarGridApp(root)
    root.mainloop()