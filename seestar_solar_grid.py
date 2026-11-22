"""
===============================================================================
PROJECT NAME:      seestar-helio-grid
AUTHOR:      ......Albino Carbognani/Virgil Observatory (IAU M60)
DATE:        ......November 22, 2026
VERSION:    .......1.0
===============================================================================

ENGLISH VERSION
PROGRAM DESCRIPTION:
This software provides an interactive graphical user interface (GUI) designed to
overlay a heliographic coordinate grid (Stonyhurst/Carrington) onto full-disk
solar images captured with telescopes in an alt-azimuth mount configuration
(specifically optimized for JPG files produced by the ZWO Seestar S50 Pro). It
enables sub-pixel solar limb detection, geometric grid calibration, direct
astrometric determination of sunspot heliographic coordinates, historical logging
of observations, and the generation of the Maunder Butterfly Diagram.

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
   radius (R) and translation offsets (dX, dY).
4. Heliographic Grid and Cardinal Orientation: Highlights the solar Equator
   (0°) and Central Meridian (0°) in white, plots secondary parallels and
   meridians in cyan, and dynamically positions cardinal labels (N, S, E, W)
   along the rotated axes at the edge of the disk.
5. Heliographic Measurement and Historical Logging: Upon clicking a sunspot,
   computes and displays its sequential ID (#N), heliographic latitude (B),
   and absolute Carrington heliographic longitude (L), automatically saving
   each measurement (N, JD, Long_Carr, Lat) to the tab-delimited log file
   `macchie_solari_log.txt` in the script's directory (a second click clears
   the visual marker without altering the log).
6. Butterfly Diagram and Export: Includes a dedicated module ("Plot") that
   reads the observation log and generates the Butterfly Diagram (heliographic
   latitude vs. Julian Date JD, with a synchronized top axis displaying UTC
   calendar dates), exportable at high resolution (PNG, JPG, PDF) alongside
   the processed solar image.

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

4. 2D -> 3D Inverse Transformation and Carrington Coordinates (Click Readout):
   - Normalizes the clicked pixel coordinates (X, Y) relative to the center and
     radius of the calibrated grid, verifying that the point lies within the
     solar disk (r <= 1).
   - Reconstructs depth on the unit sphere: z2 = sqrt(1 - x2^2 - y2^2).
   - Applies the inverse rotation matrices for -(q - P) and -B0 in reverse
     order, converting the resulting Cartesian vector back into heliographic
     latitude (B) and Central Meridian Distance (CMD) via inverse trigonometric
     functions.
   - Finally, computes the true Carrington heliographic longitude in the solar
     rotating frame: L = (L0 + CMD) mod 360°.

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
delle coordinate eliografiche delle macchie solari, la registrazione storica 
delle osservazioni e la generazione del Diagramma a Farfalla di Maunder.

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
   regolare finemente raggio (R) e traslazione (dX, dY) del reticolo.
4. Griglia Eliografica e Orientamento Cardinale: Evidenzia in bianco l'Equatore 
   solare (0°) e il Meridiano Centrale (0°), traccia i paralleli e meridiani 
   secondari in ciano e posiziona dinamicamente le etichette cardinali (N, S, 
   E, W) lungo gli assi ruotati al bordo del disco.
5. Misurazione Eliografica e Logging Storico: Al clic su una macchia solare, 
   calcola e visualizza il numero progressivo (#N), la latitudine eliografica 
   (B) e la longitudine eliografica assoluta di Carrington (L), salvando 
   automaticamente ogni misura (N, JD, Long_Carr, Lat) nel file di log 
   tabellare `macchie_solari_log.txt` nella cartella dello script (un secondo 
   clic rimuove il marcatore visivo senza alterare il log).
6. Diagramma a Farfalla ed Esportazione: Include un modulo dedicato ("Plot") 
   che legge lo storico delle osservazioni e genera il Diagramma a Farfalla 
   (Latitudine eliografica in funzione del Giorno Giuliano JD, con asse 
   superiore sincronizzato alle date di calendario UTC), salvabile ad alta 
   risoluzione (PNG, JPG, PDF) insieme all'immagine solare elaborata.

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

4. Trasformazione Inversa 2D -> 3D e Coordinate di Carrington (Clic):
   - Normalizza le coordinate pixel (X, Y) del clic rispetto al centro e al 
     raggio del reticolo calibrato, verificando l'appartenenza al disco (r <= 1).
   - Ricostruisce la profondità sulla sfera unitaria: z2 = sqrt(1 - x2^2 - y2^2).
   - Applica in ordine inverso le matrici di rotazione per -(q - P) e -B0, 
     riconvertendo il vettore cartesiano risultante in latitudine eliografica (B) 
     e distanza dal meridiano centrale (CMD) tramite funzioni trigonometriche 
     inverse.
   - Calcola infine la longitudine eliografica vera di Carrington nel sistema 
     rotante solare: L = (L0 + CMD) mod 360°.

DIPENDENZE RICHIESTE:
- Python 3.x
- numpy, matplotlib, pillow (PIL), astropy, sunpy, tkinter
===============================================================================
"""


import tkinter as tk
from tkinter import filedialog, messagebox
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
import matplotlib.dates as mdates
from PIL import Image, ExifTags
from datetime import datetime
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
from sunpy.coordinates import sun
from datetime import datetime, timezone
import os
import re
from PIL import Image, ExifTags, ImageDraw, ImageFont

class SolarGridApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Heliographic Grid for Seestar S50 Pro")
        self.root.protocol("WM_DELETE_WINDOW", self.exit_app)
        self.root.geometry("1200x880")
        self.root.minsize(1000, 780)
        self.image = None
        self.image_array = None
        self.cx = 0
        self.cy = 0
        self.R = 100
        
        # Variabili per l'etichetta interattiva
        self.marker = None
        self.annotation = None
        
        # File di salvataggio dati nella stessa cartella dello script Python
        script_dir = os.path.dirname(os.path.abspath(__file__))
        self.data_file = os.path.join(script_dir, "Sunspot_log.txt")
        self.spot_counter = self._get_next_spot_id()
        
        self.create_widgets()
        
    def create_widgets(self):
        # Pannello sinistro per i controlli
        control_frame = tk.Frame(self.root, width=320, padx=10, pady=5)
        control_frame.pack(side=tk.LEFT, fill=tk.Y)
        
        # Mette il pulsante Exit in fondo al pannello sinistro così resta sempre visibile
        tk.Button(
            control_frame,
            text="Exit",
            command=self.exit_app,
            bg="#ffcccc",
            font=("Arial", 10, "bold")
        ).pack(side=tk.BOTTOM, fill=tk.X, pady=(6, 2))
        
        tk.Button(control_frame, text="1. Upload JPG Image", command=self.load_image, bg="lightblue").pack(fill=tk.X, pady=5)
        
        tk.Label(control_frame, text="Date and Time (UTC) [YYYY-MM-DD HH:MM:SS]:").pack(anchor=tk.W)
        self.time_entry = tk.Entry(control_frame)
        self.time_entry.pack(fill=tk.X, pady=(0, 5))
        
        tk.Label(control_frame, text="Observer's Latitude (e.g. 44.0 for Italy):").pack(anchor=tk.W)
        self.lat_entry = tk.Entry(control_frame)
        self.lat_entry.insert(0, "44.15")
        self.lat_entry.pack(fill=tk.X, pady=(0, 5))
        
        tk.Label(control_frame, text="Observer Longitude (e.g. 11.0):").pack(anchor=tk.W)
        self.lon_entry = tk.Entry(control_frame)
        self.lon_entry.insert(0, "11.32")
        self.lon_entry.pack(fill=tk.X, pady=(0, 5))
        
        tk.Label(control_frame, text="Grid spacing (degrees):").pack(anchor=tk.W)
        self.step_entry = tk.Entry(control_frame)
        self.step_entry.insert(0, "15")
        self.step_entry.pack(fill=tk.X, pady=(0, 10))
        
        self.view_zoom_slider = tk.Scale(control_frame, label="Zoom View (Frame %)", from_=100, to=300, orient=tk.HORIZONTAL, command=self.update_view_zoom)
        self.view_zoom_slider.set(100)
        self.view_zoom_slider.pack(fill=tk.X)
        
        tk.Button(control_frame, text="2. Calculate and Draw Grid", command=self.calculate_and_draw, bg="lightgreen").pack(fill=tk.X, pady=10)
        
        # Area risultati calcolati
        self.results_var = tk.StringVar()
        self.results_var.set("Valori:\nq = --\nP = --\nB0 = --\nL0 = --\nRot = --\nCarrington = --")
        tk.Label(control_frame, textvariable=self.results_var, justify=tk.LEFT, fg="blue").pack(anchor=tk.W, pady=5)
        
        # Slider per il Raggio (Zoom) e Traslazione
        tk.Label(control_frame, text="Adjust Size and Position:", font=("Arial", 9, "bold")).pack(anchor=tk.W, pady=(5, 0))
        self.radius_slider = tk.Scale(control_frame, label="Zoom (Radius in pixels)", from_=100, to=2000, resolution=0.5, orient=tk.HORIZONTAL, command=self.update_grid)
        self.radius_slider.pack(fill=tk.X)
        
        self.dx_slider = tk.Scale(control_frame, label="Horizontal Translation (X)", from_=-200, to=200, resolution=0.5, orient=tk.HORIZONTAL, command=self.update_grid)
        self.dx_slider.pack(fill=tk.X)
        
        self.dy_slider = tk.Scale(control_frame, label="Vertical Translation (Y)", from_=-200, to=200, resolution=0.5, orient=tk.HORIZONTAL, command=self.update_grid)
        self.dy_slider.pack(fill=tk.X)
        
        tk.Button(control_frame, text="3. Save Image", command=self.save_image, bg="orange").pack(fill=tk.X, pady=15)
        tk.Label(control_frame, text="💡 Click on the Sun to read the\ncoordinates. Click again to clear.", fg="gray", justify=tk.LEFT).pack(anchor=tk.W)
        
        tk.Button(control_frame, text="Plot (Butterfly Diagram)", command=self.plot_butterfly_diagram, bg="#d8bfd8").pack(fill=tk.X, pady=5)
        
        #tk.Button(control_frame, text="Exit", command=self.exit_app, bg="#f08080", fg="black").pack(side=tk.BOTTOM, fill=tk.X, pady=10)

        # Pannello destro per il grafico Matplotlib
        self.fig, self.ax = plt.subplots(figsize=(8, 8))
        self.fig.patch.set_facecolor('black')
        self.ax.set_facecolor('black')
        self.ax.axis('off')
        
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.root)
        self.canvas.get_tk_widget().pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
        
        # Associazione dell'evento Clic del mouse
        self.canvas.mpl_connect('button_press_event', self.on_click)
        
    def detect_solar_limb(self, img_array):
        """
        Rileva centro (cx, cy) e raggio (R) del disco solare tramite gradiente 
        radiale di intensità e fit ai minimi quadrati della circonferenza.
        """
        gray = np.mean(img_array, axis=2)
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
        
    def extract_seestar_metadata(self, file_path, img):
        """
        Attempts to extract date/time and coordinates from:
           1. Standard EXIF ​​tags and sub-IFDs (ExifOffset 0x8769)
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
                # Controlla tag principali
                for tag_id, val in exif.items():
                    tag_name = ExifTags.TAGS.get(tag_id, tag_id)
                    if tag_name in ('DateTimeOriginal', 'DateTime', 'DateTimeDigitized'):
                        dt_found = datetime.strptime(str(val).strip()[:19], "%Y:%m:%d %H:%M:%S")
                        break
                # Controlla il sotto-blocco ExifIFD (0x8769) dove spesso risiede DateTimeOriginal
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
                    raw_header = f.read(65536) # Legge i primi 64 KB di intestazione
                # Cerca pattern tipo 2026:11:21 11:19:00 o 2026-11-21T11:19:00
                match = re.search(rb'(20\d{2})[:\-](\d{2})[:\-](\d{2})[T\s](\d{2}):(\d{2})(?::(\d{2}))?', raw_header)
                if match:
                    y, m, d, hh, mm, ss = match.groups()
                    ss = ss if ss else b'00'
                    dt_found = datetime(int(y), int(m), int(d), int(hh), int(mm), int(ss))
            except Exception:
                pass

        # --- TENTATIVO 3: Estrazione dal nome del file (es. Sun_20261121_111900) ---
        if dt_found is None:
            fname = os.path.basename(file_path)
            # Cerca YYYYMMDD_HHMMSS o YYYYMMDD
            m_full = re.search(r'(20\d{2})[-_]?(\d{2})[-_]?(\d{2})[-_\s](\d{2})[-_:]?(\d{2})[-_:]?(\d{2})?', fname)
            m_date = re.search(r'(20\d{2})[-_]?(\d{2})[-_]?(\d{2})', fname)
            if m_full:
                y, m, d, hh, mm, ss = m_full.groups()
                ss = ss if ss else '00'
                dt_found = datetime(int(y), int(m), int(d), int(hh), int(mm), int(ss))
            elif m_date:
                y, m, d = m_date.groups()
                # Se il nome file ha solo la data, imposta 12:00:00 di default
                dt_found = datetime(int(y), int(m), int(d), 12, 0, 0)

        return dt_found, lat_found, lon_found
        
    def load_image(self):
        script_dir = os.path.dirname(os.path.abspath(__file__))
        examples_dir = os.path.join(script_dir, "examples")
        initial_dir = examples_dir if os.path.isdir(examples_dir) else script_dir

        file_path = filedialog.askopenfilename(initialdir=initial_dir,filetypes=[("Image files", "*.jpg *.jpeg *.png")])
        if not file_path:
            return
        
        self.image = Image.open(file_path)
        self.image_array = np.array(self.image)
        
        # Ricerca metadati (EXIF, XMP/Header raw o nome file)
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
        
        # Rilevamento ad alta precisione basato sul gradiente di intensità del lembo
        self.cx, self.cy, self.R = self.detect_solar_limb(self.image_array)
        
        # Configura e centra gli slider attorno ai valori rilevati
        self.radius_slider.config(from_=max(10, self.R * 0.5), to=self.R * 1.5)
        self.radius_slider.set(self.R)
        self.dx_slider.set(0)
        self.dy_slider.set(0)
            
        self.ax.clear()
        self.ax.imshow(self.image_array)
        self.ax.axis('off')
        self.view_zoom_slider.set(160) # Inquadra subito il Sole più grande al caricamento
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
            
            loc = EarthLocation(lat=lat*u.deg, lon=lon*u.deg)
            sun_coord = get_sun(obs_time)
            
            # Angolo Parallattico (q)
            lst = obs_time.sidereal_time('mean', longitude=loc.lon)
            ha = (lst - sun_coord.ra).to(u.rad).value
            dec = sun_coord.dec.to(u.rad).value
            lat_rad = loc.lat.to(u.rad).value
            
            q_rad = np.arctan2(np.sin(ha), np.tan(lat_rad)*np.cos(dec) - np.sin(dec)*np.cos(ha))
            q_deg = np.degrees(q_rad)
            
            # Angolo di Posizione (P), Latitudine (B0) e Longitudine Centrale di Carrington (L0)
            P_deg = sun.P(obs_time).to(u.deg).value
            B0_deg = sun.B0(obs_time).to(u.deg).value
            L0_deg = sun.L0(obs_time).to(u.deg).value
            
            # Numero di Rotazione di Carrington
            cr_num = sun.carrington_rotation_number(obs_time)
            
            total_roll = q_deg - P_deg
            
            self.results_var.set(f"Computed values:\nq = {q_deg:.2f}°\nP = {P_deg:.2f}°\nB0 = {B0_deg:.2f}°\nL0 = {L0_deg:.2f}°\nRot. (q-P) = {total_roll:.2f}°\nCarrington = {int(cr_num)} ({cr_num:.2f})")
            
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
            # Centra l'inquadratura sul disco solare (includendo eventuali traslazioni)
            cx_eff = self.cx + float(self.dx_slider.get())
            cy_eff = self.cy + float(self.dy_slider.get())
            
            # Dimensione della finestra inquadrata attorno al Sole
            half_span = (self.R * 2.6) / zoom_factor
            
            self.ax.set_xlim(cx_eff - half_span, cx_eff + half_span)
            self.ax.set_ylim(cy_eff + half_span, cy_eff - half_span)

    def update_view_zoom(self, val=None):
        if self.image_array is not None:
            self.apply_view_limits()
            self.canvas.draw()

    def draw_grid(self):
        # Azzera eventuali etichette residue al ridisegno
        self.marker = None
        self.annotation = None
        self.ax.clear()
        self.ax.imshow(self.image_array)
        self.ax.axis('off')
        
        B0 = np.radians(self.B0_deg)
        roll = np.radians(self.total_roll)
        
        R = float(self.radius_slider.get())
        cx_eff = self.cx + float(self.dx_slider.get())
        cy_eff = self.cy + float(self.dy_slider.get())
        
        # Funzione interna per proiettare e disegnare una singola curva del reticolo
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

        # 1. Disegna i paralleli e meridiani secondari in ciano (escludendo lo 0°)
        lon_span = np.radians(np.linspace(-90, 90, 200))
        lat_span = np.radians(np.linspace(-90, 90, 200))
        
        for lat in np.arange(-90, 91, self.step):
            if not np.isclose(lat, 0.0):
                plot_curve(np.radians(lat) * np.ones_like(lon_span), lon_span, 'cyan', 0.8, 0.7)
                
        for lon in np.arange(-90, 91, self.step):
            if not np.isclose(lon, 0.0):
                plot_curve(lat_span, np.radians(lon) * np.ones_like(lat_span), 'cyan', 0.8, 0.7)

        # 2. Disegna Equatore (lat = 0°) e Meridiano Centrale (lon = 0°) in BIANCO
        plot_curve(np.zeros_like(lon_span), lon_span, 'white', 1.2, 0.95)
        plot_curve(lat_span, np.zeros_like(lat_span), 'white', 1.2, 0.95)

        # 3. Posiziona le etichette N, S, E, W appena fuori dal lembo lungo gli assi ruotati
        # Convenzione eliografica standard: E a sinistra (-X), W a destra (+X)
        label_radius = R * 1.06
        cardinals = [
            ('N',  0.0,  1.0),   # Polo Nord solare
            ('S',  0.0, -1.0),   # Polo Sud solare
            ('E', -1.0,  0.0),   # Lembo Est (dove sorgono le macchie)
            ('W',  1.0,  0.0),   # Lembo Ovest (verso cui ruotano le macchie)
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
        self.canvas.draw()

    # 3. Funzione per leggere le coordinate via mouse
    def on_click(self, event):
        if not event.inaxes or not hasattr(self, 'total_roll'):
            return
            
        # Se l'etichetta esiste già, il secondo clic la elimina
        if self.marker or self.annotation:
            if self.marker: self.marker.remove()
            if self.annotation: self.annotation.remove()
            self.marker = None
            self.annotation = None
            self.canvas.draw()
            return
            
        X, Y = event.xdata, event.ydata
        R = float(self.radius_slider.get())
        cx = self.cx + float(self.dx_slider.get())
        cy = self.cy + float(self.dy_slider.get())
        
        # Normalizzazione
        x2 = (X - cx) / R
        y2 = -(Y - cy) / R
        
        # Controlla se il clic è avvenuto fuori dal disco solare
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
        
        # Conversione in gradi (Stonyhurst: Latitudine B e Distanza dal Meridiano Centrale CMD)
        lat = np.degrees(np.arcsin(y0))
        lon = np.degrees(np.arctan2(x0, z0))
        
        # Longitudine eliografica assoluta di Carrington (0° - 360°)
        carr_lon = (self.L0_deg + lon) % 360.0
        
        # Ricava il Giorno Giuliano (JD) dell'osservazione
        jd_val = self.obs_time.jd
        spot_id = self.spot_counter
        
        # Salva automaticamente la misura nel file di testo
        self.save_spot_measurement(spot_id, jd_val, carr_lon, lat)
        self.spot_counter += 1
        
        # Disegna il puntatore e il testo
        self.marker, = self.ax.plot(X, Y, 'r+', markersize=12, mew=2)
        text = f"#{spot_id} | Lat: {lat:.1f}°\nCarr. Lon: {carr_lon:.1f}°"
        self.annotation = self.ax.annotate(text, (X, Y), xytext=(15, -15), 
                                           textcoords="offset points", color='yellow',
                                           fontsize=10, fontweight='bold', backgroundcolor='black')
        self.canvas.draw()

    def save_image(self):
        if self.image_array is None: return
        file_path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG files", "*.png"), ("JPEG files", "*.jpg")])
        if file_path:
            self.fig.savefig(file_path, bbox_inches='tight', pad_inches=0, facecolor='black', dpi=300)
            messagebox.showinfo("Saved", f"Image successfully saved to:\n{file_path}")
            
    def exit_app(self):
        plt.close('all')      # Libera la memoria chiudendo la figura Matplotlib
        self.root.quit()      # Interrompe il ciclo principale (mainloop)
        self.root.destroy()   # Chiude definitivamente la finestra
        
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

    def save_spot_measurement(self, spot_id, jd, carr_lon, lat):
        """Appende la misura al file di testo tabellare nella cartella dello script."""
        file_exists = os.path.exists(self.data_file)
        with open(self.data_file, "a", encoding="utf-8") as f:
            if not file_exists:
                f.write("# N\tJD\t\tLong_Carr(deg)\tLat(deg)\n")
            f.write(f"{spot_id}\t{jd:.5f}\t{carr_lon:.2f}\t\t{lat:.2f}\n")

    def plot_butterfly_diagram(self):
        """Apre una nuova finestra con il Diagramma a Farfalla (Latitudine vs JD)."""
        if not os.path.exists(self.data_file):
            messagebox.showinfo("No data", "No measurements saved.\nFirst, click on the sunspots to record them.")
            return

        jds = []
        lats = []
        try:
            with open(self.data_file, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) >= 4:
                        jds.append(float(parts[1]))
                        lats.append(float(parts[3]))
        except Exception as e:
            messagebox.showerror("File read error", f"Unable to read the data file:\n{e}")
            return

        if not jds:
            messagebox.showinfo("Empty file", "The log file does not yet contain any valid measurements.")
            return

        # Crea una finestra separata per il grafico
        plot_win = tk.Toplevel(self.root)
        plot_win.title("Butterfly Diagram - Latitude Drift")
        plot_win.geometry("850x550")
        plot_win.protocol("WM_DELETE_WINDOW", lambda: (plt.close(fig), plot_win.destroy()))

        fig, ax = plt.subplots(figsize=(8, 5), dpi=100)
        
        # Scatter plot delle macchie
        ax.scatter(jds, lats, color='darkorange', edgecolors='black', s=45, alpha=0.85, zorder=3, label="Observed Sunspots")
        
        # Linee di riferimento (Equatore e fascia attiva +/- 40°)
        ax.axhline(0, color='black', linestyle='-', linewidth=1.2, label="Solar Equator (0°)")
        ax.axhline(30, color='gray', linestyle='--', linewidth=0.7, alpha=0.6)
        ax.axhline(-30, color='gray', linestyle='--', linewidth=0.7, alpha=0.6)
        
        ax.set_ylim(-50, 50)
        ax.set_xlabel("Julian Day (JD)", fontsize=11, fontweight='bold')
        ax.set_ylabel("Heliographic Latitude (°)", fontsize=11, fontweight='bold')
        ax.set_title("Maunder Butterfly Diagram (Latitude vs. JD)", fontsize=13, fontweight='bold')
        ax.grid(True, linestyle=':', alpha=0.6)
        
        # Evita la notazione scientifica abbreviata sull'asse JD (mostra le cifre intere leggibili)
        ax.ticklabel_format(useOffset=False, style='plain', axis='x')
        ax.legend(loc="upper right")
        
        # Aggiunge un margine fisso di 2 giorni prima della prima osservazione e 2 giorni dopo l'ultima
        ax.set_xlim(min(jds) - 2, max(jds) + 2)
        
        # --- ASSE SUPERIORE: DATE DI CALENDARIO SINCRONIZZATE CON JD ---
        # L'epoca 0 di Matplotlib (1970-01-01 00:00 UTC) corrisponde esattamente a JD 2440587.5
        def jd_to_mpl(jd_val):
            return np.asarray(jd_val) - 2440587.5

        def mpl_to_jd(mpl_val):
            return np.asarray(mpl_val) + 2440587.5

        ax_top = ax.secondary_xaxis('top', functions=(jd_to_mpl, mpl_to_jd))
        ax_top.set_xlabel("Observation Date (UTC)", fontsize=10, fontweight='bold', labelpad=8)
        
        # Formatta le etichette superiori in modo compatto (es. 2026-11-21) e ruotate leggermente se necessario
        ax_top.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
        ax_top.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=8))
        plt.setp(ax_top.get_xticklabels(), rotation=20, ha='left', fontsize=9)
        
        fig.tight_layout()

        # Funzione interna per salvare il grafico del Diagramma a Farfalla
        def save_butterfly_plot():
            file_path = filedialog.asksaveasfilename(
                parent=plot_win,
                defaultextension=".png",
                initialfile="Butterfly_Diagram.png",
                filetypes=[
                    ("PNG image (high resolution)", "*.png"),
                    ("JPEG image", "*.jpg"),
                    ("PDF document", "*.pdf")
                ]
            )
            if file_path:
                fig.savefig(file_path, dpi=300, bbox_inches="tight")
                messagebox.showinfo("Saved", f"Butterfly diagram successfully saved in:\n{file_path}", parent=plot_win)

        # Pannello inferiore per il pulsante di salvataggio
        btn_frame = tk.Frame(plot_win, pady=8)
        btn_frame.pack(side=tk.BOTTOM, fill=tk.X)

        tk.Button(
            btn_frame,
            text="Save Butterfly Diagram",
            command=save_butterfly_plot,
            bg="orange",
            font=("Arial", 10, "bold"),
            padx=15,
            pady=4
        ).pack()

        # Area del grafico
        canvas = FigureCanvasTkAgg(fig, master=plot_win)
        canvas.draw()
        canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

if __name__ == "__main__":
    root = tk.Tk()
    app = SolarGridApp(root)
    root.mainloop()