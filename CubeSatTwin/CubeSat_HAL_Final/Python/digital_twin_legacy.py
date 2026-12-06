"""
Digital Twin Viewer: 3U CubeSat frame, live strain map.

Data path:
    14 half-bridges -> 14 x HX711 (shared clock) -> STM32F401RE (hx711_array.ino)
        -> USB serial, binary frames -> this app
        raw counts -> strain (µε) -> stress (MPa) -> colour per beam on a 3D model

Edit the CONFIG block below (channel map, frame size, calibration). Nothing else needs touching.
Run:  python digital_twin_3u.py
It starts in simulation mode. Pick the board's COM port and press Connect for real data.
Every frame's raw counts can be recorded to CSV (Record button) for later analysis.
"""

import os
os.environ["QT_OPENGL"] = "desktop"
os.environ["QT_API"] = "pyside6"

import binascii
import struct
import sys
import time
from collections import deque, namedtuple
from datetime import datetime

import numpy as np
import pyvista as pv

from PySide6.QtCore import Qt, QTimer, QIODevice
from PySide6.QtGui import QBrush, QColor
from PySide6.QtSerialPort import QSerialPort, QSerialPortInfo
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMainWindow,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from pyvistaqt import QtInteractor
import pyqtgraph as pg


# =====================================================================
# CONFIG
# =====================================================================

BAUD = 460800                    # must equal SERIAL_BAUD in the firmware

# ---- sensor / bridge (must match the wiring) ----
GAUGE_FACTOR   = 2.0             # from the BF350 pack
BRIDGE_FACTOR  = 0.50            # half bridge, two active gauges on opposite faces (bending)
DEFAULT_GAIN   = 64              # simulation only; with real hardware the gain is read from each frame
ADC_FULL_SCALE = 2 ** 23         # 24-bit signed
SAT_LIMIT      = 8_300_000       # |raw| above this is treated as railed
WARMUP_SECONDS = 600             # recommended bridge warm-up before pressing Tare
E_MODULUS_MPA  = 2100.0          # printed ABS; tune so stress matches a hand calculation

# ---- frame geometry in mm (placeholder = standard 3U envelope; replace with your CAD numbers) ----
FRAME_W = 100.0                  # x
FRAME_D = 100.0                  # y
FRAME_H = 340.5                  # z, the long axis
RING_LEVELS = (0.0, 1 / 3, 2 / 3, 1.0)   # heights of the four rings as fractions of FRAME_H
BEAM_SECTION = 8.0               # square beam section, for drawing only

# ---- channel map ----
# Beam names
#   corners   NE = (+x,+y)   NW = (-x,+y)   SW = (-x,-y)   SE = (+x,-y)
#   rings     0 = bottom ... 3 = top
#   ring beam R<ring><side>  side N/W/S/E = the face at +y / -x / -y / +x      e.g. R2E
#   post      V<corner><n>   n = 1 (bottom third) ... 3 (top third)            e.g. VSW1
# sign: -1 if tension reads negative on that channel (gauges wired the other way round)
# cal:  per-channel scale factor, 1.0 until you calibrate against a known load
CHANNELS = [
    # fw  beam    sign  cal
    (0,  "R0N",  +1,   1.0),
    (1,  "R1N",  +1,   1.0),
    (2,  "R2N",  +1,   1.0),
    (3,  "R3N",  +1,   1.0),
    (4,  "R0E",  +1,   1.0),
    (5,  "R1E",  +1,   1.0),
    (6,  "R2E",  +1,   1.0),
    (7,  "R3E",  +1,   1.0),
    (8,  "VNE1", +1,   1.0),
    (9,  "VNE2", +1,   1.0),
    (10, "VNE3", +1,   1.0),
    (11, "VSW1", +1,   1.0),
    (12, "VSW2", +1,   1.0),
    (13, "VSW3", +1,   1.0),
]

# ---- display ----
HISTORY_LEN       = 4096         # samples kept per channel for the plots
SPECTRUM_WINDOW_S = 10.0         # seconds of data in each spectrum
SPECTRUM_MIN_HZ   = 0.5          # hide slower content (static load, drift) so it cannot hide a vibration peak
RENDER_HZ         = 20           # 3D refresh rate (data is stored at full rate regardless)
DEFAULT_RANGE_UE  = 500.0        # colour scale: +-this many µε

# ---- simulation ----
SIM_RATE_HZ = 80
SIM_TAP_HZ  = 11.5               # frequency of the simulated "tap" ringing


# =====================================================================
# Strain maths
# =====================================================================

def counts_to_strain(counts, gain):
    """
    HX711 counts (already zeroed) -> absolute strain.
        Vout/Vex = counts / (2 * gain * 2^23)       (full scale is +-0.5*Vex/gain)
        strain   = (Vout/Vex) / (GF * BRIDGE_FACTOR)
    The excitation voltage cancels, so it never needs measuring.
    """
    v_over_vex = np.asarray(counts, dtype=float) / (2.0 * gain * ADC_FULL_SCALE)
    return v_over_vex / (GAUGE_FACTOR * BRIDGE_FACTOR)


def strain_to_counts(strain, gain):
    """Inverse of counts_to_strain (used by the simulator)."""
    return np.asarray(strain, dtype=float) * (GAUGE_FACTOR * BRIDGE_FACTOR) * 2.0 * gain * ADC_FULL_SCALE


# =====================================================================
# Serial protocol (see the header of hx711_array.ino)
# =====================================================================

SYNC = b"\xa5\x5a"
HDR = struct.Struct("<2sBBHHIBB")      # sync, ver, nch, seq, mask, t_us, gain_pulses, rate_high
GAIN_FROM_PULSES = {25: 128, 26: 32, 27: 64}
Frame = namedtuple("Frame", "seq mask t_us gain rate_high raw")


class FrameParser:
    """Turns a raw byte stream into validated frames; resynchronises after noise or dropped bytes."""

    def __init__(self):
        self.buf = bytearray()
        self.reset_counters()

    def reset_counters(self):
        self.crc_errors = 0
        self.lost = 0
        self._last_seq = None

    def feed(self, data):
        buf = self.buf
        buf += data
        frames = []
        while True:
            i = buf.find(SYNC)
            if i < 0:
                del buf[:-1]                         # keep a trailing byte that could start a sync
                break
            if i:
                del buf[:i]
            if len(buf) < HDR.size:
                break
            _, ver, nch, seq, mask, t_us, pulses, rate = HDR.unpack_from(buf)
            if ver != 1 or not 1 <= nch <= 16:
                del buf[:1]
                continue
            total = HDR.size + 4 * nch + 2
            if len(buf) < total:
                break
            crc_rx = int.from_bytes(buf[total - 2:total], "little")
            if binascii.crc_hqx(bytes(buf[2:total - 2]), 0xFFFF) != crc_rx:
                self.crc_errors += 1
                del buf[:1]
                continue
            raw = np.frombuffer(bytes(buf[HDR.size:total - 2]), dtype="<i4").astype(np.int64)
            if self._last_seq is not None:
                self.lost += (seq - self._last_seq - 1) & 0xFFFF
            self._last_seq = seq
            frames.append(Frame(seq, mask, t_us, GAIN_FROM_PULSES.get(pulses, DEFAULT_GAIN), rate, raw))
            del buf[:total]
        if len(buf) > 65536:                         # never let garbage pile up
            del buf[:-1024]
        return frames


# =====================================================================
# Strain engine (no GUI code: raw counts in, strain / stress / peaks / history out)
# =====================================================================

class StrainEngine:
    OK, SAT, NODATA = 0, 1, 2
    STATUS_TEXT = {OK: "ok", SAT: "SATURATED", NODATA: "no data"}

    def __init__(self, channels, history_len=HISTORY_LEN):
        self.n = len(channels)
        self.fw = np.array([c[0] for c in channels], dtype=int)
        self.sign = np.array([c[2] for c in channels], dtype=float)
        self.cal = np.array([c[3] for c in channels], dtype=float)
        self.cap = history_len
        self.reset()

    def reset(self):
        n = self.n
        self.offset = np.full(n, np.nan)              # raw-count zero reference per channel
        self.raw = np.zeros(n, dtype=np.int64)
        self.strain_ue = np.full(n, np.nan)
        self.peak_ue = np.zeros(n)
        self.headroom = np.full(n, np.nan)
        self.status = np.full(n, self.NODATA, dtype=int)
        self.recent = np.full((8, n), np.nan)         # last raw samples, averaged by tare()
        self._recent_i = 0
        self.gain = DEFAULT_GAIN
        self.n_frames = 0
        self.reset_history()

    def reset_history(self):
        self.hist_t = np.zeros(self.cap)
        self.hist_s = np.full((self.cap, self.n), np.nan)
        self._head = 0
        self._count = 0

    @property
    def has_data(self):
        return np.isfinite(self.offset)

    def ingest(self, frame, t_s):
        n_fw = len(frame.raw)
        have_fw = self.fw < n_fw
        raw = np.where(have_fw, frame.raw[np.minimum(self.fw, n_fw - 1)], 0)
        present = have_fw & (((frame.mask >> self.fw) & 1) == 1)

        if frame.gain != self.gain:                   # counts change meaning when the gain changes
            self.gain = frame.gain
            self.offset[:] = np.nan

        sat = present & (np.abs(raw) > SAT_LIMIT)     # a railed ADC carries no information
        valid = present & ~sat
        newly = valid & np.isnan(self.offset)         # auto-zero on the first good sample; Tare later
        self.offset[newly] = raw[newly]

        counts = np.where(valid, raw - np.nan_to_num(self.offset), 0.0)
        strain = counts_to_strain(counts, self.gain) * self.sign * self.cal
        strain_ue = np.where(valid, strain * 1e6, np.nan)

        self.raw = raw
        self.strain_ue = strain_ue
        self.headroom = np.where(present, 100.0 * (1.0 - np.abs(raw) / ADC_FULL_SCALE), np.nan)
        self.status = np.where(valid, self.OK, np.where(sat, self.SAT, self.NODATA))
        self.peak_ue = np.where(valid, np.maximum(self.peak_ue, np.abs(strain_ue)), self.peak_ue)

        h = self._head
        self.hist_t[h] = t_s
        self.hist_s[h, :] = strain_ue
        self._head = (h + 1) % self.cap
        self._count = min(self._count + 1, self.cap)

        self.recent[self._recent_i % len(self.recent)] = np.where(valid, raw, np.nan)
        self._recent_i += 1
        self.n_frames += 1

    def history(self):
        if self._count < self.cap:
            return self.hist_t[:self._count], self.hist_s[:self._count]
        order = (np.arange(self.cap) + self._head) % self.cap
        return self.hist_t[order], self.hist_s[order]

    def tare(self, only=None):
        """Zero channels at the average of their last few good samples. Returns how many were zeroed."""
        finite = np.isfinite(self.recent)
        count = finite.sum(axis=0)
        mean = np.where(finite, self.recent, 0.0).sum(axis=0) / np.maximum(count, 1)
        ok = count >= 3
        if only is not None:
            pick = np.zeros(self.n, dtype=bool)
            pick[only] = True
            ok &= pick
        self.offset[ok] = mean[ok]
        self.peak_ue[ok] = 0.0
        self.strain_ue[ok] = 0.0
        self.reset_history()                          # a zero shift would otherwise show as a step
        return int(ok.sum())


def amplitude_spectrum(t, y, window_s=SPECTRUM_WINDOW_S):
    """
    Amplitude spectrum (units of y) of the last window_s seconds of a slightly irregular signal.
    Returns (freq_hz, amplitude, sample_rate_hz) or None when there is too little data.
    """
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    if len(t) < 32:
        return None
    keep = t >= t[-1] - window_s
    t, y = t[keep], y[keep]
    if len(t) < 32:
        return None
    dt = float(np.median(np.diff(t)))
    if dt <= 0:
        return None
    tu = np.arange(t[0], t[-1], dt)
    x = tu - tu[0]
    yu = np.interp(tu, t, y)
    yu = yu - np.polyval(np.polyfit(x, yu, 1), x)     # drop offset and slow drift
    w = np.hanning(len(yu))
    amp = 2.0 * np.abs(np.fft.rfft(yu * w)) / np.sum(w)
    return np.fft.rfftfreq(len(yu), dt), amp, 1.0 / dt


# =====================================================================
# Beam model of the 3U frame: 16 ring beams + 12 post segments = 28 beams
# =====================================================================

CORNERS = ("NE", "NW", "SW", "SE")
SIDES = ("N", "W", "S", "E")           # side k joins corner k and corner k+1


def build_beam_model():
    """Returns nodes (16, 3) and beams [(id, node_a, node_b, kind)]. Node index = ring * 4 + corner."""
    xs = (+FRAME_W / 2, -FRAME_W / 2, -FRAME_W / 2, +FRAME_W / 2)
    ys = (+FRAME_D / 2, +FRAME_D / 2, -FRAME_D / 2, -FRAME_D / 2)
    nodes = np.array([[xs[c], ys[c], RING_LEVELS[r] * FRAME_H] for r in range(4) for c in range(4)])
    beams = []
    for r in range(4):
        for k, side in enumerate(SIDES):
            beams.append((f"R{r}{side}", r * 4 + k, r * 4 + (k + 1) % 4, "ring"))
    for c, corner in enumerate(CORNERS):
        for s in range(3):
            beams.append((f"V{corner}{s + 1}", s * 4 + c, (s + 1) * 4 + c, "post"))
    return nodes, beams


def build_frame_mesh(nodes, beams):
    """
    One surface mesh made of 28 separate boxes. Returns (mesh, beam index per point, u per point),
    where u runs 0..1 from a beam's first node to its second (used for the interpolated view).
    """
    half = BEAM_SECTION / 2.0
    pts, faces, pt_beam, pt_u = [], [], [], []
    for bi, (_bid, ia, ib, kind) in enumerate(beams):
        a0, b0 = nodes[ia], nodes[ib]
        length = float(np.linalg.norm(b0 - a0))
        d = (b0 - a0) / length
        a, b = a0.copy(), b0.copy()
        if kind == "ring":                    # butt against the posts instead of overlapping them
            a, b = a + d * half, b - d * half
        else:                                 # end posts run out to the outer face of the end rings
            if ia < 4:
                a = a - d * half
            if ib >= 12:
                b = b + d * half
        ref = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(d, ref)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(d, e1)
        for end in (a, b):
            for s1, s2 in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
                p = end + s1 * half * e1 + s2 * half * e2
                pts.append(p)
                pt_beam.append(bi)
                pt_u.append(float(np.clip(np.dot(p - a0, d) / length, 0.0, 1.0)))
        o = 8 * bi
        faces += [4, o, o + 1, o + 2, o + 3, 4, o + 4, o + 5, o + 6, o + 7]
        for i in range(4):
            j = (i + 1) % 4
            faces += [4, o + i, o + j, o + 4 + j, o + 4 + i]
    mesh = pv.PolyData(np.array(pts, dtype=float), np.array(faces, dtype=np.int64))
    return mesh, np.array(pt_beam, dtype=int), np.array(pt_u, dtype=float)


def smooth_node_values(beam_value, node_beams, node_nbrs):
    """Cosmetic blend: each joint takes the mean of the measured beams meeting there; empty joints borrow from neighbours."""
    nv = np.full(len(node_beams), np.nan)
    for n, bl in enumerate(node_beams):
        vals = [beam_value[b] for b in bl if np.isfinite(beam_value[b])]
        if vals:
            nv[n] = float(np.mean(vals))
    for _ in range(len(nv)):
        missing = np.where(np.isnan(nv))[0]
        if len(missing) == 0:
            break
        filled = nv.copy()
        for n in missing:
            nb = [nv[m] for m in node_nbrs[n] if np.isfinite(nv[m])]
            if nb:
                filled[n] = float(np.mean(nb))
        if np.array_equal(np.isnan(filled), np.isnan(nv)):
            break
        nv = filled
    return nv


# =====================================================================
# Raw-count logger
# =====================================================================

class RawLogger:
    """Writes every frame's raw counts (all firmware channels, not only the mapped ones) to CSV."""

    def __init__(self, folder):
        os.makedirs(folder, exist_ok=True)
        self.path = os.path.join(folder, datetime.now().strftime("strain_%Y%m%d_%H%M%S.csv"))
        self.f = None
        self._last_flush = time.time()

    def write(self, t_pc, frame):
        if self.f is None:
            self.f = open(self.path, "w", newline="")
            cols = ",".join(f"raw{i}" for i in range(len(frame.raw)))
            self.f.write(f"pc_time_s,mcu_time_s,seq,mask,gain,rate_high,{cols}\n")
        self.f.write(f"{t_pc:.4f},{frame.t_us / 1e6:.6f},{frame.seq},{frame.mask},{frame.gain},"
                     f"{frame.rate_high}," + ",".join(str(int(v)) for v in frame.raw) + "\n")
        if time.time() - self._last_flush > 1.0:
            self.f.flush()
            self._last_flush = time.time()

    def close(self):
        if self.f is not None:
            self.f.close()
            self.f = None


# =====================================================================
# Main window
# =====================================================================

class DigitalTwinApp(QMainWindow):
    SIM_LABEL = "Simulated (no hardware)"
    VIEWS = [
        "Strain (µε)",
        "Stress (MPa)",
        "Peak |strain| (µε)",
        "Interpolated strain (cosmetic)",
    ]
    # VTK's built-in font cannot draw Greek letters, so text inside the 3D view stays plain ASCII
    BAR_TITLES = ["Strain (ue)", "Stress (MPa)", "Peak strain (ue)", "Interp. strain (ue)"]
    COLUMNS = ["Ch", "Beam", "Raw", "Headroom %", "µε", "MPa", "Peak µε", "Status"]

    def __init__(self):
        super().__init__()
        self.setWindowTitle("Digital Twin Viewer: 3U frame strain map")
        self.resize(1500, 950)

        self.engine = StrainEngine(CHANNELS)
        self._setup_geometry()

        self.parser = FrameParser()
        self.logger = None
        self.sel = 0
        self._dirty_3d = True
        self._next_render = 0.0
        self._tick = 0
        self._frame_times = deque(maxlen=200)
        self._last_frame_info = None
        self.first_frame_wall = None
        self.spec_max = None
        self.spec_grid = np.arange(0.0, 100.0, 0.1)

        self._build_ui()

        # ---- data sources ----
        self.serial = QSerialPort(self)
        self.serial.readyRead.connect(self._on_serial_ready)
        self.serial.errorOccurred.connect(self._on_serial_error)
        self.sim_timer = QTimer(self)
        self.sim_timer.timeout.connect(self._on_sim_tick)
        self.connected = False
        self.source_mode = None                 # "serial" | "sim"
        self._reset_time_base()
        rng = np.random.default_rng(3)
        self.sim_pattern = rng.uniform(0.3, 1.0, self.engine.n) * rng.choice([-1.0, 1.0], self.engine.n)
        self.sim_seq = 0

        self.ui_timer = QTimer(self)
        self.ui_timer.timeout.connect(self._on_ui_tick)
        self.ui_timer.start(int(1000 / RENDER_HZ))

        self._populate_ports()
        self._connect()                         # start in simulation so the window is alive at once

    # -----------------------------------------------------------------
    # Geometry and mapping
    # -----------------------------------------------------------------

    def _setup_geometry(self):
        self.nodes, self.beams = build_beam_model()
        ids = [b[0] for b in self.beams]
        index = {bid: i for i, bid in enumerate(ids)}
        seen = set()
        for fw, beam, _sign, _cal in CHANNELS:
            if beam not in index:
                raise ValueError(f"CHANNELS: unknown beam '{beam}'. Valid names: {', '.join(ids)}")
            if beam in seen:
                raise ValueError(f"CHANNELS: beam '{beam}' is listed twice; one bridge per beam")
            seen.add(beam)
        if len({c[0] for c in CHANNELS}) != len(CHANNELS):
            raise ValueError("CHANNELS: a firmware channel number is used twice")

        self.ch_beam = np.array([index[c[1]] for c in CHANNELS], dtype=int)    # channel -> beam index
        self.beam_a = np.array([b[1] for b in self.beams], dtype=int)
        self.beam_b = np.array([b[2] for b in self.beams], dtype=int)
        n_nodes = len(self.nodes)
        self.node_beams = [[i for i in range(len(self.beams)) if n in (self.beam_a[i], self.beam_b[i])]
                           for n in range(n_nodes)]
        self.node_nbrs = [sorted({int(self.beam_b[i] if self.beam_a[i] == n else self.beam_a[i])
                                  for i in self.node_beams[n]}) for n in range(n_nodes)]

        self.mesh, self.pt_beam, self.pt_u = build_frame_mesh(self.nodes, self.beams)
        self.mesh.point_data["value"] = np.full(self.mesh.n_points, np.nan, dtype=np.float32)

    # -----------------------------------------------------------------
    # UI
    # -----------------------------------------------------------------

    def _build_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        root = QVBoxLayout(central)

        # ---- row 1: source / connection ----
        bar1 = QHBoxLayout()
        root.addLayout(bar1)
        bar1.addWidget(QLabel("Source:"))
        self.port_combo = QComboBox()
        bar1.addWidget(self.port_combo, stretch=1)
        self.refresh_btn = QPushButton("Refresh")
        self.connect_btn = QPushButton("Connect")
        self.tare_btn = QPushButton("Tare all")
        self.tare_sel_btn = QPushButton("Tare selected")
        for b in (self.refresh_btn, self.connect_btn, self.tare_btn, self.tare_sel_btn):
            bar1.addWidget(b)
        bar1.addWidget(QLabel("Sample rate:"))
        self.rate_combo = QComboBox()
        self.rate_combo.addItems(["10 SPS", "80 SPS"])
        self.rate_combo.setToolTip("Sends a command to the board. Only has an effect if the HX711 RATE pads are wired to PA9.")
        bar1.addWidget(self.rate_combo)
        self.status_label = QLabel("Not connected")
        bar1.addWidget(self.status_label, stretch=3)

        self.refresh_btn.clicked.connect(self._populate_ports)
        self.connect_btn.clicked.connect(self._toggle_connection)
        self.tare_btn.clicked.connect(self._on_tare_all)
        self.tare_sel_btn.clicked.connect(self._on_tare_selected)
        self.rate_combo.currentIndexChanged.connect(self._on_rate_changed)

        # ---- row 2: view options ----
        bar2 = QHBoxLayout()
        root.addLayout(bar2)
        bar2.addWidget(QLabel("View:"))
        self.view_combo = QComboBox()
        self.view_combo.addItems(self.VIEWS)
        bar2.addWidget(self.view_combo)
        bar2.addWidget(QLabel("Colour range ±"))
        self.range_spin = QDoubleSpinBox()
        self.range_spin.setRange(1.0, 100000.0)
        self.range_spin.setDecimals(0)
        self.range_spin.setSingleStep(50.0)
        self.range_spin.setValue(DEFAULT_RANGE_UE)
        self.range_spin.setSuffix(" µε")
        bar2.addWidget(self.range_spin)
        self.fit_btn = QPushButton("Fit range")
        self.reset_peaks_btn = QPushButton("Reset peaks")
        self.labels_chk = QCheckBox("Beam labels")
        self.labels_chk.setChecked(True)
        self.record_btn = QPushButton("Record CSV")
        self.record_btn.setCheckable(True)
        for w in (self.fit_btn, self.reset_peaks_btn, self.labels_chk, self.record_btn):
            bar2.addWidget(w)
        bar2.addStretch(1)
        for name, slot in (("Iso", "view_isometric"), ("Front", "view_xz"), ("Side", "view_yz"), ("Top", "view_xy")):
            btn = QPushButton(name)
            btn.clicked.connect(lambda _=False, s=slot: getattr(self.plotter, s)())
            bar2.addWidget(btn)

        self.view_combo.currentIndexChanged.connect(self._rebuild_actor)
        self.range_spin.valueChanged.connect(self._rebuild_actor)
        self.fit_btn.clicked.connect(self._on_fit_range)
        self.reset_peaks_btn.clicked.connect(self._on_reset_peaks)
        self.labels_chk.toggled.connect(self._update_labels)
        self.record_btn.toggled.connect(self._on_record_toggled)

        # ---- middle: 3D view + channel table ----
        middle = QSplitter(Qt.Orientation.Horizontal)
        self.plotter = QtInteractor(central)
        self.plotter.set_background("#1c1c20", top="#3a3a42")
        middle.addWidget(self.plotter)

        self.table = QTableWidget(self.engine.n, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.cells = []
        for j in range(self.engine.n):
            row = []
            for k in range(len(self.COLUMNS)):
                item = QTableWidgetItem("")
                item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self.table.setItem(j, k, item)
                row.append(item)
            row[0].setText(str(CHANNELS[j][0]))
            row[1].setText(CHANNELS[j][1])
            self.cells.append(row)
        self.table.selectRow(0)
        self.table.itemSelectionChanged.connect(self._on_row_selected)
        self.table.horizontalHeaderItem(3).setToolTip(
            "How far the raw count is from full scale. 100 % = bridge balanced; trim with the pot if it is low.")
        middle.addWidget(self.table)
        middle.setSizes([900, 600])

        # ---- bottom: strain vs time, spectrum ----
        bottom = QSplitter(Qt.Orientation.Horizontal)
        left = QWidget()
        left_l = QVBoxLayout(left)
        left_l.setContentsMargins(0, 0, 0, 0)
        self.time_plot = pg.PlotWidget(title="Strain vs time")
        self.time_plot.setLabel("left", "Strain (µε)")
        self.time_plot.setLabel("bottom", "Time (s)")
        self.time_plot.showGrid(x=True, y=True)
        self.time_plot.getAxis("left").enableAutoSIPrefix(False)
        n = self.engine.n
        self.curves = [self.time_plot.plot(pen=pg.mkPen(pg.intColor(i, hues=max(n, 2), sat=220), width=2))
                       for i in range(n)]
        left_l.addWidget(self.time_plot)
        self.all_chk = QCheckBox("Show all channels")
        self.all_chk.toggled.connect(lambda _=False: self._update_time_plot())
        left_l.addWidget(self.all_chk)
        bottom.addWidget(left)

        self.spec_plot = pg.PlotWidget(title="Spectrum of the selected channel")
        self.spec_plot.setLabel("left", "Amplitude (µε)")
        self.spec_plot.setLabel("bottom", "Frequency (Hz)")
        self.spec_plot.showGrid(x=True, y=True)
        self.spec_plot.getAxis("left").enableAutoSIPrefix(False)
        self.spec_max_curve = self.spec_plot.plot(pen=pg.mkPen("#777777", width=1))
        self.spec_curve = self.spec_plot.plot(pen=pg.mkPen("#4cc2ff", width=2))
        self.spec_line = pg.InfiniteLine(angle=90, pen=pg.mkPen("#ffb000", width=1, style=Qt.PenStyle.DashLine))
        self.spec_plot.addItem(self.spec_line)
        self.spec_text = pg.TextItem(color="#ffb000", anchor=(1, 0))
        self.spec_plot.addItem(self.spec_text)
        self.spec_plot.setXRange(SPECTRUM_MIN_HZ, 40, padding=0)
        self.spec_plot.setYRange(0, 10, padding=0)
        self.spec_text.setPos(40, 10)
        bottom.addWidget(self.spec_plot)

        vertical = QSplitter(Qt.Orientation.Vertical)
        vertical.addWidget(middle)
        vertical.addWidget(bottom)
        vertical.setStretchFactor(0, 3)
        vertical.setStretchFactor(1, 2)
        root.addWidget(vertical, stretch=1)

        self._rebuild_actor()
        self.plotter.add_axes()
        self.plotter.enable_parallel_projection()
        self.plotter.view_isometric()

    # -----------------------------------------------------------------
    # 3D view
    # -----------------------------------------------------------------

    def _beam_values(self, mode):
        """One number per beam for the current view; NaN where there is no valid sensor reading."""
        s = self.engine.strain_ue
        if mode == 1:
            v = s * 1e-6 * E_MODULUS_MPA
        elif mode == 2:
            v = np.where(self.engine.has_data, self.engine.peak_ue, np.nan)
        else:
            v = s
        bv = np.full(len(self.beams), np.nan)
        bv[self.ch_beam] = v
        return bv

    def _update_point_values(self):
        mode = self.view_combo.currentIndex()
        bv = self._beam_values(mode)
        if mode == 3:
            nv = smooth_node_values(bv, self.node_beams, self.node_nbrs)
            va = nv[self.beam_a[self.pt_beam]]
            vb = nv[self.beam_b[self.pt_beam]]
            values = (1.0 - self.pt_u) * va + self.pt_u * vb
        else:
            values = bv[self.pt_beam]
        self.mesh.point_data["value"][:] = values.astype(np.float32)

    def _rebuild_actor(self, *_):
        """(Re)create the coloured mesh. Needed when the view or colour range changes."""
        mode = self.view_combo.currentIndex()
        lim = self.range_spin.value()
        if mode == 1:
            clim = [-lim * E_MODULUS_MPA * 1e-6, lim * E_MODULUS_MPA * 1e-6]
        elif mode == 2:
            clim = [0.0, lim]
        else:
            clim = [-lim, lim]
        self._update_point_values()
        try:
            self.plotter.remove_scalar_bar()
        except Exception:
            pass
        self.plotter.add_mesh(
            self.mesh,
            scalars="value",
            cmap="turbo",
            clim=clim,
            nan_color="#8d8d95",
            show_edges=True,
            edge_color="#222222",
            line_width=1,
            name="frame",
            reset_camera=False,
            render=False,
            scalar_bar_args={
                "title": self.BAR_TITLES[mode],
                "vertical": True,
                "fmt": "%.2f" if mode == 1 else "%.0f",
                "n_labels": 5,
                "color": "white",
                "title_font_size": 14,
                "label_font_size": 12,
                "position_x": 0.84,
                "position_y": 0.12,
                "width": 0.05,
                "height": 0.76,
            },
        )
        self._update_labels(render=False)
        self.plotter.render()

    def _update_labels(self, *_, render=True):
        try:
            self.plotter.remove_actor("beam_labels", render=False)
        except Exception:
            pass
        if self.labels_chk.isChecked():
            mids = np.array([(self.nodes[self.beam_a[b]] + self.nodes[self.beam_b[b]]) / 2.0 for b in self.ch_beam])
            names = [self.beams[b][0] for b in self.ch_beam]
            self.plotter.add_point_labels(
                mids, names, font_size=14, text_color="white", shape=None, show_points=False,
                always_visible=True, shadow=True, name="beam_labels", render=False,
            )
        if render:
            self.plotter.render()

    # -----------------------------------------------------------------
    # Source selection / connection
    # -----------------------------------------------------------------

    def _populate_ports(self):
        self.port_combo.clear()
        self.port_combo.addItem(self.SIM_LABEL, None)
        for info in QSerialPortInfo.availablePorts():
            self.port_combo.addItem(f"{info.portName()}: {info.description()}", info.portName())

    def _toggle_connection(self):
        if self.connected:
            self._disconnect()
        else:
            self._connect()

    def _reset_time_base(self):
        self._t0_wall = time.time()
        self._sim_t = 0.0
        self._t0_us = None
        self._t_wraps = 0
        self._last_t_us = None
        self.first_frame_wall = None

    def _reset_stream(self):
        self.engine.reset()
        self.parser.buf.clear()
        self.parser.reset_counters()
        self._frame_times.clear()
        self._reset_time_base()
        self.spec_max = None
        self._dirty_3d = True

    def _connect(self):
        port = self.port_combo.currentData()
        self._reset_stream()
        if port is None:
            self.source_mode = "sim"
            self.sim_timer.start(int(1000 / SIM_RATE_HZ))
            self.tare_btn.setEnabled(False)
            self.tare_sel_btn.setEnabled(False)
            self._set_status("Simulated data running (no hardware).")
        else:
            self.serial.setPortName(port)
            self.serial.setBaudRate(BAUD)
            if not self.serial.open(QIODevice.OpenModeFlag.ReadWrite):
                self._set_status(
                    f"Could not open {port}: {self.serial.errorString()}. "
                    "Close any other program using this port (Arduino Serial Monitor, STM32CubeIDE console).",
                    error=True,
                )
                return
            self.source_mode = "serial"
            self.tare_btn.setEnabled(True)
            self.tare_sel_btn.setEnabled(True)
            self._set_status(f"Listening on {port} @ {BAUD}. Waiting for the first frame.")
        self.connected = True
        self.connect_btn.setText("Disconnect")
        self.port_combo.setEnabled(False)
        self.refresh_btn.setEnabled(False)

    def _disconnect(self):
        self.sim_timer.stop()
        if self.serial.isOpen():
            self.serial.close()
        self.connected = False
        self.source_mode = None
        self.connect_btn.setText("Connect")
        self.port_combo.setEnabled(True)
        self.refresh_btn.setEnabled(True)
        self.tare_btn.setEnabled(False)
        self.tare_sel_btn.setEnabled(False)
        self._set_status("Disconnected.")

    def _on_serial_error(self, err):
        if err == QSerialPort.SerialPortError.ResourceError and self.connected:
            self._disconnect()
            self._set_status("Serial port lost: the board was unplugged or reset. Plug it back in, press Refresh, then Connect.", error=True)

    # -----------------------------------------------------------------
    # Incoming data
    # -----------------------------------------------------------------

    def _on_serial_ready(self):
        data = self.serial.readAll().data()
        for fr in self.parser.feed(data):
            t_us = fr.t_us
            if self._last_t_us is not None and t_us < self._last_t_us - 2 ** 31:
                self._t_wraps += 1                       # the board's 32-bit microsecond counter wrapped
            self._last_t_us = t_us
            t_abs = t_us + (self._t_wraps << 32)
            if self._t0_us is None:
                self._t0_us = t_abs
            if self.first_frame_wall is None:
                self.first_frame_wall = time.time()
            self._handle_frame(fr, (t_abs - self._t0_us) / 1e6)

    def _handle_frame(self, frame, t_s):
        self.engine.ingest(frame, t_s)
        self._last_frame_info = frame
        self._frame_times.append(time.time())
        self._dirty_3d = True
        if self.logger is not None:
            self.logger.write(time.time(), frame)

    def _on_sim_tick(self):
        now = time.time() - self._t0_wall
        dt = 1.0 / SIM_RATE_HZ
        if now - self._sim_t > 20 * dt:                  # never try to catch up more than ~0.25 s
            self._sim_t = now - 20 * dt
        while self._sim_t + dt <= now:
            self._sim_t += dt
            self._emit_sim_sample(self._sim_t)

    def _emit_sim_sample(self, t):
        n = self.engine.n
        tap_t = t % 7.0                                  # a simulated tap every 7 s
        quasi = 250.0 * np.sin(2 * np.pi * 0.15 * t) * self.sim_pattern
        tap = 80.0 * np.exp(-tap_t / 1.2) * np.sin(2 * np.pi * SIM_TAP_HZ * tap_t) * self.sim_pattern
        strain_ue = quasi + tap + np.random.normal(0.0, 1.5, n)
        counts = strain_to_counts(strain_ue * 1e-6 / (self.engine.sign * self.engine.cal), DEFAULT_GAIN)
        counts = counts + 5000 + 700 * np.arange(n)       # fake bridge offsets, removed by the auto-zero
        n_fw = int(self.engine.fw.max()) + 1
        raw = np.zeros(n_fw, dtype=np.int64)
        raw[self.engine.fw] = np.round(counts).astype(np.int64)
        self.sim_seq = (self.sim_seq + 1) & 0xFFFF
        frame = Frame(self.sim_seq, (1 << n_fw) - 1, int(t * 1e6) & 0xFFFFFFFF, DEFAULT_GAIN, 1, raw)
        self._handle_frame(frame, t)

    # -----------------------------------------------------------------
    # Buttons
    # -----------------------------------------------------------------

    def _on_tare_all(self):
        if self.engine.n_frames < 3:
            self._set_status("Need a few readings before taring.", error=True)
            return
        n = self.engine.tare()
        self.spec_max = None
        self._set_status(f"Zeroed {n} of {self.engine.n} channels (channels with no good readings were skipped).", error=n == 0)

    def _on_tare_selected(self):
        n = self.engine.tare(only=[self.sel])
        self.spec_max = None
        self._set_status(f"Zeroed channel {CHANNELS[self.sel][0]} ({CHANNELS[self.sel][1]})." if n
                         else "That channel has no good readings to zero on.", error=n == 0)

    def _on_rate_changed(self, idx):
        if self.serial.isOpen():
            self.serial.write(b"8" if idx == 1 else b"1")
            self.engine.reset_history()
            self.spec_max = None
            self._set_status("Rate command sent. Output settles for about 0.6 s.")

    def _on_fit_range(self):
        mode = self.view_combo.currentIndex()
        s = np.abs(self.engine.strain_ue) if mode != 2 else self.engine.peak_ue
        s = s[np.isfinite(s)]
        if len(s) == 0 or s.max() <= 0:
            return
        top = float(s.max()) * 1.2
        step = 10 ** np.floor(np.log10(top)) / 2.0
        self.range_spin.setValue(max(10.0, float(np.ceil(top / step) * step)))

    def _on_reset_peaks(self):
        self.engine.peak_ue[:] = 0.0
        self.spec_max = None
        self._dirty_3d = True

    def _on_record_toggled(self, on):
        if on:
            self.logger = RawLogger(os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs"))
            self._set_status(f"Recording raw counts to {self.logger.path}")
        elif self.logger is not None:
            path = self.logger.path
            self.logger.close()
            self.logger = None
            self._set_status(f"Recording stopped. Saved {path}")

    def _on_row_selected(self):
        row = self.table.currentRow()
        if row >= 0:
            self.sel = row
            self.spec_max = None
            self._update_time_plot()

    # -----------------------------------------------------------------
    # Periodic UI refresh
    # -----------------------------------------------------------------

    def _on_ui_tick(self):
        self._tick += 1
        if self._dirty_3d and time.perf_counter() >= self._next_render:
            self._dirty_3d = False
            t0 = time.perf_counter()
            self._update_point_values()
            self.mesh.Modified()
            self.plotter.render()
            # Software OpenGL can take 50+ ms per frame. Leave twice that idle so serial data and the
            # plots are never starved; the display just refreshes more slowly on slow machines.
            self._next_render = time.perf_counter() + 2.0 * (time.perf_counter() - t0)
        if self._tick % 4 == 0:                          # 5 Hz
            self._update_table()
            self._update_time_plot()
            self._update_status()
        if self._tick % 10 == 0:                         # 2 Hz
            self._update_spectrum()

    def _update_table(self):
        e = self.engine
        colours = {e.OK: None, e.SAT: QColor("#ff5c5c"), e.NODATA: QColor("#9a9aa2")}
        for j in range(e.n):
            c = self.cells[j]
            st = int(e.status[j])
            c[2].setText(f"{int(e.raw[j]):,}" if st != e.NODATA else "-")
            head = e.headroom[j]
            c[3].setText(f"{head:.0f}" if np.isfinite(head) else "-")
            s = e.strain_ue[j]
            c[4].setText(f"{s:+.1f}" if np.isfinite(s) else "-")
            c[5].setText(f"{s * 1e-6 * E_MODULUS_MPA:+.2f}" if np.isfinite(s) else "-")
            c[6].setText(f"{e.peak_ue[j]:.1f}" if e.has_data[j] else "-")
            if st == e.OK and np.isfinite(head) and head < 60.0:
                c[7].setText("rebalance bridge")
                colour = QColor("#ffb000")
            else:
                c[7].setText(e.STATUS_TEXT[st])
                colour = colours[st]
            for item in c:
                item.setForeground(QBrush(colour) if colour is not None else QBrush())

    def _update_time_plot(self):
        t, s = self.engine.history()
        show_all = self.all_chk.isChecked()
        if len(t):
            self.time_plot.enableAutoRange(axis="y")
        else:
            self.time_plot.setYRange(-100, 100, padding=0)
        for j, curve in enumerate(self.curves):
            if len(t) and (show_all or j == self.sel):
                curve.setData(t, s[:, j], connect="finite")
            else:
                curve.setData([], [])
        self.time_plot.setTitle("Strain vs time: all channels" if show_all
                                else f"Strain vs time: {CHANNELS[self.sel][1]} (channel {CHANNELS[self.sel][0]})")

    def _update_spectrum(self):
        t, s = self.engine.history()
        res = amplitude_spectrum(t, s[:, self.sel]) if len(t) else None
        if res is None:
            self.spec_curve.setData([], [])
            self.spec_max_curve.setData([], [])
            self.spec_text.setText("collecting data...")
            self.spec_plot.setYRange(0, 10, padding=0)
            self.spec_text.setPos(self.spec_plot.viewRange()[0][1], 10)
            return
        f, amp, fs = res
        a = np.interp(self.spec_grid, f, amp, right=0.0)
        nyq = fs / 2.0
        shown = (self.spec_grid >= SPECTRUM_MIN_HZ) & (self.spec_grid <= nyq)
        self.spec_max = a if self.spec_max is None else np.maximum(self.spec_max, a)
        self.spec_curve.setData(self.spec_grid[shown], a[shown])
        self.spec_max_curve.setData(self.spec_grid[shown], self.spec_max[shown])
        band = f >= SPECTRUM_MIN_HZ
        if band.any():
            k = int(np.argmax(amp[band]))
            fpk, apk = float(f[band][k]), float(amp[band][k])
            self.spec_line.setValue(fpk)
            self.spec_text.setText(f"peak {fpk:.1f} Hz  ({apk:.1f} µε)\nsampling {fs:.0f} Hz, valid below {nyq:.0f} Hz")
            self.spec_text.setPos(nyq, float(a[shown].max()) if shown.any() else 1.0)
        self.spec_plot.setXRange(SPECTRUM_MIN_HZ, nyq, padding=0.02)
        self.spec_plot.enableAutoRange(axis="y")

    def _update_status(self):
        if self.source_mode != "serial":
            return
        if self.first_frame_wall is None:
            return
        now = time.time()
        recent = [x for x in self._frame_times if now - x <= 2.0]
        fps = len(recent) / 2.0
        e = self.engine
        n_ok = int((e.status == e.OK).sum())
        n_sat = int((e.status == e.SAT).sum())
        n_nod = int((e.status == e.NODATA).sum())
        msg = f"{fps:.0f} frames/s | gain {e.gain} | ok {n_ok}, saturated {n_sat}, no data {n_nod}"
        if self.parser.lost or self.parser.crc_errors:
            msg += f" | lost {self.parser.lost}, bad crc {self.parser.crc_errors}"
        elapsed = now - self.first_frame_wall
        if elapsed < WARMUP_SECONDS:
            remaining = int(WARMUP_SECONDS - elapsed)
            msg += f" | warming up, tare in {remaining // 60}:{remaining % 60:02d}"
        else:
            msg += " | warm-up complete"
        self._set_status(msg, error=n_sat > 0)

    def _set_status(self, text, error=False):
        self.status_label.setText(text)
        self.status_label.setStyleSheet("color: #ff6b5c; font-weight: 600;" if error else "")

    # -----------------------------------------------------------------
    # Close
    # -----------------------------------------------------------------

    def closeEvent(self, event):
        self.ui_timer.stop()
        self.sim_timer.stop()
        if self.serial.isOpen():
            self.serial.close()
        if self.logger is not None:
            self.logger.close()
        self.plotter.close()
        event.accept()


def main():
    app = QApplication(sys.argv)
    window = DigitalTwinApp()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
