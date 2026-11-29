"""
Digital Twin Viewer — live strain gauge input.

Data path:
    Arduino + HX711  --(USB serial, 115200 baud)-->  this app
        raw counts  ->  strain (µε)  ->  stress (MPa)  ->  colour contour on a STATIC mesh

The app parses lines emitted by the Arduino sketch, e.g.
    raw=-123456  headroom=98%  strain=12.3 ue
    SATURATED raw=-8388608  -> adjust trimmer ...
(also accepts the older "Raw reading: 123456" format, or a bare integer per line).
Only the raw counts are used; strain is recomputed here from the constants below,
so the sketch's own tare/strain print is ignored.
"""

import os
os.environ["QT_OPENGL"] = "software"

import re
import sys
import time
from collections import deque

import numpy as np
import pyvista as pv

from PySide6.QtWidgets import (
    QApplication,
    QMainWindow,
    QWidget,
    QVBoxLayout,
    QHBoxLayout,
    QComboBox,
    QPushButton,
    QLabel,
)
from PySide6.QtCore import QTimer, QIODevice
from PySide6.QtSerialPort import QSerialPort, QSerialPortInfo

from pyvistaqt import QtInteractor
import pyqtgraph as pg


# =====================================================================
# Sensor / bridge settings — MUST match the Arduino sketch and wiring
# =====================================================================

BAUD           = 115200      # Serial.begin() value in the sketch
HX711_GAIN     = 64          # scale.set_gain() value in the sketch (128 or 64)
GAUGE_FACTOR   = 2.0         # from your gauge pack / datasheet
BRIDGE_FACTOR  = 0.50        # Vout/Vex per unit (GF*strain):
                             #   0.25 = quarter bridge, or half-bridge with one dummy gauge
                             #   0.50 = half-bridge, two active gauges on opposite faces
SIGN           = 1           # set to -1 if tension reads negative
ADC_FULL_SCALE = 2 ** 23     # 8,388,608 counts (24-bit signed)
SAT_LIMIT      = 8_300_000   # |raw| above this is treated as railing
WARMUP_SECONDS = 600         # recommended bridge warm-up before taring
SIM_LABEL      = "Simulated (no hardware)"

RAW_PATTERN = re.compile(r"raw(?:\s*reading)?\s*[=:]\s*(-?\d+)", re.IGNORECASE)
INT_PATTERN = re.compile(r"-?\d+")


def counts_to_strain(counts):
    """
    HX711 counts -> absolute strain.
        Vout/Vex = counts / (2 * gain * 2^23)      (full scale is +-0.5*Vex/gain)
        strain   = (Vout/Vex) / (GF * BRIDGE_FACTOR)
    The excitation voltage cancels out, so no AVDD measurement is needed.
    """
    v_over_vex = counts / (2.0 * HX711_GAIN * ADC_FULL_SCALE)
    return SIGN * v_over_vex / (GAUGE_FACTOR * BRIDGE_FACTOR)


class DigitalTwinApp(QMainWindow):
    def __init__(self):
        super().__init__()

        self.setWindowTitle("Digital Twin Viewer")
        self.resize(1400, 900)

        # =========================================================
        # Central widget
        # =========================================================

        central = QWidget()
        self.setCentralWidget(central)

        main_layout = QVBoxLayout(central)

        # =========================================================
        # Top control bar: data source, connect, tare, status
        # =========================================================

        controls = QHBoxLayout()
        main_layout.addLayout(controls)

        controls.addWidget(QLabel("Source:"))

        self.port_combo = QComboBox()
        controls.addWidget(self.port_combo, stretch=1)

        self.refresh_btn = QPushButton("Refresh")
        self.connect_btn = QPushButton("Connect")
        self.tare_btn = QPushButton("Tare")
        controls.addWidget(self.refresh_btn)
        controls.addWidget(self.connect_btn)
        controls.addWidget(self.tare_btn)

        self.status_label = QLabel("Not connected")
        controls.addWidget(self.status_label, stretch=3)

        self.refresh_btn.clicked.connect(self._populate_ports)
        self.connect_btn.clicked.connect(self._toggle_connection)
        self.tare_btn.clicked.connect(self._on_tare)

        # =========================================================
        # Middle: two synchronized 3D views
        # view1 = geometry / BC view
        # view2 = FEA-style stress contour view
        # =========================================================

        views_layout = QHBoxLayout()
        main_layout.addLayout(views_layout, stretch=2)

        self.view1 = QtInteractor(central)
        self.view2 = QtInteractor(central)

        views_layout.addWidget(self.view1)
        views_layout.addWidget(self.view2)

        # =========================================================
        # Load meshes
        # =========================================================

        base_path = os.path.join(
            os.path.dirname(__file__),
            "mesh"
        )

        self.mesh = pv.read(
            os.path.join(base_path, "mesh-complete.mesh.vtu")
        )

        left_mesh = pv.read(os.path.join(base_path, "x0.vtp"))    # clamp A
        right_mesh = pv.read(os.path.join(base_path, "x1.vtp"))   # clamp B
        bottom_mesh = pv.read(os.path.join(base_path, "y0.vtp"))
        top_mesh = pv.read(os.path.join(base_path, "y1.vtp"))

        # =========================================================
        # Analytical stress model (allocates Stress_MPa once)
        # =========================================================

        self._setup_stress_model(left_mesh, right_mesh)
        self._update_stress_field(strain=0.0)

        # =========================================================
        # view1: original geometry + boundary-condition view
        # =========================================================

        self.view1.add_mesh(
            self.mesh,
            color="lightblue",
            opacity=0.4,
            smooth_shading=True
        )
        self.view1.add_mesh(left_mesh, color="red", style="wireframe", line_width=4)
        self.view1.add_mesh(right_mesh, color="green", style="wireframe", line_width=4)
        self.view1.add_mesh(bottom_mesh, color="black", style="wireframe", line_width=4)
        self.view1.add_mesh(top_mesh, color="yellow", style="wireframe", line_width=4)

        if self.use_piecewise_axis:
            corner_marker = pv.Sphere(
                radius=0.02 * self.L_total,
                center=self.corner_point
            )
            self.view1.add_mesh(corner_marker, color="orange")

        self.view1.add_axes()
        self.view1.reset_camera()

        # =========================================================
        # view2: FEA-style stress contour (static mesh, colour only)
        # =========================================================

        self.stress_clim = [-self.sigma_ref * 1.2, self.sigma_ref * 1.2]

        self.stress_actor = self.view2.add_mesh(
            self.mesh,
            scalars="Stress_MPa",
            cmap="turbo",
            clim=self.stress_clim,
            smooth_shading=True,
            scalar_bar_args={
                "title": "Stress (MPa)",
                "vertical": True,
                "fmt": "%.2f",
            },
        )
        self.view2.add_mesh(left_mesh, color="red", style="wireframe", line_width=4)
        self.view2.add_mesh(right_mesh, color="green", style="wireframe", line_width=4)

        self.view2.add_axes()
        self.view2.reset_camera()

        # =========================================================
        # Camera synchronization
        # =========================================================

        self.last_camera_pos = None

        self.sync_timer = QTimer(self)
        self.sync_timer.timeout.connect(self.sync_cameras)
        self.sync_timer.start(30)

        # =========================================================
        # Bottom: strain gauge plot
        # =========================================================

        self.sensor_plot = pg.PlotWidget(title="Strain Gauge (half-bridge, HX711)")
        self.sensor_plot.setLabel("left", "Strain (µε)")
        self.sensor_plot.setLabel("bottom", "Time (s)")
        self.sensor_plot.showGrid(x=True, y=True)
        self.sensor_curve = self.sensor_plot.plot(pen=pg.mkPen(width=2))
        main_layout.addWidget(self.sensor_plot, stretch=1)

        # Rolling plot buffers (only real samples are stored)
        self.buffer_len = 500
        self.t_buf = deque(maxlen=self.buffer_len)
        self.strain_buf = deque(maxlen=self.buffer_len)

        # =========================================================
        # Data sources: serial (event-driven) or simulation (timer)
        # =========================================================

        self.serial = QSerialPort(self)
        self.serial.readyRead.connect(self._on_serial_ready)

        self.sim_timer = QTimer(self)
        self.sim_timer.timeout.connect(self._on_sim_tick)

        self.connected = False
        self.source_mode = None            # "serial" | "sim"
        self.offset = None                 # raw-count zero reference (auto-set on 1st sample)
        self.recent_raw = deque(maxlen=5)  # used by Tare
        self.first_sample_wall = None
        self.t0 = time.time()

        self._populate_ports()
        self.tare_btn.setEnabled(False)

        # Start in simulation so the viewer is alive immediately.
        self._connect()

    # =================================================================
    # Geometry helpers
    # =================================================================

    @staticmethod
    def _compute_up(axis_unit):
        """Unit transverse direction perpendicular to axis_unit (from global Z, else X)."""
        global_up = np.array([0.0, 0.0, 1.0])
        up_perp = global_up - np.dot(global_up, axis_unit) * axis_unit
        n = np.linalg.norm(up_perp)

        if n < 1e-9:
            global_up = np.array([1.0, 0.0, 0.0])
            up_perp = global_up - np.dot(global_up, axis_unit) * axis_unit
            n = np.linalg.norm(up_perp)

        return up_perp / n

    @staticmethod
    def _point_to_segment_batch(points, a, b):
        """Clamped projection length along segment a->b and perpendicular distance, per point."""
        d = b - a
        seg_len2 = np.dot(d, d)

        if seg_len2 < 1e-12:
            return np.zeros(points.shape[0]), np.linalg.norm(points - a, axis=1)

        t = ((points - a) @ d) / seg_len2
        t_clamped = np.clip(t, 0.0, 1.0)
        proj = a[None, :] + t_clamped[:, None] * d[None, :]
        dist = np.linalg.norm(points - proj, axis=1)

        return t_clamped * np.sqrt(seg_len2), dist

    # =================================================================
    # Stress model setup — runs once
    # =================================================================

    def _setup_stress_model(self, clamp_a_mesh, clamp_b_mesh):
        """
        Analytical fixed-fixed beam model (Euler-Bernoulli, central point load).
        Each mesh point gets a normalized axial coordinate s in [0, 1]
        (0 = clamp A, 0.5 = sensor, 1 = clamp B) measured along a two-leg
        L-shaped axis with an auto-detected elbow, plus a signed transverse
        coordinate for the through-thickness bending gradient.
        Falls back to a straight axis if no real elbow is found.
        """

        p0 = np.array(clamp_a_mesh.points).mean(axis=0)
        p1 = np.array(clamp_b_mesh.points).mean(axis=0)

        pts = np.array(self.mesh.points)
        rel = pts - p0

        direct_vec = p1 - p0
        direct_len = np.linalg.norm(direct_vec)
        axis_unit_direct = direct_vec / direct_len

        perp = rel - (rel @ axis_unit_direct)[:, None] * axis_unit_direct[None, :]
        perp_dist = np.linalg.norm(perp, axis=1)

        corner_idx = np.argmax(perp_dist)
        corner = pts[corner_idx]

        L1 = np.linalg.norm(corner - p0)
        L2 = np.linalg.norm(p1 - corner)

        self.use_piecewise_axis = (
            L1 > 1e-6 and L2 > 1e-6
            and perp_dist[corner_idx] > 0.05 * max(L1, L2)
        )

        if self.use_piecewise_axis:
            self.corner_point = corner
            self.L_total = L1 + L2

            t_len1, dist1 = self._point_to_segment_batch(pts, p0, corner)
            t_len2, dist2 = self._point_to_segment_batch(pts, corner, p1)

            leg1_mask = dist1 <= dist2

            s = np.where(leg1_mask, t_len1 / self.L_total, (L1 + t_len2) / self.L_total)
            self.s_coord = np.clip(s, 0.0, 1.0)

            up1_unit = self._compute_up((corner - p0) / L1)
            up2_unit = self._compute_up((p1 - corner) / L2)

            q1 = p0[None, :] + (t_len1 / max(L1, 1e-9))[:, None] * (corner - p0)[None, :]
            q2 = corner[None, :] + (t_len2 / max(L2, 1e-9))[:, None] * (p1 - corner)[None, :]

            t_raw = np.where(leg1_mask, (pts - q1) @ up1_unit, (pts - q2) @ up2_unit)

        else:
            self.corner_point = None
            self.L_total = direct_len

            self.s_coord = np.clip((rel @ axis_unit_direct) / direct_len, 0.0, 1.0)

            up_unit = self._compute_up(axis_unit_direct)
            q = p0[None, :] + self.s_coord[:, None] * direct_vec[None, :]
            t_raw = (pts - q) @ up_unit

        t_max = np.max(np.abs(t_raw))
        self.t_norm = t_raw / t_max if t_max > 1e-9 else np.zeros_like(t_raw)

        # M(s) ~ 1 - 4|s - 0.5|  : +1 at the sensor (midspan), -1 at both clamps
        self.axial_shape = 1.0 - 4.0 * np.abs(self.s_coord - 0.5)

        # ---- Material constants (ABS) ----
        self.E_modulus_MPa = 2100.0
        # Sets the fixed colour range to +-(1.2 * sigma_ref). Peak |stress| on the mesh
        # equals the centre-sensor stress, so choose this near E * (expected peak strain):
        # e.g. 1000 µε on ABS -> ~2.1 MPa.
        self.sigma_ref = 10.0

        # Allocate once; every later update writes into it in place.
        self.mesh.point_data["Stress_MPa"] = np.zeros(self.mesh.n_points, dtype=np.float32)

    def _update_stress_field(self, strain):
        """
        strain: absolute strain at the centre sensor (tension positive).
        In-place update of Stress_MPa only — mesh.points is never touched.
        """
        sigma_center = self.E_modulus_MPa * strain
        stress_field = sigma_center * self.axial_shape * self.t_norm
        self.mesh.point_data["Stress_MPa"][:] = stress_field.astype(np.float32)

    # =================================================================
    # Source selection / connection handling
    # =================================================================

    def _populate_ports(self):
        self.port_combo.clear()
        self.port_combo.addItem(SIM_LABEL, None)

        for info in QSerialPortInfo.availablePorts():
            label = f"{info.portName()} — {info.description()}"
            self.port_combo.addItem(label, info.portName())

    def _toggle_connection(self):
        if self.connected:
            self._disconnect()
        else:
            self._connect()

    def _reset_stream(self):
        self.t_buf.clear()
        self.strain_buf.clear()
        self.sensor_curve.setData([], [])
        self.recent_raw.clear()
        self.offset = None
        self.first_sample_wall = None
        self.t0 = time.time()
        self._update_stress_field(0.0)
        self.mesh.Modified()
        self.view2.render()

    def _connect(self):
        port = self.port_combo.currentData()
        self._reset_stream()

        if port is None:
            self.source_mode = "sim"
            self.sim_timer.start(50)
            self.tare_btn.setEnabled(False)
            self._set_status("Simulated data running (no hardware).")
        else:
            self.serial.setPortName(port)
            self.serial.setBaudRate(BAUD)

            if not self.serial.open(QIODevice.OpenModeFlag.ReadOnly):
                self._set_status(
                    f"Could not open {port}: {self.serial.errorString()} "
                    "(close the Arduino Serial Monitor if it is open).",
                    error=True,
                )
                return

            self.source_mode = "serial"
            self.tare_btn.setEnabled(True)
            self._set_status(
                f"Listening on {port} @ {BAUD}. The Uno resets when the port opens; "
                "wait ~2 s for the first reading."
            )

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
        self._set_status("Disconnected.")

    # =================================================================
    # Serial input (event-driven)
    # =================================================================

    def _on_serial_ready(self):
        while self.serial.canReadLine():
            line = self.serial.readLine().data().decode("ascii", errors="ignore").strip()
            if line:
                self._handle_line(line)

    def _handle_line(self, line):
        m = RAW_PATTERN.search(line)

        if m:
            raw = int(m.group(1))
        elif INT_PATTERN.fullmatch(line):
            raw = int(line)
        else:
            return  # banner / text line — ignore

        self._ingest_raw(raw)

    def _ingest_raw(self, raw):
        """One HX711 reading (counts) -> plot + stress field + status."""

        now = time.time()
        if self.first_sample_wall is None:
            self.first_sample_wall = now

        t = now - self.t0
        headroom = 100.0 * (1.0 - abs(raw) / ADC_FULL_SCALE)

        # Railed ADC carries no information: show a gap, keep the last stress map,
        # and keep these values out of the tare average.
        if abs(raw) > SAT_LIMIT:
            self.recent_raw.clear()
            self._push_plot_point(t, None)
            self._set_status(
                f"SATURATED  raw={raw:,}  — balance the bridge (trimmer) / check wiring",
                error=True,
            )
            return

        self.recent_raw.append(raw)

        # Auto-zero on the first valid sample so the view is alive immediately;
        # press Tare after warm-up for the real zero.
        if self.offset is None:
            self.offset = float(raw)

        strain = counts_to_strain(raw - self.offset)
        self._apply_strain(t, strain, raw=raw, headroom=headroom)

    # =================================================================
    # Simulation input (timer-driven)
    # =================================================================

    def _on_sim_tick(self):
        t = time.time() - self.t0

        base_microstrain = 300.0 * np.sin(2 * np.pi * 0.5 * t)
        noise_microstrain = np.random.normal(0, 8.0)
        strain = (base_microstrain + noise_microstrain) * 1e-6

        self._apply_strain(t, strain)

    # =================================================================
    # Common path: strain sample -> plot + stress field + render
    # =================================================================

    def _apply_strain(self, t, strain, raw=None, headroom=None):
        strain_ue = strain * 1e6
        self._push_plot_point(t, strain_ue)

        self._update_stress_field(strain)
        self.mesh.Modified()
        self.view2.render()

        sigma_center = self.E_modulus_MPa * strain

        if raw is None:
            return  # simulation: status already says so

        msg = (
            f"raw {raw:,}   headroom {headroom:.0f}%   "
            f"strain {strain_ue:+.1f} µε   σ(center) {sigma_center:+.2f} MPa   "
        )
        elapsed = time.time() - self.first_sample_wall
        if elapsed < WARMUP_SECONDS:
            remaining = int(WARMUP_SECONDS - elapsed)
            msg += f"| warming up, tare in {remaining // 60}:{remaining % 60:02d}"
        else:
            msg += "| warm-up complete"

        self._set_status(msg)

    def _push_plot_point(self, t, strain_ue):
        self.t_buf.append(t)
        self.strain_buf.append(np.nan if strain_ue is None else strain_ue)
        self.sensor_curve.setData(
            np.array(self.t_buf),
            np.array(self.strain_buf),
            connect="finite",
        )

    # =================================================================
    # Tare / status
    # =================================================================

    def _on_tare(self):
        if self.source_mode != "serial":
            return

        if len(self.recent_raw) < 3:
            self._set_status("Need a few valid readings before taring.", error=True)
            return

        self.offset = float(np.mean(self.recent_raw))

        # Restart the trace so the zero shift doesn't show as a step.
        self.t_buf.clear()
        self.strain_buf.clear()
        self.sensor_curve.setData([], [])
        self._update_stress_field(0.0)
        self.mesh.Modified()
        self.view2.render()

        self._set_status(f"Tared at raw = {self.offset:,.0f} counts.")

    def _set_status(self, text, error=False):
        self.status_label.setText(text)
        self.status_label.setStyleSheet("color: #c0392b; font-weight: 600;" if error else "")

    # =============================================================
    # Camera synchronization
    # =============================================================

    def sync_cameras(self):
        """Copy camera position from view 1 to view 2."""
        cam = self.view1.camera_position

        if cam != self.last_camera_pos:
            self.view2.camera_position = cam
            self.view2.render()
            self.last_camera_pos = cam

    # =============================================================
    # Close application
    # =============================================================

    def closeEvent(self, event):
        self.sync_timer.stop()
        self.sim_timer.stop()

        if self.serial.isOpen():
            self.serial.close()

        self.view1.close()
        self.view2.close()

        event.accept()


# ================================================================
# Main
# ================================================================

if __name__ == "__main__":
    app = QApplication(sys.argv)

    window = DigitalTwinApp()
    window.show()

    sys.exit(app.exec())