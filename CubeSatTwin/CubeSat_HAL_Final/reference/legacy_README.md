# 3U frame digital twin: strain map

| File | What it is |
|---|---|
| `firmware/hx711_array/hx711_array.ino` | STM32 firmware (Nucleo-F401RE). The wiring table is in the header comment. |
| `firmware/platformio.ini` | Optional PlatformIO setup (instead of the Arduino IDE). |
| `viewer/digital_twin_3u.py` | PC viewer. Config block (channel map, frame size, calibration) at the top. |

## Run it
1. **Flash.** Arduino IDE 2 -> Boards Manager -> install "STM32 MCU based boards" (add ST's board-manager URL first:
   `https://github.com/stm32duino/BoardManagerFiles/raw/main/package_stmicroelectronics_index.json`).
   Board: Nucleo-64 -> Nucleo F401RE. Serial interface: Enabled (generic "Serial"). Upload via ST-LINK
   (menu wording varies a little between core versions). Or open `firmware/` in VS Code with PlatformIO.
2. **Viewer.** `python viewer/digital_twin_3u.py` (same packages as your old script: PySide6, pyvista, pyvistaqt, pyqtgraph, numpy).
   It starts in simulation. Pick "STMicroelectronics STLink Virtual COM Port", press Connect.
   Only one program can hold the port, so close any serial monitor first.

## Bring-up order
1. Board alone, no HX711 modules: every channel reads "no data". That confirms the link and parser.
2. Add modules one at a time. Each should turn "ok" within about a second.
3. Trim each bridge until its raw count is near 0 (Headroom near 100 %). Amber "rebalance bridge" = under 60 %;
   red SATURATED = badly unbalanced or mis-wired.
4. Let the bridges warm up (the status bar counts 10 min), then **Tare all**.
5. Push on a beam. If it turns the wrong colour, set that channel's `sign` to `-1` in `CHANNELS`.

## Loads
Each bridge is two gauges on opposite faces, so it measures **bending and ignores pure axial load**. A weight resting
on top of the frame loads the posts axially and will read about zero. Load the frame as a whole so its members bend
against their joints:
- push sideways near the top with the base clamped (a mass hanging over a pulley gives a known force), or
- lay the frame on its side, fix one end, and hang the mass from the other (frame shear bends the members).

Push **perpendicular to the gauged faces**, so one gauge of each pair is stretched and the other compressed.
Do not press on the middle of a single beam whose gauges sit near a joint. That spot is close to where the bending reverses,
so the reading is small, can even change sign, and depends on how stiff the printed joint is.

Start near 0.5 kg and raise it until the largest channel reads 200-1000 µε. Keep the hold time the same every run (ABS creeps).
Stress shown is E·ε (E = 2100 MPa, set at the top) at the gauge position only, so tune E against a hand calculation.

## Gauge placement
The viewer only needs to know **which beam** each channel is on (`CHANNELS`) and its sign. It never uses gauge coordinates,
so a few millimetres of placement error cannot break it. What placement changes is what the number means: it is the strain
at that spot, not the beam's peak. In a frame pushed sideways, each member's bending is largest at its joints and passes through
zero near mid-length. For a member about 100 mm long (simple beam theory, equal and opposite end moments; real joints will differ):

| Gauge distance from the joint | Reads (share of the joint value) | Change per mm of position error |
|---|---|---|
| 0.1 L (about 10 mm) | 80 % | 2.5 % |
| 0.2 L (about 20 mm) | 60 % | 3.3 % |
| 0.3 L (about 30 mm) | 40 % | 5 % |

So ±2 mm at 0.2 L is about ±7 %. That is probably smaller than the uncertainty in printed-ABS stiffness, which affects the
stress view but not the strain view. Bigger problems than a few millimetres: a pair on the wrong faces (reads about zero),
a gauge near mid-length (small, unstable reading), and a gauge tilted off the beam axis (5° costs about 1 %, 10° about 4 %).

Rules:
- Put each gauge pair 0.1-0.2 L from a joint, clear of the joint fillet, at the same fraction of length on every beam.
- Measure with calipers, centre each gauge on its face, and keep the two gauges of a pair directly opposite each other.
- Write the as-built distances next to each channel in `CHANNELS` (a comment is enough).
- Push on each beam once to confirm the direction, and set `sign` where it comes out reversed.
- `cal` can absorb a scale error if you calibrate with a known load, but only for that kind of loading.
- Read the colours as relative strain at the gauge station, not as peak stress.

## Vibration panel (demo)
Tap the frame and read the peak in the spectrum panel. The HX711 samples at 10 SPS (Nyquist 5 Hz) or 80 SPS (40 Hz).
Anything faster folds back to a wrong, lower frequency. For 80 SPS, cut each module's RATE trace to GND and join the RATE pads
to PA9 (or tie them to 3.3 V), then choose 80 SPS in the viewer. The modules free-run, so channels are not sampled
at the same instant: fine for finding a resonance on one channel, not for mode shapes. Record CSV keeps every raw count.

## Known limits
- The 3D model is a placeholder built from the dimensions in `CONFIG`; swap in the real CAD later.
- 14 of the 28 beams carry a sensor. The rest are grey, or filled in the "Interpolated (cosmetic)" view, which is not measured data.
- At 80 SPS an isolated one-channel spike is possible (see the firmware header).
