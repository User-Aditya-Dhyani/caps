# CubeSat SHM — phase 2/3 starter

## Firmware (existing STM32CubeIDE project)
Keep the existing clock, GPIO, TIM2 and USART2 configuration: PA0 input, PA1 output initially low, TIM2 1 MHz, USART2 115200 8N1. Back up main.c. Copy firmware/shm.h to Core/Inc and firmware/shm.c to Core/Src. In main.c add `#include "shm.h"` in USER CODE BEGIN Includes. Replace the previous custom initialization in USER CODE BEGIN 2 with `SHM_Init();`. Replace the previous acquisition loop body in USER CODE BEGIN 3 with `SHM_Step();`. Keep generated initialization and USER CODE markers; old unused driver code can be removed. If CubeMX generated separate peripheral source files, the external handles must still be named htim2 and huart2. Refresh project, build and flash. Reset with no external load and wait for 50 valid samples (about five seconds after initial stabilization). Reset again unloaded to retare. Saturated samples are not accepted for tare; a missing converter can prevent progress. No division by the baseline.

## Protocol
Each channel is one newline-terminated CSV record: D,frame,time_ms,id,raw,baseline,corrected,status. IDs are 1-based. Records in a successful shared-clock acquisition have identical frame and time. Status OK is the only status for which corrected counts are meaningful; raw on TIMEOUT and corrected on non-OK are placeholders, not measurements. TARE means calibration in progress; SAT means raw ADC at signed limit. TIMEOUT means group acquisition failed. This starter does not guarantee individual failure isolation or detect every detached gauge. The desktop updates records as received rather than enforcing an all-channel barrier. The firmware currently has no CRC or retransmission.

## Windows desktop build
Use Visual Studio 2022 with Desktop development with C++, CMake and Git. Install vcpkg if not already installed (example C:\vcpkg). In PowerShell:

```
git clone https://github.com/microsoft/vcpkg.git C:\vcpkg
& C:\vcpkg\bootstrap-vcpkg.bat
& C:\vcpkg\vcpkg.exe install 'vtk[qt]:x64-windows' qtserialport:x64-windows
```

VTK must be built against Qt 6, not Qt 5; do not mix MinGW and MSVC libraries. From the extracted desktop directory, run:

```
cmake -S . -B build -G 'Visual Studio 17 2022' -A x64 '-DCMAKE_TOOLCHAIN_FILE=C:/vcpkg/scripts/buildsystems/vcpkg.cmake'
cmake --build build --config Release
$env:Path = 'C:\vcpkg\installed\x64-windows\bin;' + $env:Path
$env:QT_PLUGIN_PATH = 'C:\vcpkg\installed\x64-windows\Qt6\plugins'
.\build\Release\CubeSatTwin.exe
```

If your package layout differs, locate the Qt plugins directory containing platforms/qwindows.dll and adjust QT_PLUGIN_PATH. Alternatively configure CMake with an existing matching Qt6 and VTK installation. Package install can involve substantial downloads/compilation. These build steps are not tested on Windows here.

## Live test
Close PuTTY before opening COM7 in the application. Reset the STM32 unloaded after connection. TARE -> OK; corrected counts should hover near zero, then vary with bending. Colour scale is illustrative: +/-500000 counts reaches the colour extremes; it is not a stress threshold. Rotate with left mouse drag, zoom with scroll, pan with middle mouse drag. The default geometry is a translucent box, not your CubeSat. Load actual STL via Load STL. Then use Load sensor XYZ CSV with rows `id,x,y,z` in the STL coordinate system. Example CSV is only for the placeholder. Radius is 3 STL units (assumed mm). No FEA reconstruction is included. No data logging or live plot yet. A serial connection without data will not update markers; after 750 ms previously seen channels become stale. Disconnecting resets displayed readings.

## Two-channel test
With power off, connect second HX711 DOUT to PA4, SCK to the existing PA1, and common ground and compatible 3.3 V supply. Configure PA4 GPIO input in CubeMX (no pull, as with PA0); regenerate, preserve user sections. Set CHANNELS to 2 in shm.c, rebuild and flash. Both modules must use the same gain and RATE setting. Reset unloaded. Both IDs should appear with the same frame number/timestamp. Load one beam at a time; observe independent responses. Disconnecting a data line is not a reliable way to simulate failure because a floating input can read either level. Test loss of readiness using an appropriate controlled setup; don't short powered lines. If a converter never becomes ready, both channels report TIMEOUT; the UI remains interactive. Do not expect healthy channels to continue acquiring with this shared-clock design.

## Validation status
Source starter only: no physical STM32, Windows Qt/VTK build or actual STL available in this environment. The intended architecture and data format are implemented, not hardware-validated. The current firmware supports one or two channels; extending to 14 requires expanding GPIO sampling across ports and checking timing and power. All 14 desktop slots are already reserved.
