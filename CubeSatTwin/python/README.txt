Copy main.py into D:\CubeSatTwin\python. Activate .venv and run python main.py.
Use Simulation to test without hardware. Close PuTTY before Connect; select COM7 or current COM port.
Load STL, then load a CSV with header id,x,y,z and actual sensor coordinates in STL units and coordinate system. Example coordinates are placeholders only. No markers are placed automatically.
Firmware protocol D,frame,tick,sensor,raw,baseline,corrected,status; statuses OK/TARE/SAT/TIMEOUT. Each row updates independently; no waiting for all sensors. Frame IDs are retained. No exact simultaneity is claimed. No FEA or physical calibration yet. Reset STM32 unloaded to tare. Record CSV logs every accepted line; invalid corrected values are blank.
