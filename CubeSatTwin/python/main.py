import os
os.environ['QT_API'] = 'pyside6'
import csv
import math
import time
from collections import deque
from dataclasses import dataclass
from pathlib import Path

@dataclass
class Sample:
    frame: int
    tick: int
    sensor: int
    raw: int
    baseline: int
    corrected: int
    status: str


def parse(line):
    p = line.strip().split(',')
    if len(p) != 8 or p[0] != 'D':
        return None
    try:
        s = Sample(*map(int, p[1:7]), p[7])
    except ValueError:
        return None
    if not (1 <= s.sensor <= 14 and 0 <= s.frame <= 0xffffffff and 0 <= s.tick <= 0xffffffff):
        return None
    if s.status not in ('OK', 'SAT', 'TIMEOUT', 'TARE'):
        return None
    if s.status == 'OK':
        if not -8388608 <= s.raw <= 8388607 or s.corrected != s.raw - s.baseline:
            return None
        if s.raw in (-8388608, 8388607):
            s.status = 'SAT'
    return s


def main():
    import numpy as np
    import serial
    from serial.tools import list_ports
    from PySide6 import QtCore, QtWidgets
    import pyvista as pv
    from pyvistaqt import QtInteractor
    import pyqtgraph as pg

    class Twin(QtWidgets.QMainWindow):
        def __init__(self):
            super().__init__()
            self.setWindowTitle('CubeSat SHM | Live digital twin')
            self.resize(1450, 850)
            self.port = None
            self.demo = False
            self.buffer = bytearray()
            self.samples = {}
            self.history = {i: deque(maxlen=1200) for i in range(1,15)}
            self.markers = {}
            self.positions = {}
            self.mesh = None
            self.log = None
            self.start = time.monotonic()
            self.last_render = 0
            self.frame = 0
            self.bad = 0
            root = QtWidgets.QWidget(); self.setCentralWidget(root)
            layout = QtWidgets.QVBoxLayout(root)
            bar = QtWidgets.QHBoxLayout(); layout.addLayout(bar)
            self.ports = QtWidgets.QComboBox(); bar.addWidget(self.ports)
            def button(label, fn):
                b = QtWidgets.QPushButton(label); b.clicked.connect(fn); bar.addWidget(b); return b
            button('Refresh ports', self.refresh)
            self.connectbutton = button('Connect', self.connect_port)
            button('Load STL', self.load_stl)
            button('Load sensor CSV', self.load_map)
            self.demobutton = button('Simulation', self.toggle_demo)
            self.logbutton = button('Record CSV', self.toggle_log)
            bar.addStretch()
            self.info = QtWidgets.QLabel('Disconnected | ADC counts, not physical strain'); layout.addWidget(self.info)
            split = QtWidgets.QSplitter(); layout.addWidget(split, 1)
            view = QtWidgets.QWidget(); vl = QtWidgets.QVBoxLayout(view); split.addWidget(view)
            self.plotter = QtInteractor(view); vl.addWidget(self.plotter.interactor)
            self.plotter.set_background('#202b38'); self.plotter.add_axes()
            self.plotter.add_text('Load your CubeSat STL', font_size=12, name='hint')
            right = QtWidgets.QWidget(); rl = QtWidgets.QVBoxLayout(right); split.addWidget(right)
            split.setSizes([800,650])
            self.table = QtWidgets.QTableWidget(14, 7)
            self.table.setHorizontalHeaderLabels(['Sensor','Frame','Raw','Baseline','Corrected','Status','Age (s)'])
            self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
            self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
            for i in range(14):
                for j in range(7): self.table.setItem(i,j,QtWidgets.QTableWidgetItem(f'S{i+1:02}' if j==0 else '—'))
            rl.addWidget(self.table, 2)
            options = QtWidgets.QHBoxLayout(); rl.addLayout(options)
            options.addWidget(QtWidgets.QLabel('Plot sensor:'))
            self.selection = QtWidgets.QComboBox(); self.selection.addItems([f'S{i:02}' for i in range(1,15)]); options.addWidget(self.selection)
            options.addWidget(QtWidgets.QLabel('Colour full scale (counts):'))
            self.scale = QtWidgets.QSpinBox(); self.scale.setRange(1,16777215); self.scale.setValue(200000); options.addWidget(self.scale)
            self.graph = pg.PlotWidget(); self.graph.setLabel('left','Corrected ADC counts'); self.graph.setLabel('bottom','Session time','s'); self.graph.showGrid(x=True,y=True); self.curve = self.graph.plot(pen=pg.mkPen('#56b4e9',width=2)); rl.addWidget(self.graph, 1)
            self.refresh()
            self.timer = QtCore.QTimer(self); self.timer.timeout.connect(self.poll); self.timer.start(20)
            self.display = QtCore.QTimer(self); self.display.timeout.connect(self.draw); self.display.start(100)

        def refresh(self):
            self.ports.clear(); self.ports.addItems([p.device for p in list_ports.comports()]); self.ports.setEditable(True)
            if self.ports.findText('COM7') >= 0: self.ports.setCurrentText('COM7')

        def clear_data(self):
            self.samples.clear(); self.buffer.clear(); self.bad=0; self.start=time.monotonic()
            for h in self.history.values(): h.clear()

        def disconnect(self):
            if self.port: self.port.close(); self.port=None
            self.connectbutton.setText('Connect')

        def connect_port(self):
            if self.port: self.disconnect(); return
            self.demo=False; self.demobutton.setText('Simulation'); self.clear_data()
            try:
                self.port=serial.Serial(self.ports.currentText().strip(),115200,timeout=0,write_timeout=0)
                self.connectbutton.setText('Disconnect')
            except (serial.SerialException, ValueError) as e:
                QtWidgets.QMessageBox.warning(self,'Serial connection',str(e))

        def toggle_demo(self):
            self.disconnect(); self.demo=not self.demo; self.clear_data(); self.frame=0
            self.demobutton.setText('Stop simulation' if self.demo else 'Simulation')

        def accept(self,s):
            now=time.monotonic(); self.samples[s.sensor]=(s,now)
            self.history[s.sensor].append((now-self.start,s.corrected if s.status=='OK' else float('nan')))
            if self.log:
                self.writer.writerow([('SIM' if self.demo else 'LIVE'),time.time(),s.frame,s.tick,s.sensor,s.raw,s.baseline,s.corrected if s.status=='OK' else '',s.status]); self.log.flush()

        def poll(self):
            if self.demo:
                now=time.monotonic()
                if now-self.last_render>=0.1:
                    self.last_render=now; self.frame+=1
                    for i in (1,2):
                        c=int(150000*math.sin((now-self.start)*2+i)); b=-1800000 if i==1 else 800000
                        self.accept(Sample(self.frame,int((now-self.start)*1000),i,b+c,b,c,'OK'))
                return
            if not self.port: return
            try:
                self.buffer.extend(self.port.read(min(self.port.in_waiting,65536)))
                while b'\n' in self.buffer:
                    line,_,tail=self.buffer.partition(b'\n'); self.buffer=bytearray(tail)
                    text=line.decode('ascii',errors='replace').strip()
                    if not text or text.startswith('#'): continue
                    s=parse(text)
                    if s: self.accept(s)
                    else: self.bad+=1
                if len(self.buffer)>65536: self.buffer.clear(); self.bad+=1
            except (serial.SerialException,OSError) as e:
                self.disconnect(); QtWidgets.QMessageBox.warning(self,'Serial disconnected',str(e))

        def load_stl(self):
            path,_=QtWidgets.QFileDialog.getOpenFileName(self,'Load CubeSat geometry','','STL (*.stl)')
            if not path: return
            try:
                mesh=pv.read(path)
                if not mesh.n_points: raise ValueError('Empty mesh')
                self.mesh=mesh; self.plotter.clear(); self.markers.clear(); self.positions.clear()
                self.plotter.add_mesh(mesh,color='#b9c3cf',smooth_shading=False)
                self.plotter.add_axes(); self.plotter.reset_camera()
                self.plotter.add_text('Load sensor XYZ CSV to place markers',font_size=10,name='hint')
            except Exception as e: QtWidgets.QMessageBox.warning(self,'STL error',str(e))

        def load_map(self):
            if self.mesh is None: QtWidgets.QMessageBox.information(self,'Sensor mapping','Load STL first.'); return
            path,_=QtWidgets.QFileDialog.getOpenFileName(self,'Sensor coordinates','','CSV (*.csv)')
            if not path: return
            try:
                positions={}
                with open(path,newline='',encoding='utf-8-sig') as f:
                    for row in csv.DictReader(f):
                        i=int(row['id']); p=tuple(float(row[k]) for k in ('x','y','z'))
                        if not 1<=i<=14 or i in positions or not all(math.isfinite(v) for v in p): raise ValueError('Invalid or duplicate sensor coordinate')
                        positions[i]=p
                if not positions: raise ValueError('No sensor coordinates')
                for i in self.markers: self.plotter.remove_actor(f'sensor{i}',render=False)
                self.plotter.remove_actor('labels',render=False); self.markers.clear(); self.positions=positions
                r=max(self.mesh.length*.012,1e-6)
                for i,p in positions.items(): self.markers[i]=self.plotter.add_mesh(pv.Sphere(radius=r,center=p),color='gray',name=f'sensor{i}',render=False)
                self.plotter.add_point_labels(list(positions.values()),[f'S{i:02}' for i in positions],name='labels',point_size=0,font_size=12,always_visible=True)
                self.plotter.remove_actor('hint'); self.plotter.render()
            except Exception as e: QtWidgets.QMessageBox.warning(self,'Mapping error',str(e))

        def toggle_log(self):
            if self.log: self.log.close(); self.log=None; self.logbutton.setText('Record CSV'); return
            path,_=QtWidgets.QFileDialog.getSaveFileName(self,'Save readings','readings.csv','CSV (*.csv)')
            if not path: return
            try:
                self.log=open(path,'w',newline='',encoding='utf-8'); self.writer=csv.writer(self.log)
                self.writer.writerow(['mode','pc_unix_s','frame','stm_ms','sensor','raw','baseline','corrected','status']); self.logbutton.setText('Stop recording')
            except OSError as e: QtWidgets.QMessageBox.warning(self,'Logging error',str(e))

        def draw(self):
            now=time.monotonic(); online=0
            for i in range(1,15):
                color=(.5,.5,.5); values=['—']*4+['NO DATA','—']
                if i in self.samples:
                    s,t=self.samples[i]; age=now-t; status=s.status if age<=1 and (self.port or self.demo) else 'STALE'
                    values=[str(s.frame),str(s.raw) if s.status!='TIMEOUT' else '—',str(s.baseline) if s.status=='OK' else '—',str(s.corrected) if status=='OK' else '—',status,f'{age:.2f}']
                    if status=='OK':
                        online+=1; a=min(1,abs(s.corrected)/self.scale.value()); target=(.9,.15,.15) if s.corrected>=0 else (.15,.4,1.0); color=tuple((1-a)*g+a*b for g,b in zip((.15,.75,.35),target))
                    elif status=='SAT': color=(1,.55,.1)
                    elif status=='TARE': color=(.9,.8,.2)
                for j,v in enumerate(values,1): self.table.item(i-1,j).setText(v)
                if i in self.markers: self.markers[i].prop.color=color
            h=self.history[self.selection.currentIndex()+1]
            if h:
                arr=np.array(h); self.curve.setData(arr[:,0],arr[:,1],connect='finite')
            else: self.curve.setData([],[])
            mode='SIMULATION' if self.demo else ('LIVE '+self.port.port if self.port else 'DISCONNECTED')
            self.info.setText(f'{mode} | {online}/14 valid | Rejected lines: {self.bad} | ADC counts; red positive, blue negative, gray unavailable')
            if self.markers: self.plotter.render()

        def closeEvent(self,event):
            self.timer.stop(); self.display.stop(); self.disconnect()
            if self.log: self.log.close()
            self.plotter.close(); event.accept()

    app=QtWidgets.QApplication([]); window=Twin(); window.show(); app.exec()

if __name__=='__main__':
    main()
