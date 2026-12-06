"""Final FEM UI, built on the original acquisition/plotting/logging application."""
import sys
from pathlib import Path
from datetime import datetime
import numpy as np
import digital_twin_legacy as old
from fem_engine import FEMModel
from hal_protocol import FrameParser, convert
import csv
from PySide6.QtWidgets import QApplication, QLabel, QCheckBox, QDoubleSpinBox, QPushButton, QMessageBox

ROOT=Path(__file__).resolve().parent.parent

class SnapshotLogger:
    def __init__(self,folder):
        folder=Path(folder); folder.mkdir(parents=True,exist_ok=True)
        self.path=str(folder/('strain_'+datetime.now().strftime('%Y%m%d_%H%M%S')+'.csv'))
        self.f=open(self.path,'w',newline=''); self.w=csv.writer(self.f)
        self.w.writerow(['pc_time_s','mcu_time_ms','frame','valid_mask']+[f'ch{i+1}_{field}' for i in range(14) for field in ('raw','baseline','status')])
    def write(self,t_pc,frame):
        values=[]
        for i in range(14):
            ok=bool(frame.mask&(1<<i)); base=getattr(frame,'baseline',None); status=getattr(frame,'status',None)
            values.extend([int(frame.raw[i]) if ok else '',int(base[i]) if ok and base is not None else '',status[i] if status is not None else ('OK' if ok else 'NA')])
        self.w.writerow([t_pc,frame.t_us/1000,frame.seq,frame.mask]+values); self.f.flush()
    def close(self): self.f.close()

class FEMTwin(old.DigitalTwinApp):
    VIEWS=['Von Mises stress (MPa)','Axial strain Ezz (ue)','Total displacement (mm)',
           'Sxx (MPa)','Syy (MPa)','Szz (MPa)','Txy (MPa)','Tyz (MPa)','Txz (MPa)',
           'Exx (ue)','Eyy (ue)','Gxy (ue)','Gyz (ue)','Gxz (ue)','Ux (mm)','Uy (mm)','Uz (mm)']
    BAR_TITLES=VIEWS
    COLUMNS=['Ch','Pair','Raw','Headroom %','Bridge ue','E × bridge MPa*','Peak ue','Status']
    def __init__(self,model):
        self.fem=model; self.state=None; self._last_wall=None; self._live_tared=np.zeros(14,dtype=bool)
        old.CHANNELS=[(int(x['Channel']),f"CH{int(x['Channel'])+1:02}",float(x['Polarity']),float(x['Scale'])) for x in model.sensors]
        old.E_MODULUS_MPA=model.meta['material']['E_Pa']/1e6
        old.BAUD=115200; old.DEFAULT_GAIN=128; old.RawLogger=SnapshotLogger
        old.GAUGE_FACTOR=float(model.meta['gauge_factor']); old.BRIDGE_FACTOR=float(model.meta['bridge_factor'])
        self._manual_offsets=np.full(14,np.nan); self._last_ms=None; self._ms_wraps=0; self._ms_start=None
        super().__init__()
        self.parser=FrameParser()
        self.setWindowTitle('CubeSat | Half-bridge FEM digital twin')

    def _setup_geometry(self):
        f=self.fem.faces
        cells=np.column_stack((np.full(len(f),3),f)).ravel()
        self.mesh=old.pv.PolyData(self.fem.nodes*1000,cells)
        self.mesh.cell_data['value']=np.full(len(f),np.nan)
        self.mesh.point_data['nodal_value']=np.full(len(self.fem.nodes),np.nan)

    def _build_ui(self):
        super()._build_ui()
        root=self.centralWidget().layout()
        self.model_label=QLabel('Waiting for samples')
        root.insertWidget(2,self.model_label)
        
        for j,row in enumerate(self.cells): row[0].setText(str(j+1))
        self.labels_chk.setText('Gauge A/B labels'); self.labels_chk.setChecked(False)
        self.rate_combo.clear(); self.rate_combo.addItem('Measured from timestamps'); self.rate_combo.setEnabled(False)
        self.rate_combo.setToolTip('RATE is not controlled by this HAL firmware.')
        self.table.horizontalHeaderItem(5).setToolTip('E times equivalent bridge strain, not actual local stress. FEM stress is shown on the mesh.')
        bar=root.itemAt(1).layout()
        self.auto=QCheckBox('Auto range'); self.auto.setChecked(True)
        self.auto.toggled.connect(lambda _: self._rebuild_actor())
        self.amp=QDoubleSpinBox(); self.amp.setRange(0,100); self.amp.setValue(1); self.amp.setSuffix('x')
        self.amp.valueChanged.connect(lambda _:self._mark_dirty())
        self.edges=QCheckBox('Mesh edges'); self.edges.toggled.connect(lambda _:self._rebuild_actor())
        self.snapshot=QPushButton('Export FEM snapshot'); self.snapshot.clicked.connect(self._snapshot)
        for w in [self.auto,QLabel('Deformation'),self.amp,self.edges,self.snapshot]: bar.insertWidget(6,w)
        self.range_spin.setDecimals(3); self.range_spin.setMinimum(.001); self.range_spin.setSuffix(''); self.range_spin.setValue(5)
        self._rebuild_actor()

    def _mark_dirty(self): self._dirty_3d=True

    def _reset_stream(self):
        super()._reset_stream(); self._last_wall=None; self._live_tared=np.zeros(14,dtype=bool); self.state=None
        self._manual_offsets=np.full(14,np.nan); self._last_ms=None; self._ms_wraps=0; self._ms_start=None; self._last_frame_info=None

    def _disconnect(self):
        super()._disconnect(); self._last_wall=None; self.state=None; self._dirty_3d=True
        self.engine.strain_ue[:]=np.nan; self.engine.raw=np.full(14,np.nan); self.engine.status[:]=self.engine.NODATA; self._last_frame_info=None

    def _on_rate_changed(self, idx):
        pass  # RATE is not wired to the MCU.

    def _on_serial_ready(self):
        frames=self.parser.feed(self.serial.readAll().data())
        for fr in frames:
            if fr.reboot or (self._last_ms is not None and fr.ms<self._last_ms and self._last_ms-fr.ms<2**31):
                self.engine.reset(); self._manual_offsets[:]=np.nan; self._live_tared[:]=False
                self._last_ms=None; self._ms_wraps=0; self._ms_start=None; self._frame_times.clear(); self.spec_max=None
            if self._last_ms is not None and fr.ms<self._last_ms: self._ms_wraps+=1
            self._last_ms=fr.ms; t=fr.ms+self._ms_wraps*2**32
            if self._ms_start is None: self._ms_start=t
            self._handle_frame(fr,(t-self._ms_start)/1000)

    def _handle_frame(self,frame,t_s):
        if self.source_mode!='serial':
            super()._handle_frame(frame,t_s); self._last_wall=old.time.monotonic(); return
        e=self.engine; valid=np.isfinite(frame.raw)
        baseline=np.where(np.isfinite(self._manual_offsets),self._manual_offsets,frame.baseline)
        y=convert(frame,e.sign,e.cal,old.GAUGE_FACTOR,old.BRIDGE_FACTOR,
                  self.fem.meta.get('excitation_ratio',1.0),baseline)
        self._live_tared=valid.copy()
        e.gain=128; e.raw=frame.raw.copy(); e.offset=baseline.copy(); e.strain_ue=y
        e.headroom=np.where(valid,100*(1-np.abs(frame.raw)/old.ADC_FULL_SCALE),np.nan)
        e.status=np.where(valid,e.OK,np.where(np.array(frame.status)=='SAT',e.SAT,e.NODATA))
        e.peak_ue=np.where(valid,np.maximum(e.peak_ue,np.abs(y)),e.peak_ue)
        h=e._head; e.hist_t[h]=t_s; e.hist_s[h]=y; e._head=(h+1)%e.cap; e._count=min(e.cap,e._count+1)
        e.recent[e._recent_i%len(e.recent)]=frame.raw; e._recent_i+=1; e.n_frames+=1
        self._last_frame_info=frame; self._frame_times.append(old.time.time()); self._last_wall=old.time.monotonic(); self._dirty_3d=True
        if self.logger is not None: self.logger.write(old.time.time(),frame)

    def _tare(self,only=None):
        if self.source_mode!='serial' or self._last_wall is None or old.time.monotonic()-self._last_wall>=1: return
        e=self.engine; eligible=np.isfinite(e.raw)&(np.isfinite(e.recent).sum(axis=0)>=3)
        if only is not None: eligible &= np.arange(14)==only
        for i in np.flatnonzero(eligible): self._manual_offsets[i]=np.nanmean(e.recent[:,i])
        e.strain_ue[:]=np.nan; self._live_tared[:]=False; e.peak_ue[eligible]=0; e.reset_history(); self.spec_max=None; self.state=None; self._mark_dirty()
        self._set_status(f'PC tare: {eligible.sum()} channels; awaiting next snapshot.')

    def _on_tare_all(self): self._tare()
    def _on_tare_selected(self): self._tare(self.sel)

    def _update_table(self):
        # The legacy table assumes raw is always integer. Render only real samples.
        e=self.engine
        for j,c in enumerate(self.cells):
            valid=np.isfinite(e.raw[j]) and e.status[j]==e.OK
            c[2].setText(f'{int(e.raw[j]):,}' if valid else '-')
            c[3].setText(f'{e.headroom[j]:.0f}' if valid else '-')
            y=e.strain_ue[j]; c[4].setText(f'{y:+.1f}' if np.isfinite(y) else '-')
            c[5].setText(f'{y*1e-6*old.E_MODULUS_MPA:+.2f}' if np.isfinite(y) else '-')
            c[6].setText(f'{e.peak_ue[j]:.1f}' if e.has_data[j] else '-')
            fr=self._last_frame_info
            c[7].setText(fr.status[j] if self.source_mode=='serial' and hasattr(fr,'status') else e.STATUS_TEXT[int(e.status[j])])

    def _update_status(self):
        if self.source_mode!='serial': return
        t,_=self.engine.history(); dt=np.diff(t[-30:]); dt=dt[dt>0]
        hz=1/np.median(dt) if len(dt) else 0
        self._set_status(f'{hz:.2f} batches/s | 115200 | {np.isfinite(self.engine.strain_ue).sum()}/14 valid | dropped {self.parser.lost} | malformed {self.parser.bad}')

    def _emit_sim_sample(self,t):
        # Use mechanically consistent readings from FOM, not arbitrary independent channels.
        k=self.fem.G.shape[1]; f=np.zeros(k)
        f[0]=1.5*np.sin(2*np.pi*.15*t); f[1]=.8*np.sin(2*np.pi*.11*t)
        f[0]+=.2*np.sin(2*np.pi*old.SIM_TAP_HZ*t)*np.exp(-(t%7)/1.2)
        y=self.fem.full_G@f+np.random.normal(0,1.5,14)
        counts=old.strain_to_counts(y*1e-6/(self.engine.sign*self.engine.cal),old.DEFAULT_GAIN)+5000+700*np.arange(14)
        self.sim_seq=(self.sim_seq+1)&0xffff
        self._handle_frame(old.Frame(self.sim_seq,sum(1<<int(i) for i in np.flatnonzero(self.fem.installed)),int(t*1e6)&0xffffffff,old.DEFAULT_GAIN,1,np.round(counts).astype(np.int64)),t)

    def _values(self):
        mode=self.view_combo.currentIndex(); s=self.state
        if s is None:
            return (np.full(len(self.fem.nodes),np.nan),True) if mode in (2,14,15,16) else (np.full(len(self.fem.faces),np.nan),False)
        if mode==0: return s['vm'][self.fem.face_map]/1e6,False
        if mode==1: return s['strain'][self.fem.face_map,2]*1e6,False
        if mode==2: return np.linalg.norm(s['displacement'],axis=1)*1000,True
        if 3<=mode<=8: return s['stress'][self.fem.face_map,mode-3]/1e6,False
        if 9<=mode<=13: return s['strain'][self.fem.face_map,[0,1,3,4,5][mode-9]]*1e6,False
        return s['displacement'][:,mode-14]*1000,True

    def _update_point_values(self):
        source=getattr(self,'source_mode',None)
        fresh=self._last_wall is not None and old.time.monotonic()-self._last_wall<1.0
        permitted=source=='sim' or (source=='serial' and self.fem.layout_confirmed and self._live_tared.any())
        y=self.engine.strain_ue.copy()
        y[~self.fem.installed]=np.nan
        if source=='serial': y[~self._live_tared]=np.nan
        self.state=self.fem.reconstruct(y) if fresh and permitted else None
        val,point=self._values()
        if point: self.mesh.point_data['nodal_value'][:]=val
        else: self.mesh.cell_data['value'][:]=val
        amp=self.amp.value() if hasattr(self,'amp') else 1
        self.mesh.points[:]=self.fem.nodes*1000+(self.state['displacement']*1000*amp if self.state is not None else 0)
        if hasattr(self,'model_label'):
            tag='SIMULATION' if source=='sim' else 'LIVE (nominal GF/excitation conversion)'
            mat=' | provisional material' if not self.fem.meta['material']['confirmed'] else ''
            if self.state is None:
                why='Confirm sensor layout and await firmware tare' if source=='serial' and not permitted else 'No fresh observable measurements'
                self.model_label.setText(f'{tag}{mat} | {why}; FEM blank')
            else:
                s=self.state; warning=(' | PARTIAL load projection' if s['partial'] else '')+(' | HIGH residual: model mismatch' if s['mismatch'] else '')
                self.model_label.setText(f"{tag}{mat} | quasi-static | {s['valid']}/{self.fem.installed.sum()} installed channels | rank {s['rank']}/{self.fem.G.shape[1]} | residual {s['residual']:.1f} ue | surface max {s['vm'].max()/1e6:.3f} MPa{warning}")
        if hasattr(self,'auto') and self.auto.isChecked() and hasattr(self,'_actor'):
            self._actor.mapper.scalar_range=self._range(val)

    def _range(self,val):
        mode=self.view_combo.currentIndex(); finite=val[np.isfinite(val)]; lim=self.range_spin.value()
        if hasattr(self,'auto') and self.auto.isChecked() and len(finite): lim=max(float(np.max(np.abs(finite))),1e-6)
        return (0,lim) if mode in (0,2) else (-lim,lim)

    def _rebuild_actor(self,*_):
        self._update_point_values(); val,point=self._values(); mode=self.view_combo.currentIndex()
        try:self.plotter.remove_scalar_bar()
        except Exception:pass
        self._actor=self.plotter.add_mesh(self.mesh,scalars='nodal_value' if point else 'value',preference='point' if point else 'cell',
          cmap='turbo' if mode in (0,2) else 'coolwarm',clim=self._range(val),nan_color='#888888',
          show_edges=self.edges.isChecked() if hasattr(self,'edges') else False,name='frame',reset_camera=False,render=False,
          scalar_bar_args={'title':self.BAR_TITLES[mode],'vertical':True,'fmt':'%.3g'})
        self._update_labels(render=False); self.plotter.render()

    def _update_labels(self,*_,render=True):
        try:self.plotter.remove_actor('beam_labels',render=False)
        except Exception:pass
        if self.labels_chk.isChecked():
            labels=[f'{i//2+1}{"A" if i%2==0 else "B"}' for i in range(28)]
            take=np.repeat(self.fem.installed,2)
            self.plotter.add_point_labels(self.fem.centers[take],np.asarray(labels)[take].tolist(),font_size=10,shape=None,show_points=True,always_visible=True,name='beam_labels',render=False)
        if render:self.plotter.render()

    def _on_fit_range(self):
        val,_=self._values(); val=val[np.isfinite(val)]
        if len(val): self.range_spin.setValue(max(.001,float(np.max(np.abs(val)))*1.1))

    def _on_ui_tick(self):
        if self._last_wall is not None and old.time.monotonic()-self._last_wall>=1:
            self.engine.strain_ue[:]=np.nan; self.engine.raw=np.full(14,np.nan); self.engine.status[:]=self.engine.NODATA; self._last_frame_info=None
            if self.state is not None:self._dirty_3d=True
        super()._on_ui_tick()

    def _snapshot(self):
        self._update_point_values()
        if self.state is None: return
        try:
            folder=ROOT/'snapshots'/datetime.now().strftime('%Y%m%d_%H%M%S')
            self.fem.export_snapshot(self.state,folder)
            self._set_status(f'Full FEM snapshot: {folder}')
        except Exception as e: QMessageBox.warning(self,'Export failed',str(e))


def main():
    app=QApplication(sys.argv)
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'FEM_Model'
    try: model=FEMModel(folder)
    except Exception as e:
        QMessageBox.critical(None,'FEM package missing or invalid',f'{e}\nRun MATLAB exporter and extract FEM_Model.zip into project root.\nOriginal viewer remains available as digital_twin_legacy.py.')
        return 1
    window=FEMTwin(model); window.show(); return app.exec()

if __name__=='__main__': sys.exit(main())
