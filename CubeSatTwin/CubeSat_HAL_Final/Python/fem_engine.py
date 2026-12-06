"""Standalone ROM reader: no MATLAB, Qt or hardware dependency."""
from pathlib import Path
import csv
import json
import numpy as np


def von_mises(stress):
    x, y, z, xy, yz, xz = stress.T
    return np.sqrt(np.maximum(0, .5*((x-y)**2+(y-z)**2+(z-x)**2)+3*(xy**2+yz**2+xz**2)))


class FEMModel:
    def __init__(self, folder):
        self.folder = Path(folder)
        self.meta = json.loads((self.folder/'metadata.json').read_text())
        if self.meta['schema'] != 1 or self.meta['index_base'] != 1:
            raise ValueError('Unsupported model schema or indexing')
        def read(name):
            a = np.loadtxt(self.folder/(name+'.csv'), delimiter=',', ndmin=2)
            if not np.isfinite(a).all():
                raise ValueError(f'Nonfinite data: {name}')
            return a
        def indices(name):
            a=read(name)
            if not np.equal(a,np.round(a)).all() or (a<1).any():
                raise ValueError(f'Invalid connectivity: {name}')
            return a.astype(np.int64)-1
        self.nodes = read('nodes_m')
        self.faces = indices('surface_faces_1based')
        self.tets = indices('tetrahedra_1based')
        self.face_map = indices('face_to_surface_element_1based').ravel()
        self.Phi = read('Phi_full')
        self.Kr, self.Mr, self.Cr, self.Lr, self.Hr = [read(x) for x in ['Kr','Mr','Cr','Lr','Hr']]
        self.Esurf = read('strain_basis_surface')
        self.Ssurf = read('stress_basis_surface_Pa')
        self.centers = read('gauge_centers_mm')
        self.freq = read('natural_frequencies_Hz').ravel()
        with (self.folder/'sensor_locations.csv').open(newline='') as f:
            self.sensors = sorted(list(csv.DictReader(f)),key=lambda row:int(row['Channel']))
        n, r, k = len(self.nodes), self.Kr.shape[0], self.Lr.shape[1]
        if self.nodes.shape!=(n,3) or self.Phi.shape!=(3*n,r) or self.Hr.shape!=(14,r) or self.Lr.shape!=(r,k):
            raise ValueError('Inconsistent ROM dimensions')
        if self.faces.shape[1]!=3 or self.tets.shape[1]!=4 or max(self.faces.max(),self.tets.max())>=n:
            raise ValueError('Invalid FEM connectivity')
        if len(self.face_map)!=len(self.faces) or self.Esurf.shape!=self.Ssurf.shape or self.Ssurf.shape[1]!=r or self.Ssurf.shape[0]%6 or self.face_map.max()>=self.Ssurf.shape[0]//6:
            raise ValueError('Invalid surface tensor mapping')
        if self.centers.shape!=(28,3) or [int(x['Channel']) for x in self.sensors]!=list(range(14)) or len(self.meta['load_names'])!=k:
            raise ValueError('Invalid sensor configuration or load names')
        for name in ('Kr', 'Mr', 'Cr'):
            a = getattr(self, name)
            if a.shape != (r,r):
                raise ValueError(f'{name}: expected {(r,r)}, found {a.shape}')
            scale = np.linalg.norm(a, ord='fro')
            skew = np.linalg.norm(a-a.T, ord='fro')
            relative = skew / max(scale, np.finfo(float).tiny)
            print(f'{name}: shape={a.shape}, relative asymmetry={relative:.3e}')
            if not np.isfinite(relative) or relative > 1e-10:
                raise ValueError(f'{name}: excessive relative asymmetry {relative:.3e}')
            setattr(self, name, (a+a.T)*0.5)
        for name in ('Kr', 'Mr'):
            try:
                np.linalg.cholesky(getattr(self, name))
            except np.linalg.LinAlgError as exc:
                raise ValueError(f'{name}: not positive definite after symmetry correction') from exc
        self.static_q = np.linalg.solve(self.Kr,self.Lr)
        self.G = 1e6*self.Hr@self.static_q
        self.full_G = read('Gstatic_full_ue_per_N')
        if self.full_G.shape!=self.G.shape: raise ValueError('Bad full-order sensor map')
        self.relative_cut = float(self.meta['relative_singular_cutoff'])
        self.absolute_cut = float(self.meta['min_singular_ue_per_N'])
        self.noise = float(self.meta['noise_ue'])
        self.layout_confirmed = bool(self.meta['layout_confirmed'])
        self.installed = np.asarray(self.meta.get('installed_channels', [True]*14), dtype=bool).reshape(14)
        self._cache={}
        # Static runtime uses preprojected load basis, not repeated big solves.
        self.Uload = self.Phi@self.static_q
        self.Eload = self.Esurf@self.static_q
        self.Sload = self.Ssurf@self.static_q

    def inverse(self, valid):
        key = tuple(np.asarray(valid,dtype=bool) & self.installed)
        if key not in self._cache:
            G=self.G[np.array(key)]
            if not len(G): return None
            u,s,vh=np.linalg.svd(G,full_matrices=False)
            keep=s>=max(self.absolute_cut,self.relative_cut*s[0],np.finfo(float).eps)
            if not keep.any(): return None
            inv=(vh[keep].T/s[keep])@u[:,keep].T
            self._cache[key]=(inv,int(keep.sum()),float(s[0]/s[keep][-1]),s)
        return self._cache[key]

    def reconstruct(self, y):
        y=np.asarray(y,dtype=float).reshape(14)
        valid=np.isfinite(y) & self.installed
        result=self.inverse(valid)
        if result is None: return None
        inverse,rank,cond,s=result
        force=inverse@y[valid]
        pred=self.G@force
        residual=float(np.sqrt(np.mean((pred[valid]-y[valid])**2)))
        u=(self.Uload@force).reshape(-1,3)
        e=(self.Eload@force).reshape(-1,6)
        stress=(self.Sload@force).reshape(-1,6)
        return dict(force=force,q=self.static_q@force,pred=pred,residual=residual,rank=rank,
                    condition=cond,valid=int(valid.sum()),displacement=u,strain=e,stress=stress,
                    vm=von_mises(stress),partial=rank<self.G.shape[1],mismatch=residual>3*self.noise)

    def export_snapshot(self, state, folder):
        """All volume elements, not just rendered boundary. Called only on demand."""
        folder=Path(folder); folder.mkdir(parents=True,exist_ok=True)
        q=state['q']; ne=len(self.tets)
        e=np.loadtxt(self.folder/'strain_basis_all.csv',delimiter=',',ndmin=2)
        if e.shape!=(6*ne,len(q)): raise ValueError('Bad full element basis')
        e=(e@q).reshape(ne,6)
        E=self.meta['material']['E_Pa']; nu=self.meta['material']['nu']; G=E/(2*(1+nu)); lam=E*nu/((1+nu)*(1-2*nu))
        stress=np.empty_like(e); stress[:,:3]=2*G*e[:,:3]+lam*e[:,:3].sum(axis=1)[:,None]; stress[:,3:]=G*e[:,3:]
        centers=self.nodes[self.tets].mean(axis=1)*1000
        np.savetxt(folder/'elements.csv',np.column_stack((np.arange(1,ne+1),centers,e*1e6,stress/1e6,von_mises(stress)/1e6)),delimiter=',',header='ElementID,X_mm,Y_mm,Z_mm,Exx_ue,Eyy_ue,Ezz_ue,Gxy_ue,Gyz_ue,Gxz_ue,Sxx_MPa,Syy_MPa,Szz_MPa,Txy_MPa,Tyz_MPa,Txz_MPa,VonMises_MPa',comments='')
        np.savetxt(folder/'nodes.csv',np.column_stack((np.arange(1,len(self.nodes)+1),self.nodes*1000,state['displacement']*1000)),delimiter=',',header='NodeID,X_mm,Y_mm,Z_mm,Ux_mm,Uy_mm,Uz_mm',comments='')
        (folder/'state.json').write_text(json.dumps({'load_names':self.meta['load_names'],'estimated_load_N':state['force'].tolist(),'partial':state['partial'],'mismatch':state['mismatch'],'residual_ue':state['residual'],'rank':state['rank'],'material':self.meta['material']},indent=2))
