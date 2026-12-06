"""Dependency-light regression checks; run python test_fem_engine.py."""
import json, csv, tempfile, ast, struct, binascii
from collections import namedtuple
from pathlib import Path
import numpy as np
from fem_engine import FEMModel, von_mises

with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)
    def write(name,v): np.savetxt(p/(name+'.csv'),np.atleast_2d(v),delimiter=',')
    rng=np.random.default_rng(4)
    nodes=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])*.001
    G=rng.normal(size=(14,3))*200
    E=rng.normal(size=(6,3))*1e-5
    mat=dict(E_Pa=2.39e9,nu=.399,rho_kg_m3=1040,confirmed=True)
    mu=mat['E_Pa']/(2*(1+mat['nu'])); lam=mat['E_Pa']*mat['nu']/((1+mat['nu'])*(1-2*mat['nu']))
    D=np.diag([2*mu]*3+[mu]*3); D[:3,:3]+=lam
    data={'nodes_m':nodes,'tetrahedra_1based':[[1,2,3,4]],'surface_faces_1based':[[1,2,3],[1,2,4],[1,3,4],[2,3,4]],'face_to_surface_element_1based':[[1],[1],[1],[1]],'Phi_full':rng.normal(size=(12,3))*1e-5,'Kr':np.eye(3),'Mr':np.eye(3),'Cr':np.eye(3),'Lr':np.eye(3),'Hr':G/1e6,'strain_basis_surface':E,'stress_basis_surface_Pa':D@E,'strain_basis_all':E,'gauge_centers_mm':rng.normal(size=(28,3)),'natural_frequencies_Hz':[[50],[60],[70]],'Gstatic_full_ue_per_N':G}
    for name,val in data.items():write(name,val)
    (p/'metadata.json').write_text(json.dumps(dict(schema=1,index_base=1,material=mat,load_names=['x','y','z'],layout_confirmed=False,relative_singular_cutoff=.02,min_singular_ue_per_N=5,noise_ue=5)))
    with (p/'sensor_locations.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['Channel','Polarity','Scale']);w.writerows((i,1,1) for i in range(14))
    m=FEMModel(p); force=np.array([1,-2,3]); y=G@force
    state=m.reconstruct(y); np.testing.assert_allclose(state['force'],force,atol=1e-10); np.testing.assert_allclose(state['stress'],(D@E@force).reshape(1,6)); assert not state['partial']
    y[3]=np.nan; np.testing.assert_allclose(m.reconstruct(y)['force'],force,atol=1e-10)
    y[:]=np.nan; assert m.reconstruct(y) is None
    y[0]=100; assert m.reconstruct(y)['partial']
    m.export_snapshot(state,p/'snapshot'); assert (p/'snapshot/elements.csv').exists()
    np.testing.assert_allclose(von_mises(np.array([[100,0,0,0,0,0],[100,100,100,0,0,0]])),[100,0])
    meta=json.loads((p/'metadata.json').read_text()); meta['installed_channels']=[True]*4+[False]*10; (p/'metadata.json').write_text(json.dumps(meta))
    m=FEMModel(p); y=G@force; y[4:]=1e9; state=m.reconstruct(y); assert state['valid']==4; np.testing.assert_allclose(state['force'],force,atol=1e-10)
    y[:4]=np.nan; assert m.reconstruct(y) is None
    print('PASS: uninstalled channels excluded even if finite')
    print('PASS: model loading, exact recovery, missing channels, partial rank, volume export, von Mises')
# Test actual unchanged parser without installing Qt.
src=ast.parse(Path(__file__).with_name('digital_twin_legacy.py').read_text())
select=[]
for node in src.body:
    if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in {'SYNC','HDR','GAIN_FROM_PULSES','Frame','DEFAULT_GAIN'} for t in node.targets): select.append(node)
    if isinstance(node,ast.ClassDef) and node.name=='FrameParser':select.append(node)
ns=dict(np=np,struct=struct,binascii=binascii,namedtuple=namedtuple)
exec(compile(ast.Module(body=select,type_ignores=[]),'legacy parser','exec'),ns)
raw=np.arange(14,dtype='<i4'); header=ns['HDR'].pack(ns['SYNC'],1,14,3,0x3fff,1000,27,1); packet=header+raw.tobytes(); packet+=struct.pack('<H',binascii.crc_hqx(packet[2:],0xffff))
parser=ns['FrameParser'](); assert parser.feed(packet[:10])==[]; frames=parser.feed(packet[10:]); assert len(frames)==1 and frames[0].gain==64 and np.array_equal(frames[0].raw,raw)
print('PASS: original binary frame parser on fragmented 14-channel packet')
