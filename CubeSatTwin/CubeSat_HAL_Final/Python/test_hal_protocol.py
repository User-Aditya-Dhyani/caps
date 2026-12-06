import numpy as np
from hal_protocol import FrameParser,convert
p=FrameParser(); line=('F,1,100,120:100,100:100,NA,OFF,TARE,SAT,'+','.join(['-100:-100']*8)+'\r\n').encode()
assert not p.feed(line[:13]); f=p.feed(line[13:])[0]
y=convert(f,np.ones(14),np.ones(14)); assert y[0]>0 and y[1]==0 and np.isnan(y[2:6]).all(); assert np.all(y[6:]==0)
assert not p.feed(line); assert not p.feed(b'F,2,200,0\n'); assert p.bad==1
line2=line.replace(b'F,1,100',b'F,3,300').replace(b'120:100',b'NA'); f2=p.feed(line2)[0]; assert np.isnan(convert(f2,np.ones(14),np.ones(14))[0]); assert p.lost==1
print('PASS: HAL batch fragmentation, valid zero, missing/tare/sat/off excluded, duplicate/drop/malformed handling, no stale sample')
