"""STM32 HAL ASCII snapshot parser. Missing slots remain NaN, never zero."""
from dataclasses import dataclass
import re
import numpy as np
@dataclass
class Frame:
    seq: int
    ms: int
    mask: int
    raw: np.ndarray
    baseline: np.ndarray
    status: tuple
    gain: int = 128
    rate_high: int = -1
    reboot: bool = False
    @property
    def t_us(self): return self.ms*1000
class FrameParser:
    def __init__(self):
        self.buf=bytearray(); self.reset_counters()
    def reset_counters(self):
        self.lost=0; self.crc_errors=0; self.bad=0; self.last=None; self.boot=False
    def feed(self,data):
        self.buf.extend(data); frames=[]
        while b'\n' in self.buf:
            line,_,rest=self.buf.partition(b'\n'); self.buf=bytearray(rest)
            if line.startswith(b'# BOOT'): self.last=None; self.boot=True; continue
            if line.startswith(b'#'): continue
            try:
                fields=line.decode('ascii').strip().split(',')
                if len(fields)!=17 or fields[0]!='F': raise ValueError()
                seq,ms=map(int,fields[1:3]); assert 0<=seq<2**32 and 0<=ms<2**32
                raw=np.full(14,np.nan); baseline=raw.copy(); statuses=[]; mask=0
                for i,token in enumerate(fields[3:]):
                    if token in ('NA','OFF','TARE','SAT'): statuses.append(token); continue
                    if not re.fullmatch(r'-?\d+:-?\d+',token): raise ValueError()
                    a,b=map(int,token.split(':'))
                    if not (-8300000<a<8300000 and -8300000<b<8300000): raise ValueError()
                    raw[i]=a; baseline[i]=b; mask|=1<<i; statuses.append('OK')
                if self.last is not None:
                    delta=(seq-self.last)&0xffffffff
                    if delta==0: continue
                    if delta<2**31: self.lost+=delta-1
                    else: self.boot=True
                self.last=seq; frames.append(Frame(seq,ms,mask,raw,baseline,tuple(statuses),reboot=self.boot)); self.boot=False
            except (ValueError,UnicodeError,AssertionError): self.bad+=1
        if len(self.buf)>2048: self.buf.clear(); self.bad+=1
        return frames

def convert(frame,sign,scale,gauge_factor=2.,bridge_factor=.5,excitation_ratio=1.,offset=None):
    """Ratiometric only if bridge Vex / ADC AVDD matches excitation_ratio."""
    baseline=frame.baseline if offset is None else np.asarray(offset,dtype=float)
    y=(frame.raw-baseline)*1e6/(2*frame.gain*2**23*gauge_factor*bridge_factor*excitation_ratio)
    y*=np.asarray(sign)*np.asarray(scale)
    y[~np.isfinite(frame.raw)]=np.nan
    return y
