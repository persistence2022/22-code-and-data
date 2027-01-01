import io,struct,math
from itertools import cycle
from functools import lru_cache
import numpy as np
from matplotlib.backend_bases import RendererBase
from matplotlib.path import Path
from matplotlib.font_manager import weight_dict
from matplotlib.colors import to_rgba
from matplotlib import transforms

def pack(fmt,*vals):return struct.pack('<'+fmt,*vals)
def pad(b):return b+b'\0'*(-len(b)%4)
def rec(n,data=b''):
    data=pad(data)
    return pack('II',n,len(data)+8)+data
def color(v):
    r,g,b,a=to_rgba(v)
    if a==0.:return None
    if abs(a-1.)>1e-8:raise ValueError('EMF needs opaque colour '+str(v))
    return round(255*r)+256*round(255*g)+65536*round(255*b)
def fixed(s,n):return s.encode('utf-16le')[:2*n-2].ljust(2*n,b'\0')
def value(x):return round(x*(2540/72))
def part(v):
    t=str(v);return t.split('.')[-1].lower()
def dashpath(seq,dashes,off):
    if len(dashes)%2:dashes=list(dashes)*2
    period=sum(dashes);assert period>0 and min(dashes)>0
    for pts,code in seq:
        if code==Path.MOVETO:
            pre=begin=np.asarray(pts,float)
            k=0;phase=off%period
            while phase>=dashes[k]:phase-=dashes[k];k=(k+1)%len(dashes)
            span=dashes[k]-phase
            if k%2==0:yield pts,Path.MOVETO
            continue
        if code==Path.CLOSEPOLY:end=begin
        elif code==Path.LINETO:end=np.asarray(pts,float)
        else:raise ValueError('Dashed curve must be polygonal')
        dist=math.hypot(*(end-pre))
        if dist<1.e-11:continue
        x=0
        while x+1.e-10<dist:
            step=min(dist-x,span);x+=step;span-=step
            r=pre+(end-pre)*(x/dist)
            if k%2==0:yield r,Path.LINETO
            if span<=1.e-10:
                k=(k+1)%len(dashes);span=dashes[k]
                if k%2==0:yield r,Path.MOVETO
        pre=end
class Renderer(RendererBase):
    def __init__(self,width,height):
        super().__init__();self.width,self.height=width,height
        self.w=value(width);self.h=value(height)
        self.bounds=pack('4i',0,0,self.w-1,self.h-1)
        self.frame=pack('4i',0,0,self.w,self.h)
        self.head=[];self.pool={};self.code=[]
        self.emit(17,'I',1);self.emit(18,'I',1);self.emit(19,'I',2);self.emit(22,'I',24)
    def flipy(self):return False
    def get_canvas_width_height(self):return self.width,self.height
    def emit(self,n,fmt,*args):self.code.append(rec(n,pack(fmt,*args)))
    def xy(self,p):return value(p[0]),value(self.height-p[1])
    def use(self,kind,body):
        key=(kind,body)
        if key not in self.pool:
            j=len(self.pool)+1;self.pool[key]=j
            self.head.append(rec(kind,pack('I',j)+body))
        self.emit(37,'I',self.pool[key])
    def pen(self,gc,rgb,thick):
        if rgb is None or thick<=0.:
            self.emit(37,'I',0x80000008);return False
        cap={'butt':512,'round':0,'projecting':256}[part(gc.get_capstyle())]
        join={'bevel':4096,'round':0,'miter':8192}[part(gc.get_joinstyle())]
        self.use(95,pack('10I',0,0,0,0,65536+cap+join,max(1,value(thick)),0,rgb,0,0))
        return True
    def brush(self,face):
        rgb=None if face is None else color(face)
        if rgb is None:
            self.emit(37,'I',0x80000005);return False
        self.use(39,pack('III',0,rgb,0));return True
    def clipping(self,gc):
        clip=gc.get_clip_rectangle()
        base,mat=gc.get_clip_path()
        if base is not None:raise ValueError('Non-rectangular clip')
        if clip is not None:
            self.code.append(rec(33))
            self.emit(30,'4i',*self.xy((clip.x0,clip.y1)),*self.xy((clip.x1,clip.y0)))
            return True
        return False
    def draw_path(self,gc,path,transform,rgbFace=None):
        if gc.get_hatch():raise ValueError('Hatch not supported')
        if not len(path.vertices):return
        clip=self.clipping(gc)
        edge=color(gc.get_rgb());thick=gc.get_linewidth()
        line=self.pen(gc,edge,thick);fill=self.brush(rgbFace)
        if line or fill:
            self.code.append(rec(59))
            off,dash=gc.get_dashes()
            seq=path.iter_segments(transform,simplify=False,remove_nans=True,curves=True,snap=False)
            if dash and line:
                assert not fill
                seq=dashpath(seq,dash,off)
            pre=None
            for pts,code in seq:
                if code in [Path.MOVETO,Path.LINETO]:
                    self.emit(27 if code==Path.MOVETO else 54,'ii',*self.xy(pts))
                    pre=np.asarray(pts)
                elif code in [Path.CURVE3,Path.CURVE4]:
                    if code==Path.CURVE3:
                        mid=np.asarray(pts[:2]);end=np.asarray(pts[2:])
                        a=pre+2/3*(mid-pre);b=end+2/3*(mid-end)
                    else:a,b,end=pts[:2],pts[2:4],pts[4:6]
                    self.code.append(rec(5,self.bounds+pack('I6i',3,*self.xy(a),*self.xy(b),*self.xy(end))))
                    pre=np.asarray(end)
                elif code==Path.CLOSEPOLY:self.code.append(rec(61))
                else:raise ValueError(code)
            self.code.append(rec(60));self.code.append(rec(63 if (line and fill)else 64 if line else 62,self.bounds))
        if clip:self.emit(34,'i',-1)
    def draw_text(self,gc,x,y,s,prop,angle,ismath=False,mtext=None):
        if not s:return
        if ismath:
            self._draw_text_as_path(gc,x,y,s,prop,angle,ismath,mtext)
            return
        clip=self.clipping(gc)
        rgb=color(gc.get_rgb());assert rgb is not None
        self.emit(24,'I',rgb)
        weight=prop.get_weight();weight=weight if isinstance(weight,int)else weight_dict[weight]
        face=prop.get_name()
        size=-value(prop.get_size_in_points())
        a=round(angle*10)
        lf=pack('5i8B',size,0,a,a,int(weight),int(prop.get_style()!='normal'),0,0,1,0,0,4,0)+fixed(face,32)
        lf+=fixed('',64)+fixed('',32)+bytes(36);assert len(lf)==320
        self.use(82,lf)
        raw=s.encode('utf-16le');assert len(raw)==len(s)*2
        raw=pad(raw)
        dx=[]
        for j in range(len(s)+1):
            adv=self.get_text_width_height_descent(s[:j],prop,False)[0] if j else 0.
            dx.append(value(adv))
        run=pack('2iIII',*self.xy((x,y)),len(s),76,0)+self.bounds+pack('I',76+len(raw))
        body=self.bounds+pack('Iff',1,1.,1.)+run+raw+b''.join(pack('i',v-u)for u,v in zip(dx,dx[1:]))
        assert len(body)==68+len(raw)+4*len(s)
        self.code.append(rec(84,body))
        if clip:self.emit(34,'i',-1)
    def finish(self):
        end=rec(14,pack('III',0,0,20));m=len(self.pool)+1
        assert m<65536
        data=b''.join(self.head+self.code+[end]);n=len(self.head)+len(self.code)+2
        header=self.bounds+self.frame+pack('4I2H3I',0x464D4520,65536,len(data)+108,n,m,0,0,0,0)

        header+=pack('4i3I2i',30000,30000,300,300,0,0,0,300000,300000)
        head=rec(1,header);assert len(head)==108
        return head+data
def write(fig,dest):
    dpi=fig.dpi
    try:
        fig.set_dpi(72)
        w,h=fig.get_size_inches()*72
        r=Renderer(w,h);fig.draw(r)
        dest.write_bytes(r.finish())
    finally:fig.set_dpi(dpi)
