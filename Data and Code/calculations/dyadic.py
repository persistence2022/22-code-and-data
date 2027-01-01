from fractions import Fraction as Q
from math import isqrt
BITS=204
U=1<<BITS
def raw(a,b):
    assert type(a) is int and type(b) is int and a<=b
    t=object.__new__(D)
    t.a=a;t.b=b
    return t
def R(x):
    return x if type(x) is D else D(x)
class D:
    __slots__=('a','b')
    def __init__(self,x=0,y=None):
        if y is None:y=x
        assert not isinstance(x,(float,complex)) and not isinstance(y,(float,complex))
        x=Q(x);y=Q(y)
        assert x<=y
        self.a=x.numerator*U//x.denominator
        self.b=-(-y.numerator*U//y.denominator)
    def __neg__(self):return raw(-self.b,-self.a)
    def __add__(self,x):
        if type(x) is C:return NotImplemented
        x=R(x)
        return raw(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __sub__(self,x):
        if type(x) is C:return NotImplemented
        x=R(x)
        return raw(self.a-x.b,self.b-x.a)
    def __rsub__(self,x):return R(x)-self
    def __mul__(self,x):
        if type(x) is C:return NotImplemented
        if type(x)is int:
            return raw(self.a*x,self.b*x) if x>=0 else raw(self.b*x,self.a*x)
        if type(x)is not D:x=D(x)
        a=self.a;b=self.b;c=x.a;d=x.b
        r,s,t,v=a*c,a*d,b*c,b*d
        return raw(min(r,s,t,v)>>BITS,-((-max(r,s,t,v))>>BITS))
    __rmul__=__mul__
    def __truediv__(self,x):
        if type(x) is C:return NotImplemented
        if type(x)is int and x>0:return raw(self.a//x,-(-self.b//x))
        return self*R(x).inv()
    def __rtruediv__(self,x):return self.inv()*x
    def inv(self):
        if self.a<=0<=self.b:raise ArithmeticError('Interval division by zero')
        return raw((U*U)//self.b,-((-U*U)//self.a))
    def __pow__(self,n):
        assert type(n)is int and n>=0
        if n==0:return D(1)
        if n==1:return self
        if n==2:
            lo=0 if self.a<=0<=self.b else min(self.a*self.a,self.b*self.b)
            return raw(lo>>BITS,-((-max(self.a*self.a,self.b*self.b))>>BITS))
        return (self**2)**(n//2)*(self if n%2 else 1)
    def sqrt(self):
        if self.a<0:raise ArithmeticError('Negative lower endpoint')
        a=isqrt(self.a*U);b=isqrt(self.b*U)
        return raw(a,b+(b*b<self.b*U))
    def __abs__(self):
        if self.a>=0:return self
        if self.b<=0:return -self
        return raw(0,max(-self.a,self.b))
    def mag(self):return max(-self.a,self.b)
    def below(self,x):return self.b<R(x).a
    def above(self,x):return self.a>R(x).b
    def contains(self,x):
        x=R(x)
        return self.a<=x.a<=x.b<=self.b
    def __str__(self):return f'[{self.a/U:.14g},{self.b/U:.14g}]'
    __repr__=__str__
    def decimal(self,n=18):

        factor=10**n
        def fmt(i):
            return ('-'if i<0 else '')+str(abs(i)//factor)+'.'+str(abs(i)%factor).zfill(n)
        return fmt(self.a*factor//U),fmt(-(-self.b*factor//U))
    def width(self):return (self.b-self.a)/U
class C:
    __slots__=('x','y')
    def __init__(self,x=0,y=0):self.x=R(x);self.y=R(y)
    def __add__(self,z):
        if type(z)is not C:return C(self.x+z,self.y)
        return C(self.x+z.x,self.y+z.y)
    __radd__=__add__
    def __neg__(self):return C(-self.x,-self.y)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return -self+z
    def __mul__(self,z):
        if type(z)is not C:return C(self.x*z,self.y*z)
        return C(self.x*z.x-self.y*z.y,self.y*z.x+self.x*z.y)
    __rmul__=__mul__
    def __truediv__(self,z):
        if type(z)is not C:return C(self.x/z,self.y/z)
        return self*z.inv()
    def __rtruediv__(self,z):return self.inv()*z
    def inv(self):return C(self.x,-self.y)/self.mod2()
    def mod2(self):return self.x**2+self.y**2
    def __abs__(self):return self.mod2().sqrt()
    def mag(self):return self.x.mag()+self.y.mag()
    def __str__(self):return f'{self.x}+i{self.y}'
    __repr__=__str__
def pi():
    def series(m,n=55):
        q=sum(Q((-1)**k,(2*k+1)*m**(2*k+1)) for k in range(n))
        e=Q(1,(2*n+1)*m**(2*n+1))
        return D(q-e,q+e)
    return 16*series(5)-4*series(239)
PI=pi()
def exponential(x):

    x=R(x)
    if x.a<0:raise ValueError('negative interval argument')
    z=x/64
    assert z.b<=U
    t=D(1);v=t
    for k in range(1,51):
        t=t*z/k;v=v+t
    v=v+raw(0,(2*t/51).b)
    for i in range(6):v=v**2
    return v
def hyp(x):
    e=exponential(x)
    return (e-1/e)/2,(e+1/e)/2
def test():
    import random,decimal
    rng=random.Random(2305007)
    for j in range(360):
        a,b=sorted(Q(rng.randint(-10000,10000),rng.randint(1,1000))for _ in range(2))
        c,d=sorted(Q(rng.randint(-10000,10000),rng.randint(1,1000))for _ in range(2))
        x=D(a,b);y=D(c,d)
        for u in (a,(a+b)/2,b):
            for v in (c,(c+d)/2,d):
                for op in [lambda s,t:s+t,lambda s,t:s-t,lambda s,t:s*t]:
                    assert op(x,y).contains(op(u,v))
                if c*d>0:assert (x/y).contains(u/v)
                assert (x**2).contains(u*u)
                if u or v:
                    z=C(u,v).inv()
                    assert z.x.contains(u/(u*u+v*v)) and z.y.contains(-v/(u*u+v*v))
        lo,hi=(x*y).decimal()
        assert D(lo,hi).contains(x*y)
    with decimal.localcontext()as ctx:
        ctx.prec=100
        for i in [0,1,3,11,23,270,512]:
            assert exponential(Q(i,8)).contains(str((decimal.Decimal(i)/8).exp()))
    assert PI.contains('3.141592653589793238462643383279502884197169399375105820974944592307816')
    assert (D(2).sqrt()**2).contains(2)
    assert (D(0,3)*D(1,4)).contains(0)
    return dict(bits=BITS,interval_pairs=360)
if __name__=='__main__':print(test())

