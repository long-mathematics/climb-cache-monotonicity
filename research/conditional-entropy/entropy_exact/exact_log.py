"""Small exact helpers: rational enclosures and finite log-linear expressions."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

@lru_cache(maxsize=None)
def log_interval(a, terms=40):
    """Enclose log(a) using rational artanh series; a>0 is rational."""
    a=F(a)
    if a<=0: raise ValueError('logarithm requires a positive rational')
    k=a.numerator.bit_length()-a.denominator.bit_length()
    scale=F(2)**k
    while a<scale:k-=1;scale/=2
    while a>=2*scale:k+=1;scale*=2
    def series(z):
        total=F(0);power=z;z2=z*z
        for j in range(terms):
            total+=2*power/(2*j+1);power*=z2
        tail=2*power/((2*terms+1)*(1-z2))
        return total,total+tail
    l2,u2=series(F(1,3))
    y=a/scale;lo,hi=series((y-1)/(y+1))
    return (lo+k*l2,hi+k*u2) if k>=0 else (lo+k*u2,hi+k*l2)

def sqrt_interval(a,digits=45):
    """Rational enclosure of the nonnegative square root."""
    a=F(a)
    if a<0: raise ValueError('negative radicand')
    if a==0:return F(0),F(0)
    scale=10**digits
    k=isqrt((a.numerator*scale*scale)//a.denominator)
    lo,hi=F(k,scale),F(k+1,scale)
    assert lo*lo<=a<=hi*hi
    return lo,hi

def decimal_enclosure(iv,digits=30):
    """Outward decimal strings, not rounded point approximations."""
    scale=10**digits
    low=(iv[0].numerator*scale)//iv[0].denominator
    high=-((-iv[1].numerator*scale)//iv[1].denominator)
    def fmt(k):
        sign='-' if k<0 else '';k=abs(k)
        return f'{sign}{k//scale}.{k%scale:0{digits}d}'
    return {'lower':fmt(low),'upper':fmt(high)}

class LogForm:
    """constant + sum(coeff[base]*log(base)), with exact rational coefficients."""
    def __init__(self,constant=0,coeff=None):
        self.constant=F(constant);self.coeff={}
        if coeff:
            for base,value in coeff.items():self.add_log(base,value)
    def copy(self):return LogForm(self.constant,self.coeff)
    def add_log(self,base,value=1):
        base=F(base);value=F(value)
        if base<=0:raise ValueError('log base must be positive')
        if base==1 or value==0:return self
        value+=self.coeff.get(base,F(0))
        if value:self.coeff[base]=value
        else:self.coeff.pop(base,None)
        return self
    def add(self,other,scale=1):
        scale=F(scale);self.constant+=scale*other.constant
        for base,value in other.coeff.items():self.add_log(base,scale*value)
        return self
    def scaled(self,scale):return LogForm().add(self,scale)
    def interval(self):
        low=high=self.constant
        for base,value in self.coeff.items():
            a,b=log_interval(base)
            if value>=0:low+=value*a;high+=value*b
            else:low+=value*b;high+=value*a
        return low,high
    def __eq__(self,other):
        return self.constant==other.constant and self.coeff==other.coeff
    def json(self):
        return {'constant':str(self.constant),'log_coefficients':{str(k):str(v) for k,v in sorted(self.coeff.items())}}
