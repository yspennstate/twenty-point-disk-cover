"""Exact rational checks for LGRAPH022, with no nonstandard dependencies.
From code/ run python3 bounds.py
Sizes: Taylor degrees 10 and 12 for cos, 9 and 11 for atan, 64 bins per variable.
Seed: none. All inequalities are deterministic. No calls to libm.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
import sys

def require(ok):
    if not ok:
        raise ArithmeticError("failed comparison")

def sqrt_lo(v):
    v = Q(v)
    m = 10**14
    n = isqrt(v.numerator*m*m // v.denominator)
    require(n*n <= v*m*m < (n+1)**2)
    return Q(n,m)

def sqrt_hi(v):
    return sqrt_lo(v) + Q(1,10**14)

def atan(x, k):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(k+1))

def cos(x, k):
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(k+1))

def arc(x, lo, hi):
    require(0 < lo < hi < 1 and cos(lo,5) > x > cos(hi,6))
    return lo,hi

def check(name, lo, hi, lower=None, upper=None):
    require(lo <= hi)
    if lower is not None:
        require(Q(lower) < lo)
    if upper is not None:
        require(hi < Q(upper))
    # Display an outward-rounded interval with ten decimal places.
    den = 10**10
    def render(n):
        return f'{n//den}.{n%den:010d}'
    print(f'{name:<37} [{render(lo*den//1)}, {render(-((-hi*den)//1))}]')

print('command: python3 bounds.py')
print('python:',sys.version.split()[0], 'seed: none (exact arithmetic)')
print('cos degrees 10/12, atan degrees 9/11, sqrt scale 10^14, 64 bins per variable')
a,h = Q('0.97'),Q('0.03')
b = 1+h
# tan(4 atan(1/5) - atan(1/239)) = 1 with the angle in (0,pi/2).
x,y = Q(1,5), Q(1,239)
t = 2*x/(1-x*x)
t = 2*t/(1-t*t)
require((t-y)/(1+t*y)==1)
pl = 16*atan(x,5)-4*atan(y,4)
pu = 16*atan(x,4)-4*atan(y,5)
check('pi',pl,pu,'3.1415926','3.1415927')
al,au = 2*sqrt_lo(3)*a*a,2*sqrt_hi(3)*a*a
check('fundamental area A',al,au,'3.259','3.26')
gl,gu = arc(a,Q('.2455655175'),Q('.2455655176'))
fl,fu = arc(a/b,Q('.3430071080'),Q('.3430071081'))
check('gamma(1)',gl,gu)
check('gamma(b)',fl,fu)
require(3*b*b<4*a*a and 2*a*sqrt_lo(3)>1+b)
require(1+b < 4*a*a and b*b < 4*a*a-1)
require(Q('1.2')**2 < 1+a and Q('1.2')**2 > h*h)
# Nonpositive numerator in the aperture derivative for d >= 6/5.
D = Q('1.2')
require(2*(1+b*b-D*D) < a*sqrt_lo((1+a+D)*(D*D-h*h)))
Plo = 6*(gl-a*sqrt_hi(1-a*a))
Phi = 6*(gu-a*sqrt_lo(1-a*a))
Blo = 6*(b*b*fl-a*sqrt_hi(b*b-a*a))
Bhi = 6*(b*b*fu-a*sqrt_lo(b*b-a*a))
ol,ou = Plo/au,Phi/al
ql,qu = 1-pu/al+ol,1-pl/au+ou
wl = (pl*(b*b-1) - Bhi + Plo)/au
wu = (pu*(b*b-1) - Blo + Phi)/al
check('gap Q',ql,qu,'.05409','.05410')
check('overlap O',ol,ou,'.01795','.01796')
check('shallow gap W',wl,wu,'.02533','.02534')
check('expected initial defects',15*ql+19*ol,15*qu+19*ou,'1.152','1.153')
check('near bound',h*h/au,h*h/al,upper='.00028')
G = 4*b*h*sqrt_hi(h)/(3*al)*(1-6*(2*gl+3*fl)/(5*pu))
U = 8*h*h/(al*pl)*sqrt_hi(2/a)*sqrt_hi(2/(a*(1+a)))*Q(17,40)
require(Q(3,5)**2/2<Q(17,40)**2)
check('gap blocker upper estimate',0,G,upper='.00092')
check('overlap blocker upper estimate',0,U,upper='.00044')
def total(g,u):
    return 30*Q('.05410')+19*Q('.01796')-15*Q('.02533')+270*g+342*u
m = total(Q('.00092'),Q('.00044'))
check('primary rounded total',m,m,upper='2')
# Alternative derivation: projection, chord lengths and monotone sums.
check('alternative near estimate',0,(2+h)*h*h/(2*al*a),upper='.00030')
require(Q('1.27')/(2*D*a)<Q('.55'))
require(Q('.9')+Q('.55')*h < Q('.92'))
require(Q('.55')/sqrt_lo(1-Q('.92')**2)<Q('1.5'))
check('intermediate gap estimate',0,wu*Q('1.5')*h/pl,upper='.00037')
check('intermediate overlap estimate',0,ou*Q('1.5')*h/pl,upper='.00026')
K = Q('1.031')
require((1-Q('.23')/4)*K*K>1)
N = 64
G2 = 0
M = 0
for i in range(N):
    l,r = Q(i,N),Q(i+1,N)
    G2 += (1+h*r)*(1-6*sqrt_lo(2*(1-a/(1+h*l)))/pu)*sqrt_hi(h*r)
    M = max(M,sqrt_hi(r)*(1+2*(1-l)*sqrt_hi(1-l))/3)
G2 *= 2*K*h/(al*N)
U2 = 8*h*h*K*sqrt_hi(2/a)*M/(al*pl)
check('alternative maximum estimate',0,M,upper='.415')
check('alternative gap estimate',0,G2,upper='.000945')
check('alternative overlap estimate',0,U2,upper='.000435')
n = total(Q('.000945'),Q('.000435'))
check('alternative rounded total',n,n,upper='2')
# Joint bounds in the paper, in millionths.
require(Q('3.2593732') < al < au < Q('3.2593733'))
require(G < Q('.0009182') and U < Q('.0004391'))
coef=U*Q(40,17)
check('double integral prefactor',0,coef,upper='.00104')
# Coefficients in increasing order for 920*(1+r^2/2-r)+1040*r*(1-3r^2/5)
polynomial=[920,1040-920,460,-1040*Q(3,5)]
p=Q(3,5)
v,w,c=Q('1022.816'),Q('1.92'),Q('288.8')
require(polynomial == [v+w*p-c*p*p, -w+2*c*p-624*p*p,1248*p-c,-624])
require(v+w*p < 1030)
require(920*(sqrt_hi(2)-1)+260 < 1030)
require(3*280 < 880 and Q('1.94')**2 > 1+b)
require(Q('1.94') == 2-2*h)
require(920*(sqrt_hi(3)-sqrt_lo(2))+2*260 < 880)
require(32*Q('.05410')+20*Q('.01796')-16*Q('.02533')+
        304*Q('.00092')+380*Q('.00044') == Q('2.132'))
# Independent sums on r=sqrt(e/h) with N intervals, each with N radial bins.
# l for r is a lower bound. The chord difference decreases with r.
def chord_gap(l):
    area=0
    for i in range(N):
        t0,t1 = Q(i,N),Q(i+1,N)
        term=1-6*sqrt_lo(2*(1-a/(1+h*t0)))/pu
        require(term>0)
        area += (1+h*t1)*term*(sqrt_hi(l*l+t1)-l)
    return 2*K*h*sqrt_hi(h)*area/(al*N)

J=0
for j in range(N):
    l,r=Q(j,N),Q(j+1,N)
    alt=8*h*h*K*sqrt_hi(2/a)/(al*pl)*r*(1+2*(1-l*l)*sqrt_hi(1-l*l))/3
    J=max(J,chord_gap(l)+alt)
check('joint chord bound (0 <= e/h <= 1)',0,J,upper='.00096')
check('joint chord bound (e/h >= 1)',0,chord_gap(1)+U2,upper='.00096')
require(2*Q('.000435')<Q('.00089'))
require(Q('.00037')+2*Q('.00026')==Q('.00089'))
# For close mixed pairs the double at the ordinary point cannot lose a mark
# as a blocker. Only the other two events count.
require(2*Q('.00030')<Q('.00089'))

def grouped(count,oo,mixed,mm):
    k=count-4
    fixed=2*k*Q('.05410')+count*Q('.01796')-k*Q('.02533')
    return fixed+Q(k*(k-1)*oo+4*k*mixed+12*mm,10**6)
for count,target,alternative in [(19,'1.85867','1.84451'),(20,'1.99392','1.97770')]:
    cost=grouped(count,1030,880,440)
    altcost=grouped(count,960,890,435)
    require(cost==Q(target) and altcost==Q(alternative))
    check(f'primary grouped cost, n={count}',cost,cost,upper='2')
    check(f'alternative grouped cost, n={count}',altcost,altcost,upper='2')
    check(f'primary success lower bound, n={count}',1-cost/2,1-cost/2,lower='0')
print('PASS')
