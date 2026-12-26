"""Independent rational calculations and negative controls."""
from fractions import Fraction as Q
from rational import require,certify,opposite,adjacent

def f(m,s):
    return 1+m*m/24+s*s/4+(m-s)**2/20+(24-2*m)**2/576
def g(k,m,s):
    return 1+s*s/4+(m-s)**2/20+5*k*(24-m)**2/(24*400)
def deriv(h,x,y):
    return (h(x+1,y)-h(x-1,y))/2,(h(x,y+1)-h(x,y-1))/2

def tangent(m,s,ma,sa):
    g1,g2=deriv(f,m,s)
    require(g1>0 and g2>0)
    def q(x):return f(m,s)+g1*(ma(x)-m)+g2*(sa(x)-s)
    a=(q(1)+q(-1))/2-q(0)
    b=(q(1)-q(-1))/2
    require(a>0)
    return q(-b/(2*a))

three=tangent(Q(79,50),Q(2,5),lambda x:5*(x*x+(1-x)**2)-1,
              lambda x:5*(x*x+(1-x)**2/Q(3))-1)
two=tangent(Q(8,5),Q(63,100),lambda x:20*(x*x+(Q(1,2)-x)**2)-1,
            lambda x:18*x*x+10*(Q(1,2)-x)**2-1)
require(three==Q(10184599127,5171400000)>Q(246,125))
require(two==Q(4833485081,2414700000)>2)
for k,s,expected in [(Q(69,20),Q(1,4),Q(4103,2048)),
                     (Q(10,3),Q(73,132),Q(185875,92928))]:
    h=lambda x,y:g(k,x,y)
    m=Q(3,2)
    a,b=deriv(h,m,s)
    require(h(m,s)==expected>2 and a>0 and b>=0)
    print('support',k,a,b,expected)
print('tangents',three,two)
root2=Q(1414214,10**6)
m=Q(49,625)-Q(1,13)
eps=Q(38431,10**6)
require(root2**2>2 and eps**2>m and Q(1,13)+eps<Q(34,100)**2)
for r,z,u,v in [(Q(1,250),Q(246,5),4232,4238),(Q(1,60),50,5502,5546)]:
    t=root2*r
    require(eps+t*(Q(68,100)+t)<Q(u,10**5)<Q(v,10**5))
    require(Q(v,10**5)**2<z/Q(625)-Q(1,13))
t=Q(19,100)**2
require((1-t)**4*Q(29,320)+Q(6,25)*(1-t)**2*t**2>Q(4907,62500))
print('radii passed')
for fn,cap in [(opposite,Q(4,5)),(adjacent,Q(4,5)),(adjacent,Q(9,10))]:
    try:certify(fn,cap,Q(4))
    except ArithmeticError:print('raised target rejected',fn.__name__,cap)
    else:raise ArithmeticError("accepted a false target")
