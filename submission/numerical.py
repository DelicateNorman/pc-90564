"""Independent tests on complex amplitudes. The proof uses no sampling."""
import numpy as np
from itertools import product
rng=np.random.default_rng(90564)
w=np.exp(2j*np.pi/5)
I=np.eye(5)
idx=np.arange(5)
D=np.array([np.roll(I*w**(b*idx),a,axis=0) for a,b in product(idx,repeat=2)])
full=np.array([[np.kron(a,b) for b in D] for a in D])
si=np.indices([5,5]).reshape(2,25)
add=si[:,:,None]+si[:,None,:]
sub=si[:,:,None]-si[:,None,:]

def random(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
def unit(x):return x/np.linalg.norm(x)
def check(b):
    if not b:raise ArithmeticError("numerical check")
def audit(c):
    x=c.ravel()
    h=x.conj()@full@x
    total=np.sum(np.abs(h)**4)/25
    T=c[tuple(add%5)]*c[tuple(sub%5)]
    check(abs(total-np.sum(np.linalg.svd(T,compute_uv=False)**4))<1e-10)
    return total,np.sum(np.abs(h)**4,axis=0)/5,T

def test(first,second,j,k,u):
    U=unit(random(5))*np.sqrt(u)
    V=unit(random(5))*np.sqrt(.5-u)
    c=np.zeros((5,5),complex)
    for pair,v,d in [(first,U,j),(second,V,k)]:
        c[list(pair)]=np.sqrt([1+d,1-d])[:,None]*v
    c*=np.exp(1j*random((5,1)).real)
    p,Z,_=audit(c)
    check(625*p>50)
    a,b=j*j,k*k
    height=np.array([abs(x.conj()@D@y)**2 for x,y in [(U,U),(V,V),(V,U),(U,V)]])
    A,B,C,E=height
    if max(a,b)<=.8:
        K=3.45 if first==(1,4) or max(abs(j),abs(k))<=.8 else 10/3
        check(np.all(Z+1e-11>=K*height.sum(axis=0)**2))
    # Rebuild the three-position lower bound in each nonzero shift.
    lower=4*((1+a)*A+(1+b)*B)**2
    for d in (1,2,3,4):
        q=[abs(c[(x+d)%5].conj()@D@c[x])**2 for x in [(d*i)%5 for i in (1,2,3)]]
        X,Y,L=q
        lower+=(X+Y+L)**2+2*X*L+2*Y*(np.sqrt(X)-np.sqrt(L))**2
    check(np.all(Z+1e-11>=lower))
    if max(a,b)<=.8:check(np.all(lower+1e-11>=K*height.sum(axis=0)**2))

for first,second in [((1,4),(2,3)),((1,2),(3,4))]:
    for _ in range(100):test(first,second,*rng.uniform(-1,1,2),rng.uniform(0,.5))
    for j,k in product([-1,-.8,0,.8,1],repeat=2):
        for u in (0,.25,.5):test(first,second,j,k,u)
    print('pair tests',first,second,175)

for _ in range(60):
    c=random((5,5))
    c[0]=0
    c[1:4]=random((3,1))*c[1]
    check(audit(unit(c))[0]*625>49.2)
print('three plus one',60)

for radius,first in [(.19,True),(.14,False)]:
    for _ in range(40):
        c=random((5,5))
        v=c[-idx] if first else c[-idx][:,-idx]
        o=unit(c-v)
        e=unit(c+v)
        p,_,F=audit(o)
        if first:
            check(p>=29/320-1e-11)
            T=F.reshape(5,5,5,5)
            check(np.max(abs(T+T.transpose(2,1,0,3)))<1e-11)
        else:check(p>=1/12-1e-11 and np.linalg.norm(F+F.T)<1e-11)
        p2,_,_=audit(np.sqrt(1-radius**2)*o+radius*e)
        t=radius**2
        check(p2>49/625 and p2+1e-11>=(1-t)**4*p+6*(1-t)**2*t**2/25)
    print('odd tests at',radius,40)
x,y=np.indices([5,5])
c=w**((2*x**3+2*x*y*y)%5)/5
check(abs(625*audit(c)[0]-49)<1e-10)
print('trace cubic attained 49')
