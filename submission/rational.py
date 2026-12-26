"""Rational certificates of two quadratic lower bounds."""
from fractions import Fraction as Q
from math import isqrt

def require(x):
    if not x:raise ArithmeticError("comparison failed")

def root(x):
    # Only upper bounds on square roots are needed.
    z=1<<32
    require(x>=0)
    return Q(1+isqrt((x.numerator*z*z)//x.denominator),z)

def opposite(box):
    (a,A),(b,B),(s,S),(y,Y)=box
    lo=min(a*t+b*(1-t) for t in (s,S))
    hi=max(A*t+B*(1-t) for t in (s,S))
    d=max(0,(1-B)*(1-S)-(1-a)*S,(1-A)*s-(1-b)*(1-s))
    D=max((1-b)*(1-s)-(1-A)*s,(1-a)*S-(1-B)*(1-S))
    L=5+6*lo+5*lo**2+d**2
    R=4+4*a*b+min(2*(1-A)*(1-B)*t*t+4*(a+b)*(1-t*t) for t in (y,Y))
    M=(4-2*root((1-a)*(1-b))*Y)*(1-hi)-4*root(A*B)*D
    return L,M,R

def adjacent(box):
    (j,J),(k,K),(s,S)=box
    a=0 if j<=0<=J else min(j*j,J*J)
    b=0 if k<=0<=K else min(k*k,K*K)
    A=max(j*j,J*J)
    B=max(k*k,K*K)
    lo=min(a*t+b*(1-t) for t in (s,S))
    hi=max(A*t+B*(1-t) for t in (s,S))
    c=(1-J)*(1+k)
    e=(1+j)*(1-K)
    v=2*(1+min(j*k,j*K,J*k,J*K))
    r=(1-A)*(1-B)
    w=(1-a)*(1-b)
    t=min(s*(1-s),S*(1-S))
    L=6+4*lo+6*lo**2+4*r*t
    M=c*max(1-hi,2*(1-hi)-2*root(w*min(Q(1,4),S*(1-s))))
    R=c*c+v*v+e*e+2*r
    R=min(R,R/2+e*max(v,2*v-2*root(w)))
    return L,M,R

def certify(fn,limit,target):
    z,o=Q(0),Q(1)
    unit=(z,o)
    if fn==opposite:
        init=((z,limit),(z,limit),unit,unit)
        weights=[1,1,1,Q(3,5)]
    else:
        init=((-limit,limit),(-limit,limit),unit)
        weights=[1,1,Q(1,2)]
    stack=[(init,0)]
    leaves=depth=0
    while stack:
        box,h=stack.pop()
        L,M,R=fn(box)
        if L>=target and R>=target and (L-target)*(R-target)>=max(0,target-M)**2:
            leaves+=1
            depth=max(depth,h)
            continue
        require(h<60)
        j=max(range(len(box)),key=lambda i:(box[i][1]-box[i][0])*weights[i])
        a,b=box[j]
        mid=(a+b)/2
        for part in [(a,mid),(mid,b)]:
            stack.append((box[:j]+(part,)+box[j+1:],h+1))
    print(fn.__name__,limit,target,leaves,depth,flush=True)

def main():
    certify(opposite,Q(4,5),Q(69,20))
    certify(adjacent,Q(4,5),Q(69,20))
    certify(adjacent,Q(9,10),Q(10,3))
if __name__=="__main__":main()
