"""Moment inequalities for the weighted pair measure and five-atom recurrence."""
import pentspec_cover as p
from pentspec_cover import R, printrow, dk
one=R(1)
zero=R(0)

def coefficients(data,qd):
    out=[]
    for t in [10,15,20,25,30,35,40,45,50,60,70,80,90,100]:
        u=R(t)/100
        v=d=c=zero
        for row in data:
            x,f=row[-2],row[-1]
            a=f*x/(x+u)
            v+=a
            d+=a/(x+u)
            c+=a/((x+u)*(x+1))
        A=v+u*d+u*u*c
        B=-d-2*u*c
        assert A<qd and B+c/2<0 and c>0
        out.append((A.lower(),(B+c/2).lower(),(c/8).lower(),(qd-A).lower()))
    return out

def positive(x):
    return max(zero,x.lower())
