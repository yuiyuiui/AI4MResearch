"""Displacement and source-fraction cover. Inputs from affine5link_kernel.py."""
from affine5link_radial import R,PI,one,root5,root2,max0,norm,Radial
from time import monotonic

q2,q3,qd=map(R,['36.19413','4.2059','5.88336'])
I=R('1.497')
c=(5-root5)/2
d=5-c
gamma=R('.70')
knot=[(R(x),R(y)) for x,y in (('.4','2.49'),('.45','2.35'),('.5','2.23'),('.55','2.12'),
                           ('.6','2.02'),('.65','1.94'),('.74','1.80'))]
D1,D2,D3,T2,T3=map(R,['1.32131','.58381','.37670','.41132','.66553'])


def angle():
    e=R('.40')
    a=1/q2.sqrt()
    b=1/q3.sqrt()
    f=(5/(2*I)).sqrt()
    p=b/(1-e**2*a*a)
    den=(1-e**2*a*a)*(1-e**2*p*p)
    extra=(e*a*a+e**2*p*a*b)/den
    arg=f/den+extra
    assert den>0 and e*arg<1
    value=R('.4')*(norm(norm(a,b)/(1-e*e*a*a),f/den)+extra)/(1-e*e*arg**2).sqrt()
    assert value<gamma and 5*e*gamma<2*PI
    print('angle',value.str(9))


def lo(x):
    return max(R(0),x.lower())


def posqrt(x):
    return max0(x).sqrt().upper()


def lowerI(z):
    for t,v in knot:
        if z<t:
            return v
    return I


def small(*args):
    return min(a.upper() for a in args)


def test(rad,box,cap):
    (x,X),(y,Y),(a,A)=box
    if x+y+a>1:
        return None
    e=cap
    O=max0(1-x-y-a)
    X,Y,A=small(X,1-y-a),small(Y,1-x-a),small(A,1-x-y)
    b=posqrt(A/qd)
    b2=lo(a/R('5.884'))
    M2,M3=posqrt(X/q2),posqrt(Y/q3)
    M4=posqrt(5*(1-x-y)/(2*I))
    u=gamma
    for _ in range(8):
        delta=small(2*gamma,R(10).sqrt()*u)*e
        z1=(PI/5+delta/2).sin()**2
        z2=(2*PI/5+delta/2).sin()**2
        w=(R('1.5').sqrt()*b*e)
        factor=(1-25*delta**2/24)
        assert delta<PI/5 and w<R('.375') and factor>0
        k=(1-w)**2*factor**2/2
        l1=k*lowerI(z1)/z1
        l2=k*I/z2
        f1=(c*l1+d*l2).lower()
        f2=(d*l1+c*l2).lower()
        assert f2>=f1>0
        u=small(u,posqrt(O/f1))
        V=1+2*b*e
        z=root2*e*(b*u+V*u*u/2)
        w1=small(u+z,b)
        w2=small(b,root2*((3*M2+2*M3)/5+3*e*V*u*u))
        if w1*w1+w2*w2<b2:
            return None
        umin=lo(lo(b2-w2*w2).sqrt()-z)
        if umin>u or f1*umin**2>O:
            return None
        u2=small(posqrt((O-f1*umin**2)/f2),u,
                 root2*((M2+M3)/5+e*(b*u+V*u*u*(R('.5')+7*e*u/3))))
        u=small(u,norm(w1+z,u2))
        if x>0:
            m2,m3,m4=small(R('.0291'),M2*e),M3*e,M4*e
            m5=1-R('12.5')*V*e**2*u**2
            m7=small(m2+5*V.sqrt()*u*e,2*m2+m3+25*V*e**2*u**2)
            p7=2*m7/7+2*m2/5+(m3*m4+m2*m2*m3)/3
            excess=lo(R('.4')*m5-2*m2*m3/3-R('.803')*2*m3/3-R('.332')*p7)
            disc=R('5.71')*excess**2
            assert disc<R('2.06')
            e=small(e,R('36.195').sqrt()*(R('2.06')-disc)/(R('.0227')*3125*x.sqrt()))
    lin=small(norm(D1*w1,D2*w2+T2*u2),norm(D1*b,T2*u2/(1-(D2/D1)**2).sqrt()))/root2
    shear=small((D3*w2+T3*u2)/root2,
               R('.04394')*w2/root2+T3/2*(M2+2*e*(b*u+V*u*u)))
    C=sum(rad.remainder(e,b,u,w1,w2,z,u2))
    cost=e*(lin+shear/10)+R('1.02').sqrt()*e**2*C
    return cost.upper(),(e,b,u,w1,w2,z,u2,lin,shear,C)


def cover(rad,cap,threshold,depth=25):
    cap,threshold=R(cap),R(threshold)
    assert cap<R('.40') and (threshold==0 or cap**2*threshold>R('.0307'))
    start=((threshold,R('.37')),(R(0),one),(R(0),one))
    tick=monotonic()
    totals=[0,0,0]
    best=R(0)
    def visit(box,k):
        nonlocal best
        result=test(rad,box,cap)
        if result is None:
            totals[0]+=1
            return
        value,detail=result
        if value<R('.1'):
            best=max(best,value)
            totals[1]+=1
            return
        if k==0:
            print('remaining',[[float(x) for x in p] for p in box],float(value),[float(t) for t in detail])
            raise AssertionError("unresolved")
        totals[2]+=1
        i=max(range(3),key=lambda i:float(box[i][1]-box[i][0])*(2,1,3)[i])
        a,b=box[i]
        m=(a+b)/2
        for v in ((a,m),(m,b)):
            visit(box[:i]+(v,)+box[i+1:],k-1)
    visit(start,depth)
    print('cap',cap.str(4),'threshold',threshold.str(5),'passes',totals,'worst',best.str(9),
          'seconds',round(monotonic()-tick,2))


if __name__=='__main__':
    angle()
    rad=Radial(80,8)
    print('radial remainder beyond 32',rad.tail.str(9))
    cover(rad,'.255','0')
    cover(rad,'.383','.21')
    print('PASS')
