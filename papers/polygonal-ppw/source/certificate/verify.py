"""Pentagon budget, pair and density checks."""
import pentspec_pairturns as t
from spectral import R, D, dk, one, zero, p, printrow, variance, step
from radius import density,boundary,product

def boxes(C,cf,U,s,v,w0,slope,yn,max4):
    Q2,Q3,QD=U
    pos=t.positive
    peaks=[zero]*7
    count=0
    for u in range(12):
        x,y=R(u)/400,R(u+1)/400
        # This budget replaces w0 within this slice.
        w=(w0-slope*x*x).upper()
        if w<0:continue
        z=v/(1-y*y)
        den=(1-y*y)*(1-z*z)
        assert den>0
        for h in range(170):
            l,r=R(h)/200,R(h+1)/200
            S=6*x*x+4*s*s+2*l*l
            if l>max4 or R('1.497')*S>w: break
            # Five-atom recurrence and Newton identities.
            L=pos(l-y*y-z*y*v)
            T=(r+y*y+z*y*v)/den
            assert T<1
            Z=pos(L*(1-z)-z*y)
            Y=z*y+T*z+T
            U3=z*(1+T*y)
            U2=y*(1+T)
            b1=2*Z**2/(5+Y**2+2*(U2+U3))
            b2=pos(2*s*(1-T*y)-(3+2*T)*y-Y**2)**2/5
            ba=max(b1.lower(),b2.lower())
            m5=pos(den*(1-T*T)-z*(y+T)*r-U2*v-U3*y)
            m6=pos(Z*m5-(U2+U3)*(r+v)-(T+z*(y+T))*y)
            p4=pos(l-y*y)/2
            p5=pos(2*m5/5-2*y*v/3)
            p6=pos(m6/3-y*r/2-2*v*v/9-y**3/6)
            used=C[2]*x*x+C[3]*4*s*s/9+C[4]*p4*p4+C[5]*p5*p5+C[6]*p6*p6
            if used>yn: continue
            H5=(1-m5*m5)/2
            assert H5>0
            if any(A*S+B*H5+CC*(l*l+m6*m6)+Q*ba>w for A,B,CC,Q in cf):
                continue
            bc=(w-R('1.497')*S)/(QD[0]-R('1.497'))
            for A,B,CC,Q in cf:
                bc=min(bc.upper(),((w-A*S-B*H5-CC*(l*l+m6*m6))/Q).upper())
            cap=(1+(4*pos(bc.upper())/5).sqrt()).upper()
            for g,h0 in [(one,one),(R('1.2'),R('1.5')),(R('1.5'),R('1.8')),(R('1.1'),R('1.8'))]:
                cap=min(cap,(5*(2+2*g*g+h0*h0+2*((g*g+2*h0)*y+2*g*v+r))/(2+2*g+h0)**2).upper())
            arc=2*(y.asin()+z.asin()+T.asin())/5
            vals=[v,r,T,arc,cap,Q2[1]*y*y+Q3[1]*v*v,y]
            count+=1
            peaks=[max(a,b.upper()) for a,b in zip(peaks,vals)]
    return count,peaks
def cover():
    assert p.ctx.threads==1 and p.ctx.prec==p.precision and D==1024 and p.M==20*D
    top,low,base,U,hi,prim,data,y,p2,ucap=p.setup()
    gap=p.spacing(data,U)
    assert y<R('1.876') and p2<R('.04347') and ucap<R('.821')
    m0,a,xsq=variance()
    assert m0<R('2.77') and a<R('.030') and xsq<R('.127')
    a=R('.030')
    assert hi[2]==hi[3] and hi[2]>max(hi[:2])
    cf=t.coefficients(data,U[2][0])
    assert all(A>0 and B<0 and C>0 and Q>0 for A,B,C,Q in cf)
    C=[zero,zero]+[dk(k)[0]*5**5 for k in range(2,7)]
    assert U[1][0]*R('.45')**2>ucap
    peaks=[zero]*11
    counts=[0,0,0,0]
    total=0
    beta=boundary(a,R(".338"),R("1.387"))
    minW,maxV,maxP=one,zero,zero
    print('cell columns: j boxes 5wd E signed y m3 m4 alpha4 angle turn u m2 Wmin V1 product',flush=True)
    for j in range(45):
        s,v=R(j)/100,R(j+1)/100
        u0=U[1][0]*s*s
        rem=(y-C[3]*4*s*s/9).upper()
        if rem<0:
            counts[0]+=1
            continue
        d=(a*a+2*(rem/C[4]).sqrt()).upper()
        assert 0<d<R('.85')
        W,_=density(a,v,d,False)
        yn,c,m=step(y,W,p.radial_moments(W,prim),top,low,base,m0,xsq,R('1.20'))
        rates=p.price(data,W,U,(8*D,8*D),None,c)
        l=min(rates[:2])
        z=min(rates[2:])
        assert l>z>0
        w=((m-l*u0)/z).upper()
        if w<0:
            counts[1]+=1
            continue
        ee=(w+u0).upper()
        er=(hi[2]*w+max(hi[:2])*u0).upper()
        count,vals=boxes(C,cf,U,s,v,(5*w).upper(),(5*l*U[0][0]/z).lower(),yn,d)
        if count==0:
            counts[2]+=1
            continue
        counts[3]+=1
        total+=count
        W2,V=density(a,v,vals[1],True)
        v2=V[D]
        e=product(W2,V,beta)
        minW,maxV,maxP=min(minW,W2[0]),max(maxV,v2),max(maxP,e)
        printrow('cell '+str(j)+' '+str(count),5*w,ee,er,yn,*vals,W2[0],v2,e)
        peaks=[max(x,b.upper()) for x,b in zip(peaks,[5*w,ee,er,yn,*vals])]
    print('m3 cells by norm exclusion, price exclusion, pair exclusion, retained',*counts)
    assert sum(counts)==45
    print('total',total)
    printrow('peaks',*peaks)
    printrow('density extrema',minW,maxV,maxP)
    assert total>0
    for x,cap in zip(peaks,['3.719','.779','.339','1.7929','.338','.761','.769','.411','1.387','.517','.0421']):
        assert x<R(cap),(x,cap)
    assert R('1.7929')<R('1.339')**2
    assert 1-2*(peaks[0]/(5*U[2][0])).sqrt()>R('.288')
    assert peaks[0]<gap
    assert minW>R('.451') and maxV<R('2.227') and maxP<R('.110')
    for x,cap in zip(peaks,['3.679','.764','.333','1.770','.331','.751','.759','.406','1.374','.491','.0301']):
        assert x<R(cap),(x,cap)
    assert minW>R('.4569') and maxV<R('2.131') and maxP<R('.1013')
    printrow('turn lower, d/H upper, exponent upper',1-2*(peaks[0]/(5*U[2][0])).sqrt(),peaks[3].sqrt(),beta)
    print('All replacement inequalities verified under the stated inputs.')
if __name__=='__main__':cover()
