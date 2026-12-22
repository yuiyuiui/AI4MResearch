"""Improved common phase row for an interval of counts."""
from balance_phase import R,ctx,D
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def common(n,n2,diagonal,total,gap):
    A=R(diagonal)
    B=R(total)
    d=R(gap)/100
    pi=R.pi()
    h=R(1)/n
    f=R('1.2')*h
    mesh=64
    deg=R('.99')*pi*d
    assert n*(pi*d/n).sin()>deg
    delta=deg**2
    aa=[R(0)]*(4*mesh+1)
    bb=[R(0)]*(4*mesh+1)
    F=R(0)
    C=R(0)
    co=[R(0)]*(100-gap)
    for i in range(10*D):
        t=R(i)/D
        v=R(i+1)/D
        w=R(8)/3*max((1-f*v).lower(),(-2*f*v).exp().lower())
        val=w*t**7/(D*v.sinh()**2)
        k=min(4*mesh,i*mesh//D)
        aa[k]+=val
        bb[k]+=val/(delta+v*v)
        F+=val/(pi*pi*d*d+v*v)
        if 3*D<=i<4*D:C+=w*t**4/D
    for k in range(4*mesh-1,-1,-1):
        aa[k]+=aa[k+1]
        bb[k]+=bb[k+1]
    for i in range(10*128):
        t=R(i)/128
        v=R(i+1)/128
        w=R(8)/3*max((1-f*v).lower(),(-2*f*v).exp().lower())
        val=w*t**7/(128*v.sinh()**2)
        for j in range(100-gap):
            co[j]+=val/(v*v+(pi*(d+R(j+1)/100))**2)
    cr=min((z*((pi*(1-d-R(i)/100)).sin()/(pi*(1-d-R(i)/100)))**2).lower() for i,z in enumerate(co))
    gapcost=F*(pi*d).sin()**2/(pi*d)**2
    print(n,'gap', (2*A*gapcost/(2*A+gapcost)).str(9),cr.str(9),C.str(9))
    assert 2*A*gapcost/(2*A+gapcost)>B and B/A<R('.5')
    assert R(4)/3*(R(120)/16*R(5).zeta()-f*R(720)/32*R(6).zeta())>A
    assert B/A<R(n*(n-2))/(2*(n-1)**2) and delta>R(n*n)/(n*n-1)
    L=96
    rows=[]
    for k in range(1,L+1):
        x,y=(2*(R(2)/k).sqrt(),R(1)/k) if k<=n//2 else (4/R(k).sqrt(),R(2)/k)
        rows.append((pi**2*k*k,x,y))
    cut=64
    costs=[]
    for l in range(cut):
        d0=R(1)-R(l)/cut
        o=R(l+1)/cut
        price=1/(1-(B*d0*(n2-2)/(2*n2*A)).sqrt())**2
        Q=B*o*price/cr
        costs.append((d0,o,price,Q,Q.sqrt()))
    def row(t,v,tail=False):
        s1=R(8)/3/(R(L)**R('1.5')*pi*pi)
        s2=1/(R(L)**2*pi*pi)
        for z,x,y in rows:
            p=z/(t*t+z)**2
            s1+=p*x
            s2+=p*y
        # subtract a constant kernel on zero-sum vectors
        q=R(1)/3
        if t>0:
            u=R(0) if tail else v/v.sinh()**2
            q=min(q.upper(),((1/t.tanh()-u)/(2*t)).upper()) if not tail else 1/(2*t.tanh()*t)
        sub=(v/n2).tanh()/(2*v)
        nc=((n*(t/n).sinh()/t.sinh())**2 if t>0 else R(1))
        sub*=1-nc/(n*n)
        if v<=4:
            z=(t/t.sinh())**2 if t>0 else R(1)
            i=int(float(v)*mesh)
            b=z*((h*v).sinh()/(h*v))**2/((delta+t*t)*bb[i])
            a=z/aa[i]
        else:b=a=2/(C*t)
        def value(d0,o,pri,q2,q1):
            m=d0*(q-sub+(s1*q1+s2*q2)/2)/A
            g=o*pri*b
            assert m>0 and g>0
            return ((a+m+g+((a-m-g)**2+4*a*m).sqrt())/2).upper()
        val=max(value(*l) for l in costs)
        return [val,val*v,4*val*v/(v/2).tanh(),4*val*v/v.tanh()]
    r=[row(R(i)/mesh,R(i+1)/mesh) for i in range(8*mesh)]
    r.append(row(R(8),R(8),True))
    bounds=[max(x.upper() for x in col) for col in zip(*r)]
    s=R(0);q0=R(0)
    for i in range(8*mesh):
        t=R(i)/mesh
        v=R(i+1)/mesh
        x=t/n2;y=v/n
        p=(1-R('1.5')*x+R('1.2')*x*x)-R(2)/3*x**3+R(2)/7*x**4
        da=max((-y).exp().lower(),(1-y*y).lower())
        z=p*y.exp()/da
        b=t/((2*t).exp()-1) if i else R('.5')
        s+=z*z*2*v**3*b*r[i][1]/mesh
        q0+=z*z*2*v**3*b/mesh
    z=R(8)
    tail=bounds[1]*R('2.01')*z**4*(-(2-4*h)*z).exp()/(2-4*h-4/z)
    print('row',*[u.str(8) for u in bounds],R(4)/3*(s+tail).sqrt(),flush=True)
    print('J',*[max(z[2].upper() for z in r[i*32:]).str(5) for i in range(17)])
    from balance_phase import moment
    caps={12:('.0595','.0624','.476','.259','.408','.003','.046'),
        11:('.0663','.0648','.530','.280','.398','.0045','.064'),
        10:('.0787','.0714','.629','.322','.421','.0061','.076'),
        9:('.1081','.0874','.865','.433','.471','.0076','.082')}
    a0,b0,j0,l0,p0,d2,d5=map(R,caps[n])
    assert bounds[0]<a0 and bounds[1]<b0 and bounds[2]<j0 and bounds[3]<l0 and R(4)/3*(s+tail).sqrt()<p0
    for m in range(n,n2+1):
        for k in range(2,6):
            z=R(k*k)*((m-k)**3-(m-k))/(4*m**5*moment(0,m,k)*(m**3-m))
            f=d2 if k==2 else d5
            assert z*R(16)/3<j0*f and z*4<l0*f and z<b0*f and z*2/3<a0*f
            assert z*(q0+tail/bounds[1])<f*(3*p0/4)**2
            if n==12:
                for l,c in enumerate(['.476','.466','.42','.367','.326','.293','.267','.255','.255']):
                    t=R(l)/2
                    y=R(16)/3 if not l else min(R(16)/3,4/(t/2).tanh())
                    assert z*y/f<R(c) and max(v[2].upper() for v in r[l*32:])<R(c), (m,k,l,z*y/f)
    assert C>200
    print('primitive', (q0+tail/bounds[1]).str(5))
    return r,bounds,R(4)/3*(s+tail).sqrt(), q0+tail/bounds[1]
if __name__=='__main__':
    common(12,14,'7.31','1.56',63)
    common(11,11,'7.03','1.91',59)
    common(10,10,'6.70','2.34',54)
    common(9,9,'6.29','3.07',46)

