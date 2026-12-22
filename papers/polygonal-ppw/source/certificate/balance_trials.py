"""Norm bounds for periodic correctors, in units h^4 on the t cylinder."""
from balance_arithmetic import R,reg,rho,ctx,dk,regular
from math import factorial
import hessian_check as hc
from disk_forms import add,scale,spin,energy,Poly,ang,integral,product
if not __debug__:raise RuntimeError('assertions required')

def norm(n,f,m,diff=False,what='total'):
    s=Poly([])
    for k,p in f.items():
        if diff:
            if what!='theta':s+=(p.derivative().left_shift(1))**2
            if what!='radial':s+=(p*k)**2
        else:s+=p**2
    assert s[0].is_zero()
    return (sum(c*factorial(m)*R(n)**(m+1)/l**(m+1) for l,c in enumerate(s.coeffs()) if l)/(n*n if diff else 1)).sqrt()
def row(n):
    top,ma,rem=regular(n)
    h=R(1)/n
    c=(1/(1-h)**2+64*h*h).sqrt()
    coeff=[]
    vals=[]
    for i,z in enumerate([hc.U,hc.V]):
        s=z.f[i]
        f=spin({k:p for k,p in z.f.items() if k!=i},-i)
        A=[reg.A,reg.B][i]
        F=Poly([x for g in reg.series(i,reg.roots[i]) for x in [g,0]]).left_shift(i)*(2*A/reg.integral(i,0)).sqrt()
        prod=integral({0:s*F})/A+R(0,'1e-32')
        assert abs(prod)>R('.99') and prod*integral({0:s})>0
        if prod<0:prod=-prod;f=scale(f,-1)
        e0=energy({i:s},{i:s})+1-2*prod
        eps=z.eps
        u=z.Q.mid()
        e=(z.Q.rad()+eps*z.Q.upper())*h**R("-3.5")
        q=scale(f,u*n**4)
        qm=product(q,q)
        # |q|/(1-r^2) is bounded by the full sum before scaling
        ls=hc.q[['u','v'][i]]
        center=len(ls)//2
        raw=sum(sum(abs(l)*(R(2*j+abs((m-center)*n+i)+2)/2).sqrt() for j,l in enumerate(cs)) for m,cs in enumerate(ls) if m!=center)
        normz=sum(l*l for cs in ls for l in cs).sqrt()
        ww=(n*hc.S.form(1,R(0),R(0),2,'1',qm,2,(raw/normz*u*n**4)**2)).sqrt()
        # use a tighter tail on q by the same Jacobi coefficient bound
        a=[(e0.sqrt()+eps)*h**R("-3.5"),
           ((2-2*prod).sqrt()+eps)*h**R("-3.5"),e,
           norm(n,q,0,True,'theta')+e/(1-h),norm(n,q,0,True)+e/(1-h),
           norm(n,q,0)+e/(1-h),ww+c*e,norm(n,q,2),norm(n,q,4,True)]
        assert all(x.is_finite() for x in a)
        vals+=a
        coeff.append((q,e))
    (p,ep),(q,eq)=coeff
    x=scale(add(q,{-k:v for k,v in q.items()}),R(1)/2)
    d=add(p,scale(x,-1))
    vals.append(norm(n,d,0,True)+ep+eq/(1-h))
    return vals
if __name__=='__main__':
    rows=[]
    for n in range(18,32):
        a=row(n)
        print(n,*[round(float(x.upper()),5) for x in a],flush=True)
        for x,b in zip(a,['.47','8.43','.032','1.21','1.48','1.23','1.16','2.70','10.42','1.33','21.61','.044','1.225','1.48','1.23','1.16','2.70','10.42','.081']):
            assert x<R(b),(n,x,b)
        if n in (18,19):
            bounds=['.47','7.89','.034','1.14','1.39','1.14','1.04','2.45','9.26',
                    '1.33','20.23','.034','1.14','1.39','1.14','1.04','2.45','9.26','.071']
            assert len(a)==len(bounds)
            for x,b in zip(a,bounds):
                assert x<R(b),(n,x,b)
        rows.append(a)
    print('max',*[max(x.upper() for x in col).str(7) for col in zip(*rows)])
