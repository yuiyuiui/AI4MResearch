"""Certified regular sector, mean and flux norms for five sides."""
from five18_regular import *
def spectral(n):
    a=row(n)
    print(n,'mode',*[y.upper().str(7) for y in a],flush=True)
    # Entries in balance_trials.row are grouped in blocks of nine.
    # These bounds are used in (219), (231), the metric and the gap.
    for i,(z,eps,lam,distance,angular,high) in enumerate((
            (hc.U,'.000105124','6','5.484','.716','.705'),
            (hc.V,'.000380561','14.69','15.626','.866','.854'))):
        assert z.eps<R(eps) and 0<1/z.Q<R(lam)
        assert a[9*i+1]<R(distance)
        assert a[9*i+3]<R(angular)
        assert a[9*i+5]<R(high)
    def trial(z,i):
        u=scale(spin({k:p for k,p in z.f.items() if k!=i},-i),z.Q.mid()*n**4)
        return u if integral({0:z.f[i]})>0 else scale(u,-1)
    u=trial(hc.U,0)
    v=trial(hc.V,1)
    q=scale(add(v,{-k:p for k,p in v.items()}),R(1)/2)
    d=add(u,scale(q,-1))
    

    h=R(1)/n
    r2=Poly([0,0,1])
    g=multiplier()
    rg=g.derivative().left_shift(1)
    print('lambda',*[z.Q.str(7) for z in [hc.U,hc.V]])
    for z,lt in [(hc.U,'5.78'),(hc.V,'14.68')]:
        print(1/z.Q,lt)
    def der(p,k):
        return p.derivative().left_shift(1)*h,p*(k*h)
    def ng(k):
        return [der(f[k],k) for f in [u,q]]
    fs=Poly([])
    for k in q:
        for a0,b0 in zip(*ng(k)):
            fs+=(a0-g*b0)**2
    err0=a[2];err1=a[11]/(1-h)
    cc=R('.000001')
    ff=trialnorm(n,fs).sqrt()+cc*norm(n,q,0,True)+err0+err1
    print('flux',ff)
    assert ff<R('.119')
if __name__=='__main__':spectral(5)
