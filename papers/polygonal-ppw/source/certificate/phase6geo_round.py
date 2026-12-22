from flint import arb as R,ctx
ctx.prec=256
ctx.threads=1
with open("phase6geo_data2.dat") as src:
    N,L,M=map(int,src.readline().split())
    assert (N,L,M)==(8192,2048,2**36)
    for _ in range(9):
        src.readline()
    exactcos=[2,None,1,0,-1,None,-2,None,-1,0,1,None]
    exactsin=[0,1,None,2,None,1,0,-1,None,-2,None,-1]
    for j in range(6*N):
        c0,s0,d0,_=map(int,src.readline().split())
        u=R.pi()*j/(3*N)
        c,s=u.cos(),u.sin()
        if (2*j)%N==0:
            k=2*j//N
            if exactcos[k] is not None:
                c=R(exactcos[k])/2
            if exactsin[k] is not None:
                s=R(exactsin[k])/2
        for m,t in ((c0,c),(s0,s),(d0,(1-c)/2)):
            assert R(m)<=M*t<=R(m+1),(j,m,M*t)
    assert not src.read().strip()
print("verified",6*N,"angular nodes")
