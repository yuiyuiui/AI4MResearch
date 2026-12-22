"""Directed checks for the pentagon fraction test in the manuscript."""
from pentspec_cover import R, kernels, printrow, sources

if not __debug__:
    raise RuntimeError('assertions required')

q2=R('36.19413')
q3=R('4.20590')
qd=R('5.88339')
g0=R('1.777')
p2max=R('.0291')
p3max=R('.338')
zero=R(0)
one=R(1)

def constants():
    u=sources()[0]
    assert q2<u[0][0] and q3<u[1][0] and qd>u[2][1]
    assert u[0][1]<R('36.19415') and u[1][1]<R('4.20591') and u[2][0]>R('5.88336')
    vals=kernels()
    test=sum(r[-1]*r[-2]/(r[-2]+R('.75728')) for r in vals)
    printrow("I(.75728) lower",test)
    assert test>g0 and (3+p2max)/4<R('.75728')

def cap(s,X,Y,O):
    u=(X/q2).sqrt()
    v=(Y/q3).sqrt()
    x=min(p2max,(s*u).upper())
    y=min(p3max,(s*v).upper())
    g=(y+(y*y+4*x*x).sqrt())/2
    L=max(zero,(1-(3+x)*5*s*s*O/(2*g0)).lower()).sqrt()
    return ((4*u*u+2*v*v+4*u*v)*qd/5+qd*O/g0*((3+x)*(1+g)/(1+L)-1)).upper()

def run():
    constants()
    cases=[('.45','.12','.08','.16','.459'),
           ('.56','.14','.10','.18','.580'),
           ('.884','.37','.0301','.091','.344')]
    for row in cases:
        s,X,Y,O,bound=map(R,row)
        D=cap(s,X,Y,O)
        printrow('s X Y O Dmax Drequired',s,X,Y,O,D,1-X-Y-O)
        assert D<bound and D<1-X-Y-O
    for x,y in [('.10','.05'),('.14','.10'),('.20','.15'),('.28','.20'),('.37','.25')]:
        X,Y=R(x),R(y)
        out=[]
        for t in ['.25','.35','.45','.55','.65','.75','.884']:
            s=R(t)
            a,b=0,1000
            while b-a>1:
                c=(a+b)//2
                m=R(c)/1000
                if cap(s,X,Y,m)<1-X-Y-m:a=c
                else:b=c
            O=R(a)/1000
            assert cap(s,X,Y,O)<1-X-Y-O
            out.append(a)
        print('X Y Omin in thousandths',x,y,*out)
    print('All geometric exclusions passed.')

if __name__=='__main__':run()
