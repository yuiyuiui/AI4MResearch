"""Quadratic trial proposals. The linear metric displacement is only a predictor."""
from affine5ext_response import (Fan, Jet, R, np, L0, derivatives, transformed,
                                 physical, analyze, Integrator, time)


def proposals(fan,step=.00025):
    linear=derivatives(fan)
    v0=np.column_stack([row[0] for row in linear[:3]])
    z=np.zeros(4)
    def shape(x,y):
        return np.array(transformed([R(float(u)) for u in x]+[0,0],*map(float,y)),float)
    M0=fan.primal.density(shape(z,[0,0]))
    def nominate(x):
        # Determine a nearly isotropic point for the first-order dipole trials.
        V=np.column_stack([np.dot([1,*x],row) for row in linear[1:3]])
        M=fan.primal.density(shape(x,[0,0]))
        def anis(y):
            K=fan.primal.stiffness(shape(x,y))
            D=V.T@((K-float(L0)*M)@V)
            return np.array([.5*(D[0,0]-D[1,1]),D[0,1]])
        b0=anis([0,0])
        J=np.column_stack([anis(y)-b0 for y in np.eye(2)])
        y=np.linalg.solve(J,-b0)
        xyz=physical(x,y)
        h,K,M,e,V=fan.solve(xyz)
        det=1-xyz[4]**2-xyz[5]**2
        rot=V[:,1:3].T@(M0@v0[:,1:3])
        a,_,b=np.linalg.svd(rot)
        U=V[:,0].copy()
        if U@(M0@v0[:,0])<0:
            U=-U
        Z=V[:,1:3]@(a@b)
        S=fan.residual(h,U,e[0])[1]/(e[0]*det)
        return np.sqrt(det)*np.stack([U,Z[:,0],Z[:,1]]), np.sqrt(det)*S

    def quad(x):
        p,s=nominate(x)
        m,t=nominate(-x)
        return [(a+b-2*row[0])/(2*step**2)
                for a,b,row in zip([*p,s],[*m,t],linear)]
    X=np.eye(4)*step
    diag=[quad(x) for x in X]
    out=[]
    for i,x in enumerate(X):
        for j,y in enumerate(X[:i+1]):
            if i==j:
                out.append(diag[i])
            else:
                out.append([t-u-v for t,u,v in zip(quad(x+y),diag[i],diag[j])])
    return [row+list(q) for row,q in zip(linear,zip(*out))]


def make(p=9):
    fan=Fan(p,p)
    return Integrator(fan,proposals(fan))


if __name__=='__main__':
    t0=time.monotonic()
    itr=make()
    print('prepared',round(time.monotonic()-t0,2))
    analyze(itr,'.05',7)
    print('total seconds',round(time.monotonic()-t0,2))
