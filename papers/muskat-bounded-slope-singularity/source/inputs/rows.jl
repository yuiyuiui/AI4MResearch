include("checks.jl")
# The analytic continuation uses y = -X(u + ir).
# V, U, F are densities for the drift, local slope, and height difference.
@inline function kernels(P,B,wi,w2)
    z=inv(P.x+B.x)
    q=(P.f-B.f)*z
    d=P.p-q
    K=inv(1+q*q)
    K1=(-2)*q*K*K
    K2=(8*q*q*K-2)*K*K
    Jp=2*(d*K1-K)
    Jq=2*K-4*d*K1+d*d*K2
    Z=B.W*z
    Z2=Z*z
    K*Z,-wi*Jp*Z2,-(w2*K1+wi*Jq*z)*Z2
end
function row(P,states,r,c,a,H,vector=nothing)
    V=B=D=Disk(0)
    absF=absFW=0.0
    W=P.W
    w2=P.w/W
    for j in eachindex(states)
        S=states[j]
        v,b,f=kernels(P,S,W,w2)
        V=V+v
        B=B+b
        D=D+f
        absF+=high(f)
        absFW+=high(f*S.W)
        if vector!==nothing
            vector[j]=f*H*S.W
        end
    end
    m=a[1]
    K=inv(1+m*m)
    V=V*H-2*r*Disk(im)*K
    A=(c*P.x-V)/W
    M=(-4)*r*Disk(im)*w2*m*K*K
    A,B*H,D*H,M,absF*high(H),absFW*high(H)
end
function outer(K=640,R=12,Y=40)
    c,L,a=inputs()
    r=BigFloat(18)/100
    u=samples(K,Y*K,r,c,L,a)
    H=rd(1/BigFloat(K))
    mA=mIm=mRe=marg=Inf
    prev=Disk(0)
    diff=Am=Gm=Ar=0.0
    for k=0:R*K
        p=u[Y*K+1+k]
        A,B,D,M,X,Z=row(p,u,rd(r),c,a,H)
        S=rd(1/(1/cosh(BigFloat(k)/K)^2+BigFloat(1)/25))
        wA=S*A
        G=(0.12*high(B/p.W)+0.0072*(high(D)+X)+
            0.000025*(high(B)+high(M)+1.1*(high(p.W*D)+Z)))*high(S)
        marg=min(marg,low(wA)-G)
        mA=min(mA,low(wA))
        Am=max(Am,high(wA))
        Ar=max(Ar,wA.r)
        Gm=max(Gm,G)
        if k>0
            diff=max(diff,high(wA-prev))
        end
        prev=wA
        if k<=3*K
            mIm=min(mIm,imag(wA.z)-wA.r)
        else
            mRe=min(mRe,real(wA.z)-wA.r)
        end
        if k%K==0
            println("s ",k/K," |A| ",mA," ",Am," G ",Gm," margin ",marg,
              " signs ",mIm," ",mRe," diff ",diff," radius ",Ar)
            flush(stdout)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    @time outer(parse(Int,ARGS[1]),parse(Int,ARGS[2]),parse(Int,ARGS[3]))
end
