include("rows.jl")
using LinearAlgebra
BLAS.set_num_threads(1)
# S_l is the integral from 0 to l of sinc(x) exp(-50 (x/K)^2).
# The discrete operator uses S_l=sign(l)/2 for |l|>=100.
function weights(K)
    setprecision(BigFloat,1536) do
        M=840
        p=BigFloat(pi)^2
        d=BigFloat(50)/(K*K)
        A=ones(BigFloat,M+1)
        B=ones(BigFloat,M+1)
        for j=1:M
            A[1+j]=A[j]*p/((2*j+1)*(2*j))
            B[1+j]=B[j]*d/j
        end
        H=zeros(BigFloat,M+1)
        for i=0:M
            for j=0:i
                H[i+1]+=A[j+1]*B[i-j+1]
            end
            H[i+1]/=2*i+1
        end
        S=BigFloat[0]
        for l=1:99
            h=zero(BigFloat)
            for i=M:-1:0
                h=H[i+1]-(l*l)*h
            end
            push!(S,l*h)
        end
        push!(S,BigFloat(0.5))
        T=vcat(-reverse(S[2:end]),S)
        @assert maximum(abs,T)<BigFloat(0.61)
        rd.(T),rd.(diff(T))
    end
end
@inline function sval(T,j)
    abs(j)>=100 ? Disk(0.5*sign(j)) : T[101+j]
end
# Fill J by summation by parts in the translated primitive.
function form(K,R,Y,stride=1)
    c,L,a=inputs()
    r=big"0.06"
    n=R*K
    N=2*n+1
    b=Y*K
    states=samples(K,b,r,c,L,a)
    S,dS=weights(K)
    J=zeros(ComplexF64,N,N)
    CX=Vector{Disk}(undef,2*b+1)
    CF=similar(CX)
    cv=similar(CX)
    H=rd(1/BigFloat(K))
    hW=[H/states[b+1+j].W for j=-n:n]
    hT=[hW[j+n+1]*states[b+1+j].x for j=-n:n]
    emax=Jmax=Fmax=Lmax=Bmax=Mmax=0.0
    for i in 0:stride:n
        p=states[b+1+i]
        A,B,D,M,X,Z=row(p,states,rd(r),c,a,H,cv)
        Lmax=max(Lmax,high(p.W*D))
        Bmax=max(Bmax,high(B))
        Mmax=max(Mmax,high(M))
        Fmax=max(Fmax,Z)
        U=V=Disk(0)
        for k in eachindex(states)
            f=cv[k]/states[k].W
            U=U+f*states[k].x
            V=V+f
            CX[k]=U
            CF[k]=V
        end
        for k in eachindex(states)
            CX[k]=Disk(0.5)*U-CX[k]
            CF[k]=Disk(0.5)*V-CF[k]
        end
        EI=JI=0.0
        for j=-n:n
            u=v=Disk(0)
            # S_(k-j) is constant outside [-100,100].
            @inbounds for l=-100:99
                d=dS[101+l]
                u=u+d*CX[b+1+j+l]
                v=v+d*CF[b+1+j+l]
            end
            z=sval(S,i-j)
            entry=hW[n+1+j]*((B+D*p.x)*z-u+Disk(0.5)*M)+hT[n+1+j]*(v-D*z)
            if i==j
                entry=entry+A
            end
            J[n+1+i,n+1+j]=entry.z
            if i>0
                J[n+1-i,n+1-j]=-conj(entry.z)
            end
            EI+=entry.r
            JI+=high(entry)
        end
        emax=max(emax,EI)
        Jmax=max(Jmax,JI)
        if i%(K*2)==0 || i==n
            println("s ",i/K," norm ",Jmax," err ",emax," blocks ",(Bmax,Lmax,Fmax,Mmax))
            flush(stdout)
        end
    end
    J,(Jmax,emax,Bmax,Lmax,Fmax,Mmax)
end
if abspath(PROGRAM_FILE)==@__FILE__
    @time J,e=form(parse.(Int,ARGS)...)
end
