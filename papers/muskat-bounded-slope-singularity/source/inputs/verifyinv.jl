include("finite.jl")
# Nominal inversion uses the host BLAS. Verification recomputes every
# complex product by the conventional dot products below, independent of BLAS.
function product!(Y,X,J,lo,hi)
    n=size(J,1)
    # t rows of X stored in split real form, t a multiple of 8.
    t=size(X,1)÷2
    @inbounds for j in lo:hi
        for k in 1:n
            a=real(J[k,j])
            b=imag(J[k,j])
            @simd for i=1:t
                u=X[i,k]
                v=X[t+i,k]
                Y[i,j]=muladd(u,a,muladd(-v,b,Y[i,j]))
                Y[t+i,j]=muladd(u,b,muladd(v,a,Y[t+i,j]))
            end
        end
    end
end
function verify(J,R,rate=1)
    n=size(J,1)
    nr=(n+1)÷2
    # The central row
    # of J itself need not be exactly symmetric, so test both halves.
    batch=80
    Y=zeros(2*batch,n)
    X=similar(Y)
    W=zeros(n)
    err=0.0
    time0=time()
    for first in 1:batch*rate:n
        fill!(Y,0.0)
        fill!(X,0.0)
        for k=1:n, j=first:min(n,first+batch-1)
            X[j-first+1,k]=real(R[j,k])
            X[batch+j-first+1,k]=imag(R[j,k])
        end
        # Split only on output columns. The summation order is ordinary.
        for lo in 1:64:n
            product!(Y,X,J,lo,min(n,lo+63))
        end
        for j=first:min(n,first+batch-1)
            Y[j-first+1,j]-=1.0
            w=0.
            for k=1:n
                w+=abs(Y[j-first+1,k])+abs(Y[batch+j-first+1,k])
            end
            err=max(err,w)
        end
        if (first-1)%(10*batch)==0
            println("product ",first," ",err," seconds ",time()-time0)
            flush(stdout)
        end
    end
    err
end
function runcheck(K,R,Y,rate)
    @time J,e=form(K,R,Y)
    println("J bounds ",e); flush(stdout)
    @time Q=inv(J)
    iq=maximum(sum(sizez,Q,dims=2))
    println("inverse norm ",iq)
    flush(stdout)
    @time err=verify(J,Q,rate)
    println("inverse residual ",err)
    @assert e[1]<13 && e[2]<1.e-6 && e[3]<15 && e[4]<40 && e[5]<350 && e[6]<.2
    @assert iq<18000 && err<.001 && rate==1
end
if abspath(PROGRAM_FILE)==@__FILE__
    runcheck(parse.(Int,ARGS)...)
end
