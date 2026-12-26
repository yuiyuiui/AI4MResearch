function moments()
    setprecision(BigFloat,512)
    c,L=parse.(BigFloat,readlines(joinpath(@__DIR__,"cl.dat")))
    a=parse.(BigFloat,readlines(joinpath(@__DIR__,"map960_4.dat")))
    m=a[1]
    d=2*m/(c*(1+m*m))
    println("d ",d)
    for k in [18,21,31,45]
        terms=[abs(a[j+1])*exp(BigFloat(k*251*j)/100000) for j=1:960]
        out=[sum(terms[j]*(BigFloat(j)/4)^p for j=1:960) for p=0:4]
        println(k," bounds ",ceil.(Int,out))
    end
    for p=1:4
        u=[(-1)^j*a[j+1]*(BigFloat(2*j)^(2*p))/factorial(2*p) for j=1:960]
        println(p," endpoint ",sum(u)," magnitude ",sum(abs,u))
    end
end
moments()
