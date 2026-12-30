"""Mathematical inequalities in final edge order, including the outer trace plane."""
from independent import *
bound=F('2.6531380103')
amin=F('1.259921049894873')
assert amin**3<2
def system(k,rows):
    h=[0,1,2+k];l=[5,4,3-k]
    def sub(i,j=None):
        return [int(m==i)-int(m==j) for m in range(7)]
    chamber=[sub(h[0],h[1]),sub(h[1],h[2])]+[sub(x,y)for x,y in zip(h,l)]+[sub(x)for x in l]
    threshold=(10**10*F('3.0035')*amin**2*bound**2/2)//1
    tests=[[10**10]*6+[-threshold]]
    orders=json.loads((root/'orders.json').read_text())
    assert len(orders)==2
    for i,p in orders[k]:
        assert type(i)==int and 0<=i<len(rows)and sorted(p)==[0,1,2,3]and all(type(q)==int for q in p)
        r=rows[i]
        tests.append([r[edge.index(tuple(sorted((p[a],p[b]))))]for a,b in edge]+[r[6]])
    assert all(len(r)==7 and min(r[:6])>=0 and r[-1]<0 and all(type(i)==int and abs(i)<=10**14 for i in r)for r in tests)
    return chamber,tests,None
