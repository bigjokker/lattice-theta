"""Verify the native level-four marking at determinant 73 squared. Standard-library Python."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt, prod

G = [[6,10,5,2], [10,26,8,-5], [5,8,12,15], [2,-5,15,42]]
P2 = [[4,2,2,0], [0,2,0,1], [0,0,2,1], [0,0,0,1]]
R2 = [[0,2,0,-2], [-1,-1,1,-2], [1,-1,-1,0], [-1,1,-1,0]]
PARENT = [[24,32,22,17], [32,52,29,23], [22,29,28,26], [17,23,26,29]]

def dot(v,w):
    return sum(a*b for a,b in zip(v,w))

def multiply(a,b):
    return [[dot(r,c) for c in zip(*b)] for r in a]

def divide(a,n):
    return [[Q(x,n) for x in row] for row in a]

def gram(g,u):
    return multiply(list(zip(*u)),multiply(g,u))

def det(a):
    n=len(a)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)) *
               prod(a[i][v] for i,v in enumerate(p)) for p in permutations(range(n)))

def inverse(a):
    return [[Q((-1)**(i+j)*det([r[:i]+r[i+1:] for k,r in enumerate(a) if k!=j]),det(a))
             for j in range(len(a))] for i in range(len(a))]

def unimodular(u):
    return abs(det(u))==1 and all(Q(x).denominator==1 for r in u for x in r)

def map_count(source,target):
    """Enumerate integral images of each basis vector in complete dual-norm boxes."""
    assert det(source)==det(target)>0
    dual=inverse(target)
    source=[[int(x) for x in r] for r in source]
    target=[[int(x) for x in r] for r in target]
    partial=[[]]
    for j in sorted(range(4),key=lambda j:source[j][j]):
        norm=source[j][j]
        radii=[isqrt(int(norm*dual[k][k])) for k in range(4)]
        choices=[]
        for v in product(*(range(-b,b+1) for b in radii)):
            gv=[dot(r,v) for r in target]
            if dot(v,gv)==norm:
                choices.append((j,v,gv))
        partial=[old+[candidate] for old in partial for candidate in choices
                 if all(dot(v,candidate[2])==source[i][j] for i,v,_ in old)]
        if not partial:
            break
    # Equal determinants force every complete integral Gram isometry to have determinant ±1.
    return len(partial)

def main():
    p,r=divide(P2,2),divide(R2,2)
    assert gram(G,p)==PARENT and det(PARENT)==73**2
    mate=gram(G,r)
    assert all(Q(x).denominator==1 for row in mate for x in row)
    # In parent coordinates a=e1, b=e4, K is the lattice with last coordinate even.
    k=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,2]]
    c=[row[:] for row in k]
    c[0][0]=Q(1,2)
    f=[row[:] for row in c]
    f[3][0]=1
    assert unimodular(multiply(p,c))
    assert unimodular(multiply(inverse(r),multiply(p,f)))
    assert map_count(G,mate)==0
    assert map_count(PARENT,PARENT)==2
    kernel=gram(PARENT,k)
    assert map_count(kernel,kernel)==2
    print('Verified parent, both coset lattices, member nonisometry, and both automorphism group orders.')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O.')
    main()
