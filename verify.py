"""Finite verification for Bell pairings and the tensor powers of the determinant.
Run with Python 3.10+ and NumPy. No external inputs. The table, trace
contractions, scalar bounds and loop counts are checked over the rationals
or the Gaussian integers. The final random examples use floating point.
"""
from itertools import permutations, product
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import factorial,comb
import numpy as np

def cycles(p):
    out = []
    used = set()
    for i in range(len(p)):
        if i not in used:
            L = []
            while i not in used:
                used.add(i)
                L.append(i)
                i = p[i]
            out.append(L)
    return out

def typ(p):
    return ''.join(map(str, sorted(map(len, cycles(p)), reverse=True)))

def rel(p, q):
    return tuple(p.index(t) for t in q)

# Signed Weingarten coefficients, normalized by d^2-1.
def weights(d, k):
    if k == 2:
        return {'11':Q(1), '2':-Q(1,d)}
    if k == 3:
        return {'111': Q(d*d-2,d*(d*d-4)), '21': -Q(1,d*d-4),
                '3': Q(2,d*(d*d-4))}
    if (d,k)==(5,4):
        return dict(zip(['1111','211','22','31','4'],[Q(x,8400) for x in (431,-105,31,47,-25)]))
    assert (d,k) == (4,4)
    return {'1111': Q(67,672), '211':-Q(1,28), '22': Q(11,672),
            '31': Q(29,1344), '4':-Q(5,336)}

def check_gram():
    checks = 0
    for d,k in [(3,2),(4,2),(3,3),(4,3),(4,4),(5,2),(5,3),(5,4)]:
        ps = list(permutations(range(k)))
        w = weights(d,k)
        for p,q in product(ps,repeat=2):
            value = sum(d**len(cycles(rel(p,r))) * w[typ(rel(r,q))] for r in ps)
            assert value == (d*d-1)*(p==q)
            checks += 1
    print('Rational inverse-Gram entries passed', checks)

def orbit(p,q):
    # C = four-cycle and P = pair partition in S_4.
    a,b,k = typ(p),typ(q),typ(rel(p,q))
    if (a,b)==('22','22'):
        return 'ss' if p==q else 'rr'
    if (a,b)==('4','4'):
        return dict([('1111','u'), ('22','v'), ('31','w')])[k]
    return ('a' if a=='4' else 'b') + ('2' if k=='211' else '4')

def tr(A):
    return int(np.trace(A).real)
def contract(A,B,p,q):
    # H=sum A_i tensor B_i. Use exact small Gaussian integers represented
    # in complex128. The direct tensor-network contraction has integer entries.
    H = sum(np.kron(a,b) for a,b in zip(A,B))
    d = A[0].shape[0]
    assert H.shape==(d*d,d*d) and np.all(H==H.conj().T)
    assert np.max(np.abs(H)) < 64
    # Loop-free evaluation by row and column indices. For this check the
    # entries are tiny. 5^8 * 64^4 < 2^53, including a safe rounding margin.
    k=len(p)
    terms = []
    for r in range(k):
        terms += [H.reshape((d,)*4),[r,k+r,p[r],k+q[r]]]
    y = np.einsum(*terms,[], optimize=True)
    assert y.imag==0 and y.real==int(y.real)
    return int(y.real)
def fixtures(d):
    def pair(i,j,phase):
        x = np.zeros((d,d),dtype=complex)
        x[i,j]=phase
        x[j,i]=phase.conjugate()
        return x
    h = np.diag([1,1,-2]+[0]*(d-3)).astype(complex)
    g = np.diag([1,-1]+[0]*(d-2)).astype(complex)
    f = [pair(0,1,1), pair(0,1,1j),pair(1,2,1), pair(0,2,1j)]
    if d==4:
        f[0]+=pair(2,3,1j)
        f[1]+=pair(0,3,1)
    return [h,g]+f, [g+f[3],h-f[2],f[0]+f[1],g+f[2],f[0]+h,f[2]-f[3]]

def check_contractions():
    # Check every derangement pair against the independent trace formulas.
    n=0
    for d in (3,4,5):
        for A,B in (fixtures(d),fixtures(d)[::-1]):
            H = sum(np.kron(x,y) for x,y in zip(A,B))
            def pt(Z):
                return Z.reshape((d,)*4).transpose(0,3,2,1).reshape(d*d,d*d)
            J=pt(H)
            s=tr(H@H)
            P=H.reshape((d,)*4).transpose(0,2,1,3).reshape(d*d,d*d)
            U=P@P.conj().T
            def energy(T):
                return tr(T@T)
            def red(m):
                return np.trace((H@H).reshape((d,)*4),axis1=m,axis2=m+2)
            def crossing(L,R):
                return int(sum(np.trace(x@u@z@v)*np.trace(y@t)*np.trace(w@r)
                    for x,y in zip(L,R) for u,w in zip(L,R)
                    for z,t in zip(L,R) for v,r in zip(L,R)).real)
            val={'ss':s*s, 'rr':energy(U), 'u':energy(H@H),
                 'v':energy(J@J), 'w':tr((H@H)@pt(J@J)),
                 'a2':energy(red(1)), 'b2':energy(red(0)),
                 'a4':crossing(A,B), 'b4':crossing(B,A)}
            assert abs(val['a4'])<=val['a2'] and abs(val['b4'])<=val['b2']
            assert val['w']**2<=val['u']*val['v']
            for k in range(2,min(d,4)+1):
                ps=[p for p in permutations(range(k)) if '1' not in typ(p)]
                numbers=Counter()
                totals=defaultdict(Q)
                for p,q in product(ps,repeat=2):
                    if k==4:
                        key=orbit(p,q)
                        numbers[key]+=1
                        totals[key]+=weights(d,4)[typ(rel(p,q))]
                        formula=val[key]
                    elif k==3:
                        formula=tr(H@H@H) if p==q else tr(J@J@J)
                    else:
                        formula=s
                    got=contract(A,B,p,q)
                    assert formula==got,(d,p,q,formula,got)
                    n+=1
                if k==4:
                    assert numbers==dict(ss=3,rr=6,u=6,v=6,w=24,a2=12,b2=12,a4=6,b4=6)
                    if d==5:
                        assert {j:x*8400 for j,x in totals.items()}==dict(
                            ss=1293,rr=186,u=2586,v=186,w=1128,
                            a2=-1260,b2=-1260,a4=-150,b4=-150)
                        continue
                    assert totals==dict(ss=Q(67,224),rr=Q(11,112),u=Q(67,112),
                        v=Q(11,112),w=Q(29,56),a2=-Q(3,7),b2=-Q(3,7),
                        a4=-Q(5,56),b4=-Q(5,56))
    print('All derangement-pair contractions passed',n)

def constants():
    a=Q(19,24)
    for d,delta,bound in [(3,Q(1,8),1536),(4,Q(1,24),34560)]:
        assert a == 1-Q(1,d)+delta
        assert (d+1)*(1-Q(1,d))*d*d/delta**2==bound
        coeff=2*sum(weights(d,3)[k] for k in ('111','3'))
        if d==3:
            assert coeff*a==Q(19,20)<1
        else:
            assert coeff==Q(2,3)
            fourth_const=Q(11,112)+(Q(67,112)+Q(11,112)+Q(29,56))*a*a
            fourth_slope=Q(67,224)-2*(Q(3,7)-Q(5,56))/4
            assert fourth_slope==Q(29,224)
            c=4*coeff*a+fourth_const
            r=fourth_slope-4*coeff/(16*a)
            assert c<3 and r<0
            print('Quartic coefficient bound',c,'plus',r,'times s')
    print('Radii and incidence bounds in dimensions three and four passed')

def quintic():
    # Fourth-degree majorant of |1000+3389y| (1+y)^(5/2).
    # p(z) = Q(z^2-1) - (1000+3389(z^2-1))z^5 = (z-1)^2 w(z).
    w=[2200,4400,771,-2858,-2835,-423,1483]
    p=[0]*9
    for i,a in enumerate((1000,5889,11032,5426,1483)):
        for j in range(i+1):
            p[2*j]+=a*comb(i,j)*(-1)**(i-j)
    p[5]+=2389
    p[7]-=3389
    assert p==[sum(w[i]*c for i in range(7) for j,c in enumerate([1,-2,1])
                    if i+j==r) for r in range(9)]
    center=[sum(w[k]*comb(k,i)*(-39)**(k-i)*71**i*50**(6-k)*comb(6-k,j)
            for k in range(7) for i in range(k+1) for j in range(7-k) if i+j==r)
            for r in range(7)]
    assert min(center)>0
    print('Central numerator',center)
    for base,sgn in [(-39,-1),(71,1)]:
        # 50^6 w((base + sgn*t)/50)
        z=[sum(w[k]*comb(k,j)*base**(k-j)*sgn**j*50**(6-k)
                for k in range(j,7)) for j in range(7)]
        assert z[0]>0 and all(i>0 for i in z[2:]) and z[1]**2<4*z[0]*z[2]
        print('Outer polynomial',z)
    e=Q(1,2000)
    a,b=Q(4,5)+e,Q(1,5)+e
    assert 5*(1+e)-1<5
    assert 6*(1-Q(1,5))*25/e**2==480000000
    assert Q(2)*(weights(5,3)['111']+weights(5,3)['3'])==Q(10,21)
    assert 1293-(2520-300)//5==849 and 186-2*300//5==66
    assert 2586+186+1128==3900
    for s in [0,5]:
        r=a-Q(s,25)/a
        m3=Q(10,21)*r
        m4=(849*s+66+3900*((a-b)*r+a*b))/8400
        bound=11032+5426*m3+1483*m4
        assert bound < 13554 < 4*3389
        print('Quintic affine bound at',s,bound)

def diagonal_five():
    # Central inverse of the 120 by 120 Gram matrix, computed in class
    # coordinates. The ordered pairs are counted by joint orbits.
    ps=list(permutations(range(5)))
    tc={p:typ(p) for p in ps}
    types=['11111','2111','221','311','32','41','5']
    reps=[next(p for p in ps if tc[p]==t) for t in types]
    A=[[Q(sum(5**len(tc[rel(p,q)]) for q in ps if tc[q]==u))
            for u in types]+[Q(i==0)] for i,p in enumerate(reps)]
    for i in range(7):
        x=A[i][i]
        A[i]=[v/x for v in A[i]]
        for j in range(7):
            if i==j:continue
            x=A[j][i]
            A[j]=[s-x*t for s,t in zip(A[j],A[i])]
    vals=[p[-1] for p in A]
    counts=Counter()
    for p,q in product(ps,repeat=2):
        u=list(range(5))
        for a in (p,q):
            for i,j in enumerate(a):
                old,new=u[j],u[i]
                u=[new if v==old else v for v in u]
        counts[tc[rel(p,q)]]+=5**len(set(u))
    nums=[counts[t] for t in types]
    total=sum(y*z for y,z in zip(vals,nums))
    assert total>Q(11,3)
    print('Diagonal moment weights times 362880', [str(k*362880) for k in vals])
    print('Joint orbit totals',nums,'moment',total)

def unitary(d,rng):
    q,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
    diag=np.diag(r)
    return q*(diag/np.abs(diag))[None,:]

def levi(d):
    t=np.zeros((d,)*d)
    for p in permutations(range(d)):
        t[p]=(-1)**(d-len(cycles(p)))
    return t

def gram_vectors(d):
    # Hermitian, traceless, orthonormal in normalized trace.
    z=[]
    for i in range(d):
        for j in range(i):
            for p in (1,1j):
                a=np.zeros((d,d),complex)
                a[i,j]=p
                a[j,i]=np.conjugate(p)
                z.append(np.sqrt(d/2)*a)
    for i in range(1,d):
        z.append(np.sqrt(d/(i*(i+1)))*np.diag([1]*i+[-i]+[0]*(d-i-1)))
    return np.array(z)

def numerical():
    rng=np.random.default_rng(10593)
    n=0
    eq=lambda a,b:np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-10)
    for d in (3,4):
        eps=levi(d)
        beta=factorial(d)*d**(-d/2)
        q=d*d-1
        Z=gram_vectors(d)
        eq(np.einsum('aij,bji->ab',Z,Z),np.eye(q)*d)
        for trial in range(10):
            U,V,W=(unitary(d,rng) for _ in range(3))
            # The maximizer pairs legs (0,1) and (2,3).
            x=np.einsum('ij,kl->ijkl',U,V)/d
            # Project a non-edge (1,2). The remaining pair is unitary / sqrt(d).
            z=np.sqrt(d)*np.einsum('ijkl,jk->il',x,W)
            eq(z,U@W@V/np.sqrt(d))
            args=[eps,list(range(d)),eps,list(range(d,2*d))]
            for i in range(d):
                args.extend([z,[i,i+d]])
            value=np.einsum(*args,[],optimize=True)
            eq(value,beta*np.linalg.det(U@W@V))
            # Check both partial traces and the correlation energy for
            # a nontrivial optimizer and both kinds of two-site cut.
            for t in (x,x.transpose(0,2,1,3)):
                L=np.sqrt(d)*t.reshape(d*d,d*d).T
                G=L.conj().T@L
                H=G-np.eye(d*d)/d
                eq(np.trace(H.reshape((d,)*4),axis1=1,axis2=3),np.zeros((d,d)))
                eq(np.trace(H.reshape((d,)*4),axis1=0,axis2=2),np.zeros((d,d)))
                eq(np.trace(H.reshape((d,)*4),axis1=0,axis2=2),np.zeros((d,d)))
                eq(np.trace(G@H),np.trace(H@H))
                eq(np.trace(H@H).real,0 if t is not x else q)
            # Test the Haar integration by parts identity at the level
            # of its polynomial vector field, using complex matrices.
            W0=U.copy()
            for A,B in ((Z[0],Z[3]), (Z[1],Z[-1]), (Z[-1],Z[-2])):
                C=W0.conj().T@A@W0
                dsum=0j
                for i,j in product(range(d),repeat=2):
                    E=np.zeros((d,d))
                    E[i,j]=1
                    dsum+=((C@E-E@C)@B)[i,j]
                eq(dsum,-d*np.trace(C@B))
            # Gluing at several sites using two copies of a state with
            # proper marginals exactly maximally mixed.
            for k in (2,3,4):
                g=Z[0]+Z[-1]
                g=g/np.linalg.norm(g,2)
                h=g.copy()
                for _ in range(k-1):
                    h=np.kron(h,g)
                rho=((np.eye(d**k)+0.5*h)/d**k).reshape(d,d**(k-1),d,d**(k-1))
                U0=np.eye(1)
                m=1
                for _ in range(k-1):
                    S=unitary(d,rng)
                    U0=np.kron(U0,S)
                    m*=np.trace(S.conj().T@g@S@g.T)/d
                out=(d**(k-1))*np.einsum('aibj,ckel,ik,jl->acbe',rho,rho,
                                               U0.conj(),U0,optimize=True)
                eq(out.reshape(d*d,d*d),(np.eye(d*d)+.25*m*np.kron(g,g))/d**2)
            n+=1
    print('Floating-point examples of pairing, divergence and gluing passed',n)
    print('Analytic Haar bounds, optimization and arbitrary powers are proved in the paper.')

if __name__ == '__main__':
    check_gram()
    check_contractions()
    constants()
    quintic()
    diagonal_five()
    numerical()
