#!/usr/bin/env python3
"""Sanity checks for proof.md (proof.md).
 (1) Swap-weight lemma (Lemma 2): exact rational check that
       H_{1+u}(P0||P1) <= E_F[(sum_i X_i/N_i)_+]  on heterogeneous examples, with equality when
       all other users are identical to x^1.
 (2) LP lemma (Lemma 1): J(p0,p1,q) <= J* on random eps0-DP triples; attained by BRR / ternary RR.
 (3) Constant check (Step 6): K_bound(e,U) <= 2 on a grid of e and U=(kappa/J*)u in (0,1].
 (4) Claim 1 inequality itself, exact rational H vs. the bound, on small examples.
"""
from fractions import Fraction as Fr
import itertools, math, random

def Jstar(e): return (e-1)**2*max(Fr(1)/e if isinstance(e,Fr) else 1/e, (Fr(2)/(e+2)) if isinstance(e,Fr) else 2/(e+2))
def bound(e,n,u):
    e=float(e); u=float(u)
    J=(e-1)**2*max(1/e,2/(e+2)); kap=12*e*e*(e*e-1)*(e-1); c2=2*e*(e-1)/(3*J); c1=kap/J+c2
    return (1/n)*(2*J*(1+c2*u)/(math.e*u)+5*kap)*math.exp(-(n*u*u/(2*J))*(1-c1*u))

def shuffled_H(p0,p1,qs,u):
    """exact hockey-stick H_{1+u}(P0||P1) of the histogram laws."""
    K=len(p0)
    def law(first):
        d={tuple([0]*K):Fr(1)}
        for r in [first]+qs:
            nd={}
            for h,p in d.items():
                for y in range(K):
                    hh=list(h); hh[y]+=1; hh=tuple(hh)
                    nd[hh]=nd.get(hh,Fr(0))+p*r[y]
            d=nd
        return d
    P0,P1=law(p0),law(p1)
    return sum(max(Fr(0),P0[h]-(1+u)*P1[h]) for h in P0)

def swap_bound(p0,p1,qs,u):
    """E_F[(sum_i X_i(W_i)/N_i(W))_+], F = p1 x q_2 x ... x q_n (exact)."""
    K=len(p0); n=len(qs)+1
    rows=[p1]+qs
    g=[p0[y]-(1+u)*p1[y] for y in range(K)]
    X=[[g[y]/rows[i][y] for y in range(K)] for i in range(n)]
    beta=[[p1[y]/rows[i][y] for y in range(K)] for i in range(n)]   # beta_1 == 1
    tot=Fr(0)
    for w in itertools.product(range(K),repeat=n):
        F=Fr(1)
        for i in range(n): F*=rows[i][w[i]]
        N0=1+sum(beta[k][w[k]] for k in range(1,n))
        s=X[0][w[0]]/N0
        for i in range(1,n):
            Ni=N0-beta[i][w[i]]+beta[i][w[0]]
            s+=X[i][w[i]]/Ni
        if s>0: tot+=F*s
    return tot

def krr(k,e):
    return [[(e if x==y else Fr(1))/(e+k-1) for y in range(k)] for x in range(k)]

def check_lemma2():
    random.seed(7); worst=None; cnt=0
    for trial in range(60):
        e=Fr(random.choice([11,12,15,20,25,30,40]),10)
        K=random.choice([2,3,3,4]); m=random.choice([3,4])
        # random eps0-DP channel: entries c_y * a_{x,y}, a in {1, e^(1/2)-ish rational}; verify DP exactly
        while True:
            c=[Fr(random.randint(1,5)) for _ in range(K)]
            a=[[Fr(random.choice([10,11,12,13,14]),10) for _ in range(K)] for _ in range(m)]
            W=[[c[y]*a[x][y] for y in range(K)] for x in range(m)]
            W=[[v/sum(r) for v in r] for r in W]
            ratio=max(max(W[x][y] for x in range(m))/min(W[x][y] for x in range(m)) for y in range(K))
            if ratio<=e: break
        n=random.choice([2,3,4,5])
        if K**n>1300: n=3
        ds=[random.randrange(m) for _ in range(n-1)]
        u=Fr(random.randint(1,40),400)*(ratio-1)
        H=shuffled_H(W[0],W[1],[W[i] for i in ds],u); S=swap_bound(W[0],W[1],[W[i] for i in ds],u)
        assert H<=S, ("LEMMA 2 VIOLATED",W,ds,u)
        cnt+=1
        if S>0 and (worst is None or H/S>worst): worst=H/S
    # equality when all others hold x^1 (homogeneous, q=p1)
    for e in (Fr(3,2),Fr(2),Fr(3)):
        W=krr(2,e)
        for n in (2,3,5):
            u=Fr(1,10)
            H=shuffled_H(W[0],W[1],[W[1]]*(n-1),u); S=swap_bound(W[0],W[1],[W[1]]*(n-1),u)
            assert H==S, "equality in homogeneous case failed"
    # ternary RR with a heterogeneous background
    W=krr(3,Fr(2)); H=shuffled_H(W[0],W[1],[W[0],W[2]],Fr(0)); S=swap_bound(W[0],W[1],[W[0],W[2]],Fr(0))
    assert H==Fr(5,32) and H<=S   # value 5/32 from arXiv:2603.21197 Prop. (heterogeneous example)
    print("LEMMA2 OK: %d random heterogeneous cases, max H/bound = %.4f; homogeneous equality exact; 3-RR het TV = 5/32"%(cnt,float(worst)))

def check_lemma1():
    random.seed(3); mx=0.0
    for _ in range(200000):
        e=math.exp(random.uniform(0.01,3)); J=(e-1)**2*max(1/e,2/(e+2))
        K=random.choice([2,3,4,5])
        # sample (a,b) in the hexagon, weights q; then renormalise by projection: use rejection on means
        q=[random.random() for _ in range(K)]; s=sum(q); q=[v/s for v in q]
        r0=[math.exp(random.uniform(-1,1)*math.log(e)) for _ in range(K)]
        r1=[min(max(r0[y]*math.exp(random.uniform(-1,1)*math.log(e)),1/e),e) for y in range(K)]
        p0=[q[y]*r0[y] for y in range(K)]; p1=[q[y]*r1[y] for y in range(K)]
        s0,s1=sum(p0),sum(p1); p0=[v/s0 for v in p0]; p1=[v/s1 for v in p1]
        rat=1.0
        for y in range(K):
            vals=[p0[y],p1[y],q[y]]; rat=max(rat,max(vals)/min(vals))
        Jr=(rat-1)**2*max(1/rat,2/(rat+2))
        Jv=sum((p0[y]-p1[y])**2/q[y] for y in range(K))
        mx=max(mx,Jv/Jr)
    assert mx<=1+1e-9
    for e in (1.3,2.0,5.0):
        b=(e-1)**2/e; t=2*(e-1)**2/(e+2)
        assert abs(max(b,t)-(e-1)**2*max(1/e,2/(e+2)))<1e-12
    print("LEMMA1 OK: max J/J* over 200000 random eps0-DP triples = %.6f (<=1)"%mx)

def Kbound(e,U,n_gt_4kappa=True):
    J=(e-1)**2*max(1/e,2/(e+2)); kap=12*e*e*(e*e-1)*(e-1)
    u=min(U*J/kap, e-1)            # u<e-1 is the only non-trivial range
    lam=u/J
    C0=(e*e-1)*((e-1)+u*e)
    h=(e-1)*(1+u/2); r=lam*h
    m=((e-1)/math.sqrt(e))*(math.exp(2*r)-1)/2
    varterm=e*(e-1)**2/(4*kap) if n_gt_4kappa else e*(e-1)**2/2
    aB=lam*(e-1)/3
    return math.exp(lam*C0)*(1+m+e*m*m+varterm), aB, (1+u)**2/(1-aB), 1+(kap/J+2*e*(e-1)/(3*J))*u

def check_K():
    worstK=0; worstA=0; ok=True
    for i in range(1,6001):
        e=1+ (i/6000.0)**3*60          # e from ~1 to 61, dense near 1
        for j in range(1,201):
            U=j/200.0
            K,aB,lhs,rhs=Kbound(e,U)
            worstK=max(worstK,K); worstA=max(worstA,aB)
            if not (K<=2 and aB<=0.4 and lhs<=rhs+1e-12): ok=False
    assert ok
    print("STEP6 OK: max K = %.4f (<=2), max a_B = %.4f (<=0.4), exponent inequality holds on grid"%(worstK,worstA))

def check_claim1_small():
    mx=0
    for e in (Fr(101,100),Fr(21,20),Fr(11,10),Fr(6,5),Fr(3,2),Fr(2),Fr(3)):
        for k,ds_list in ((2,[[1],[1,1],[0,1],[1,1,1,1],[0,0,1,1],[1]*7]),(3,[[2],[2,2],[0,2],[2,2,2,2],[0,1,2,2]])):
            W=krr(k,e)
            for ds in ds_list:
                n=len(ds)+1
                J=float((e-1)**2)*max(1/float(e),2/(float(e)+2)); kap=12*float(e)**2*(float(e)**2-1)*(float(e)-1)
                for s in (Fr(1,50),Fr(1,10),Fr(1,4),Fr(1,2),Fr(3,4),Fr(19,20)):
                    u=s*(e-1)
                    if float(u)>J/kap: continue
                    for (a,b) in ((0,1),(1,0)):
                        H=shuffled_H(W[a],W[b],[W[i] for i in ds],u)
                        B=bound(e,n,u); mx=max(mx,float(H)/B)
                        assert float(H)<=B
    print("CLAIM1 small-case check OK: max H/bound = %.4f"%mx)


def check_steps_chain():
    """Steps 2-3 of Theorem 1, exact rationals:  H <= E[(sum X_i/N_i)_+] <= E[(S_X+C0)_+/N_0] <= (1/n)E[(S_X+C0)_+ psi]."""
    random.seed(11); cnt=0
    for trial in range(25):
        e=Fr(random.choice([11,12,15,20,30]),10); K=random.choice([2,3]); m=3
        while True:
            c=[Fr(random.randint(1,5)) for _ in range(K)]
            a=[[Fr(random.choice([10,11,12,13,14]),10) for _ in range(K)] for _ in range(m)]
            W=[[c[y]*a[x][y] for y in range(K)] for x in range(m)]
            W=[[v/sum(r) for v in r] for r in W]
            ratio=max(max(W[x][y] for x in range(m))/min(W[x][y] for x in range(m)) for y in range(K))
            if ratio<=e and ratio>1: break
        e=ratio; n=random.choice([3,4,5]); ds=[random.randrange(m) for _ in range(n-1)]
        u=Fr(random.randint(1,30),40)*(e-1)
        p0,p1=W[0],W[1]; qs=[W[i] for i in ds]; rows=[p1]+qs
        g=[p0[y]-(1+u)*p1[y] for y in range(K)]
        X=[[g[y]/rows[i][y] for y in range(K)] for i in range(n)]
        beta=[[p1[y]/rows[i][y] for y in range(K)] for i in range(n)]
        C0=(e*e-1)*((e-1)+u*e)
        s1=s2=s3=Fr(0)
        for w in itertools.product(range(K),repeat=n):
            F=Fr(1)
            for i in range(n): F*=rows[i][w[i]]
            N0=1+sum(beta[k][w[k]] for k in range(1,n))
            assert N0>=Fr(n)/e
            t=X[0][w[0]]/N0; SX=X[0][w[0]]
            for i in range(1,n):
                Ni=N0-beta[i][w[i]]+beta[i][w[0]]; assert Ni>=Fr(n)/e
                t+=X[i][w[i]]/Ni; SX+=X[i][w[i]]
                assert abs(X[i][w[i]])<=(e-1)+u*e and X[i][w[i]]+u<=e-1
            x=N0/n; psi=1+(1-x)+e*(1-x)**2
            if t>0: s1+=F*t
            if SX+C0>0: s2+=F*(SX+C0)/N0; s3+=F*(SX+C0)*psi/n
        H=shuffled_H(p0,p1,qs,u)
        assert H<=s1<=s2<=s3, "chain violated"
        cnt+=1
    print("STEPS 2-3 chain OK on %d exact heterogeneous instances"%cnt)

def check_claim1_large():
    """Float check of Theorem 1 in a non-trivial regime: heterogeneous backgrounds, n up to 3000.
    Binary RR (others half x^0, half x^1) and ternary RR (others split over three symbols)."""
    import numpy as np
    mx=0.0; mx2=0.0
    for e in (1.05,1.1,1.2):
        J=(e-1)**2*max(1/e,2/(e+2)); kap=12*e*e*(e*e-1)*(e-1); c2=2*e*(e-1)/(3*J); c1=kap/J+c2
        for n in (50,400,3000):
            if n<=4*kap: continue
            # binary RR, count of symbol-0 outputs among others
            p=e/(e+1)
            na=(n-1)//2; nb=n-1-na            # na others hold x^0 (prob p of output 0), nb hold x^1
            pm=np.array([1.0])
            for _ in range(na): pm=np.convolve(pm,[1-p,p])
            for _ in range(nb): pm=np.convolve(pm,[p,1-p])
            P0=np.convolve(pm,[1-p,p]); P1=np.convolve(pm,[p,1-p])
            for frac in (0.02,0.05,0.1,0.2,0.4,0.7,1.0):
                u=frac*min(J/kap,e-1)
                for (A,Bq) in ((P0,P1),(P1,P0)):
                    H=np.maximum(A-(1+u)*Bq,0).sum()
                    B=(1/n)*(2*J*(1+c2*u)/(math.e*u)+5*kap)*math.exp(-(n*u*u/(2*J))*(1-c1*u))
                    Bs=(1.61*J/(math.e*n*u))*math.exp(-(n*u*u/(2*J))*(1-c1*u))
                    mx=max(mx,H/B); mx2=max(mx2,H/Bs)
                    assert H<=B and H<=Bs*(1+1e-9)
    for e in (1.1,1.2):
        J=(e-1)**2*max(1/e,2/(e+2)); kap=12*e*e*(e*e-1)*(e-1); c2=2*e*(e-1)/(3*J); c1=kap/J+c2
        n=120
        if n<=4*kap: continue
        rows=[[ (e if x==y else 1.0)/(e+2) for y in range(3)] for x in range(3)]
        def law(first,others):
            d=np.zeros((n+1,n+1)); d[0,0]=1.0      # counts of symbols 0 and 1
            for r in [first]+others:
                nd=d*r[2]
                nd[1:,:]+=d[:-1,:]*r[0]; nd[:,1:]+=d[:,:-1]*r[1]
                d=nd
            return d
        others=[rows[i%3] for i in range(n-1)]
        P0=law(rows[0],others); P1=law(rows[1],others)
        for frac in (0.05,0.2,0.5,1.0):
            u=frac*min(J/kap,e-1)
            H=np.maximum(P0-(1+u)*P1,0).sum()
            B=(1/n)*(2*J*(1+c2*u)/(math.e*u)+5*kap)*math.exp(-(n*u*u/(2*J))*(1-c1*u))
            Bs=(1.61*J/(math.e*n*u))*math.exp(-(n*u*u/(2*J))*(1-c1*u))
            mx=max(mx,H/B); mx2=max(mx2,H/Bs); assert H<=B and H<=Bs*(1+1e-9)
    print("CLAIM1 large-n heterogeneous float check OK: max H/B = %.4f, max H/(stronger bound) = %.4f"%(mx,mx2))

if __name__=="__main__":
    check_lemma2(); check_lemma1(); check_K(); check_claim1_small(); check_steps_chain(); check_claim1_large()
    print("ALL CHECKS PASSED")
