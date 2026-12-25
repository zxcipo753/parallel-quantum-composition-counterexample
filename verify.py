#!/usr/bin/env python3
"""Finite checks for main.tex. No network, packages or data files required.

Integer and Fraction checks are exact. Decimal outputs are displays only.
The universal mathematical statements are proved in the paper.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import isqrt


def require(b, *msg):
    if not b:
        raise AssertionError(msg)


def divup(a, b):
    return (a+b-1)//b


def rootup(n):
    return 1+isqrt(n-1) if n else 0


def reps(n):
    a = 0
    while 3*n*3**a > 4**a:
        a += 1
    return a


def xorb(n, x):
    return sum((x >> i) & 1 for i in range(n)) % 2


def adj(xs, labels, edges):
    """Exact symmetric unweighted matrix, in sparse row format."""
    a = [[] for _ in xs]
    for i, j in combinations(range(len(xs)), 2):
        if edges(xs[i], xs[j]):
            require(labels[i] != labels[j])
            a[i].append(j)
            a[j].append(i)
    return a


def mask(a, xs, s):
    return [[j for j in row if (xs[i] ^ xs[j]) & s] for i, row in enumerate(a)]


def mul(a, v):
    return [sum(v[j] for j in row) for row in a]


def exact_norm_sq(a, t):
    # A symmetric nonnegative A has norm^2 = rho(A^2). Certify A^2 w = t w
    # with a strictly positive w on every nonisolated index by row scaling.
    w = [int(bool(row)) for row in a]
    require(mul(a, mul(a, w)) == [t*b for b in w], 'squared norm', t)
    require(bool(t) == any(w))


def matrix_tests():
    count = 0
    for n in range(1, 8):
        xs = list(range(1 << n))
        z = [0] + [1 << j for j in range(n)]
        a = adj(xs, [xorb(n, x) for x in xs],
                lambda x,y: bin(x^y).count('1') == 1)
        b = adj(z, [int(x != 0) for x in z], lambda x,y: x*y == 0)
        for s in range(1 << n):
            q = bin(s).count('1')
            exact_norm_sq(mask(a, xs, s), q*q)
            exact_norm_sq(mask(b, z, s), q)
            count += 2
    # PARITY_m of OR_n on inputs with at most one 1 per block.
    # Cartesian products of stars. For every filter use the product of
    # positive factors sqrt(s_i) at the star center, 1 on a leaf.
    # With integer s_i=0,1,4 the eigen-equations use only integers. For
    # arbitrary filters the per-star squared norm is checked independently.
    for m,n in [(2,2),(3,2),(2,4),(3,4)]:
        names = list(product(range(n+1),repeat=m))
        xs = [sum(1 << (n*i+t-1) for i,t in enumerate(y) if t) for y in names]
        a = adj(xs,[xorb(n*m,x) for x in xs],
                lambda x,y: bin(x^y).count('1') == 1)
        for row in product([0]+[1<<j for j in range(n)]+([15] if n==4 else []),repeat=m):
            ns = [bin(v).count('1') for v in row]
            b = mask(a,xs,sum(v << (n*i) for i,v in enumerate(row)))
            w = []
            for y in names:
                t = 1
                for j,k in enumerate(y):
                    if k == 0:
                        t *= max(1,isqrt(ns[j]))
                w.append(t)
            y = mul(b,w)
            lam = sum(isqrt(k) for k in ns)
            require(all(yj <= lam*wj for yj,wj in zip(y,w)))
            # Nonzero invariant subcube of centers and selected leaves.
            v = [wj if all(k==0 or ((row[j]>>(k-1))&1) for j,k in enumerate(z))
                 else 0 for wj,z in zip(w,names)]
            require(v[0] and mul(b,v) == [lam*vi for vi in v])
            count += 1
    print('Exact adversary/filter checks:',count)


def chain_tests():
    # Exhaust the supported hidden paths and final marks.
    for M,h in [(2,2),(2,3),(4,2)]:
        for a in product(range(M),repeat=h-1):
            for bit in (0,1):
                table = [[0]*M for _ in range(h)]
                for i,(addr,val) in enumerate(zip((0,)+a, a+(bit,))):
                    table[i][addr] = val
                addr = 0
                for layer in table:
                    addr = layer[addr]
                require(addr == bit)
        # Every query tuple of at most two row queries (ignore bit position,
        # allow repetition and idle) and every value of the exposed prefix.
        for t in range(1,h):
            for prefix in product(range(M),repeat=t-1):
                tails = list(product(range(M),repeat=h-t))
                rows = [None]+list(product(range(1,h+1),range(M)))
                for q in [1,2]:
                    for tuple_ in product(rows,repeat=q):
                        hits=0
                        for tail in tails:
                            a=(0,)+prefix+tail
                            hits+=any((i,a[i-1]) in tuple_ for i in range(t+1,h+1))
                        require(hits*M<=q*len(tails))
    print('Hidden rows: all tested conditional prefix and tuple bounds pass.')


def one_trial(n,k,m):
    # Grover amplitudes relative to the common factor 1/sqrt(n),
    # before and after each one-call phase inversion and diffusion.
    good,bad=F(1),F(1)
    s=F(0)
    for _ in range(m):
        require(k*good**2+(n-k)*bad**2==n)
        s+=k*good**2/n
        avg=((n-k)*bad-k*good)/n
        good,bad=2*avg+good,2*avg-bad
    return s/m


def basic(p):
    h=rootup(p)
    b=(256*p*h*h-1).bit_length()
    M=1<<b
    m=rootup(p)
    a=reps(p)
    require(144*(h-1)**2*p < M)
    require(3*p*3**a <= 4**a and 3*p*3**(a-1)>4**(a-1))
    depth=a*m+(h-1)*b+1
    calls=p*a*m+p*((h-1)*b+1)
    require(calls==p*depth)
    return h,b,depth


def baseline_tests():
    trials=0
    for n in range(1,101):
        m=rootup(n)
        for k in range(n+1):
            u=one_trial(n,k,m)
            require(u>=F(1,4) if k else u==0,n,k,u)
            trials+=1
    print('Exact random-length Grover trials (all weights):',trials)
    splits=0
    for p in list(range(1,301))+[513,1023,1024,4093,4096,65536,99991]:
        h,b,d=basic(p)
        for q in range(1,p+1):
            r=divup(p,q)
            w=max(divup(p,2*q),h)
            # w*sqrt(p/r)/6 >= sqrt(p*h)/12.
            require(q*r<=2*p and 4*w*w >= h*r,p,q)
            splits+=1
    print('All-split lower-bound checks:',splits)
    print('p=2^e    h     b    charged rounds     certified split/depth lower bound')
    for e in (0,4,12,24,36,48,64):
        p=1<<e
        h,b,d=basic(p)
        print('%5d  %11d %3d %17d  %12.6g'%(e,h,b,d,(p*h)**0.5/(12*d)))


def pop(n):
    return bin(n).count("1")


def fwht(v):
    w=list(v)
    h=1
    while h<len(w):
        for z in range(0,len(w),2*h):
            for j in range(z,z+h):
                a,b=w[j],w[j+h]
                w[j],w[j+h]=a+b,a-b
        h*=2
    return w


def layer_toy():
    # An independent tiny example of the subspace calculation. We use the
    # actual sampling error of the tiny map. This is NOT an instance of the
    # asymptotic constants k=16b, W>=1024. Rows of B have masks 3,5.
    k,W,N=3,2,4
    L=k*W
    selected=[tuple(j*W+(pop(a&s)%2) for j,s in enumerate((1,2,3))) for a in range(N)]
    masks=[sum(1<<i for i in row) for row in selected]
    require(min(pop(u) for u in [3,5,3^5])==2)
    err2=max(F(sum(bool((1<<i)&m) for m in masks),N) for i in range(L))
    require(err2==F(1,2))
    def word(x,a):
        s=sum(((x>>t)&1)<<j for j,t in enumerate(selected[a]))
        return pop(s&3)%2 + 2*(pop(s&5)%2)
    states=list(product(range(N),repeat=2))
    def step(x,y,a,d):
        u=a^word(x,d)
        return u,d^word(y,u)
    M=1<<L
    vals=list(product(range(M),repeat=2))
    for x,y in vals:
        require({step(x,y,*z) for z in states}==set(states))
    # Test Fourier degree for one nonlinear sign on the outgoing pair.
    # Its mean over the 16 pairs is -3/8. Each path reads at most 2k bits,
    # and the Walsh transform checks the resulting degree bound.
    for a,d in states:
        def sign(x,y):
            u,w=step(x,y,a,d)
            return (-1)**((u&1)^int(u==2 or (w==0 and u==1)))
        coeff=fwht([sign(x,y) for x,y in vals])
        require(all(pop(i)<=2*k for i,t in enumerate(coeff) if t))
        # A vector-valued signed Fourier superposition on X and Y. Hold
        # each Y-frequency fixed and measure the first output on X.
        ylabels=[0]+[1<<i for i in range(L)]
        xs=[1<<i for i in range(L) if not (masks[d]>>i)&1]
        def amp(x,yfreq,coord):
            z=2+coord+(yfreq%7)
            if yfreq==0:
                z+=sum((1+i+2*coord)*(-1)**pop(x&t) for i,t in enumerate(xs))
            return z
        mass=[0]*N
        mass_lost=0
        for ef in ylabels:
            partial=[0]*N
            for x in range(M):
                u=a^word(x,d)
                v=sum(amp(x,ef,j)**2 for j in range(2))
                partial[u]+=v
                if ef&masks[u]: mass_lost+=v
            require(len(set(partial))==1)
            mass=[r+s for r,s in zip(mass,partial)]
        require(0<mass_lost<=err2*sum(mass))
        retained=[[0]*N for _ in range(N)]
        for x in range(M):
            u=a^word(x,d)
            for j in range(2):
                coeff=[0]*M
                for e in ylabels:
                    if not e&masks[u]: coeff[e]=amp(x,e,j)
                for y,val in enumerate(fwht(coeff)):
                    retained[u][d^word(y,u)]+=val*val
        require(all(len(set(row))==1 for row in retained))
        require(max(map(max,retained))*N*N<=M*sum(mass))
        require(sum(map(sum,retained))==M*(sum(mass)-mass_lost))
    print('Fourier toy: 4096 reversible table pairs and 16 incoming pairs, exact norm tests.')


def cutoff_tests():
    # Integer units of c*u_s. Raising d_i is the extremal shift for the
    # bound. Test increases, decreases, and simultaneous changes.
    def cut(u,b):
        if b>=u[-1]: return len(u)-1
        return max([j for j,t in enumerate(u) if t<=b]+[-1])
    def scores(d,c):
        return [j*c+sum(d[j:]) for j in range(len(d)+1)]
    n=0
    for h,c in [(3,2),(4,3)]:
        for d in product(range(2*c+1),repeat=h):
            u=scores(d,c)
            for b in range(c*h):
                j=cut(u,b)
                if j<0:continue
                require(d[j]<c)
                for r in range(1,4):
                    if b+c+r>=h*c:continue
                    for s in product(range(-r,r+1),repeat=h):
                        if sum(map(abs,s))>r:continue
                        e=tuple(x+y for x,y in zip(d,s))
                        if min(e)<0:continue
                        t=cut(scores(e,c),b+c+r)
                        require(t>j and e[t]<c)
                        n+=1
    print('Exact cutoff transitions:',n)


def strong(p):
    h=rootup(p)
    b=((2*p)**16-1).bit_length()
    k=16*b
    w=p//(2*k*h)
    L=k*w
    require(w>=1024 and (1<<b)>=16*w*(2*h)**12)
    require(2*h*L<=p<=4*h*L)
    require(L+1024*k<=2*L)
    # Exponential union bounds, clearing all denominators.
    require(2*3**4*2**16<3**16)
    require(271**4 < 2*256**4)
    require(16*w*b==L)
    require(3*(5*h+4*h*h)<(2*h)**6)
    b0=(256*p*h*h-1).bit_length()
    rounds=2*h*k+(h-1)*b0+1
    calls=2*h*k*p+2*h*L*((h-1)*b0+1)
    require(calls<=p*rounds and rounds*8>=h*k)
    # For all q<=h the relaxed split bound after clearing q has
    # denominator increasing in q. For q>=h the bound increases. The
    # common endpoint is checked, plus a grid of exact ceilings.
    require(8194*h>=2*(h+4096*h))
    require(8194*h*h>=p*(1+4096))
    queries=set(range(1,101))|{h-1,h,h+1,p-1,p}
    for a in range(1,p.bit_length()):
        queries.update([(1<<a)-1,1<<a,divup(p,1<<a)])
    for q in queries:
        r=divup(p,q)
        require(q*r<=2*p)
        require(8194*max(divup(p,2*q),h)*h*L>=p*(L+512*r))
    return w,rounds,p/(8194*rounds)


def theorem_tests():
    layer_toy()
    cutoff_tests()
    print('Stronger family. Certified p/(8194 times charged rounds)')
    for e in [56,64,80,96,128,192,256]:
        p=1<<e
        w,r,ratio=strong(p)
        strong(p+12345)
        strong(2*p-1)
        print('e=%3d  W=%d   rounds=%d  ratio>=%.8g'%(e,w,r,ratio))



def structural_tests():
    # The coded path and the equal-profile pair with the dense inner function.
    # Give a rational check of (log 3)/8-1/32>1/10 by bounding
    # log(3)=2*(1/2+(1/2)^3/3+...) from below.
    require((1+F(1,12))/8-F(1,32)>F(1,10))
    require(F(1,3)+F(2,3)*F(1,2)==F(2,3))
    for p in [(1<<n)+d for n in [56,58,64,80,128,192,256] for d in (0,5,(1<<n)-1)]:
        h=rootup(p)
        H=4*h
        t=h
        ell=(p**10-1).bit_length()
        bc=(p**20-1).bit_length()
        mc=1<<bc
        nr=((h-1)*t+1)*(1<<ell)
        require(h*h<=2*p and h>=16*ell)
        require(mc>=256*nr*H*H)
        require(h>=100*p.bit_length())  # e^{-h/10} <= p^{-10}
        w=1+p//128
        require(144*(h-1)**2*w*w*p*2 < p**10)
        # Exact cost for quoted strategies, including small q and edges.
        require(3*(bc+1)+H*(2*bc+1)<=4*p)
        for q in list(range(1,bc+3))+[h//2,h-1,h,h+1,p//2,p,nr]:
            cost=max(divup(4*p,q),H)
            c=H if q>=bc+2 else 3+H*divup(bc,q)
            a=(2 if q>=bc+2 else 3)+h*divup(t,q)
            require(c<=cost and a<=cost)
    # Multiplicative bound on an actual normalized star adversary with four leaves.
    # Lambda=2I-B. Verify ZBZ=-B and Lambda Z Lambda Z >= 3I via B^2.
    ns=5
    Z=[1,-1,-1,-1,-1]
    B=[[F(int((i==0)!=(j==0)),2) for j in range(ns)] for i in range(ns)]
    v=[2,1,1,1,1]
    require([sum(e*t for e,t in zip(row,v)) for row in B]==v)
    for i,j in product(range(ns),repeat=2):
        require(Z[i]*B[i][j]*Z[j]==-B[i][j])
        require(sum(B[i][a]*B[a][j] for a in range(ns))==
                (int(j==0) if i==0 else F(int(j>0),4)))
    print('Coded path: exact star identities and selector budget checks pass.')


def shortcut_tests():
    # The Walsh decoding and Fourier-independence statements.
    for d in range(1,7):
        h=1<<d
        for a in range(h):
            v=fwht([(-1)**pop(a&u) for u in range(h)])
            require(v[a]==h and sum(v)==h and sum(q*q for q in v)==h*h)
    # Two output bits from 3 group parities, group length 3. The three
    # nontrivial output characters all have distance 6.
    labels=[]
    for x in range(1<<9):
        runs=[pop((x>>(3*j))&7)%2 for j in range(3)]
        labels.append((runs[0]^runs[1])+2*(runs[0]^runs[2]))
    for a in range(4):
        coeff=fwht([int(l==a) for l in labels])
        require(coeff[0]==128)
        require(all(w==0 for m,w in enumerate(coeff) if 0<pop(m)<6))
    # All traces on triples: recurrence and all group-end values have
    # unique correct completions for every data word.
    for x in range(1<<6):
        good=[]
        for trace in range(1<<6):
            if all(((trace>>j)&1)==(((x>>j)&1)^(0 if j%3==0 else (trace>>(j-1))&1))
                   for j in range(6)):
                good.append(trace)
        require(len(good)==1 and (good[0]>>2)&1==pop(x&7)%2 and
                (good[0]>>5)==pop(x>>3)%2)
    # Verify error budgets without exponentials, using
    # 2*(15/16)^64 < 1/16 and the exact 12-trial chain error.
    require(2*15**64*16 < 16**64 and 12*3**12<4**12)
    for e in [30,31,32,39,56,63,80,127,192,256]:
        for p in [2**e,2**e+1,2**(e+1)-1]:
            d=(rootup(p)-1).bit_length()
            h,t=1<<d,4*d
            m=192*d
            n=m*(p//m)
            require(m<=h and p<=h*h<4*p and p<=2*n<=2*p)
            record=1+(h-1)*12*d+n
            require(record<=3*h*h and record+12*h*(h-1)+1<=16*h*h)
            require(2*(1+divup(record,p)+divup(12*h*(h-1),p))<=122)
            require(144*h*h*p<h**12)
            require(12*4096*p<16**t)
            require(256*p*(t*h)**2<=h**12)
            H=4*t*h
            N=4096*t*p
            require(256*p*H*H<=h**32 and 3*(32*h+1)+H*(64*h+1)<=N//2)
            for q in {1,2,3, h-1,h,h+1,32*h-1,32*h,32*h+1,32*h+2,p-1,p}:
                r=divup(p,q)
                require(r*q<=2*p)
                # Use Q_r >= min(h,n/(8r)).
                require(64*max(divup(t*p,2*q),t*h)*min(8*r*h,n)>=t*p*8*r)
                if q<32*h+2:
                    require(3+H*divup(32*h,q)<=divup(N,2*q))
                else:
                    require(2+t*h*divup(h,q)<=H)
    # Descending exact searches: allow arbitrary non-success if the weight
    # differs from the guess. A success can delete a whole group.
    for t in range(1,33):
        possible=set(range(t+1))
        for j in range(t,0,-1):
            possible={s for x in possible for s in range(x+int(x!=j))}
            require(possible==set(range(j)))
    print('Shortcut, full-width oracle, selector and exact search checks pass.')


def or_refinement_tests():
    # e^(1/10)<1/(1-1/10)=10/9 by the exponential series.
    require(F(9,16)*F(10,9)==F(5,8) and F(5,8)**3<F(1,4))
    # Exact rational check of the interference overlap and its norm.
    # Represent a complex number by rational real and imaginary parts.
    def times(a,b):
        return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    def plus(a,b):
        return a[0]+b[0],a[1]+b[1]
    count=0
    for n in range(2,43):
        for l in range(n+1):
            g,b=F(1),F(1)
            for r in range(1,12,2):
                x=l*g*g/n
                y=times((1-x,x),(1-x,x))
                z=plus(y,times((0,1),times(times((-1,1),(-1,1)),(x*(1-x),0))))
                require(z==(1-2*x*x,2*x*(1-x)))
                require(z[0]**2+z[1]**2<=1)
                avg=((n-l)*b-l*g)/n
                g,b=2*avg+g,2*avg-b
                count+=1
    # Use upper integer bounds on K, b, width and rounding.
    for e in range(80,257):
        for n in [1<<e,(1<<e)+1,(1<<(e+1))-1]:
            h,b,_=basic(n)
            K=(12*n-1).bit_length()
            r=isqrt(b)
            if r%2==0:r-=1
            require(9*r*r>=b)
            require(16*K*r*r<=n and 12*19600*K**4*b**2<=n)
            require((h-1)*b<=n)
            # 3<pi<22/7. An upper bound covering both roundings.
            m_upper=divup(22*n,7*r*r)+1
            require(b*(m_upper-1+divup(8*n,r*r))<=117*n)
            windows=1+isqrt(b)//630
            # Check 2*(h-1)*windows*2^(-b/3)/sqrt2 < 1/6.
            require((72*(h-1)**2*windows**2)**3<2**(2*b))
    print('Original OR sharpening: %d rational probe checks, large-size budgets pass.'%count)


def balanced_product_tests():
    """Scalar identities and scale estimates from the balanced product proof."""
    # Complex rationals are pairs of Fractions. Test the actual difference
    # quotient, including the separate multiplier at the upper endpoint.
    def sub(z, w):
        return z[0]-w[0], z[1]-w[1]

    def mul(z, w):
        return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]

    def div(z, w):
        den = w[0]**2+w[1]**2
        require(den > 0)
        a, b = mul(z, (w[0], -w[1]))
        return a/den, b/den

    one = F(1), F(0)
    count = 0
    for a, b in product(range(-3, 4), repeat=2):
        if a*a+b*b > 9:
            continue
        rho = F(a, 4), F(b, 4)
        H = sub(one, rho)
        for k, j in product(range(8), range(10)):
            u, lam = F(1, 2**k), F(1, 2**j)
            shifted = (1+u, F(0))
            X = sub(one, mul((F(1), lam), H))
            f0 = div((u, F(0)), sub(shifted, rho))
            f1 = div((u, F(0)), sub(shifted, X))
            quotient = div(sub(f0, f1), (F(0), lam))
            factor = sub(one, mul((F(0), -lam), sub(one, f0)))
            denom = (u+H[0], H[1])
            require(mul(quotient, factor) ==
                    div(mul((u, F(0)), H), mul(denom, denom)))
            if u == 1:
                require(mul(quotient, sub(shifted, X)) == div(H, denom))
            count += 1

    # Use positive integer powers so that the scale factors never need
    # floating-point roots. Test both orders of the diagonal deficits.
    grid = [F(1, 2**j) for j in range(0, 49, 4)]
    triples = 0
    for u, a, b in product(grid, repeat=3):
        A, B = 1+u/a, 1+u/b
        L32 = max(F(1), A*B/2**32)
        require(A*B <= 2**32*L32 and L32 <= (2*2**24)**32)
        for X, Y in ((A, B), (B, A)):
            require(1/X**32 <= 1/X and 1/(X*Y)**16 <= 1/X)
            if L32 > 1:
                # Fourth power of 2 v L^8 / X, where v^2 = X/Y.
                excess4 = 16*(X/Y)**2*L32/X**4
                require(excess4 == 1/(128**4*X*Y) and excess4 <= F(1, 4)**4)
        triples += 1
    require(count == 2320 and triples == 2197)
    print('Balanced product: %d rational complex resolvent checks and '
          '%d dyadic scale triples pass.' % (count, triples))


def prefix_certificate_tests():
    """Certify norms of the filtered prefix matrix on a grid of step 1/16."""
    def positive_semidefinite(matrix):
        # Fraction-free Schur complements. A zero diagonal requires a zero
        # row. On the other rows keep the common positive scaling.
        scale = 1
        n = len(matrix)
        for i in range(n):
            pivot = matrix[i][i]
            if pivot < 0:
                return False
            if pivot == 0:
                if any(matrix[i][i+1:]):
                    return False
                continue
            for j in range(i+1, n):
                for k in range(j, n):
                    val = pivot*matrix[j][k]-matrix[i][j]*matrix[i][k]
                    require(val % scale == 0)
                    matrix[j][k] = val//scale
            scale = pivot
        return True

    def grid_ceiling(block, h):
        # Rows of block are N times the corresponding rows of the mask
        # applied to the cross block. Test (j*N)^2 I - 256 block block^T.
        n = len(block)
        gram = [[256*sum(a*b for a, b in zip(x, y)) for y in block]
                for x in block]
        def fits(j):
            return positive_semidefinite([
                [(int(i == k)*(j*n)**2 - gram[i][k]) for k in range(n)]
                for i in range(n)])
        lo, hi = -1, 16*h
        require(fits(hi))
        while hi-lo > 1:
            mid = (hi+lo)//2
            if fits(mid):
                hi = mid
            else:
                lo = mid
        return hi

    count = 0
    maxima = []
    for M, h in [(2, 2), (2, 3), (2, 4), (2, 5), (4, 2), (4, 3), (8, 2)]:
        words = list(product(range(M), repeat=h-1))
        n = len(words)
        K = [[sum(M**i for i in range(h) if x[:i] == y[:i])
              for y in words] for x in words]
        require(all(sum(row) == h*n for row in K))
        def planted(path, out):
            # One stored bit per position of this integer, layer by layer.
            b = M.bit_length()-1
            v = prev = 0
            for i, nxt in enumerate(path):
                v |= nxt << ((i*M+prev)*b)
                prev = nxt
            return v | (out << ((h-1)*M*b+prev))
        zero = [planted(path, 0) for path in words]
        one = [planted(path, 1) for path in words]
        length = (h-1)*M*(M.bit_length()-1)+M
        for q in (1, 2):
            worst = 0
            for I in combinations(range(length), q):
                mask = sum(1 << i for i in I)
                block = [[K[i][j] if (x ^ y) & mask else 0
                          for j, y in enumerate(one)] for i, x in enumerate(zero)]
                worst = max(worst, grid_ceiling(block, h))
                count += 1
            # Compare without square roots to 4 + 4h sqrt(q/M).
            require(M*max(0, worst-64)**2 <= (64*h)**2*q)
            maxima.append(worst)
    require(count == 938 and maxima == [26, 32, 36, 48, 47, 64, 58, 80,
                                        22, 26, 28, 36, 19, 22])
    print('Prefix certificate: %d masks, maximal grid indices %s.' % (count, maxima))


def deterministic_window_tests():
    """Minimum raw slots for a prescribed charge by dynamic programming."""
    cases = 0
    for a in range(2, 11):
        for d in range(4, 17):
            # cost[j] is the minimum to accrue exactly j additional units.
            cost = [0] + [a*d + 1]*d
            for k in range(1, d//4+1):
                cost = [min(cost[j-divup(s,a)]+s for s in range(a*j+1))
                        for j in range(d+1)]
                for b in range(divup(d,2)):
                    require(min(cost[d-b:])*4 >= a*d)
                    cases += 1
    # Put log_2 p exactly on a grid. Both branches of min(1,ad/p) occur.
    # The triples are arithmetic tests, not claims of realizable functions.
    modes = set()
    for L in [256, 512, 1024, 4096, 16384]:
        root = 1 << (L//2)
        p = root*root
        for A in [32, 96, L]:
            a = A*root
            d = 112*root//L
            require(a <= root*L and d*L > 100*root and d*L <= 4*a+L)
            k = L*min(p,a*d)//(64*p)
            q = divup(p*k,d)
            r = divup(p,q)
            require(1 <= k <= d//4 and q <= p and q*L >= root)
            require(64*p*k <= a*d*L and 1 << (L//16) <= q)
            require((1 << (L//16))*L <= root)
            require(2*k*r >= d and r.bit_length()-1 >= L//4)
            require(a <= 512*k*root)
            modes.add(a*d >= p)
    require(len(modes)==2)
    print('Window charge minima:', cases, 'and both lookahead regimes pass.')


def fixed_inner_tests():
    """Integer comparisons for tuning, relevant inputs and the OR windows."""
    for p in range(1, 81):
        for t in range(1, p+1):
            r = divup(p,t)
            for q in range(1,t+1):
                require(divup(t,q)*r >= divup(p,q))
            a = t
            require(a <= 2*divup(p,divup(p,a)) <= 2*a)
    # If A=Q_1 and b=Q_p then b<=A<=p*b. Include A>p.
    for p in range(1,81):
        for b in [1, 2, 7, 30, 97]:
            for A in range(b,p*b+1):
                x = divup(A,b)
                t = divup(p,x)
                r = divup(p,t)
                require(1 <= r <= x <= min(A,p))
                require(t*A <= 2*p*b and 2*r >= x)
    # Actual truth tables of the small address branch.
    for n in range(5, 14):
        l = (n-1).bit_length()
        def address(x):
            i = x % (1 << l)
            return (x >> (l+(i if i < n-l else 1))) & 1
        for j in range(n):
            require(any(address(x) != address(x^(1 << j)) for x in range(1 << n)))
    windows = 0
    for e in [30,31,41,56,64,80,128,255]:
        for p in [1 << e, (1 << e)+1, (1 << (e+1))-1]:
            d = (rootup(p)-1).bit_length()
            h = 1 << d
            lam = 1 << (d//2)
            bottom = max(192*d,lam)
            require(lam**64 >= h**28 >= 256*p*(4*p)**2)
            require(3*(64*lam+1)+4*p*(128*lam+1) <= 2048*p*bottom)
            ts = {bottom, h, p}
            for m in [1,2,3,h-1,h,p-1,p,p+1,2*p,p*p,1 << (4*e+17)]:
                u = min(p,m)
                t = rootup(divup(p*p,u))
                require((t-1)**2*u < p*p <= t*t*u)
                r = divup(p,t)
                require(bottom <= t <= p and u <= 4*r*r <= 16*u)
                w = 1+isqrt(m*t//p)//64
                require((64*(w-1))**2*p <= m*t < (64*w)**2*p)
                require(144*(p-1)**2*w*w*p < m*h**12)
                windows += 1
                ts.add(t)
            for t in ts:
                n = t+((p-2)*t+1)*h**12
                l = (n-1).bit_length()
                require(n <= h**16 and l <= 16*d <= t and n-l >= 2)
                for q in [1,2,3,64*lam+1,64*lam+2,t-1,t,t+1,p]:
                    budget = max(divup(2048*p*t,q),4*p)
                    require(3+p*divup(t,q) <= budget)
                    require(3+divup(l,q) <= budget)
                    require(q >= 64*lam+2 or 3+4*p*divup(64*lam,q) <= budget)
            if e >= 56:
                b = ((2*p)**16-1).bit_length()
                k = 16*b
                s = isqrt(p//(4*k))
                require(4*k*s*s <= p < 4*k*(s+1)**2)
                require(s >= max(1024,bottom) and 16*s*(2*s)**12 <= 1 << b)
                require(4*k*s <= divup(p,s) <= 16*k*s)
    print('Relevant selectors, compact tables and sparse OR windows:', windows, 'OR cases.')


def phase_series_tests():
    """Binomial moments via falling factorials, with the actual M."""
    from math import factorial, comb
    n = 10
    def conv(a,b):
        return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(n+1)]
    stirling = [[0]*(n+1) for _ in range(n+1)]
    stirling[0][0] = 1
    for i in range(1,n+1):
        for j in range(1,i+1):
            stirling[i][j] = j*stirling[i-1][j]+stirling[i-1][j-1]
    for q in (1,2,3,8,32):
        M = (1 << 28)*q
        falling = [1]
        for j in range(n):
            falling.append(falling[-1]*(M-j))
        # With v=i*z the probe response is (1+v+v^2)^q exp(-q*v).
        c = [F((-q)**k,factorial(k)) for k in range(n+1)]
        for _ in range(q):
            c = conv(c, [1,1,1]+[0]*(n-2))
        require(c[:2] == [1,0])
        for k in range(1,n+1):
            moment = [F(0)]*(k+1)
            for j in range(k+1):
                for l in range(j+1):
                    moment[k-j+l] += F(comb(k,j)*(-1)**j*stirling[j][l]*falling[l], M**j)
            require(sum(moment) == 0 and moment[0] == 0)
            norm = sum(2**j*abs(x) for j,x in enumerate(moment))
            require(abs(c[k])*norm*4**k <= 1)
    print('Centered probe: finite moment and coefficient bounds pass.')


def main():
    matrix_tests()
    chain_tests()
    baseline_tests()
    theorem_tests()
    structural_tests()
    shortcut_tests()
    or_refinement_tests()
    balanced_product_tests()
    prefix_certificate_tests()
    deterministic_window_tests()
    fixed_inner_tests()
    phase_series_tests()
    print('PASS. Finite verification only. Universal bounds use the proofs in main.tex.')


if __name__=='__main__':
    main()
