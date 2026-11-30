import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test22.py")

a0,KPC = t["a0"],t["KPC"]
rng = np.random.default_rng(2029)
N = 500

A = np.arange(-32,33)/40
mid = np.arange(16,49,2)
tau = np.array([.05,.10,.15,.20,.25,.30,.40])

W = np.exp(-0.5*(
    (A[None,None,:]-A[mid,None,None])
    /tau[None,:,None]
)**2)

W = W.reshape(-1,len(A))
W /= W.sum(axis=1,keepdims=True)

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

sample = []

for name,rows in t["data"].items():
    r,v,e,g,star = np.array(sorted(rows)).T
    dist,ed,inc,ei,q = t["meta"][name]

    inner = g/a0 >= 0.5
    if inner.sum()<3:
        continue

    outer = (g/a0<=0.2)&(r>max(r[inner]))
    if outer.sum()<3:
        continue

    if dist<=0 or ed<0 or ei<0:
        continue

    sig = np.hypot(
        0.5*ed/dist,
        np.deg2rad(ei)/np.tan(np.deg2rad(inc))
    )

    lr = np.log(r)

    C = np.diag((e/v)**2)
    C += 0.1**2*np.exp(
        -abs(lr[:,None]-lr[None,:])
    )
    C += sig**2

    L = np.linalg.cholesky(C)

    m = np.linspace(-.2,.2,41)
    gb = g+(10**m[:,None]-1)*star

    good = np.all(gb>0,axis=1)
    gb,m = gb[good],m[good]

    pm = np.exp(-0.5*(m/.2)**2)
    pm /= pm.sum()

    pred = 0.5*np.log(
        rar(gb[None,:,:],
            a0*10**A[:,None,None])
        *r*KPC/1e6
    )

    base = 0.5*np.log(rar(g,a0)*r*KPC/1e6)

    P = np.linalg.solve(
        L,(pred-base).reshape(-1,len(r)).T
    ).T

    sample.append(
        (L,pred,base,P,pm,np.log(v))
    )

assert len(sample)==38

def analyze(scatter=None,center=None):
    n = 1 if scatter is None else N

    F = np.zeros((len(mid),n))
    V = np.zeros((len(W),n))

    for L,pred,base,P,pm,obs in sample:

        if scatter is None:
            Y = obs[:,None]
        else:
            if scatter==0:
                ia = np.full(n,center)
            else:
                p = np.exp(
                    -0.5*((A-A[center])/scatter)**2
                )
                p /= p.sum()
                ia = rng.choice(len(A),n,p=p)

            im = rng.choice(len(pm),n,p=pm)

            Y = pred[ia,im].T+L@rng.normal(
                size=(len(obs),n)
            )

        Z = np.linalg.solve(L,Y-base[:,None])

        ll = P@Z-0.5*np.sum(P*P,axis=1)[:,None]
        ll = ll.reshape(len(A),len(pm),n)

        ll = np.logaddexp.reduce(
            ll+np.log(pm)[None,:,None],axis=1
        )

        ll -= ll.max(axis=0)

        F += ll[mid]

        V += np.log(np.maximum(
            W@np.exp(ll),1e-300
        ))

    T = np.maximum(
        0,2*(V.max(axis=0)-F.max(axis=0))
    )

    return T,F,V

real,F,V = analyze()
center = mid[np.argmax(F[:,0])]
best = np.argmax(V[:,0])

print("=== SUPER TEST 29 ===")
print("Galassie:",len(sample))
print("Scala universale:",a0*10**A[center])
print("Dispersione candidata:",tau[best%len(tau)])
print("Statistica reale:",real[0])

null,_,_ = analyze(0,center)
threshold = np.quantile(null,.95)

print("Soglia:",threshold)
print("p-value simulato:",
      (1+sum(null>=real[0]))/(N+1))

for s in [0,.15,.30]:
    z,_,_ = analyze(s,center)
    print("Dispersione:",s,
          "Rilevamento %:",100*np.mean(z>threshold))

print("SUPER TEST 29 COMPLETATO")
