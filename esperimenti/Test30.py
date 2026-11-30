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
validation = []

for name,rows in t["data"].items():
    r,v,e,g,star = np.array(sorted(rows)).T
    dist,ed,inc,ei,q = t["meta"][name]

    if len(r)<3 or name=="NGC3198":
        continue

    inner = g/a0 >= 0.5
    eligible = False

    if inner.sum()>=3:
        outer = (g/a0<=0.2)&(r>max(r[inner]))
        eligible = outer.sum()>=3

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

    (sample if eligible else validation).append(
        (L,pred,base,P,pm,np.log(v))
    )

assert len(sample)==38


assert len(validation)>0

def score(item):
    L,pred,base,P,pm,obs = item

    Z = np.linalg.solve(L,obs-base)

    ll = P@Z-0.5*np.sum(P*P,axis=1)
    ll = ll.reshape(len(A),len(pm))

    ll = np.logaddexp.reduce(
        ll+np.log(pm)[None,:],axis=1
    )

    fixed = ll[mid]

    variable = np.logaddexp.reduce(
        ll[None,:]+np.log(W),axis=1
    )

    return fixed,variable

cal = [score(item) for item in sample]

i = np.argmax(sum(x[0] for x in cal))
j = np.argmax(sum(x[1] for x in cal))

d = []

for item in validation:
    f,v = score(item)
    d.append(v[j]-f[i])

d = np.array(d)

rng = np.random.default_rng(42)
boot = rng.choice(
    d,(10000,len(d))
).mean(axis=1)

print("=== SUPER TEST 30 ===")
print("Galassie calibrazione:",len(sample))
print("Galassie verifica:",len(validation))
print("a0 fisso:",a0*10**A[mid[i]])
print("a0 centrale variabile:",
      a0*10**A[mid[j//len(tau)]])
print("Dispersione:",tau[j%len(tau)])
print("Vantaggio medio:",d.mean())
print("Galassie favorevoli:",sum(d>0))
print("Bootstrap 95%:",
      np.quantile(boot,[.025,.975]))
print("SUPER TEST 30 COMPLETATO")
