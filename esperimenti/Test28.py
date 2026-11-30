import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test22.py")

a0,KPC = t["a0"],t["KPC"]
import sys
from pathlib import Path
scatter = float(sys.argv[1])
rng = np.random.default_rng(int(sys.argv[2]))
N = 999
results = []

for name,rows in t["data"].items():
    r,v,e,g,star = np.array(sorted(rows)).T
    dist,ed,inc,ei,q = t["meta"][name]

    test = g/a0 >= 0.5
    if test.sum()<3:
        continue

    train = (g/a0<=0.2)&(r>max(r[test]))
    if train.sum()<3:
        continue

    if dist<=0 or ed<0 or ei<0:
        continue

    keep = train|test
    r,v,e,g,star = [
        x[keep] for x in [r,v,e,g,star]
    ]
    train,test = train[keep],test[keep]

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

    S = C[np.ix_(train,train)]
    cross = C[np.ix_(test,train)]
    W = np.linalg.solve(S,cross.T).T
    L = np.linalg.cholesky(S)

    obs = np.log(v)

    def rar(g,a):
        return g/(-np.expm1(-np.sqrt(g/a)))

    base = 0.5*np.log(rar(g,a0)*r*KPC/1e6)

    def model(scales):
        m,a = np.meshgrid(
            10**np.linspace(-0.2,0.2,41),
            scales
        )
        m,a = m.ravel(),a.ravel()

        gb = g+(m[:,None]-1)*star
        valid = np.all(gb>0,axis=1)
        gb,m,a = gb[valid],m[valid],a[valid]

        pred = 0.5*np.log(
            rar(gb,a[:,None]*a0)*r*KPC/1e6
        )
        return pred,(np.log10(m)/0.2)**2,m

    def fit(pred,penalty,Y):
        P = np.linalg.solve(
            L,(pred[:,train]-base[train]).T
        ).T

        Z = np.linalg.solve(
            L,Y[train]-base[train,None]
        )

        loss = np.sum(P*P,axis=1)[:,None]
        loss = loss-2*(P@Z)+penalty[:,None]

        i = np.argmin(loss,axis=0)
        chosen = pred[i].T

        correction = W@(Y[train]-chosen[train])
        err = chosen[test]+correction-Y[test]

        return np.mean(err**2,axis=0),i

    fixed,pf,mf = model([1])
    variable,pv,_ = model(np.geomspace(0.25,4,81))

    _,i = fit(fixed,pf,obs[:,None])

    gb = g+(mf[i[0]]-1)*star
    scale = 10**np.clip(
        rng.normal(0,scatter,N),-0.6,0.6
    )
    mu = 0.5*np.log(
        rar(gb[:,None],a0*scale[None,:])
        *r[:,None]*KPC/1e6
    )
    synthetic = mu+np.linalg.cholesky(C)@(
        rng.normal(size=(len(r),N))
    )

    Y = np.column_stack((obs,synthetic))

    ef,_ = fit(fixed,pf,Y)
    ev,_ = fit(variable,pv,Y)

    results.append([ef,ev])

z = np.array(results)
assert len(z)==38

avg = z.mean(axis=0)
delta = avg[0]-avg[1]

real = delta[0]
null = delta[1:]
count = int(sum(null>=real))


Path("risultati").mkdir(exist_ok=True)
np.save(f"risultati/Test28_{scatter:.2f}.npy",null)
print("Dispersione:",scatter)
print("Simulazioni:",N)
print("Vantaggio mediano:",np.median(null))
print("Scenario completato")
