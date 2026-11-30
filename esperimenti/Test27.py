import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test22.py")

a0,KPC = t["a0"],t["KPC"]
rng = np.random.default_rng(42)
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
        return pred,(np.log10(m)/0.2)**2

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

    fixed,pf = model([1])
    variable,pv = model(np.geomspace(0.25,4,81))

    _,i = fit(fixed,pf,obs[:,None])

    mu = fixed[i[0]]
    synthetic = mu[:,None]+np.linalg.cholesky(C)@(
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

print("=== SUPER TEST 27 ===")
print("Galassie:",len(z))
print("Universi simulati:",N)
print("RMSE fisso reale:",np.sqrt(avg[0,0]))
print("RMSE variabile reale:",np.sqrt(avg[1,0]))
print("Vantaggio reale:",real)
print("Vantaggio simulato mediano:",np.median(null))
print("Intervallo simulato 95%:",
      np.quantile(null,[.025,.975]))
print("Simulazioni uguali o superiori:",count)
print("Frequenza Monte Carlo:",(count+1)/(N+1))
print("SUPER TEST 27 COMPLETATO")
