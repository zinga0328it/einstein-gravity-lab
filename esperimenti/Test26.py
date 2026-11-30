import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test22.py")

a0,KPC = t["a0"],t["KPC"]

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

for amp,ell in [(0.05,0.5),(0.05,1),(0.10,1)]:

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

        sig = np.hypot(
            0.5*ed/dist,
            np.deg2rad(ei)/np.tan(np.deg2rad(inc))
        )

        lr = np.log(r)

        C = np.diag((e/v)**2)
        C += amp**2*np.exp(
            -abs(lr[:,None]-lr[None,:])/ell
        )
        C += sig**2

        S = C[np.ix_(train,train)]
        cross = C[np.ix_(test,train)]
        L = np.linalg.cholesky(S)
        obs = np.log(v)

        def fit(scales):
            m,a = np.meshgrid(
                10**np.linspace(-0.2,0.2,41),
                scales
            )

            m,a = m.ravel(),a.ravel()

            gb = g+(m[:,None]-1)*star
            valid = np.all(
                gb[:,train|test]>0,axis=1
            )

            gb,m,a = gb[valid],m[valid],a[valid]

            pred = 0.5*np.log(
                rar(np.where(gb>0,gb,g),
                    a[:,None]*a0)*r*KPC/1e6
            )

            res = obs[train]-pred[:,train]
            z = np.linalg.solve(L,res.T)

            loss = np.sum(z*z,axis=0)
            loss += (np.log10(m)/0.2)**2

            i = np.argmin(loss)

            correction = cross@np.linalg.solve(
                S,res[i]
            )

            err = pred[i,test]+correction-obs[test]

            return np.mean(err**2)

        results.append([
            fit([1]),
            fit(np.geomspace(0.25,4,81))
        ])

    z = np.array(results)
    assert len(z)==38

    d = z[:,0]-z[:,1]

    rng = np.random.default_rng(42)
    boot = rng.choice(
        d,(10000,len(d))
    ).mean(axis=1)

    print("\n=== SUPER TEST 26 ===")
    print("Galassie:",len(z))
    print("Errore correlato:",amp)
    print("Correlazione:",ell)
    print("RMSE fisso:",np.sqrt(z[:,0].mean()))
    print("RMSE variabile:",np.sqrt(z[:,1].mean()))
    print("Bootstrap 95%:",
          np.quantile(boot,[.025,.975]))

print("SUPER TEST 26 COMPLETATO")
