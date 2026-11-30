import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test22.py")

a0,KPC = t["a0"],t["KPC"]
rng = np.random.default_rng(42)
N = 600
import sys
AMP,ELL = map(float,sys.argv[1:3])
print("Errore correlato:",AMP)
print("Scala correlazione:",ELL)

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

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

    keep = train|test
    r,v,e,g,star = [
        x[keep] for x in [r,v,e,g,star]
    ]
    train,test = train[keep],test[keep]

    noise = np.hypot(e/v,0.05)
    w = 1/noise**2
    masses = 10**np.linspace(-0.2,0.2,41)

    def predictions(m,a):
        gb = g+(m[:,None]-1)*star
        return 0.5*np.log(
            rar(gb,a[:,None]*a0)*r*KPC/1e6
        )

    valid = np.all(
        g+(masses[:,None]-1)*star>0,axis=1
    )
    masses = masses[valid]

    prob = np.exp(-0.5*(np.log10(masses)/0.2)**2)
    prob /= prob.sum()

    mtrue = rng.choice(masses,N,p=prob)
    synthetic = predictions(mtrue,np.ones(N)).T

    synthetic += np.clip(
        rng.normal(0,sig,N),-2*sig,2*sig
    )

    lr = np.log(r)
    corr = np.exp(
        -abs(lr[:,None]-lr[None,:])/ELL
    )
    L = np.linalg.cholesky(
        corr+np.eye(len(r))*1e-10
    )

    synthetic += (e/v)[:,None]*rng.normal(
        size=(len(r),N)
    )

    synthetic += AMP*(L@rng.normal(
        size=(len(r),N)
    ))

    Y = np.column_stack((np.log(v),synthetic))

    def fit(scales):
        m,a = np.meshgrid(masses,scales)
        m,a = m.ravel(),a.ravel()

        pred = predictions(m,a)
        p = pred[:,train]
        y = Y[train]
        wt = w[train]

        u = (wt@y)[None,:]-(p@wt)[:,None]

        loss = (
            ((p*p)@wt)[:,None]
            +(wt@(y*y))[None,:]
            -2*((p*wt)@y)
        )

        shift = np.zeros_like(u)

        if sig>0:
            den = wt.sum()+1/sig**2
            shift = np.clip(u/den,-2*sig,2*sig)
            loss += den*shift**2-2*u*shift

        loss += (np.log10(m)/0.2)[:,None]**2

        i = np.argmin(loss,axis=0)
        s = shift[i,np.arange(N+1)]

        err = pred[i][:,test].T+s-Y[test]
        return np.mean(err**2,axis=0)

    fixed = fit([1])
    variable = fit(np.geomspace(0.25,4,81))

    results.append([fixed,variable])

z = np.array(results)
assert len(z)==38

avg = z.mean(axis=0)
delta = avg[0]-avg[1]
real = delta[0]
null = delta[1:]

print("=== SUPER TEST 25 ===")
print("Galassie:",len(z))
print("Universi simulati:",N)
print("RMSE fisso reale:",np.sqrt(avg[0,0]))
print("RMSE variabile reale:",np.sqrt(avg[1,0]))
print("Vantaggio osservato:",real)
print("Vantaggio simulato mediano:",np.median(null))
print("Intervallo simulato 95%:",
      np.quantile(null,[.025,.975]))
print("Frequenza vantaggi uguali o superiori:",
      (1+sum(null>=real))/(N+1))
print("SUPER TEST 25 COMPLETATO")
