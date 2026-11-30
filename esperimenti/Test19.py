import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test18.py")

data = t["data"]
grid = t["grid"]
a0 = t["a0"]
KPC = t["KPC"]

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

errors = []
factors = []

for name,rows in data.items():
    r,v,g = np.array(sorted(rows)).T

    test = g/a0 >= 0.5
    if test.sum() < 3:
        continue

    train = (g/a0 <= 0.2) & (r > max(r[test]))
    if train.sum() < 3:
        continue

    obs = np.log(v)

    def velocity(acc):
        return 0.5*np.log(acc*r*KPC)-np.log(1000)

    base = velocity(rar(g,a0))

    models = [
        velocity(rar(grid[:,None]**2*g,a0)),
        velocity(grid[:,None]*rar(g,a0)),
        velocity(rar(g,a0*grid[:,None]**2))
    ]

    row = []
    params = []

    for m in models:
        i = np.argmin(np.mean(
            (m[:,train]-obs[train])**2,axis=1
        ))
        row.append(np.mean((m[i,test]-obs[test])**2))
        params.append(grid[i])

    row.append(np.mean((base[test]-obs[test])**2))
    errors.append(row)
    factors.append(params[1])

z = np.array(errors)
f = np.array(factors)

assert len(z) == 38

names = ["Massa","Gravita","Scala a0","RAR"]
print("=== SUPER TEST 19 ===")
print("Galassie:",len(z))

for i,name in enumerate(names):
    print(name,"RMSE:",np.sqrt(z[:,i].mean()))

print("Gravita aumentata:",sum(f>1))
print("Gravita diminuita:",sum(f<1))
print("Fattore mediano:",np.median(f))

rng = np.random.default_rng(42)

for i in [0,2,3]:
    d = z[:,i]-z[:,1]
    boot = rng.choice(d,(10000,len(d))).mean(axis=1)
    loo = (d.sum()-d)/(len(d)-1)

    print("\nGravita contro",names[i])
    print("Bootstrap 95%:",np.quantile(boot,[.025,.975]))
    print("Vantaggio minimo senza una galassia:",min(loo))

print("\nSUPER TEST 19 COMPLETATO")
