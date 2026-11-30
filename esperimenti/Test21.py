import runpy
import io
import contextlib
import numpy as np
from collections import defaultdict

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test18.py")

a0,KPC = t["a0"],t["KPC"]
grid,meta = t["grid"],t["meta"]
data = defaultdict(list)

p = t["root"]/"MassModels_Lelli2016c.mrt"

for line in p.read_text().splitlines():
    p = line.split()
    if not p or p[0] not in meta:
        continue

    inc,q = meta[p[0]]
    if inc < 30 or q == 3:
        continue

    r,v,e,gas,d,b = map(float,p[2:8])

    if min(r,v,e) <= 0 or e/v > 0.1:
        continue

    vb2 = gas*abs(gas)+0.5*d*d+0.7*b*b

    if vb2 > 0:
        u = 1e6/(r*KPC)
        star = (0.5*d*d+0.7*b*b)*u
        data[p[0]].append(
            (r,v,vb2*u,star)
        )

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

results = []

for name,rows in data.items():
    r,v,g,star = np.array(sorted(rows)).T
    gas = g-star

    test = g/a0 >= 0.5
    if test.sum() < 3:
        continue

    train = (g/a0 <= 0.2)&(r>max(r[test]))
    if train.sum() < 3:
        continue

    obs = np.log(v)

    def vel(a):
        return 0.5*np.log(a*r*KPC/1e6)

    def fit(pred):
        i = np.argmin(np.mean(
            (pred[:,train]-obs[train])**2,
            axis=1
        ))
        return np.mean(
            (pred[i,test]-obs[test])**2
        )

    def stellar(f):
        a = gas+f[:,None]*star
        valid = np.all(a[:,train|test]>0,axis=1)
        a = a[valid]
        return fit(vel(rar(
            np.where(a>0,a,g),a0
        )))

    results.append([
        fit(vel(rar(g,a0*grid[:,None]**2))),
        stellar(grid**2),
        stellar(np.geomspace(
            10**(-0.2),10**0.2,801
        )),
        np.mean((vel(rar(g,a0))[test]
                 -obs[test])**2)
    ])

z = np.array(results)
assert len(z) == 38

names = [
    "Scala a0 variabile",
    "Massa stellare libera",
    "Massa stellare vincolata",
    "RAR originale"
]

print("=== SUPER TEST 21 ===")
print("Galassie:",len(z))

for i,name in enumerate(names):
    print(name,"RMSE:",np.sqrt(z[:,i].mean()))

rng = np.random.default_rng(42)

for i in [1,2,3]:
    d = z[:,i]-z[:,0]
    boot = rng.choice(
        d,(10000,len(d))
    ).mean(axis=1)

    print("\nScala a0 contro",names[i])
    print("Bootstrap 95%:",
          np.quantile(boot,[.025,.975]))

print("\nSUPER TEST 21 COMPLETATO")
