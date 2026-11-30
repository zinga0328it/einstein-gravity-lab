import numpy as np
from pathlib import Path
from collections import defaultdict

a0 = 1.2e-10
KPC = 3.085677581e19
root = Path("dati/SPARC")

meta = {}
for line in (root/"SPARC_Lelli2016c.mrt").read_text().splitlines():
    p = line.split()
    try:
        meta[p[0]] = (float(p[5]),int(p[17]))
    except (ValueError,IndexError):
        pass

assert len(meta) == 175

data = defaultdict(list)

for line in (root/"MassModels_Lelli2016c.mrt").read_text().splitlines():
    p = line.split()
    if not p or p[0] not in meta:
        continue
    inc,q = meta[p[0]]
    if inc < 30 or q == 3:
        continue

    r,v,e,g,d,b = map(float,p[2:8])

    if min(r,v,e) <= 0 or e/v > 0.1:
        continue

    vb2 = g*abs(g)+0.5*d*d+0.7*b*b

    if vb2 > 0:
        a = vb2*1e6/(r*KPC)
        data[p[0]].append((r,v,a))

def rar(g):
    return g/(-np.expm1(-np.sqrt(g/a0)))

grid = np.exp(np.linspace(np.log(0.5),np.log(2),801))
results = []

for name,rows in data.items():
    r,v,g = np.array(sorted(rows)).T

    test = g/a0 >= 0.5

    if test.sum() < 3:
        continue

    train = (g/a0 <= 0.2) & (r > max(r[test]))

    if train.sum() < 3:
        continue

    obs = np.log(v)
    base = np.log(np.sqrt(rar(g)*r*KPC)/1000)

    mass = 0.5*np.log(
        rar(grid[:,None]**2*g)*r*KPC
    )-np.log(1000)

    gravity = base+0.5*np.log(grid[:,None])

    im = np.argmin(np.mean(
        (mass[:,train]-obs[train])**2,axis=1
    ))

    ig = np.argmin(np.mean(
        (gravity[:,train]-obs[train])**2,axis=1
    ))

    em = np.mean((mass[im,test]-obs[test])**2)
    eg = np.mean((gravity[ig,test]-obs[test])**2)
    eb = np.mean((base[test]-obs[test])**2)

    results.append((em,eg,eb))

    print(name,
          "Massa:",round(np.sqrt(em),5),
          "Gravita:",round(np.sqrt(eg),5),
          "RAR:",round(np.sqrt(eb),5))

assert results, "Nessuna galassia utilizzabile"

z = np.array(results)

print("\n=== SUPER TEST 18 ===")
print("Galassie:",len(z))
print("RMSE Massa:",np.sqrt(z[:,0].mean()))
print("RMSE Gravita:",np.sqrt(z[:,1].mean()))
print("RMSE RAR originale:",np.sqrt(z[:,2].mean()))
print("Vittorie Massa:",sum(z[:,0]<z[:,1]))
print("Vittorie Gravita:",sum(z[:,1]<z[:,0]))

diff = z[:,0]-z[:,1]
rng = np.random.default_rng(42)
boot = rng.choice(diff,(5000,len(diff))).mean(axis=1)
print("Bootstrap 95%:",np.quantile(boot,[0.025,0.975]))

print("SUPER TEST 18 COMPLETATO")
