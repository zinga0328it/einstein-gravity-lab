import numpy as np
from pathlib import Path
from collections import defaultdict

a0 = 1.2e-10
KPC = 3.085677581e19
root = Path("dati/SPARC")

meta = {}
data = defaultdict(list)

for line in (root/"SPARC_Lelli2016c.mrt").read_text().splitlines():
    p = line.split()
    try:
        meta[p[0]] = (
            float(p[2]),float(p[3]),
            float(p[5]),float(p[6]),int(p[17])
        )
    except (ValueError,IndexError):
        pass

assert len(meta) == 175

for line in (root/"MassModels_Lelli2016c.mrt").read_text().splitlines():
    p = line.split()
    if not p or p[0] not in meta:
        continue

    dist,ed,inc,ei,q = meta[p[0]]

    if inc < 30 or q == 3:
        continue

    r,v,e,gas,d,b = map(float,p[2:8])

    if min(r,v,e) <= 0 or e/v > 0.1:
        continue

    u = 1e6/(r*KPC)
    star = (0.5*d*d+0.7*b*b)*u
    g = gas*abs(gas)*u+star

    if g > 0:
        data[p[0]].append((r,v,e,g,star))

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

errors = []
scales = []

for name,rows in data.items():
    r,v,e,g,star = np.array(sorted(rows)).T
    dist,ed,inc,ei,q = meta[name]

    test = g/a0 >= 0.5
    if test.sum() < 3:
        continue

    train = (g/a0 <= 0.2)&(r>max(r[test]))
    if train.sum() < 3:
        continue

    if dist <= 0 or ed < 0 or ei < 0:
        continue

    sig = np.hypot(
        0.5*ed/dist,
        np.deg2rad(ei)/np.tan(np.deg2rad(inc))
    )

    obs = np.log(v)
    w = 1/((e/v)**2+0.05**2)

    base = 0.5*np.log(rar(g,a0)*r*KPC/1e6)

    def fit(masses,accels,nuisance):
        m,a = np.meshgrid(masses,accels)
        m,a = m.ravel(),a.ravel()

        gb = g+(m[:,None]-1)*star
        valid = np.all(gb[:,train|test]>0,axis=1)
        m,a,gb = m[valid],a[valid],gb[valid]

        pred = 0.5*np.log(
            rar(np.where(gb>0,gb,g),
                a[:,None]*a0)*r*KPC/1e6
        )

        res = obs[train]-pred[:,train]
        wt = w[train]

        if nuisance and sig>0:
            shift = (res@wt)/(wt.sum()+1/sig**2)
            shift = np.clip(shift,-2*sig,2*sig)
            penalty = (shift/sig)**2
        else:
            shift = np.zeros(len(m))
            penalty = np.zeros(len(m))

        loss = np.sum(
            wt*(res-shift[:,None])**2,axis=1
        )+penalty

        loss += (np.log10(m)/0.2)**2

        i = np.argmin(loss)

        err = np.mean(
            (pred[i,test]+shift[i]-obs[test])**2
        )

        return err,a[i]

    mass = 10**np.linspace(-0.2,0.2,41)
    accel = np.geomspace(0.25,4,81)

    fixed,_ = fit(mass,[1],True)
    variable,a = fit(mass,accel,True)
    only_a,_ = fit([1],accel,False)

    errors.append([
        np.mean((base[test]-obs[test])**2),
        fixed,variable,only_a
    ])

    scales.append(a)

z = np.array(errors)
assert len(z)>0

print("=== SUPER TEST 22 ===")
print("Galassie:",len(z))

names = [
    "RAR originale",
    "RAR con incertezze astronomiche",
    "a0 variabile con incertezze",
    "Solo a0 variabile"
]

for i,name in enumerate(names):
    print(name,"RMSE:",np.sqrt(z[:,i].mean()))

d = z[:,1]-z[:,2]

rng = np.random.default_rng(42)
boot = rng.choice(
    d,(10000,len(d))
).mean(axis=1)

print("Bootstrap 95%:",
      np.quantile(boot,[.025,.975]))

print("Fattore a0 mediano:",np.median(scales))
print("SUPER TEST 22 COMPLETATO")
