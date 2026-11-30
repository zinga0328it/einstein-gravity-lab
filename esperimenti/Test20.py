import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test18.py")

data = t["data"]
a0 = t["a0"]
KPC = t["KPC"]
grid = t["grid"]

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

def F(x):
    return np.log1p(x)-x/(1+x)

V,C = np.meshgrid(
    np.geomspace(20,500,151),
    np.geomspace(3,30,101)
)

V = V.reshape(-1,1)
C = C.reshape(-1,1)
R200 = V/0.7

results = []
edges = 0

for name,rows in data.items():
    r,v,g = np.array(sorted(rows)).T

    test = g/a0 >= 0.5
    if test.sum() < 3:
        continue

    train = (g/a0 <= 0.2) & (r > max(r[test]))
    if train.sum() < 3:
        continue

    obs = np.log(v)

    base = 0.5*np.log(rar(g,a0)*r*KPC/1e6)

    grav = base+0.5*np.log(grid[:,None])

    scale = 0.5*np.log(
        rar(g,a0*grid[:,None]**2)*r*KPC/1e6
    )

    x = r/R200
    halo = V**2*F(C*x)/(x*F(C))
    nfw = 0.5*np.log(g*r*KPC/1e6+halo)

    row = []

    for m in [grav,scale,nfw]:
        i = np.argmin(np.mean(
            (m[:,train]-obs[train])**2,axis=1
        ))
        row.append(np.mean(
            (m[i,test]-obs[test])**2
        ))

        if m is nfw:
            if (np.isclose(V[i,0],20) or
                np.isclose(V[i,0],500) or
                np.isclose(C[i,0],3) or
                np.isclose(C[i,0],30)):
                edges += 1

    row.append(np.mean(
        (base[test]-obs[test])**2
    ))

    results.append(row)

z = np.array(results)
assert len(z) == 38

names = ["Gravita","Scala a0","Materia oscura NFW","RAR"]

print("=== SUPER TEST 20 ===")
print("Galassie:",len(z))

for i,name in enumerate(names):
    print(name,"RMSE:",np.sqrt(z[:,i].mean()))

print("NFW ai limiti dei parametri:",edges)

rng = np.random.default_rng(42)

for i in [0,2,3]:
    d = z[:,i]-z[:,1]
    boot = rng.choice(
        d,(10000,len(d))
    ).mean(axis=1)

    print("\nScala a0 contro",names[i])
    print("Bootstrap 95%:",
          np.quantile(boot,[.025,.975]))

print("\nSUPER TEST 20 COMPLETATO")
