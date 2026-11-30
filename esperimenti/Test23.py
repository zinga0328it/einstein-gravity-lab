import runpy
import io
import contextlib
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    t = runpy.run_path("Test18.py")

data = t["data"]
a0,KPC = t["a0"],t["KPC"]

sb = {}

for line in (t["root"]/"SPARC_Lelli2016c.mrt").read_text().splitlines():
    p = line.split()
    if p and p[0] in t["meta"]:
        sb[p[0]] = float(p[10])

train = []
test = []

for name,rows in data.items():
    if len(rows)<3 or sb.get(name,0)<=0:
        continue

    r,v,g = np.array(sorted(rows)).T

    inner = g/a0 >= 0.5
    eligible = False

    if inner.sum()>=3:
        outer = (g/a0<=0.2)&(r>max(r[inner]))
        eligible = outer.sum()>=3

    item = (name,r,v,g,np.log10(sb[name]/100))

    if eligible:
        train.append(item)
    elif name != "NGC3198":
        test.append(item)

assert len(train)==38
assert len(test)>0

def loss(item,b,beta):
    name,r,v,g,s = item

    a = a0*10**(b+beta*s)
    a = np.asarray(a)[...,None]

    acc = g/(-np.expm1(-np.sqrt(g/a)))
    pred = 0.5*np.log(acc*r*KPC/1e6)

    return np.mean(
        (pred-np.log(v))**2,axis=-1
    )

B,P = np.meshgrid(
    np.linspace(-0.6,0.6,61),
    np.linspace(-0.4,0.4,81)
)

E = sum(loss(item,B,P) for item in train)

i,j = np.unravel_index(np.argmin(E),E.shape)
b,beta = B[i,j],P[i,j]

grid = np.linspace(-0.6,0.6,61)

constant = grid[np.argmin(
    sum(loss(item,grid,0) for item in train)
)]

z = np.array([
    [loss(item,0,0),
     loss(item,constant,0),
     loss(item,b,beta)]
    for item in test
])

print("=== SUPER TEST 23 ===")
print("Galassie calibrazione:",len(train))
print("Galassie verifica:",len(test))
print("Parametro A:",a0*10**b)
print("Parametro beta:",beta)
print("a0 universale calibrato:",a0*10**constant)

for i,name in enumerate([
    "RAR originale",
    "RAR universale calibrato",
    "Nuova formula H23"
]):
    print(name,"RMSE:",np.sqrt(z[:,i].mean()))

d = z[:,1]-z[:,2]

rng = np.random.default_rng(42)
boot = rng.choice(
    d,(10000,len(d))
).mean(axis=1)

print("Bootstrap 95%:",
      np.quantile(boot,[.025,.975]))

print("SUPER TEST 23 COMPLETATO")
