import urllib.request
import math
import random
from collections import defaultdict
from statistics import mean

BASE = "https://astroweb.cwru.edu/SPARC/"
KPC = 3.085677581e19

def download(name):
    return urllib.request.urlopen(
        BASE + name, timeout=60
    ).read().decode()

meta = {}
for line in download("SPARC_Lelli2016c.mrt").splitlines():
    p = line.split()
    try:
        meta[p[0]] = (float(p[5]), int(p[17]))
    except (ValueError, IndexError):
        pass

assert len(meta) == 175, "Errore lettura catalogo"

raw = defaultdict(list)

for line in download("MassModels_Lelli2016c.mrt").splitlines():
    p = line.split()
    if not p or p[0] not in meta:
        continue
    inc, q = meta[p[0]]
    if inc < 30 or q == 3:
        continue
    r,v,e,g,d,b = map(float,p[2:8])
    vb2 = g*abs(g) + 0.5*d*d + 0.7*b*b
    if r > 0:
        a = vb2*1e6/(r*KPC)
        raw[p[0]].append((r,v,e,a,vb2))

galaxies = {}

for name, rows in raw.items():
    rows.sort()
    result = []
    for i in range(1,len(rows)-1):
        r,v,e,a,b2 = rows[i]
        r1,_,_,a1,_ = rows[i-1]
        r2,_,_,a2,_ = rows[i+1]
        if min(a,a1,a2,v,e) <= 0:
            continue
        if e/v > 0.10 or r2 <= r1:
            continue
        s = math.log(a2/a1)/math.log(r2/r1)
        result.append((v,math.sqrt(b2),a,s))
    if len(result) >= 3:
        galaxies[name] = result

names = sorted(
    n for n in galaxies if n != "NGC3198"
)
random.Random(20261130).shuffle(names)

cut = int(len(names)*0.7)
train = names[:cut]
test = names[cut:]

if "NGC3198" in galaxies:
    train.append("NGC3198")

def features(row,a0):
    v,vb,a,s = row
    y = a/a0
    den = -math.expm1(-math.sqrt(y))
    residual = math.log(v/vb)+0.5*math.log(den)
    x = 0.5*math.tanh(s+2)/(1+y)
    return residual,x

def fit(extended):
    best = (float("inf"),0,0)
    for i in range(30,301,2):
        a0 = i*1e-12
        rows = [
            (*features(row,a0),1/len(galaxies[n]))
            for n in train for row in galaxies[n]
        ]
        beta = 0.0
        if extended:
            beta = (
                sum(w*d*x for d,x,w in rows) /
                sum(w*x*x for d,x,w in rows)
            )
        loss = sum(
            w*(d-beta*x)**2 for d,x,w in rows
        )
        if loss < best[0]:
            best = loss,a0,beta
    return best[1:]

def mse(name,model):
    a0,beta = model
    return mean(
        (d-beta*x)**2
        for d,x in (
            features(row,a0)
            for row in galaxies[name]
        )
    )

rar = fit(False)
h5 = fit(True)

e1 = [mse(n,rar) for n in test]
e2 = [mse(n,h5) for n in test]

r1 = math.sqrt(mean(e1))
r2 = math.sqrt(mean(e2))

print("\n=== EINSTEIN TEST 5 ===")
print("Galassie utilizzabili:",len(galaxies))
print("Calibrazione:",len(train))
print("Verifica:",len(test))
print("RAR a0:",rar[0])
print("H5 a0:",h5[0])
print("H5 beta:",h5[1])
print("RMSE log RAR:",round(r1,6))
print("RMSE log H5:",round(r2,6))
print("Miglioramento %:",round(100*(1-r2/r1),2))
print("Galassie migliorate:",
      sum(b<a for a,b in zip(e1,e2)))

diff = [a-b for a,b in zip(e1,e2)]
rng = random.Random(42)
boot = sorted(
    mean(rng.choices(diff,k=len(diff)))
    for _ in range(5000)
)
print("Intervallo bootstrap 95%:",
      boot[125],boot[4874])

print("TEST 5 COMPLETATO")
