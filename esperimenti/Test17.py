import math
import urllib.request
from pathlib import Path

BASE = "https://astroweb.cwru.edu/SPARC/"
KPC = 3.085677581e19
a0 = 1.2e-10
k = math.sqrt(2)

def load(name):
    p = Path("dati/SPARC") / name
    p.parent.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        p.write_bytes(urllib.request.urlopen(
            BASE+name, timeout=60
        ).read())
    return p.read_text().splitlines()

def rar(g):
    return g/(-math.expm1(-math.sqrt(g/a0)))

meta = {}
for line in load("SPARC_Lelli2016c.mrt"):
    p = line.split()
    try:
        meta[p[0]] = (float(p[5]),int(p[17]))
    except (ValueError,IndexError):
        pass

assert len(meta) == 175

best = {}
total = 0
selected = 0

for line in load("MassModels_Lelli2016c.mrt"):
    p = line.split()
    if not p or p[0] not in meta:
        continue

    name = p[0]
    inc,quality = meta[name]

    if inc < 30 or quality == 3:
        continue

    r,v,e,gas,disk,bulge = map(float,p[2:8])

    if min(r,v,e) <= 0 or e/v > 0.1:
        continue

    b2 = gas*abs(gas)+0.5*disk**2+0.7*bulge**2

    if b2 <= 0:
        continue

    g = b2*1e6/(r*KPC)

    vm = math.sqrt(rar(k*k*g)*r*KPC)/1000
    vg = math.sqrt(k*rar(g)*r*KPC)/1000

    delta = abs(vm-vg)
    percent = 100*delta/vg
    score = delta/e

    total += 1

    if percent >= 5 and score >= 3:
        selected += 1
        row = (score,name,r,g/a0,vm,vg,percent)
        if name not in best or score > best[name][0]:
            best[name] = row

print("=== SUPER TEST 17 ===")
print("Misurazioni valide:",total)
print("Punti candidati:",selected)
print("Galassie candidate:",len(best))

print("\nMIGLIORI GALASSIE:")

for score,name,r,g,vm,vg,pct in sorted(
    best.values(),reverse=True
)[:15]:
    print(name,
          "R:",round(r,2),"kpc",
          "g/a0:",round(g,3),
          "Massa:",round(vm,2),
          "Gravita:",round(vg,2),
          "Differenza:",round(pct,2),"%",
          "Indice:",round(score,2))

print("SUPER TEST 17 COMPLETATO")
