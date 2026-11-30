import runpy
import io
import contextlib
import numpy as np
import zipfile
import json
from pathlib import Path

with contextlib.redirect_stdout(io.StringIO()):
    s = runpy.run_path("Test22.py")
    t = runpy.run_path("Test34.py")

p = t["p"]
a0,KPC = s["a0"],s["KPC"]
m,pm = t["m"],t["pm"]
scales,pa = t["scales"],t["pa"]
fixed = t["fixed"]
nu = p["student_nu"]
amp = p["errore_correlato"]

center = np.argmin(abs(np.log(
    scales/p["a0_variabile_centrale"]
)))

def score(r,v,e,g,star,si=0):
    i,j = sorted([np.argmin(g),np.argmax(g)])
    if i == j:
        i,j = 0,len(r)-1

    assert r[j]>r[i]

    gb = g+(10**m[:,None]-1)*star
    good = np.all(gb>0,axis=1)
    weights = pm[good]
    weights = weights/weights.sum()

    gb = gb[good][:,[i,j]]

    acc = gb[None,:,:]/(-np.expm1(
        -np.sqrt(gb[None,:,:]/scales[:,None,None])
    ))

    pred = 0.5*np.log(
        acc[:,:,1]*r[j]/(acc[:,:,0]*r[i])
    )

    obs = np.log(v[j]/v[i])

    variance = (e[i]/v[i])**2+(e[j]/v[j])**2
    variance += 2*amp**2*(1-r[i]/r[j])+si**2

    Q = (obs-pred)**2/variance

    ll = -(nu+1)/2*np.log1p(Q/(nu-2))

    ll = np.logaddexp.reduce(
        ll+np.log(weights)[None,:],axis=1
    )

    var = np.logaddexp.reduce(ll+np.log(pa))

    return [
        float(var-ll[fixed]),
        float(var-ll[center])
    ]

sparc = {}

for name,rows in s["data"].items():
    r,v,e,g,star = np.array(sorted(rows)).T
    dist,ed,inc,ei,q = s["meta"][name]

    if len(r)<3 or name=="NGC3198":
        continue

    if dist<=0 or ed<0 or ei<0:
        continue

    inner = g/a0>=0.5

    if inner.sum()>=3:
        outer = (g/a0<=0.2)&(r>max(r[inner]))
        if outer.sum()>=3:
            continue

    sparc[name] = score(r,v,e,g,star)

atlas = {}

with zipfile.ZipFile("dati/ATLAS3D/rotmod.zip") as z:
    for file in sorted(z.namelist()):
        if not file.endswith("_rotmod.dat"):
            continue

        name = file.split("_")[0]

        r,v,e,gas,disk,bulge = np.loadtxt(
            io.BytesIO(z.read(file))
        ).T

        dist,ed,_,inc,ei = t["meta"][name][:5]

        star = 0.8*(disk**2+bulge**2)*1e6/(r*KPC)
        g = gas*abs(gas)*1e6/(r*KPC)+star

        si = np.deg2rad(ei)/np.tan(np.deg2rad(inc))

        atlas[name] = score(r,v,e,g,star,si)

assert len(sparc)==102
assert len(atlas)==16

def report(name,data):
    z = np.array(list(data.values()))
    rng = np.random.default_rng(42)

    print("\nCAMPIONE:",name)
    print("Galassie:",len(z))

    for i,label in enumerate([
        "Variabile contro fisso calibrato",
        "Effetto della sola dispersione"
    ]):
        d = z[:,i]
        boot = rng.choice(
            d,(10000,len(d))
        ).mean(axis=1)

        print(label)
        print("Vantaggio medio:",d.mean())
        print("Galassie favorevoli:",sum(d>0))
        print("Bootstrap 95%:",
              np.quantile(boot,[.025,.975]))

print("=== SUPER TEST 35 ===")

report("SPARC",sparc)
report("ATLAS3D",atlas)

Path("risultati/Test35.json").write_text(
    json.dumps({"SPARC":sparc,"ATLAS3D":atlas},
               indent=2)
)

print("SUPER TEST 35 COMPLETATO")
