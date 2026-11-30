import numpy as np
import json
import zipfile
import io
from pathlib import Path

p = json.loads(Path(
    "risultati/Test33_protocollo.json"
).read_text())

KPC = 3.085677581e19
nu = p["student_nu"]
amp = p["errore_correlato"]

meta = {}

for line in Path(
    "dati/ATLAS3D/catalogo.mrt"
).read_text().splitlines():
    if line.strip() and not line.startswith("#"):
        x = line.split()
        meta[x[0]] = list(map(float,x[1:]))

m = np.linspace(-.2,.2,41)
pm = np.exp(-0.5*(m/.2)**2)
pm /= pm.sum()

A = np.arange(-32,33)/40
scales = 1.2e-10*10**A

fixed = np.argmin(
    abs(np.log(scales/p["a0_fisso"]))
)

pa = np.exp(-0.5*(
    np.log10(scales/p["a0_variabile_centrale"])
    /p["dispersione_dex"]
)**2)

pa /= pa.sum()

def rar(g,a):
    return g/(-np.expm1(-np.sqrt(g/a)))

results = []

with zipfile.ZipFile(
    "dati/ATLAS3D/rotmod.zip"
) as z:

    for file in sorted(z.namelist()):
        if not file.endswith("_rotmod.dat"):
            continue

        name = file.split("_")[0]

        d = np.loadtxt(io.BytesIO(z.read(file)))
        assert d.shape == (2,6)

        r,v,e,gas,disk,bulge = d.T

        dist,ed,_,inc,ei = meta[name][:5]

        star = 0.8*(disk**2+bulge**2)
        b2 = gas*abs(gas)+star

        assert np.all(b2>0)

        g = b2*1e6/(r*KPC)

        # Verify against published baryonic acceleration
        ref = np.array(meta[name][15:19:2])
        assert np.max(abs(np.log10(g)-ref))<0.015

        sig = 0.5*ed/dist
        si = np.deg2rad(ei)/np.tan(np.deg2rad(inc))

        lr = np.log(r)

        C = np.diag((e/v)**2)
        C += amp**2*np.exp(
            -abs(lr[:,None]-lr[None,:])
        )
        C += sig**2
        C[1,1] += si**2

        L = np.linalg.cholesky(C)

        gb = (
            gas*abs(gas)+10**m[:,None]*star
        )*1e6/(r*KPC)

        pred = 0.5*np.log(
            rar(gb[None,:,:],scales[:,None,None])
            *r*KPC/1e6
        )

        res = np.log(v)-pred

        Z = np.linalg.solve(
            L,res.reshape(-1,2).T
        ).T

        Q = np.sum(Z*Z,axis=1)
        Q = Q.reshape(len(A),len(m))

        ll = -(nu+2)/2*np.log1p(Q/(nu-2))

        ll = np.logaddexp.reduce(
            ll+np.log(pm)[None,:],axis=1
        )

        f = ll[fixed]
        var = np.logaddexp.reduce(ll+np.log(pa))

        delta = float(var-f)
        results.append(delta)

        print(name,"Vantaggio:",round(delta,6))

d = np.array(results)
assert len(d)==16

rng = np.random.default_rng(42)
boot = rng.choice(
    d,(10000,len(d))
).mean(axis=1)

print("\n=== SUPER TEST 34 ===")
print("Galassie:",len(d))
print("Vantaggio medio:",d.mean())
print("Galassie favorevoli:",sum(d>0))
print("Bootstrap 95%:",
      np.quantile(boot,[.025,.975]))
print("SUPER TEST 34 COMPLETATO")
