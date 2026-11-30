import tarfile
import numpy as np
import json
from pathlib import Path

K = 4*6.67430e-11*1.98847e30/3.085677581e16**2
a0 = 1.2e-10
H0 = 70000/3.085677581e22
aEG = 299792458*H0/6

def analyze(name, reference):
    with tarfile.open("dati/KiDS/rar.tar") as t:
        d = np.loadtxt(t.extractfile(name+"_Nobins.txt"))
        c = np.loadtxt(t.extractfile(name+"_covmatrix.txt"))

    d = d[np.argsort(d[:,0])]
    x = np.unique(c[:,2:4])
    n = len(x)

    assert len(d) == n
    assert len(c) == n*n

    rounded = np.array([float(f"{v:.4e}") for v in x])
    assert np.array_equal(rounded,d[:,0])

    y = K*d[:,1]/d[:,4]
    err = K*d[:,3]/d[:,4]

    C = np.full((n,n),np.nan)
    lookup = {v:i for i,v in enumerate(x)}

    for row in c:
        i,j = lookup[row[2]],lookup[row[3]]
        assert np.isnan(C[i,j])
        assert row[6] > 0
        C[i,j] = K*K*row[4]/row[6]

    assert np.all(np.isfinite(C))
    assert np.allclose(C,C.T,rtol=1e-5,atol=0)
    assert np.allclose(np.sqrt(np.diag(C)),err,rtol=0.001,atol=0)

    L = np.linalg.cholesky(C)

    models = {
        "Newton": x,
        "MOND": x/(-np.expm1(-np.sqrt(x/a0))),
        "Verlinde": x+np.sqrt(aEG*x)
    }

    result = {"dataset":name,"punti":n}

    for key,m in models.items():
        z = np.linalg.solve(L,y-m)
        result[key] = float(z@z/n)

    result["MOND_pubblicato"] = reference
    result["Differenza"] = result["MOND"]-reference

    # Controllo numerico con segnale artificiale
    u = np.linalg.solve(L,models["MOND"])
    v = np.linalg.solve(L,1.25*models["MOND"])
    A = (u@v)/(u@u)
    assert abs(A-1.25)<1e-12

    result["Test_sintetico"] = "OK"

    print(json.dumps(result,indent=2))
    return result

reports = [
    analyze("Fig-4-C1_RAR-GAMA-isolated",0.8),
    analyze("Fig-4-5-C1_RAR-KiDS-isolated",4.6)
]

Path("risultati").mkdir(exist_ok=True)
Path("risultati/Test9.json").write_text(
    json.dumps(reports,indent=2)
)

print("TEST 9 COMPLETATO")
