import tarfile
import numpy as np

K = 4*4.52e-30*3.086e16
a0 = 1.2e-10

for sample in [
    "Fig-4-C1_RAR-GAMA-isolated",
    "Fig-4-5-C1_RAR-KiDS-isolated"
]:
    with tarfile.open("dati/KiDS/rar.tar") as t:
        d = np.loadtxt(t.extractfile(sample+"_Nobins.txt"))
        c = np.loadtxt(t.extractfile(sample+"_covmatrix.txt"))

    d = d[np.argsort(d[:,0])]
    x = np.unique(c[:,2:4])
    n = len(x)
    idx = {v:i for i,v in enumerate(x)}

    assert n == len(d)
    assert np.array_equal(
        np.array([float(f"{v:.4e}") for v in x]),
        d[:,0]
    )

    C = np.full((n,n),np.nan)
    R = np.full((n,n),np.nan)
    B = np.full((n,n),np.nan)

    for row in c:
        i,j = idx[row[2]],idx[row[3]]
        assert np.isnan(C[i,j])
        C[i,j] = row[4]
        R[i,j] = row[5]
        B[i,j] = row[6]

    assert np.all(np.isfinite(C))
    assert np.allclose(C,C.T)
    np.linalg.cholesky(C)

    bias = d[:,4]
    corr = C/np.sqrt(np.outer(np.diag(C),np.diag(C)))

    model = x/(-np.expm1(-np.sqrt(x/a0)))
    residual = d[:,1]-bias*model/K

    def chi2(r,cov):
        return float(r@np.linalg.solve(cov,r))

    print("\nCAMPIONE:",sample)
    print("Errore correlazioni:",np.max(abs(R-corr)))
    print("Errore bias:",np.max(abs(B-np.outer(bias,bias))))
    print("Condizionamento:",np.linalg.cond(C))
    print("MOND 15 punti:",chi2(residual,C)/n)
    print("MOND ultimi 7:",chi2(residual[-7:],C[-7:,-7:])/7)
    print("Profilo trasversale:",chi2(d[:,2],C)/n)

print("\nTEST 10 COMPLETATO")
