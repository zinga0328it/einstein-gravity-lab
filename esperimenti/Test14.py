import tarfile
import numpy as np
import math

K = 4*6.67430e-11*1.98847e30/3.085677581e16**2

with tarfile.open("dati/KiDS/rar.tar") as t:

    for kind,ref in [("Sersic",67.8),("Color",134.2)]:

        base = "Fig-8_RAR-KiDS-isolated_"
        name = base + kind + "bin"

        d = [np.loadtxt(t.extractfile(
            name+"_"+str(i)+".txt"
        )) for i in [1,2]]

        c = np.loadtxt(t.extractfile(
            name+"s_covmatrix.txt"
        ))

        keys = sorted(
            set(zip(c[:,0],c[:,2])) |
            set(zip(c[:,1],c[:,3]))
        )

        idx = {k:i for i,k in enumerate(keys)}
        n = len(d[0])

        assert len(d[1]) == n
        assert len(keys) == 2*n
        assert len(c) == (2*n)**2

        C = np.full((2*n,2*n),np.nan)

        for row in c:
            i = idx[(row[0],row[2])]
            j = idx[(row[1],row[3])]
            assert np.isnan(C[i,j])
            assert row[6] > 0
            C[i,j] = K*K*row[4]/row[6]

        assert np.all(np.isfinite(C))
        assert np.allclose(C,C.T,rtol=1e-5,atol=0)

        for i in range(2):
            d[i] = d[i][np.argsort(d[i][:,0])]
            x = [v for _,v in keys[i*n:(i+1)*n]]
            rounded = [float(f"{v:.4e}") for v in x]
            assert np.array_equal(rounded,d[i][:,0])

        assert np.array_equal(d[0][:,0],d[1][:,0])

        y = [K*a[:,1]/a[:,4] for a in d]
        e = np.concatenate([K*a[:,3]/a[:,4] for a in d])

        assert np.allclose(
            np.sqrt(np.diag(C)),e,
            rtol=0.001,atol=0
        )

        delta = y[1]-y[0]

        D = (C[:n,:n]+C[n:,n:]
             -C[:n,n:]-C[n:,:n])


        x = d[0][:,0]
        a0 = 1.2e-10
        G = 6.67430e-11
        MS = 1.98847e30
        KPC = 3.085677581e19

        mask = x >= 1e-13
        cov = D[np.ix_(mask,mask)]
        L14 = np.linalg.cholesky(cov)

        def rar(g):
            return g/(-np.expm1(-np.sqrt(g/a0)))

        def evaluate(f,mass):
            r = np.sqrt(G*mass*MS/x)
            fraction = np.minimum(r/(100*KPC),1)
            corrected = x*(1+f*fraction)

            predicted = rar(corrected)-rar(x)
            residual = (delta-predicted)[mask]
            z = np.linalg.solve(L14,residual)
            return float(z@z)

        print("\n=== SUPER TEST 14:",kind,"===")
        print("Punti:",int(mask.sum()))

        for mass in [10**10.5,10**11]:
            print("\nMassa barionica:",mass,"Sole")

            for f in [0,0.5,1,2]:
                print("Gas:",f*100,"%",
                      "Chi2:",round(evaluate(f,mass),6))

            grid = np.linspace(0,3,601)
            best = min(grid,key=lambda f:evaluate(f,mass))

            print("Rapporto gas/massa ottimale:",best)
            print("Chi2 minimo:",evaluate(best,mass))
            print("Miglioramento Chi2:",
                  evaluate(0,mass)-evaluate(best,mass))
        L = np.linalg.cholesky(D)
        z = np.linalg.solve(L,delta)
        chi = float(z@z)

        print("\n=== TEST:",kind,"===")
        print("Punti:",n)
        print("Chi2 nostro:",chi)
        print("Chi2 pubblicato:",ref)
        print("Chi2 ridotto:",chi/n)

        mask = (y[0]>0)&(y[1]>0)
        if np.any(mask):
            ratio = np.mean(y[1][mask]/y[0][mask])
            print("Rapporto accelerazioni:",ratio)

        print("Differenze validate:",len(delta))

print("\nSUPER TEST 14 COMPLETATO")
