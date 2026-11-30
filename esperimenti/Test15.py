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


        mask = d[0][:,0] >= 1e-13
        x = d[0][mask,0]
        v = delta[mask]
        cov = D[np.ix_(mask,mask)]

        def rar(g):
            return g/(-np.expm1(-np.sqrt(g/1.2e-10)))

        p = np.linspace(0,3,601)
        q = np.linspace(0,1.5,601)

        r = np.sqrt(6.67430e-11*1e11*1.98847e30/x)
        h = np.minimum(r/3.085677581e21,1)

        models = [
            ("Gas caldo",p,
             rar(x*(1+p[:,None]*h))-rar(x)),
            ("Massa uniforme",p,
             rar(x*(1+p[:,None]))-rar(x)),
            ("Gravita amplificata",q,
             q[:,None]*rar(x))
        ]

        def fit(pred,mask):
            e = v[mask]-pred[:,mask]
            S = cov[np.ix_(mask,mask)]
            z = np.linalg.solve(
                np.linalg.cholesky(S),e.T
            )
            chi = np.sum(z*z,axis=0)
            i = np.argmin(chi)
            return i,chi[i]

        print("=== SUPER TEST 15:",kind,"===")

        for name,grid,pred in models:
            i,chi = fit(pred,np.ones(len(x),dtype=bool))
            errors = []

            for j in range(len(x)):
                train = np.arange(len(x)) != j
                k,_ = fit(pred,train)
                S = cov[np.ix_(train,train)]
                cross = cov[j,train]
                e = v[train]-pred[k,train]

                residual = v[j]-pred[k,j]
                residual -= cross@np.linalg.solve(S,e)

                variance = cov[j,j]
                variance -= cross@np.linalg.solve(S,cross)

                assert variance > 0
                errors.append(residual**2/variance)

            print(name)
            print("Parametro:",grid[i])
            print("Chi2:",round(chi,6))
            print("Errore predittivo:",round(np.mean(errors),6))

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

print("\nSUPER TEST 15 COMPLETATO")
