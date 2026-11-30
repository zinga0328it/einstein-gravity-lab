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

        D0 = C[:n,:n] + C[n:,n:]

        def chi_square(v,cov):
            z = np.linalg.solve(np.linalg.cholesky(cov),v)
            return float(z@z)

        def probability(chi,df):
            t = chi/2
            if t == 0:
                return 1.0
            if df % 2:
                p = math.erfc(math.sqrt(t))
                a = 0.5
            else:
                p = math.exp(-t)
                a = 1.0
            while a < df/2:
                p += math.exp(a*math.log(t)-t-math.lgamma(a+1))
                a += 1
            return p

        print("\n=== AUDIT TEST 13:",kind,"===")

        for label,mask in [
            ("TUTTI",x>0),
            ("ISOLAMENTO",x>=1e-13)
        ]:
            m = int(mask.sum())
            v = delta[mask]
            cov = D[np.ix_(mask,mask)]
            cov0 = D0[np.ix_(mask,mask)]

            chi = chi_square(v,cov)

            print("\nCAMPIONE:",label)
            print("Punti:",m)
            print("Chi2 completo:",chi)
            print("Chi2 ridotto:",chi/m)
            print("p-value:",probability(chi,m))
            print("Chi2 senza correlazioni incrociate:",
                  chi_square(v,cov0))

            good = mask & (y[0]>0) & (y[1]>0)
            if np.any(good):
                ratio = np.mean(y[1][good]/y[0][good])
                print("Rapporto accelerazioni:",ratio)
                print("Differenza dex:",math.log10(ratio))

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

print("\nSUPER TEST 13 COMPLETATO")
