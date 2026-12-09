import numpy as np
def vp(k,p):
    k=np.asarray(k).copy(); v=np.zeros_like(k)
    m=k!=0
    while True:
        d=m&(k%p==0)
        if not d.any(): break
        v[d]+=1; k[d]//=p
    return v
def absp(z,p,n):
    z=np.mod(z,p**n); v=vp(z,p).astype(float); out=p**(-v); out[z==0]=0; return out
for p,n in [(2,6),(3,4),(5,3)]:
    N=p**n; k=np.arange(N)
    xi=np.where(k==0,0.0,p**(n-vp(k,p)).astype(float))
    for a in [0.5,1.0,2.0,3.5]:
        c=(p**a-1)/(1-p**(-1-a)); lam0=(1-1/p)/(1-p**(-1-a))
        # direct operator matrix
        X=np.arange(N); Z=np.subtract.outer(X,X)
        d=absp(Z,p,n); K=np.zeros_like(d); K[d>0]=c*d[d>0]**(-1-a)*p**(-n)
        Ddir=np.diag(K.sum(1))-K
        F=np.fft.fft(np.eye(N),axis=0)
        Dfft=np.real(np.fft.ifft(xi[:,None]**a*(xi[:,None]>0)*F,axis=0))
        P0=np.ones((N,N))/N
        diff=Dfft-Ddir
        err=np.abs(diff-lam0*(np.eye(N)-P0)).max()
        print(f"p={p} n={n} a={a}: max|Dfft-Ddir-lam0(I-P0)|={err:.1e}, lam0={lam0:.4f}, uniform-offset? {np.abs(diff-np.eye(N)*diff[0,0]).max():.2e}")
    # Green's function
    for b in [0.3,0.7,1.0,1.5]:
        m=np.where(xi>0,xi**(-b),0.0); Kz=np.real(np.fft.ifft(m))*N
        z=np.arange(1,N); r=absp(z,p,n)
        if b!=1:
            G=(1-p**(b-1))/(1-p**(-b)); pred=r**(b-1)/G
        else:
            pred=(1-p)/(p*np.log(p))*np.log(r)
        res=Kz[1:]-pred
        print(f"  b={b}: Green - Riesz kernel: spread over x!=0 = {res.max()-res.min():.1e} (const {res.mean():.4f})")
    # Kozyrev wavelet: support ball p^g Z_p shifted, character with j/p^{g+1}
    g=1; j=1; s=0
    x=np.arange(N); inball=(np.mod(x-s,p**g)==0)
    w=np.where(inball,np.exp(2j*np.pi*j*((x-s)//p**g % p)/p),0)
    a=1.3; Dw=np.fft.ifft(np.where(xi>0,xi**a,0)*np.fft.fft(w))
    lam=Dw[inball][0]/w[inball][0]
    print(f"  wavelet supp radius p^-{g}: eigen residual {np.abs(Dw-lam*w).max():.1e}, eig={lam.real:.4f} vs p^(a(g+1))={p**(a*(g+1)):.4f}")
