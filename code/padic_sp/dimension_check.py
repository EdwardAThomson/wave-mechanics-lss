import numpy as np
def val(z,q,n):
    z=np.mod(z,q**n); out=np.zeros(z.shape,int)
    for m in range(1,n+1): out+= (np.mod(z,q**m)==0)
    return out  # = min(v,n)
p,d,n,a=2,2,3,1.3
q=p**d; N=q**n
# (Z/p^n)^d with max-norm: |x|=p^-min_i v_p(x_i)
pts=np.array([(i,j) for i in range(p**n) for j in range(p**n)])
dz=pts[:,None,:]-pts[None,:,:]
vmin=np.minimum(val(dz[...,0],p,n),val(dz[...,1],p,n))
r=p**(-vmin.astype(float))  # max-norm distance (=1 at v=0); zero distance when vmin=n
K=np.where(vmin<n, r**(-d-a), 0.0)*p**(-n*d)
A=np.diag(K.sum(1))-K
# 1D q-adic on Z/q^n with radius rescaled: |x|_q^(1/d)
X=np.arange(N); vz=val(np.subtract.outer(X,X),q,n)
r1=(q**(-vz.astype(float)))**(1/d)
K1=np.where(vz<n, r1**(-d-a),0.0)*q**(-n)
B=np.diag(K1.sum(1))-K1
print("spectra equal:",np.allclose(np.sort(np.linalg.eigvalsh(A)),np.sort(np.linalg.eigvalsh(B))))
# DFT on Z/q^n diagonalises B with eigenvalue depending on v_q(k)?
F=np.fft.fft(np.eye(N))/np.sqrt(N)
Bk=F@B@F.conj().T
off=np.abs(Bk-np.diag(np.diag(Bk))).max()
k=np.arange(N); vk=val(k,q,n)
ok=all(np.ptp(np.diag(Bk).real[vk==j])<1e-9 for j in range(n+1))
print("1D DFT on Z/4^n diagonalises:",off<1e-9,"eig depends only on v_q(k):",ok)
