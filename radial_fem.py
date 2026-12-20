import numpy as np
from scipy.special import hyp2f1, gamma
from scipy.linalg import cho_factor, cho_solve
from numpy.polynomial.legendre import leggauss
from pathlib import Path

def assemble(n,s,qorder=16):
    z,w=leggauss(qorder); z=(z+1)/2; w=w/2
    r=1-(1-np.linspace(0,1,n+1))**2
    M=np.zeros((n+1,n+1)); A=M.copy(); b=np.zeros(n+1)
    Q,V=np.meshgrid(z,z,indexing='ij'); W=np.outer(w,w).ravel(); Q=Q.ravel(); V=V.ravel()
    C=s*4**s*gamma(1+s)/(np.pi*gamma(1-s)) if s<1 else 0
    for i in range(n):
        a,hi=r[i],r[i+1]-r[i]; ids=np.array([i,i+1]); x=a+hi*z
        P=np.column_stack([1-z,z]); ww=2*np.pi*hi*w*x
        M[np.ix_(ids,ids)]+=P.T@(ww[:,None]*P); b[ids]+=P.T@ww
        if s==1:
            A[np.ix_(ids,ids)]+=np.pi*(r[i+1]**2-a*a)/hi**2*np.array([[1,-1],[-1,1]])
            continue
        H=hyp2f1(1-s,-s,1,x*x)
        ext=C*np.pi/s*H/(1-x*x)**(2*s)
        A[np.ix_(ids,ids)]+=P.T@((ww*ext)[:,None]*P)
        p=1/(2-2*s); xx=a+hi*Q; d=hi*Q*V**p; yy=xx-d
        jac=hi**2*Q*p*V**(p-1)
        h=hyp2f1(-s,-s,1,(yy/xx)**2)
        fac=C*(2*np.pi)**2*xx*yy*xx**(2*s)/(xx+yy)**(1+2*s)*h
        val=np.sum(W*jac*fac*d**(1-2*s))/hi**2
        A[np.ix_(ids,ids)]+=val*np.array([[1,-1],[-1,1]])
        for j in range(i):
            c,hj=r[j],r[j+1]-r[j]
            if j==i-1:
                xx=np.r_[a+hi*Q,a+hi*Q*V]; yy=np.r_[a-hj*Q*V,a-hj*Q]
                X=np.r_[Q,Q*V]; Y=np.r_[1-Q*V,1-Q]
                weights=np.tile(W*hi*hj*Q,2)
            else:
                X,Y=Q,V; xx=a+hi*X; yy=c+hj*Y; weights=W*hi*hj
            d=xx-yy
            h=hyp2f1(-s,-s,1,(yy/xx)**2)
            fac=C*(2*np.pi)**2*xx*yy*xx**(2*s)/(xx+yy)**(1+2*s)*h*d**(-1-2*s)
            if j==i-1:
                idx=[j,i,i+1]; D=np.column_stack([Y-1,1-X-Y,X])
            else:
                idx=[j,j+1,i,i+1]; D=np.column_stack([Y-1,-Y,1-X,X])
            A[np.ix_(idx,idx)]+=D.T@((weights*fac)[:,None]*D)
    return r,M[:-1,:-1],A[:-1,:-1],b[:-1]

def solve(n,s,times):
    r,M,A,b=assemble(n,s)
    dt=times[1]-times[0]; F=cho_factor(M+dt*A); u=np.zeros(n); U=[np.r_[u,0]]
    for t in times[1:]:
        u=cho_solve(F,M@u+dt*b); U.append(np.r_[u,0])
    steady=np.r_[np.linalg.solve(A,b),0]; exact=(1-r*r)**s/(4**s*gamma(1+s)**2)
    e=steady[:-1]-exact[:-1]; rel=np.sqrt(e@M@e/(exact[:-1]@M@exact[:-1]))
    return r,np.array(U),steady,exact,rel

if __name__=='__main__':
    times=np.linspace(0,3,121)
    for s in [.2,.4,.6,.8,1.]:
        r,U,steady,exact,rel=solve(48,s,times)
        print(s,rel,steady[0],exact[0],U[-1,0],flush=True)
