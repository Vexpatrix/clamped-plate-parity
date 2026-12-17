"""Numerical ellipse comparison for Section 2. Independent of the interval proof."""
import os
for var in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[var] = '1'
import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_jacobi, roots_jacobi, roots_legendre


def jacobi(n, alpha, x):
    def value(order):
        if n < order:
            return np.zeros_like(x)
        factor = np.prod([(n+2*alpha+i)/2 for i in range(1,order+1)])
        return factor * eval_jacobi(n-order, alpha+order, alpha+order, x)
    return (value(0), value(1), value(2))


def matrices(nx,ny,px,py):
    # Disk coordinates y=s*sqrt(h), h=1-x^2. Each column has (h-y^2)^2 as a factor.
    x,wx = roots_jacobi(2*(nx+ny)+10,0.5,0.5)
    s,ws = roots_legendre(2*ny+8)
    x=x[:,None]
    h=1-x*x
    w=np.sqrt(wx[:,None]*ws)
    columns=[]
    for j in range(ny):
        m=j+2+0.5*py
        t,dt,ddt=jacobi(2*j+py,4,s)
        r=(1-s*s)**2*t
        dr=(1-s*s)**2*dt-4*s*(1-s*s)*t
        ddr=(1-s*s)**2*ddt-8*s*(1-s*s)*dt+(12*s*s-4)*t
        for i in range(nx):
            p,dp,ddp=jacobi(2*i+px,2*m+0.5,x)
            a=h**m*p
            da=h**m*dp-2*m*x*h**(m-1)*p
            dda=h**m*ddp-4*m*x*h**(m-1)*dp+2*m*h**(m-2)*(2*(m-1)*x*x-h)*p
            # x derivatives hold physical y fixed, so ds/dx = sx/h.
            u=a*r
            xx=dda*r+(2*da*x/h+a*(1+2*x*x)/h**2)*s*dr+a*(s*x/h)**2*ddr
            yy=a*ddr/h
            columns.append([z.ravel()/np.linalg.norm(w*u) for z in (w*u,w*xx,w*yy)])
    v,xx,yy=np.array(columns).transpose(1,2,0)
    mass=v.T@v
    assert np.max(abs(mass-np.eye(nx*ny)))<1e-11
    gx,gy=-v.T@xx,-v.T@yy
    cross=xx.T@yy
    return mass,(gx+gx.T)/2,(gy+gy.T)/2,xx.T@xx,cross+cross.T,yy.T@yy


def sweep(nx,ny,grid):
    results=[]
    for px,py in ((0,0),(1,0),(0,1),(1,1)):
        mass,gx,gy,xx,xy,yy=matrices(nx,ny,px,py)
        rows=[]
        for a in grid:
            b=a**-2
            g=b*gx+gy
            k=b*b*xx+b*xy+yy
            # Scale the generalized pencils by the bending energy of each basis vector.
            scale=np.sqrt(np.diag(k))
            weight=np.outer(scale,scale)
            last=nx*ny-1
            rows.append([1/eigh(r/weight,l/weight,eigvals_only=True,subset_by_index=(last,last))[0]
                         for l,r in ((k,g),(k-9*g,mass))])
        results.append(np.array(rows))
    return np.array(results)


if __name__=='__main__':
    grid=np.arange(24,65,dtype=float)/8
    previous=None
    for nx,ny in [(10,4),(16,6),(22,8)]:
        vals=sweep(nx,ny,grid)
        gap=vals[1]-vals[0]
        assert np.isfinite(vals).all() and (vals[1:] > vals[0]).all()
        print('nx,ny',nx,ny,'EE at 3',vals[0,0],'EE at 8',vals[0,-1])
        print('min signed gaps (buckling, compression)',gap.min(axis=0),'at',grid[gap.argmin(axis=0)])
        print('min gap to either odd-in-Y sector',(vals[2:]-vals[0]).min(axis=(0,1)))
        if previous is not None:
            print('max absolute change in gap',abs(gap-previous).max(axis=0))
        previous=gap
    assert (grid[gap.argmin(axis=0)]==8).all()
    assert np.allclose(gap.min(axis=0),[0.10294,0.81053],atol=5e-6,rtol=0)
    print('a,EE_b,OE_b,gap_b,EE_v,OE_v,gap_v,EO_b,OO_b,EO_v,OO_v')
    for a,e,o,eo,oo in zip(grid,*vals):
        print(','.join(f'{v:.12g}' for v in (a,e[0],o[0],o[0]-e[0],e[1],o[1],o[1]-e[1],eo[0],oo[0],eo[1],oo[1])))
