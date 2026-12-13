import mpmath as mp, sys
mp.mp.dps=60
def run(n):
    nu=mp.mpf(n)/2-1; m=n-1
    cross=lambda x: mp.besselj(nu+1,x)*mp.besseli(nu,x)+mp.besselj(nu,x)*mp.besseli(nu+1,x)
    # bracket between j_{nu,1} and j_{nu+1,1}
    lo=mp.besseljzero(nu,1) if nu>=0 else mp.pi/2
    if n==1: lo=mp.pi/2
    hi=mp.besseljzero(nu+1,1)
    k=mp.findroot(cross,(lo+mp.mpf('1e-30'),hi-mp.mpf('1e-30')),solver='anderson')
    Ik=mp.besseli(nu,k); Jk=mp.besselj(nu,k)
    u=lambda r: (k/r)**nu*(mp.besseli(nu,r)/Ik-mp.besselj(nu,r)/Jk)/2
    # derivatives via Bessel identities: d/dr[r^-nu Z_nu] = r^-nu Z_{nu+1} (I) and -r^-nu J_{nu+1}
    def ders(r):
        a=k**nu/2
        # u = a*(r^-nu I_nu/Ik - r^-nu J_nu/Jk)
        # u' = a*(r^-nu I_{nu+1}/Ik + r^-nu J_{nu+1}/Jk)
        up=a*r**(-nu)*(mp.besseli(nu+1,r)/Ik+mp.besselj(nu+1,r)/Jk)
        # Delta u = a*(r^-nu I_nu/Ik + r^-nu J_nu/Jk)
        Lu=a*r**(-nu)*(mp.besseli(nu,r)/Ik+mp.besselj(nu,r)/Jk)
        Lup=a*r**(-nu)*(mp.besseli(nu+1,r)/Ik-mp.besselj(nu+1,r)/Jk)
        # p'=-u'' = -(Lu - m u'/r)
        upp=Lu-m*up/r
        return u(r),-up,-upp,Lup
    def quantities(r):
        U,p,pp,Lup=ders(r)
        s=U/p; A=-pp/p; C=-1/r; D=Lup/p
        Z=A-2*C+s*D; Y=(A-C)**2+D; y=Y/Z
        return s,A,y
    def AmY(r):
        s,A,y=quantities(r); return A-y
    def g(r):
        s,A,y=quantities(r)
        eps=mp.mpf('1e-8'); logf=-mp.quad(AmY,[r,(r+k)/2,k-eps],method='gauss-legendre')+AmY(k-eps)*eps
        return mp.e**logf*(1-s*y)/(1-s*A)
    out=[]
    for frac in ['0.001','0.05','0.2','0.5','0.8','0.95','0.999']:
        r=k*mp.mpf(frac); out.append((frac,mp.nstr(g(r),12)))
    print(n,mp.nstr(k,15),out,flush=True)
for n in [int(a) for a in sys.argv[1:]]: run(n)
