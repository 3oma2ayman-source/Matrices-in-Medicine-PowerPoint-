# Minimal QR encoder: byte mode, version 3, ECC level M (single block)
def gf_tables():
    exp=[0]*512; log=[0]*256; x=1
    for i in range(255):
        exp[i]=x; log[x]=i; x<<=1
        if x&0x100: x^=0x11d
    for i in range(255,512): exp[i]=exp[i-255]
    return exp,log
EXP,LOG=gf_tables()
def mul(a,b): return 0 if a==0 or b==0 else EXP[LOG[a]+LOG[b]]
def rs_gen(n):
    g=[1]
    for i in range(n):
        ng=[0]*(len(g)+1)
        for j,c in enumerate(g):
            ng[j]^=c; ng[j+1]^=mul(c,EXP[i])
        g=ng
    return g
def rs_ec(data,n):
    g=rs_gen(n); res=[0]*n
    for d in data:
        f=d^res[0]; res=res[1:]+[0]
        for i in range(n): res[i]^=mul(g[i+1],f)
    return res

def make(text):
    V=3; N=17+4*V; DATA=44; ECN=26
    b=text.encode(); assert len(b)<=42
    bits=[]
    def put(v,n): bits.extend((v>>(n-1-i))&1 for i in range(n))
    put(0b0100,4); put(len(b),8)
    for c in b: put(c,8)
    put(0,min(4,DATA*8-len(bits)))
    while len(bits)%8: bits.append(0)
    cw=[int(''.join(map(str,bits[i:i+8])),2) for i in range(0,len(bits),8)]
    pad=[0xEC,0x11]; i=0
    while len(cw)<DATA: cw.append(pad[i%2]); i+=1
    cw+=rs_ec(cw,ECN)
    allbits=[]
    for c in cw: allbits.extend((c>>(7-i))&1 for i in range(8))
    allbits+= [0]*7  # remainder bits for v3
    M=[[None]*N for _ in range(N)]; F=[[False]*N for _ in range(N)]
    def setf(r,c,v): M[r][c]=v; F[r][c]=True
    def finder(r0,c0):
        for dr in range(-1,8):
            for dc in range(-1,8):
                r,c=r0+dr,c0+dc
                if 0<=r<N and 0<=c<N:
                    on=(0<=dr<=6 and 0<=dc<=6 and (dr in(0,6) or dc in(0,6) or (2<=dr<=4 and 2<=dc<=4)))
                    setf(r,c,1 if on else 0)
    finder(0,0); finder(0,N-7); finder(N-7,0)
    for i in range(8,N-8): setf(6,i,1-i%2); setf(i,6,1-i%2)
    # alignment pattern at (22,22) for v3
    for dr in range(-2,3):
        for dc in range(-2,3):
            setf(22+dr,22+dc,1 if max(abs(dr),abs(dc))!=1 else 0)
    setf(N-8,8,1)  # dark module
    for i in range(9):
        if not F[8][i]: setf(8,i,0)
        if not F[i][8]: setf(i,8,0)
    for i in range(8):
        if not F[8][N-1-i]: setf(8,N-1-i,0)
        if not F[N-1-i][8]: setf(N-1-i,8,0)
    # place data
    def place(mask):
        G=[row[:] for row in M]; idx=0; up=True; c=N-1
        while c>0:
            if c==6: c-=1
            rng=range(N-1,-1,-1) if up else range(N)
            for r in rng:
                for cc in (c,c-1):
                    if not F[r][cc]:
                        v=allbits[idx]; idx+=1
                        if mask(r,cc): v^=1
                        G[r][cc]=v
            up=not up; c-=2
        return G
    masks=[lambda r,c:(r+c)%2==0,lambda r,c:r%2==0,lambda r,c:c%3==0,lambda r,c:(r+c)%3==0,
           lambda r,c:(r//2+c//3)%2==0,lambda r,c:(r*c)%2+(r*c)%3==0,
           lambda r,c:((r*c)%2+(r*c)%3)%2==0,lambda r,c:((r+c)%2+(r*c)%3)%2==0]
    def fmt(mi):
        d=(0b00<<3)|mi  # ECC M = 00
        r=d<<10
        for i in range(14,9,-1):
            if r>>i&1: r^=0x537<<(i-10)
        return ((d<<10)|r)^0x5412
    def apply_fmt(G,mi):
        f=fmt(mi)
        bit=lambda i:(f>>i)&1
        for i in range(6): G[i][8]=bit(i)
        G[7][8]=bit(6); G[8][8]=bit(7); G[8][7]=bit(8)
        for i in range(9,15): G[8][14-i]=bit(i)
        for i in range(8): G[8][N-1-i]=bit(i)
        for i in range(8,15): G[N-15+i][8]=bit(i)
        G[N-8][8]=1
    def penalty(G):
        p=0
        for g in (G,[list(x) for x in zip(*G)]):
            for row in g:
                run=1
                for i in range(1,N):
                    if row[i]==row[i-1]: run+=1
                    else:
                        if run>=5: p+=run-2
                        run=1
                if run>=5: p+=run-2
        for r in range(N-1):
            for c in range(N-1):
                if G[r][c]==G[r+1][c]==G[r][c+1]==G[r+1][c+1]: p+=3
        pat=[1,0,1,1,1,0,1,0,0,0,0]; pat2=pat[::-1]
        for g in (G,[list(x) for x in zip(*G)]):
            for row in g:
                for i in range(N-10):
                    s=row[i:i+11]
                    if s==pat or s==pat2: p+=40
        dark=sum(map(sum,G)); k=abs(dark*100//(N*N)-50)//5; p+=k*10
        return p
    best=None
    for mi,mk in enumerate(masks):
        G=place(mk); apply_fmt(G,mi); s=penalty(G)
        if best is None or s<best[0]: best=(s,G,mi)
    return best[1]

def svg(G,quiet=4,scale=1):
    N=len(G); T=N+2*quiet
    d=''.join(f'M{c+quiet} {r+quiet}h1v1h-1z' for r in range(N) for c in range(N) if G[r][c])
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {T} {T}" shape-rendering="crispEdges" role="img" aria-label="QR code linking to the website"><rect width="{T}" height="{T}" fill="#fff"/><path d="{d}" fill="#0b1736"/></svg>'
if __name__=="__main__":
    import sys
    G=make("https://matrices-in-medicine.vercel.app")
    open('qr.svg','w').write(svg(G))
    # PNG for verification
    from PIL import Image
    N=len(G); s=12; q=4
    im=Image.new('L',((N+2*q)*s,)*2,255)
    for r in range(N):
        for c in range(N):
            if G[r][c]:
                for y in range(s):
                    for x in range(s): im.putpixel(((c+q)*s+x,(r+q)*s+y),0)
    im.save('qr_test.png'); print('ok',N)
