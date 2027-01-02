"""Small exact binary extension field GF(2^m) for m=1,2,3,4 (Conway/lexicographic polynomial)."""
class GF2m:
    def __init__(self,m=1):
        self.m=m; self.q=1<<m
        # primitive polynomial representations: choose irreducible poly bits
        if m==1: self.mod=0b10      # x (not used)
        elif m==2: self.mod=0b111   # x^2+x+1
        elif m==3: self.mod=0b1011  # x^3+x+1
        elif m==4: self.mod=0b10011 # x^4+x+1
        else: raise ValueError
    def add(self,a,b): return a^b
    def sub(self,a,b): return a^b
    def neg(self,a): return a
    def zero(self): return 0
    def one(self): return 1
    def mul(self,a,b):
        res=0; x=a; y=b
        while y:
            if y&1: res^=x
            y>>=1; x<<=1
            if x & (1<<self.m): x^=self.mod
        return res & (self.q-1)
    def inv(self,a):
        if a==0: raise ZeroDivisionError
        for b in range(1,self.q):
            if self.mul(a,b)==1: return b
        raise ZeroDivisionError
    def elements(self): return range(self.q)
    def name(self,x):
        if self.m==1: return str(x)
        # represent as polynomial in alpha with alpha=x
        return '0' if x==0 else ('+'.join(('1' if i==0 else ('a' if i==1 else 'a^%d'%i)) for i in range(self.m) if (x>>i)&1))

if __name__=='__main__':
    F=GF2m(2)
    print([F.mul(a,b) for a in range(4) for b in range(4)][:16])
