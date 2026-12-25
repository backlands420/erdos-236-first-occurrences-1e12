import sympy,sys
bad=0
for l in open(sys.argv[1]):
    n,f=map(int,l.split())
    c=sum(1 for k in range(1,n.bit_length()) if sympy.isprime(n-2**k))
    if c!=f: bad+=1; print("MISMATCH",n,f,c)
print("checked; mismatches:",bad)
