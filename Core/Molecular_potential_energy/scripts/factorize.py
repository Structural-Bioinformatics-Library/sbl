import sympy
from sympy import Symbol

 
def isleave(a):
    return a.args==()

def isprofondeur1(a):
    l=a.args
    rep=True
    if(isleave(a)):
        return False
    for b in l:
        if not(isleave(b)):
            rep=False
    return rep

def profondeur(a):
    if(isleave(a)):
        return 0
    else:
        prof = 0
        for b in a.args:
            prof = max(prof,profondeur(b))
        return prof + 1
    
def listesousarbre(a,k):
    prof = profondeur(a)
    if prof == k:
        return [a]
    if prof < k:
        return []
    if prof > k:
        l = []
        for b in a.args:
            l=l+listesousarbre(b,k)
        return l

def listesousarbre1(a):
    if isprofondeur1(a):
        l=[a]
    else:
        l=[]
        for b in a.args:
            l=l+listesousarbre1(b)
    return l

def replaceSousArbre(expr,sousexpr,symb):
    if isleave(expr):
        return expr
    else:
        if expr == sousexpr:
            return symb
        else:
            l=[]
            for b in expr.args:
                l.append(replaceSousArbre(b,sousexpr,symb))
                #print (expr.func)
            expr1=expr.func(*tuple(l))
            #print(expr1)
            #print(expr)
            return expr1
            #expr.args=tuple(l)
    return expr
   

def factorizeMultipleExpression(H,hautmin):
    symbollist = []   
    exprlist = []
    numsym = 0 
    hautmax=max([profondeur(h) for h in H])
    for k in range(hautmax,hautmin,-1):
        print(k)
        L = []
        for h in H:
            L = L + listesousarbre(h,k)
        for e in exprlist:
            #print(e)
            L = L + listesousarbre(e,k)
        S = set([x for x in L if L.count(x) > 1])
        oldnumsym = numsym
        for x in S:
            symbollist.append(sympy.Symbol('inter'+str(numsym)))
            #print(x)
            exprlist.append(x)
            numsym=numsym+1
            for i in range(len(H)):
                #print(i)
                H[i]=replaceSousArbre(H[i],x,symbollist[-1])
            for i in range(oldnumsym):
                exprlist[i] = replaceSousArbre(exprlist[i],x,symbollist[-1])
    return [H,exprlist,symbollist]
