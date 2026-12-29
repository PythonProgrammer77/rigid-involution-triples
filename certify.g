# No rigid involution triple in a sporadic simple group.
# Run with gap -q -b -T certify.g. Requires CTblLib. Check for PASS at the end.
if LoadPackage("ctbllib") <> true then Error("need CTblLib"); fi;
SizeScreen([228,40]);;
Print("GAP ",GAPInfo.Version," CTblLib ",PackageInfo("ctbllib")[1].Version,"\n");
groups:=["M11","M12","M22","M23","M24","J1","J2","J3","J4","Co1","Co2","Co3",
         "Fi22","Fi23","Fi24'","HS","McL","He","Ru","Suz","O'N","HN","Ly","Th","B","M"];;
nm:=[5,11,8,7,9,7,9,9,13,22,11,14,14,14,25,12,12,11,15,17,13,14,9,16,30,46];;
res:=[0,0,0];;
check:=function(b) if not b then Error("verification failed"); fi; end;;
# Store the central character of each intersection U cap X_i.
prepare:=function(t,u,f)
 local i,h,p,s,d,l,ct,cols,ir,ord,fix,ii;
 s:=SizesConjugacyClasses(u);
 ir:=Irr(u);
 ir:=Concatenation([TrivialCharacter(u)],Filtered(ir,c->c<>TrivialCharacter(u)));
 check(Length(ir)=Length(s));
 d:=List(ir,a->a[1]);
 ct:=SizesCentralizers(t);
 ord:=OrdersClassRepresentatives(t);
 cols:=[1..Length(ct)];
 ii:=Filtered(cols,i->ord[i] in [2,4]);
 check(Length(f)=Length(s) and ord{f}=OrdersClassRepresentatives(u));
 p:=[]; fix:=List(cols,i->0);
 for i in ii do p[i]:=List(ir,a->0); od;
 for i in [1..Length(s)] do
   h:=f[i];
   check(ct[h] mod SizesCentralizers(u)[i]=0);
   fix[h]:=fix[h]+s[i]*ct[h]/Size(u);
   if h in ii then p[h]:=p[h]+List(ir,a->a[i]*s[i]/a[1]); fi;
 od;
 check(ForAll(fix,IsInt));
 return rec(s:=s,d:=d,p:=p,ir:=ir,f:=f,n:=Size(u),fix:=fix,id:=Identifier(u));
end;;
# Normalized tuple counts, by product class in G.
counts:=function(u,L)
 local a,r,i,j,out,b;
 a:=List([1..Length(u.d)],j->u.d[j]*Product(L,h->u.p[h][j]));
 r:=List(u.d,j->0);
 if a[1]>0 then
   for j in [1..Length(a)] do
     if a[j]<>0 then r:=r+a[j]*ComplexConjugate(ValuesOfClassFunction(u.ir[j])); fi;
   od;
 fi;
 out:=List(u.fix,j->0);
 for i in [1..Length(r)] do
   b:=r[i]*u.s[i]/u.n;
   check(IsInt(b) and b>=0);
   out[u.f[i]]:=out[u.f[i]]+b/u.n;
 od;
 check(Sum(out)=a[1]/u.n);
 return out;
end;;
# A rigid profile A,A,C would give a generating pair with first entry in A
# and second entry in a class R of square roots of C.
rootsTest:=function(t,g,H,L)
 local a,c,r,rc,sz,o,v,i,u,s,b,m,h,tag,covered,roots;
 if L[1]=L[2] then a:=L[1];c:=L[3];
 else check(L[2]=L[3]);a:=L[3];c:=L[1]; fi;
 o:=OrdersClassRepresentatives(t);
 sz:=SizesConjugacyClasses(t);
 roots:=Filtered([1..Length(o)],i->o[i]=4 and PowerMap(t,2)[i]=c);
 Print(" roots ",ClassNames(t){roots},"\n");
 for r in roots do
   v:=counts(g,[a,r]);
   Print("  ",ClassNames(t)[r]," total ",sz[a]*sz[r]/Size(t)," max ",Maximum(v),"\n");
   for i in Filtered([1..Length(v)],j->v[j]>=1) do
     covered:=false;
     for u in H do
       m:=Minimum(u.fix{[a,r,i]});
       if m>0 then
         s:=counts(u,[a,r])[i];
         b:=v[i]-s/m;
         check(b>=0);
         if b<1 then
           Print("   ",ClassNames(t)[i]," ",u.id," ",v[i]," - ",s," / ",m," = ",b,"\n");
           covered:=true;
           break;
         fi;
       fi;
     od;
     check(covered);
   od;
 od;
end;;
verifyGroup:=function(name,nmax)
 local t,o,sz,idx,inv,g,H,u,f,skip,ma,x,y,z,L,r,p,w,i,k,j,T,S,b,val;
 t:=CharacterTable(name);
 o:=OrdersClassRepresentatives(t);
 sz:=SizesConjugacyClasses(t);
 idx:=[1..Length(sz)];
 inv:=Filtered(idx,i->o[i]=2);
 g:=prepare(t,t,idx);
 H:=[];skip:=[];
 ma:=Maxes(t);
 check(Length(ma)=nmax);
 Print(name," maxes ",Length(ma),"\n");
 for k in ma do
   u:=CharacterTable(k);
   f:=GetFusionMap(u,t);
   if name="B" and k="(2^2xF4(2)):2" then
     Add(skip,Size(u));
   else
     check(f<>fail);Add(H,prepare(t,u,f));
   fi;
 od;
 for x in inv do for y in inv do for z in inv do
   if x<=y and y<=z then
     L:=[x,y,z];T:=Product(sz{L});
     Print(" ",Concatenation(ClassNames(t){L})," ");
     if T<Size(t) then
       Print("SMALL ",T," < ",Size(t),"\n");
       res[1]:=res[1]+1;
     else
       r:=counts(g,L);
       S:=List(idx,i->0);
       for u in H do S:=S+counts(u,L); od;
       # For every uncomputed fusion we discard ALL product orders
       # that could occur in that subgroup.
       w:=Filtered(idx,i->ForAll(skip,h->h mod o[i]<>0));
       p:=Maximum((r-S){w});
       if p>1 then
         i:=First(w,j->r[j]-S[j]=p);
         Print("MANY ",ClassNames(t)[i]," ",r[i]," - ",S[i]," = ",p,"\n");
         res[2]:=res[2]+1;
       else
         Print("PAIR");
         rootsTest(t,g,H,L);
         res[3]:=res[3]+1;
       fi;
     fi;
   fi;
 od;od;od;
end;;
for i in [1..Length(groups)] do verifyGroup(groups[i],nm[i]);od;
check(res=[6,103,8]);
Print("PASS 26 groups, ",Sum(res)," profiles. SMALL, MANY, PAIR = ",res,"\n");
QUIT_GAP(0);
