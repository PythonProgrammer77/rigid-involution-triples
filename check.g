# Second computation for the selected product classes in certificate.txt.
# Uses GAP's binary class multiplication routine twice in place of the
# Fourier transform in certify.g. Checks every SMALL and PAIR entry too.
LoadPackage("ctbllib");;
need:=function(ok) if not ok then Error("check failed"); fi; end;;
coeff:=ClassMultiplicationCoefficient;;
mass:=function(h,f,L,w)
 local src,a,b,c,d,j,n,sz,C,k,entry;
 src:=List(Concatenation(L,[w]),x->Positions(f,x));
 if [] in src then return 0;fi;
 a:=src[1];b:=src[2];d:=Last(src);sz:=SizesConjugacyClasses(h);
 entry:=function(t) return Sum(a,x->Sum(b,y->coeff(h,x,y,t)));end;
 if Length(L)=2 then return Sum(d,t->sz[t]*entry(t))/Size(h);fi;
 c:=src[3];n:=0;
 for j in [1..Length(sz)] do
   k:=entry(j);
   if k>0 then n:=n+k*Sum(d,t->sz[t]*Sum(c,z->coeff(h,j,z,t)));fi;
 od;
 return n/Size(h);
end;;
tr:=[0,0,0];;
dual:=function(t,H)
 local labels,sz,idx,inv,n,v,r,o,k,h,u,L,x,y,z,tt,w,key,m,fc,s,f,pos,c,a,
       alt,p,q,b,excess,raw,total,code,row,txt,sig,tag;
 labels:=ClassNames(t);sz:=SizesConjugacyClasses(t);
 idx:=[1..Length(sz)];o:=OrdersClassRepresentatives(t);
 inv:=Filtered(idx,i->o[i]=2);
 for x in inv do for y in inv do for z in inv do if x<=y and y<=z then
   L:=[x,y,z];sig:=Concatenation(labels{L});
   row:=Filtered(H,e->e[1]=sig);
   need(Length(row)=1);row:=row[1];
   if row[2]="SMALL" then
     need(Product(sz{L})<Size(t));tr[1]:=tr[1]+1;
   elif row[2]="MANY" then
     w:=Position(labels,row[3]);
     raw:=mass(t,idx,L,w);excess:=0;
     for m in Maxes(t) do
       h:=CharacterTable(m);
       if o[w] in OrdersClassRepresentatives(h) then
         f:=GetFusionMap(h,t);need(f<>fail);
         excess:=excess+mass(h,f,L,w);
       fi;
     od;
     need(raw-excess>1 and String(raw)=row[4] and String(excess)=row[6]
          and String(raw-excess)=row[8]);
     tr[2]:=tr[2]+1;
   else
     need(row[2]="PAIR");
     if x=y then a:=x;c:=z;else need(y=z);a:=y;c:=x;fi;
     for r in Filtered(idx,e->o[e]=4 and PowerMap(t,2)[e]=c) do
       for w in idx do
         raw:=mass(t,idx,[a,r],w);
         if raw>=1 then
           alt:=false;
           for m in Maxes(t) do
             h:=CharacterTable(m);f:=GetFusionMap(h,t);need(f<>fail);
             s:=mass(h,f,[a,r],w);
             if s>0 then
               # Only use the product-class multiplicity.
               k:=Sum(SizesConjugacyClasses(h){Positions(f,w)})*Size(t)/(sz[w]*Size(h));
               need(IsInt(k) and k>0 and raw-s/k>=0);
               if raw-s/k<1 then alt:=true;break;fi;
             fi;
           od;
           need(alt);
         fi;
       od;
     od;
     tr[3]:=tr[3]+1;
   fi;
 fi;od;od;od;
end;;
lines:=Filtered(List(SplitString(StringFile("certificate.txt"),"\n"),
                    a->Filtered(SplitString(a," \r\t"),b->Length(b)>0)),a->Length(a)>=2);;
start:=PositionsProperty(lines,a->a[2]="maxes");;
need(Length(start)=26 and Length(Set(List(start,i->Size(CharacterTable(lines[i][1])))))=26);
Add(start,Length(lines)+1);
for j in [1..26] do
 name:=lines[start[j]][1];;
 dual(CharacterTable(name),lines{[start[j]+1..start[j+1]-1]});
 Print(name," checked\n");
od;
need(tr=[6,103,8]);Print("PASS ",tr,"\n");QUIT_GAP(0);
