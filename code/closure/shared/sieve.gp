\\ Jacobian arithmetic over F_q for y^2 = f(x), deg f = 5 monic (general Cantor).
qred(f,D)={
  my(u=D[1],v=D[2]);
  while(poldegree(u)>2, u=(f-v^2)/u; u=u/pollead(u); v=(-v)%u);
  [u/pollead(u), v%u];
}
qadd(f,D1,D2)={
  my(u1=D1[1],v1=D1[2],u2=D2[1],v2=D2[2],g1,g2,c,d0,e1,e2,d,c1,c2,s1,s2,s3,u,v);
  g1=gcdext(u1,u2); e1=g1[1]; e2=g1[2]; d0=g1[3];
  c=pollead(d0); d0/=c; e1/=c; e2/=c;
  g2=gcdext(d0,v1+v2); c1=g2[1]; c2=g2[2]; d=g2[3];
  if(d==0, d=d0; c1=1; c2=0, c=pollead(d); d/=c; c1/=c; c2/=c);
  s1=c1*e1; s2=c1*e2; s3=c2;
  u=(u1*u2)/d^2;
  v=((s1*u1*v2+s2*u2*v1+s3*(v1*v2+f))/d)%u;
  qred(f,[u,v]);
}
qneg(D)=[D[1],-D[2]];
qmulD(f,D,n)={
  my(R=[Mod(1,QQ)*x^0,Mod(0,QQ)*x^0],B=D);
  if(n<0, B=qneg(D); n=-n);
  while(n, if(n%2, R=qadd(f,R,B)); n\=2; if(n, B=qadd(f,B,B)));
  R;
}
isid(D)=poldegree(D[1])==0;
qorder(f,D,N)={
  my(o=N, F=factor(N)[,1]);
  for(i=1,#F, my(l=F[i]); while(o%l==0 && isid(qmulD(f,D,o/l)), o/=l));
  o;
}
dkey(D)=Str([lift(D[1]),lift(D[2])]);
\\ sieve data at q: returns [N, o, list of [k,t]] where P-inf = k*D0 + J2[t] for P in C(F_q) (restricted to R if #R>0)
sievedata(q,Wv,w0,y0,R)={
  QQ=q;
  my(f=prod(i=1,5,x-Wv[i])*Mod(1,q), id=[Mod(1,q)*x^0,Mod(0,q)*x^0], D0, N, o, M=Map(), Dk, T, J2, Pts=List(), L=List(), fa, y, E, kk);
  D0=[x-Mod(w0,q), Mod(y0,q)*x^0];
  N=subst(hyperellcharpoly(f),x,1);
  if(!isid(qmulD(f,D0,N)), error("order check failed"));
  o=qorder(f,D0,N);
  Dk=id; for(k=0,o-1, mapput(M,dkey(Dk),k); Dk=qadd(f,Dk,D0));
  if(!isid(Dk), error("cycle check failed"));
  T=vector(5,i,[x-Mod(Wv[i],q), Mod(0,q)*x^0]);
  J2=List([id]); for(i=1,5,listput(J2,T[i])); for(i=1,5,for(j=i+1,5,listput(J2,qadd(f,T[i],T[j]))));
  if(#R==0, listput(Pts,id));
  for(a=0,q-1, fa=subst(f,x,Mod(a,q));
    if(fa==0, if(#R==0, listput(Pts,[x-Mod(a,q),Mod(0,q)*x^0])),
      if(issquare(fa,&y), foreach([y,-y],yy, if(#R==0 || setsearch(R,[a,lift(yy)]), listput(Pts,[x-Mod(a,q),yy*x^0]))))));
  foreach(Pts,P, for(t=1,16, E=qadd(f,P,J2[t]); if(mapisdefined(M,dkey(E),&kk), listput(L,[kk,t]))));
  [N,o,Vec(L)];
}
\\ allowed (k,t) with k*D0 + J2[t] = P - inf for P in C(F_q) (deg u <= 1); returns list of [k,t,xP,yP]
allowed(f,D0,J2,o)={
  my(L=List(),Dk=[Mod(1,QQ)*x^0,Mod(0,QQ)*x^0],E);
  for(k=0,o-1,
    for(t=1,#J2,
      E=qadd(f,Dk,J2[t]);
      if(poldegree(E[1])<=1,
        if(poldegree(E[1])==0, listput(L,[k,t,-1,-1]),
           listput(L,[k,t,lift(-polcoef(E[1],0)),lift(polcoef(E[2],0))]))));
    Dk=qadd(f,Dk,D0));
  Vec(L);
}
