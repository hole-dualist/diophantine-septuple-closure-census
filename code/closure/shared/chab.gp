\\ Genus-2 Chabauty for y^2 = f(x), f monic quintic over Z, rank J(Q)=1, good odd prime p.
\\ Divisors in Mumford form [u,v], u monic, deg u<=2, v^2 = f mod u; coefficients t_PADIC.
qinv(a,u)={ \\ inverse of a in K[x]/(u), deg u in {1,2}
  my(d=poldegree(u)); a=a%u;
  if(d==1, return(1/subst(a,'x,-polcoef(u,0))));
  my(c1=polcoef(u,1),c0=polcoef(u,0),A=polcoef(a,0),B=polcoef(a,1),N);
  N=A^2-A*B*c1+B^2*c0;
  ((A-B*c1)-B*'x)/N;
}
qmul(a,b,u)=(a*b)%u;
cred(f,D)={
  my(u=D[1],v=D[2]);
  while(poldegree(u)>2,
    u=(f-v^2)\u; u=u/pollead(u); v=(-v)%u);
  [u,v%u];
}
cadd(f,D1,D2)={
  my(u1=D1[1],v1=D1[2],u2=D2[1],v2=D2[2],u,v,k);
  if(poldegree(u1)==0, return(D2)); if(poldegree(u2)==0, return(D1));
  \\ assume gcd(u1,u2)=1 generically
  k=qmul((v1-v2)%u1, qinv(u2,u1), u1);
  u=u1*u2; v=(v2+u2*k)%u;
  cred(f,[u,v]);
}
cdbl(f,D)={
  my(u1=D[1],v1=D[2],k,u,v);
  if(poldegree(u1)==0, return(D));
  \\ v = v1 + u1*k, need v^2 = f mod u1^2: k = (f-v1^2)/u1 * (2v1)^-1 mod u1
  k=qmul(((f-v1^2)\u1)%u1, qinv(2*v1,u1), u1);
  u=u1^2; v=(v1+u1*k)%u;
  cred(f,[u,v]);
}
cmul(f,D,n)={
  my(R=[1,0],B=D,first=1);
  if(n<0, D=[D[1],-D[2]]; n=-n; B=D);
  while(n,
    if(n%2, if(first, R=B; first=0, R=cadd(f,R,B)));
    n\=2; if(n, B=cdbl(f,B)));
  R;
}
\\ series at infinity: t = x^2/y, s=1/x, t^2 = s/prod(1-W_i s)
tinyser(W,K)={
  my(g=s/prod(i=1,#W,1-W[i]*s)+O(s^(K+2)), sr=serreverse(g), sp, w0, w1);
  sr=subst(sr,s,tau); sp=deriv(sr,tau);
  w0=-2*tau*sp; w1=-2*tau*sp/sr;   \\ omega_i = w_i(t^2) dt
  w0=subst(w0,tau,t^2); w1=subst(w1,tau,t^2);
  [intformal(w0,t), intformal(w1,t)];  \\ I0(t), I1(t) power series in t
}
evser(S,T,u,K)={ \\ evaluate power series S (in t) at T in K[x]/(u), Horner, return trace
  my(r=0, c);
  forstep(k=K,0,-1, r=(r*T + polcoef(S,k,t))%u);
  if(poldegree(u)==1, subst(r,'x,-polcoef(u,0)), polcoef(r,0)*2 - polcoef(r,1)*polcoef(u,1));
}
\\ L(D) = sum over points of D (in J^1) of (I0,I1)
logsum(D,IS,K)={
  my(u=D[1],v=D[2],T);
  T=qmul('x^2, qinv(v,u), u);
  [evser(IS[1],T,u,K), evser(IS[2],T,u,K)];
}
\\ log of D in J^1 (all cases): near infinity, or R1,R2 in conjugate discs of an affine non-Weierstrass point
logD(f,D,IS,K)={
  my(u=D[1],v=D[2],a,fa,s,H0,H1,ph0,ph1,T);
  if(poldegree(u)==0, return([0,0]));
  if(poldegree(u)==2 && vecmin([valuation(polcoef(u,i),P)|i<-[0,1]])<0, return(logsum(D,IS,K)));
  if(poldegree(u)!=2, error("logD: degree-1 u not in kernel"));
  a=lift(Mod(truncate(-polcoef(u,1)/2),P));
  if(valuation(subst(u,x,a+O(P^NP)),P)<1, error("logD: u not square mod p"));
  fa=subst(f,x,a+O(P^NP));
  if(valuation(fa,P)>0, return(logW(f,D,a,K)));
  s=sqrt(subst(f,x,a+'zz)/fa+O('zz^(K+2)));
  ph0=intformal(1/s,'zz); ph1=intformal((a+'zz)/s,'zz);
  H0=ph0/(fa*s); H1=ph1/(fa*s);
  T=('x-a)%u;
  [trq(H0,T,u,v,K),trq(H1,T,u,v,K)];
}

trq(S,T,u,v,K)={ my(r=0); forstep(k=K,0,-1, r=(r*T+polcoef(S,k,'zz))%u); r=(r*v)%u; polcoef(r,0)*2-polcoef(r,1)*polcoef(u,1); }

\\ R1,R2 both in the residue disc of a Weierstrass point W = a mod p; local parameter y
logW(f,D,a,K)={
  my(u=D[1],v=D[2],Wr,g,xi,dxi,j0,j1,r0,r1);
  my(fd=0); for(i=1,5, if((Wv[i]-a)%P==0, Wr=Wv[i]+O(P^NP); fd=1));
  if(!fd, error("logW: no root"));
  g=subst(f,x,Wr+'ee)/'ee + O('ee^(K+2));     \\ y^2 = ee*g(ee)
  xi=serreverse('ee*g);                        \\ ee as series in eta=y^2
  dxi=deriv(xi,'ee);
  j0=intformal(2*subst(dxi,'ee,'yy^2),'yy); j1=intformal(2*subst((Wr+xi)*dxi,'ee,'yy^2),'yy);
  [trq2(j0,v,u,2*K+2),trq2(j1,v,u,2*K+2)];
}
trq2(S,Y,u,K)={ my(r=0); forstep(k=K,0,-1, r=(r*Y+polcoef(S,k,'yy))%u); polcoef(r,0)*2-polcoef(r,1)*polcoef(u,1); }
