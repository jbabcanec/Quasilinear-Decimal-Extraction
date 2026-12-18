\\ appended after M, al, Z (list of Gaussian z) are defined
default(realprecision, 200);
K = matkerint(M~);
th = vector(#Z, j, arg(Z[j]));
phi = vector(#K, i, my(s=sum(j=1,#Z, K[j,i]*th[j])*4/Pi); round(s));
print("kernel dim ", #K, "  nonzero phi count ", sum(i=1,#phi, phi[i]!=0));
[H,U] = mathnf(Mat(phi), 1);
KU = K*U; g = KU[,#KU]; Nb = vecextract(KU, Str("1..", #KU-1));
print("gcd of k over relations = ", H);
best = [];
for(rep=0, 5, \
  w = vector(#al, j, round(1000*(al[j] + 0.02 + 0.05*rep))); W = matdiagonal(w); \
  Lam = 10^7; \
  A = matconcat([W*Nb, W*g; vector(#Nb,i,0), Lam]); \
  R = qflll(A); B = A*R; \
  for(k=1, #B, if(abs(B[#B[,1],k])==Lam, \
     c = (R[,k])[1..#Nb]*0; \
     v = Nb*(R[,k])[1..#Nb] + g*R[#R[,1],k]; \
     s=0.; n=0; for(j=1,#v, if(v[j], s+=al[j]; n++)); \
     kk = round(sum(j=1,#Z, v[j]*th[j])*4/Pi); \
     best = concat(best, [[s, n, kk, v]]))));
best = vecsort(best, 1);
for(i=1, min(8,#best), my(v=best[i][4]); print("PIREL cost=", best[i][1], " terms=", best[i][2], " k=", best[i][3]); for(j=1,#v, if(v[j], print("    ", v[j], " * arg(", Z[j], ")   alpha=", al[j]))));
quit;
