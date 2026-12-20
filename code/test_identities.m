function test_identities()
%TEST_IDENTITIES Every numbered formula of the paper on random data (no solver).
rs=RandStream('twister','Seed',11); cn=@(a,b) (randn(rs,a,b)+1i*randn(rs,a,b))/sqrt(2); ok=true;
N=8; K=3; M=3; L=16; q=2; sc=0.7; th=[-0.3;0.1;0.5]; al=cn(M,1); ss=0.4;
% (1)-(2) covariance with orthogonal streams of unit power
Wc=cn(N,K); Ws=cn(N,N); [Q,~]=qr(cn(L,K+N),0); St=sqrt(L)*Q'; X=[Wc Ws]*St; R=Wc*Wc'+Ws*Ws';
ok=chk('covariance  X X^H / L',rel(X*X'/L,R),ok);
% (3) SINR and its lifted form (Liu 2020, eqs. (21), (29), (30e))
H=cn(N,K); g=zeros(K,1); l=g;
for k=1:K
    h=H(:,k); g(k)=abs(h'*Wc(:,k))^2/(sum(abs(h'*Wc).^2)-abs(h'*Wc(:,k))^2+norm(h'*Ws)^2+sc);
    Wk=Wc(:,k)*Wc(:,k)'; b=g(k)/(1+g(k)); Qk=h*h'; l(k)=real(trace(Qk*Wk))-b*real(trace(Qk*R))-b*sc;
end
ok=chk('lifted SINR is tight when Gamma = SINR',max(abs(l)),ok);
% (5) FIM against the Slepian-Bangs formula with finite differences
p=struct('N',N,'M',M,'L',L,'alpha',al,'theta',th,'sigma_s2',ss,'K',K); F=build_fim(R,p);
mu=@(t) reshape(sumA(al,t,N)*X,[],1); e=1e-6; J=zeros(N*L,M);
for i=1:M, d=zeros(M,1); d(i)=e; J(:,i)=(mu(th+d)-mu(th-d))/(2*e); end
ok=chk('FIM equals 2/sigma^2 Re(J^H J)',rel(F,2/ss*real(J'*J)),ok,1e-7);
% O.B. closed form of diag(F): pi^2 L P_T N (N^2-1) |alpha|^2 cos^2(theta)/(3 sigma^2)
PT=N*q; Fo=build_fim(q*eye(N),p); cf=pi^2*L*PT*N*(N^2-1)*abs(al).^2.*cos(th).^2/(3*ss);
ok=chk('closed form of diag(F) for O.B.',rel(diag(Fo),cf),ok);
% factor-M chain, for the plain and the weighted FIM
C=inv(F); lm=min(eig(F)); c1=[max(1./diag(F)-diag(C)) max(diag(C))-1/lm 1/lm-M*max(diag(C))]; ok=chk('chain 1/F_ii <= CRB <= 1/lmin <= M max',max([c1 0]),ok);
ep=[1;4;9]*1e-2; E=diag(ep); Ft=sqrt(E)*F*sqrt(E); ok=chk('CRB_i/eps_i = [(E^.5 F E^.5)^-1]_ii',rel(diag(inv(Ft)),diag(C)./ep),ok);
% Schur: the LMI turns singular exactly at eps t = [F^-1]_ii, also for singular F
w=0; below=1; sg=1./sqrt(diag(F));
for i=1:M
    ei=double((1:M)'==i); T=diag([sg;1/sqrt(C(i,i))]); f=@(t) min(eig(T*[F ei;ei' t]*T)); w=max(w,abs(f(C(i,i)))); below=min(below,f(1.01*C(i,i))); w=max(w,double(f(0.99*C(i,i))>=0));
end
ok=chk('Schur LMI is singular at t = CRB/eps',w,ok); ok=chk('Schur LMI is feasible 1% above',max(0,-below),ok);
v=randn(rs,M,1); v=v/norm(v); Fs=(eye(M)-v*v')*F*(eye(M)-v*v');
ok=chk('singular F violates at least one LMI',double(~(min(arrayfun(@(i) min(eig([Fs double((1:M)'==i);double((1:M)==i) 1e6])),1:M))<0)),ok);
% recovery from W_k of full rank (Proposition 1)
S=zeros(N); Wl=zeros(N,N,K); for k=1:K, B=cn(N,N); Wl(:,:,k)=B*B'; S=S+Wl(:,:,k); end
B=cn(N,N); Rl=S+B*B'; rec=zeros(N,K); m=0; d=0;
for k=1:K, h=H(:,k); rec(:,k)=Wl(:,:,k)*h/sqrt(real(h'*Wl(:,:,k)*h)); m=min(m,min(real(eig(Wl(:,:,k)-rec(:,k)*rec(:,k)')))/norm(Wl(:,:,k))); d=max(d,abs(abs(h'*rec(:,k))^2/real(h'*Wl(:,:,k)*h)-1)); end
ok=chk('w w^H <= W_k',-m,ok); ok=chk('|h^H w|^2 = h^H W_k h',d,ok); ok=chk('R - sum w w^H is PSD',max(0,-min(real(eig(Rl-rec*rec')))/norm(Rl)),ok);
% variational form [F^-1]_ii = max 2 x_i - x^T F x
x=F\eye(M); ok=chk('variational form at x = F^-1 e_i',rel(2*diag(x)-diag(x'*F*x),diag(C)),ok); y=x+0.1*randn(rs,M)*norm(x); ok=chk('variational form is a lower bound',max([0;2*diag(y)-diag(y'*F*y)-diag(C)]),ok);
% merging W_S into W_1 keeps R and cannot lower an SINR
W1=Wl; W1(:,:,1)=W1(:,:,1)+Rl-S; s0=zeros(K,1); s1=s0; for k=1:K, h=H(:,k); s0(k)=real(h'*Wl(:,:,k)*h)/(real(h'*(Rl-Wl(:,:,k))*h)+sc); s1(k)=real(h'*W1(:,:,k)*h)/(real(h'*(Rl-W1(:,:,k))*h)+sc); end
ok=chk('moving W_S into a user beam never lowers SINR',max([0;s0-s1]),ok);
assert(ok,'test_identities failed'); fprintf('ALL IDENTITIES PASSED\n');
end
function G=sumA(al,t,N), G=zeros(N); for i=1:numel(t), a=steering(t(i),N); G=G+al(i)*(a*a'); end, end
function r=rel(a,b), r=norm(a-b,'fro')/norm(b,'fro'); end
function ok=chk(n,v,ok,tol), if nargin<4, tol=1e-10; end
w={'FAIL','PASS'}; g=v<=tol; fprintf('%-48s %.1e (tol %.0e) %s\n',n,v,tol,w{g+1}); ok=ok&&g; end
