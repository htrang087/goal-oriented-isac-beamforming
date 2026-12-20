function run_mle(nTrial)
%RUN_MLE Does the CRB predict the DOA error? Maximum likelihood, rho=2, D=7 deg.
% Echo Y = sum_i alpha_i a(th_i) a(th_i)^H X + Z, X X^H = L R, noise sigma_s2.
% Search: coarse grid inside a tracking window of +-D/2 around each design
% angle, then Gauss-Newton on the exact likelihood, projected onto the window. The design does not depend
% on sigma_s2, so only the noise level changes.
if nargin<1, nTrial=1000; end
S=load(resfile('main.mat')); ri=find(S.rho==2); di=find(S.D==7);
ns=[-15 -10 -5 0 5 10]; mi=[1 2 3]; rmse=nan(3,3,numel(ns)); crb=rmse; gr=zeros(3,numel(ns));
start_pool;
for a=1:3
    for j=1:numel(S.out)
        g=S.out{j}.tag; if isequal(g(1:5),[di 1 ri 1 mi(a)]), R=S.out{j}.R; end
    end
    p=S.base; th0=[-1;0;1]*S.D(di)*pi/180; p.theta=th0;
    [U,D]=eig((R+R')/2,'vector'); X=sqrt(p.L)*(U.*sqrt(max(D,0)).');   % N x N root
    X=X*orth_rows(p.N,p.L);                                            % N x L, X X^H = L R
    for n=1:numel(ns)
        p.sigma_s2=10^(ns(n)/10); C=build_fim(R,p)\eye(3); crb(a,:,n)=sqrt(diag(C)).'*180/pi;
        E=zeros(nTrial,3); bad=false(nTrial,1);
        parfor t=1:nTrial
            [E(t,:),bad(t)]=mle_trial(p,X,th0,t);
        end
        rmse(a,:,n)=sqrt(mean(E.^2,1))*180/pi; gr(a,n)=mean(bad);
    end
end
save_result('mle',struct('rmse',rmse,'crb',crb,'noise_dB',ns,'edge_rate',gr,'meth',{S.meth(mi)},'nTrial',nTrial,'delta',[0.5 1 1]));
end
function V=orth_rows(N,L)
rs=RandStream('twister','Seed',77); [Q,~]=qr(randn(rs,L,N)+1i*randn(rs,L,N),0); V=Q';
end
function [e,edge]=mle_trial(p,X,th0,t)
rs=RandStream('twister','Seed',50000+t); N=p.N; al=p.alpha(:);
Z=sqrt(p.sigma_s2/2)*(randn(rs,N,p.L)+1i*randn(rs,N,p.L));
Y=Z; for i=1:3, a=steering(th0(i),N); Y=Y+al(i)*a*(a'*X); end
w=(th0(3)-th0(2))/2; n=15; g=linspace(-w,w,n)*0.999; B=Y*X'; Rx=X*X';
A=zeros(N,n,3); for i=1:3, for k=1:n, A(:,k,i)=steering(th0(i)+g(k),N); end, end
% negative log-likelihood up to constants: sum_ij Re(...) quadratic form
lin=zeros(n,3); sq=zeros(n,3); cr=zeros(n,n,3); pr=[1 2;1 3;2 3];
for i=1:3
    Ai=A(:,:,i); lin(:,i)=-2*real(conj(al(i))*sum(conj(Ai).*(B*Ai),1)).';
    sq(:,i)=abs(al(i))^2*N*real(sum(conj(Ai).*(Rx*Ai),1)).';
end
for c=1:3
    i=pr(c,1); j=pr(c,2); G1=A(:,:,i)'*A(:,:,j); G2=A(:,:,i)'*Rx*A(:,:,j);
    cr(:,:,c)=2*real(conj(al(i))*al(j)*G1.*conj(G2));
end
J=reshape(lin(:,1)+sq(:,1),n,1,1)+reshape(lin(:,2)+sq(:,2),1,n,1)+reshape(lin(:,3)+sq(:,3),1,1,n) ...
  +reshape(cr(:,:,1),n,n,1)+reshape(cr(:,:,2),n,1,n)+reshape(cr(:,:,3),1,n,n);
[~,k]=min(J(:)); [a1,a2,a3]=ind2sub([n n n],k); th=th0+g([a1 a2 a3]).';
f=inf;
for it=1:50                                       % damped Gauss-Newton
    [r,Jm]=resid(p,X,Y,th); f=real(r'*r); d=-(real(Jm'*Jm)\real(Jm'*r)); st=1;
    while st>1e-6
        tn=min(max(th+st*d,th0-w),th0+w); r2=resid(p,X,Y,tn); if real(r2'*r2)<=f, break; end, st=st/2;
    end
    if st<=1e-6 || norm(tn-th)<1e-10, break; end, th=tn;
end
e=(th-th0).'; edge=any(abs(e)>w*(1-1e-6));
end
function [r,Jm]=resid(p,X,Y,th)
r=Y; Jm=zeros(numel(Y),3);
for i=1:3
    [a,da]=steering(th(i),p.N); r=r-p.alpha(i)*a*(a'*X);
    D=-p.alpha(i)*(da*(a'*X)+a*(da'*X)); Jm(:,i)=D(:);
end
r=r(:);
end
