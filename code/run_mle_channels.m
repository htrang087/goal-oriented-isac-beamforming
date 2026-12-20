function run_mle_channels(nTrial,noise_dBm)
%RUN_MLE_CHANNELS ML error against the requirement at the nominal 0 dBm,
% every channel, four designs; rho=2, D=7 deg, target 1 tight. Same estimator,
% waveform rows and noise seeds as run_mle.m. Another noise power can be given in dBm;
% the beamformers stay optimal because sigma_s^2 only scales the FIM.
if nargin<1, nTrial=1000; end, if nargin<2, noise_dBm=0; end
S=load(resfile('main.mat')); ri=find(S.rho==2); di=find(S.D==7); mi=1:4; nC=S.nMC; del=[0.5 1 1];
Rs=cell(4,nC);
for j=1:numel(S.out)
    g=S.out{j}.tag; if g(1)==di && g(2)==1 && g(3)==ri && g(5)<=4, Rs{g(5),g(4)}=S.out{j}.R; end
end
assert(~any(cellfun(@isempty,Rs(:)))); start_pool;
p=S.base; p.sigma_s2=10^(noise_dBm/10); th0=[-1;0;1]*S.D(di)*pi/180; p.theta=th0; V0=orth_rows(p.N,p.L);
mse=zeros(4*nC,3); se=mse; edge=zeros(4*nC,1); crb=mse;
parfor q=1:4*nC
    R=Rs{q}; [U,D]=eig((R+R')/2,'vector'); X=sqrt(p.L)*(U.*sqrt(max(D,0)).')*V0;
    E=zeros(nTrial,3); bad=false(nTrial,1);
    for t=1:nTrial, [E(t,:),bad(t)]=mle_trial(p,X,th0,t); end
    mse(q,:)=mean(E.^2,1); se(q,:)=std(E.^2,0,1)/sqrt(nTrial); edge(q)=mean(bad); crb(q,:)=diag(build_fim(R,p)\eye(3)).';
end
d=(del*pi/180).^2; ratio=sqrt(mse./d); lo=sqrt(max(mse-1.96*se,0)./d); hi=sqrt((mse+1.96*se)./d); rc=sqrt(crb./d);
sh=@(x) permute(reshape(x,4,nC,3),[1 3 2]); ratio=sh(ratio); lo=sh(lo); hi=sh(hi); rc=sh(rc);
nm='mle_channels'; if noise_dBm~=0, nm=sprintf('mle_channels_m%d',-noise_dBm); end
save_result(nm,struct('noise_dBm',noise_dBm,'ratio',ratio,'lo',lo,'hi',hi,'rcrb_ratio',rc,'edge',reshape(edge,4,nC),'meth',{S.meth(mi)},'nTrial',nTrial));
w=squeeze(max(ratio,[],2)); wr=squeeze(max(rc,[],2));
for a=1:4
    fprintf('%-6s worst RMSE/req: ch1 %.3f, mean %.3f, range %.3f-%.3f, channels meeting goals %d/%d, surely violating (lower CI>1) %d | root-CRB/req mean %.3f | edge %.3f\n', ...
        S.meth{a},w(a,1),mean(w(a,:)),min(w(a,:)),max(w(a,:)),sum(w(a,:)<=1),nC,sum(squeeze(any(lo(a,:,:)>1,2))),mean(wr(a,:)),mean(edge((a:4:end))));
end
for a=2:4, fprintf('exact better than %-6s on %d/%d channels, mean paired difference %+.3f (s.e. %.3f)\n',S.meth{a},sum(w(1,:)<w(a,:)),nC,mean(w(a,:)-w(1,:)),std(w(a,:)-w(1,:))/sqrt(nC)); end
fprintf('exact by channel: %s\n',mat2str(w(1,:),3));
T=main_table(S); fprintf('CRB goals met (t<=1), target 1 tight, rho=4, rows D, columns %s\n',strjoin(S.meth,' ')); disp(squeeze(sum(T(:,1,S.rho==4,:,:)<=1,4)));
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
