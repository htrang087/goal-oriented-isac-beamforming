function run_free(nMC)
%RUN_FREE When is a requirement free? Critical ratio of Corollary 1.
% Targets -D,0,D. Target i needs delta_0, the others rho*delta_0. The requirement
% of target i is free if and only if rho <= rho_c = sqrt(tau/kappa), where
%   tau   = optimal value at rho=1 without the requirement of target i,
%   kappa = smallest CRB_i/delta_0^2 among the designs that reach tau.
% Check: P-goal solved just below and just above rho_c.
if nargin<1, nMC=20; end
% The cap on the other targets is tau*(1+eta); eta=1e-6, and 1e-5 or 1e-4 if SDPT3 fails.
D=[1:0.25:3.5 4 4.5 5 6 7 8 10 15 20]; b=zhao_params(); start_pool; n=numel(D)*2*nMC;
rc=nan(n,1); lo=rc; ok=rc; tm=rc; eta=[1e-6 1e-5 1e-4]; t0=tic;
rs=RandStream('twister','Seed',1); ord=randperm(rs,n); X=nan(n,5);
parfor q=1:n
    X(q,:)=one(ord(q),D,nMC,b,eta);
end
Y=nan(n,5); Y(ord,:)=X; et=reshape(Y(:,5),nMC,2,numel(D)); rc(:)=Y(:,1); lo(:)=Y(:,2); ok(:)=Y(:,3); tm(:)=Y(:,4);
sh=@(x) reshape(x,nMC,2,numel(D)); rc=sh(rc); lo=sh(lo); ok=sh(ok);
fprintf('threshold: %d solves ok of %d, %.1f min\n',sum(ok(:)==1),n,toc(t0)/60);
fprintf('eta used: 1e-6 %d, 1e-5 %d, 1e-4 %d times\n',sum(et(:)==1e-6),sum(et(:)==1e-5),sum(et(:)==1e-4));
for q=find(ok(:)~=1).', [a,i,d]=ind2sub(size(ok),q); fprintf('  not solved: D=%.2f, target %d, channel %d\n',D(d),i,a); end
Q=struct('D',D,'rc',rc,'lo',lo,'ok',ok,'etaused',et,'nMC',nMC,'eta',eta); save_result('free',Q);
% direct check on the main grid: t*(rho) against tau/rho^2
[di,ti,ci]=ndgrid(find(ismember(D,[2 2.75 7])),1:2,1:min(10,nMC)); di=di(:); ti=ti(:); ci=ci(:);
rcv=rc(sub2ind(size(rc),ci,ti,di)); g=isfinite(rcv); di=di(g); ti=ti(g); ci=ci(g); rcv=rcv(g); C=nan(numel(di),4);
parfor q=1:numel(di), C(q,:)=chk(b,D(di(q)),ti(q),ci(q),rcv(q)); end
fprintf('check: t*/t_free-1 at 0.98 rho_c: max %.1e, at 1.02 rho_c: min %.1e; price of i: max %.1e below, min %.1e above\n',max(C(:,1)),min(C(:,2)),max(C(:,3)),min(C(:,4)));
for i=1:2, for d=1:numel(D), x=rc(:,i,d); fprintf('tight target %d, D=%.2f: rho_c median %.3f [%.3f, %.3f], one-solve bound median %.3f\n',i,D(d),median(x,'omitnan'),min(x),max(x),median(lo(:,i,d),'omitnan')); end, end
Q.check=C; Q.checkD=D(di); Q.checkT=ti; Q.checkC=ci; save_result('free',Q);
end
function x=one(q,D,nMC,b,eta)
[c,i,d]=ind2sub([nMC 2 numel(D)],q); p=b; p.theta=[-1;0;1]*D(d)*pi/180; p.eps=deg2rad(0.5)^2*ones(3,1);
H=gen_channel(p,p.seed+c-1); o=isac_options(struct); o.skip=i; t1=tic;
[~,s]=evalc('solve_goal(''drop'',p,H,o)'); r=eval_goal(s,p,H); j=setdiff(1:3,i); tau=max(r.ratio(j));
x=nan(1,5); if ~r.valid, x(3:4)=[0 toc(t1)]; return; end
for e=eta
    o.tcap=tau*(1+e); [~,s2]=evalc('solve_goal(''free'',p,H,o)'); if ~s2.success, continue; end
    r2=eval_goal(s2,p,H); if r2.valid && max(r2.ratio(j))<=tau*(1+10*e), x=[sqrt(tau/r2.ratio(i)) sqrt(tau/r.ratio(i)) 1 toc(t1) e]; return; end
end
x(2:4)=[sqrt(tau/r.ratio(i)) 0 toc(t1)];
end
function x=chk(b,D,i,c,rc)
x=nan(1,4); p=b; p.theta=[-1;0;1]*D*pi/180; H=gen_channel(p,p.seed+c-1); o=isac_options(struct); e=deg2rad(0.5)^2;
p.eps=e*ones(3,1); o.skip=i; [~,s]=evalc('solve_goal(''drop'',p,H,o)'); r=eval_goal(s,p,H); tau=max(r.ratio(setdiff(1:3,i)));
f=[0.98 1.02];
for k=1:2
    z=f(k)*rc; p.eps=z^2*e*ones(3,1); p.eps(i)=e;
    [~,s]=evalc('solve_goal(''exact'',p,H,o)'); r=eval_goal(s,p,H); ct=certify(s,p,H); x(k)=r.tmax/(tau/z^2)-1; x(2+k)=ct.lambda(i);
end
end
