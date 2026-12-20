function run_main(nMC)
%RUN_MAIN Main study: loss against the requirement ratio rho.
% theta=[-D 0 D]; one tight target with delta_0=0.5 deg, the others rho*0.5 deg.
if nargin<1, nMC=20; end
rho=[1 1.25 1.5 2 2.5 3 4]; D=[2.75 7 20]; tight=[1 2];
meth={'exact','weig','eig','wdiag','wsum'}; base=zhao_params();
jobs=struct('p',{},'seed',{},'method',{},'nocomm',{},'tag',{});
for d=1:numel(D), for ti=1:2, for r=1:numel(rho)
    if rho(r)==1 && ti==2, continue; end      % identical to ti=1
    p=base; p.theta=[-1;0;1]*D(d)*pi/180;
    dl=0.5*rho(r)*ones(3,1); dl(tight(ti))=0.5; p.eps=deg2rad(dl).^2;
    for s=1:nMC, for m=1:numel(meth)
        jobs(end+1)=struct('p',p,'seed',base.seed+s-1,'method',meth{m}, ...
            'nocomm',false,'tag',[d ti r s m]); %#ok<AGROW>
    end, end
end, end, end
out=run_jobs(jobs,'main',true);
for j=1:numel(out), if rho(out{j}.tag(3))~=2, out{j}=rmfield(out{j},'R'); end, end   % RUN_MISMATCH and RUN_MLE need the covariances at rho=2 only
save_result('main',struct('out',{out},'rho',rho,'D',D,'tight',tight,'meth',{meth},'nMC',nMC,'base',base));
end
