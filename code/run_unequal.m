function run_unequal(nMC)
%RUN_UNEQUAL Unequal SINR targets: Delta=7 deg, delta=(0.5,1,1) deg.
% Set 1: 15 dB for all users. Set 2: 10 dB for users 1-3 and 20 dB for users 4-6.
if nargin<1, nMC=20; end
b=zhao_params(); b.theta=[-7;0;7]*pi/180; b.eps=deg2rad([0.5;1;1]).^2; G=[15*ones(1,6);10 10 10 20 20 20]; m={'exact','eig','weig','wdiag','wsum'};
J=struct('p',{},'seed',{},'method',{},'nocomm',{},'tag',{});
for s=1:nMC, for g=1:2, for k=1:5, p=b; p.Gamma=10.^(G(g,:).'/10); J(end+1)=struct('p',p,'seed',b.seed+s-1,'method',m{k},'nocomm',false,'tag',[g s k]); end, end, end %#ok<AGROW>
out=run_jobs(J,'unequal',false); T=nan(2,nMC,5); v=0; for j=1:numel(out), r=out{j}; v=v+r.valid; if r.valid, T(r.tag(1),r.tag(2),r.tag(3))=r.tmax; end, end
Q=struct('T',T,'G',G,'meth',{m},'valid',v,'n',numel(out),'loss',squeeze(10*log10(mean(T./T(:,:,1),2)))); save_result('unequal',Q);
fprintf('unequal SINR: valid %d of %d; mean t* %.4f (equal) %.4f (unequal)\n',v,numel(out),mean(T(1,:,1)),mean(T(2,:,1))); disp(m); disp(Q.loss);
end
