function run_separation(nMC)
%RUN_SEPARATION Equal requirements, targets at [-D 0 D], D = 1 to 20 deg: P-diag, P-eig and P-exact.
% W(channel,k,D) is the largest CRB in rad^2: k=1 value predicted by P-diag (max_i 1/F_ii),
% k=2 value reached by P-diag, k=3 P-eig, k=4 P-exact. The loss is 10 log10 of the mean ratio to P-exact.
if nargin<1, nMC=20; end
D=[1:0.25:5 6:10 12 15 20]; m={'wdiag','eig','exact'}; b=zhao_params();
J=struct('p',{},'seed',{},'method',{},'nocomm',{},'tag',{});
for d=1:numel(D), p=b; p.theta=[-1;0;1]*D(d)*pi/180; for s=1:nMC, for k=1:3
    J(end+1)=struct('p',p,'seed',b.seed+s-1,'method',m{k},'nocomm',false,'tag',[d s k]); end, end, end %#ok<AGROW>
out=run_jobs(J,'separation',true); W=nan(nMC,4,numel(D)); v=0;
for j=1:numel(out), r=out{j}; g=r.tag; v=v+r.valid; if ~r.valid, continue; end
    W(g(2),g(3)+1,g(1))=max(r.crb);
    if g(3)==1, p=b; p.theta=[-1;0;1]*D(g(1))*pi/180; W(g(2),1,g(1))=max(1./diag(build_fim(r.R,p))); end
end
z=W(:,2:3,:)./W(:,4,:);
save_result('separation',struct('D',D,'W',W,'mean',squeeze(mean(W,1)).','loss',squeeze(10*log10(mean(z,1))).','lossmax',squeeze(10*log10(max(z,[],1))).','valid',v,'n',numel(out)));
fprintf('separation: valid %d of %d\n',v,numel(out)); disp([D.' squeeze(10*log10(mean(z,1))).']);
end
