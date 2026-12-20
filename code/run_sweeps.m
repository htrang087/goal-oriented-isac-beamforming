function run_sweeps(nMC)
%RUN_SWEEPS Forms of Zhao et al., Figs. 4 and 5, plus the unequal close case.
% tag = [experiment, K, SINR in dB, channel, method index]
% 1: Zhao's targets, K=6, SINR 10:2:30, T.M., W.T.M., P-eig, P-exact
% 2: targets -7,0,7 deg, requirements 0.5,1,1 deg, K=6: P-eig, P-exact, P-goal
% 3: Zhao's targets, P-exact, K=2:2:14 at 12,15,18 dB; 4: K=3,8 at 10:2:28 dB
if nargin<1, nMC=20; end
b=zhao_params(); wt=abs(b.alpha).^-2/mean(abs(b.alpha).^-2); J=struct('p',{},'seed',{},'method',{},'nocomm',{},'tag',{},'w',{});
for s=1:nMC
    for G=10:2:30
        J=add(J,b,6,G,s,1,1,'wsum',[]); J=add(J,b,6,G,s,1,2,'wsum',wt); J=add(J,b,6,G,s,1,3,'eig',[]); J=add(J,b,6,G,s,1,4,'exact',[]);
        c=b; c.theta=[-7;0;7]*pi/180; J=add(J,c,6,G,s,2,1,'eig',[]); J=add(J,c,6,G,s,2,2,'exact',[]);
        c.eps=deg2rad([0.5;1;1]).^2; J=add(J,c,6,G,s,2,3,'exact',[]);
    end
    for K=2:2:14, for G=[12 15 18], J=add(J,b,K,G,s,3,1,'exact',[]); end, end
    for K=[3 8], for G=10:2:28, J=add(J,b,K,G,s,4,1,'exact',[]); end, end
end
out=run_jobs(J,'sweeps',false); save_result('sweeps',struct('out',{out},'nMC',nMC));
v=cellfun(@(x) x.valid,out); fprintf('valid %d of %d\n',sum(v),numel(v));
for j=find(~v).', fprintf('  not valid: %s tag %s\n',out{j}.status,mat2str(out{j}.tag)); end
end
function J=add(J,p,K,G,s,e,m,meth,w)
p.K=K; p.Gamma=10^(G/10)*ones(K,1);
J(end+1)=struct('p',p,'seed',p.seed+s-1,'method',meth,'nocomm',false,'tag',[e K G s m],'w',w);
end
