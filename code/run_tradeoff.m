function run_tradeoff(nMC)
%RUN_TRADEOFF Sensing cost of serving users: vary Gamma only, for each (N,K).
% Reference: the same problem without users (sensing only).
if nargin<1, nMC=20; end
G=[0 10 20 25 30 35]; NK=[32 6;16 6;16 12]; base=zhao_params();
jobs=struct('p',{},'seed',{},'method',{},'nocomm',{},'tag',{});
for c=1:size(NK,1)
    p=base; p.N=NK(c,1); p.K=NK(c,2);
    p.theta=[-1;0;1]*7*(32/p.N)*pi/180;       % separation scales with the beamwidth 2/N
    p.eps=deg2rad([0.5;1;1]).^2;
    p.Gamma=ones(p.K,1);
    jobs(end+1)=struct('p',p,'seed',base.seed,'method','exact','nocomm',true,'tag',[c 0 1]); %#ok<AGROW>
    for g=1:numel(G), for s=1:nMC
        p.Gamma=10^(G(g)/10)*ones(p.K,1);
        jobs(end+1)=struct('p',p,'seed',base.seed+s-1,'method','exact','nocomm',false,'tag',[c g s]); %#ok<AGROW>
    end, end
end
out=run_jobs(jobs,'tradeoff',false);
save_result('tradeoff',struct('out',{out},'G',G,'NK',NK,'nMC',nMC,'base',base));
end
