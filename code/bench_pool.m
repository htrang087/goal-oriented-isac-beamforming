function bench_pool(n)
%BENCH_POOL n identical-size N=32 solves; reports throughput.
p=zhao_params(); p.theta=[-7;0;7]*pi/180;
for j=n:-1:1, jobs(j)=struct('p',p,'seed',p.seed+j,'method','exact','nocomm',false,'tag',j); end
start_pool; t=tic; o=run_jobs(jobs,'bench'); s=toc(t); o=[o{:}];
fprintf('%d solves, %.1f s, %.2f solves/s, valid %d, mean solve %.1f s, max gap %.1e\n',n,s,n/s,sum([o.valid]),mean([o.time]),max([o.relgap]));
end
