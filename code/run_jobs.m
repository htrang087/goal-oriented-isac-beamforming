function out = run_jobs(jobs,label,keepR)
%RUN_JOBS Solve independent instances in parallel, with checkpoints.
% jobs(j): fields p, seed, method, nocomm, tag (free description), w (optional).
% The same (p,seed) gives the same channel for every method.
% After an interruption, the same call resumes from results/<label>_part.mat.
if nargin<3, keepR=false; end
n=numel(jobs); pool=start_pool; t0=tic;
part=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results',[label '_part.mat']);
rs=RandStream('twister','Seed',1); ord=randperm(rs,n);   % balances the load
res=cell(n,1); done=0; jb=jobs(ord); key=[n,numel(jobs(1).p.Gamma),sum([jobs.seed])];
if isfile(part), L=load(part); if isequal(L.key,key), res=L.res; done=L.done; end, end
step=10*pool.NumWorkers;
while done<n
    id=done+1:min(n,done+step); rr=cell(numel(id),1); jj=jb(id);
    parfor j=1:numel(id), rr{j}=one(jj(j),keepR); end
    res(id)=rr; done=id(end); save(part,'res','done','key');
    fprintf('  %s %d/%d (%.1f min)\n',label,done,n,toc(t0)/60);
end
out=cell(n,1); out(ord)=res; delete(part);
fprintf('%s: %d solves in %.1f min\n',label,n,toc(t0)/60);
end
function r = one(jb,keepR)
p=jb.p; H=gen_channel(p,jb.seed);
o=isac_options(struct); o.nocomm=jb.nocomm; if isfield(jb,'w') && ~isempty(jb.w), o.w=jb.w; end
[~,s]=evalc('solve_goal(jb.method,p,H,o)');
if jb.nocomm
    r=struct('method',jb.method,'status',s.status,'valid',false,'tmax',NaN, ...
        'ratio',nan(1,p.M),'time',s.solve_time);
    if s.success
        C=build_fim(s.R,p)\eye(p.M); r.ratio=(diag(C)./p.eps(:)).'; r.tmax=max(r.ratio);
        r.valid=min(real(eig(s.R)))>-2e-6*norm(s.R);
    end
else
    r=eval_goal(s,p,H,o);
end
r.relgap=NaN; r.lambda=nan(1,p.M); r.mu=[];
if strcmp(jb.method,'exact') && s.success
    ct=certify(s,p,H); r.relgap=ct.relgap; r.lambda=ct.lambda.'; r.mu=ct.mu.';
end
r.seed=jb.seed; r.tag=jb.tag; if keepR, r.R=s.R; end
end
