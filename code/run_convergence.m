function run_convergence()
%RUN_CONVERGENCE (a) SDPT3 iterations of P-goal; (b) price iteration.
% (b) repeats: solve the weighted-sum SDP at prices lambda (lower bound on t*),
% evaluate its beamformers (upper bound), then raise the price of the targets
% that are furthest from their requirement: lambda_i <- lambda_i r_i^g / sum.
setup_cvx([],'sdpt3'); p=zhao_params(); p.theta=[-7;0;7]*pi/180;
p.eps=deg2rad([0.5;1;1]).^2; H=gen_channel(p,p.seed); o=isac_options(struct('quiet',false));
txt=evalc('s=solve_goal(''exact'',p,H,o);'); ct=certify(s,p,H);
tok=regexp(txt,'^\s*(\d+)\|[\d\.]+\|[\d\.]+\|([\d\.e+-]+)\|([\d\.e+-]+)\|([\d\.e+-]+)\|\s*([\d\.e+-]+)\s+([\d\.e+-]+)','tokens','lineanchors');
it=zeros(numel(tok),6); for k=1:numel(tok), it(k,:)=str2double(tok{k}); end   % iter pinf dinf gap pobj dobj
o=isac_options(struct); lam=ones(3,1)/3; g=1; L=[];
for k=1:15
    o.w=lam; s2=solve_goal('wsum',p,H,o); r=eval_goal(s2,p,H,o);
    L(k,:)=[sum(lam.'.*r.ratio),r.tmax,lam.',r.valid]; %#ok<AGROW>
    if min(L(:,2))/max(L(:,1))-1<1e-5, break; end
    lam=lam.*(r.ratio.').^g; lam=lam/sum(lam);
end
save_result('convergence',struct('it',it,'price',L,'t',ct.upper,'lower',ct.lower,'relgap',ct.relgap,'lambda',ct.lambda,'log',txt));
disp(it); disp(L); fprintf('t*=%.8f certificate gap %.1e, lambda* = %s\n',ct.upper,ct.relgap,mat2str(ct.lambda.',4));
end
