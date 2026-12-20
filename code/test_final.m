function test_final()
%TEST_FINAL Checks of the new code on small instances (N=8 and N=16).
setup_cvx([],'sdpt3'); o=isac_options(struct); p=zhao_params();
p.N=16; p.K=3; p.Gamma=10*ones(3,1); p.theta=[-12;0;14]*pi/180; H=gen_channel(p,7); ok=true;
% 1 equal requirements: weighted P-eig = P-eig
p.eps=deg2rad([1;1;1]).^2; a=eval_goal(solve_goal('eig',p,H,o),p,H); b=eval_goal(solve_goal('weig',p,H,o),p,H);
ok=chk('weighted P-eig equals P-eig for equal eps',abs(a.tmax/b.tmax-1),1e-5,ok);
% 2 agreement with the interim solver
p.eps=deg2rad([0.5;1;2]).^2; s=solve_goal('exact',p,H,o); r=eval_goal(s,p,H); q=solve_isac('goal',p,H,o);
ok=chk('P-exact equals interim goal solver',abs(r.tmax/q.t-1),1e-6,ok);
% 3 certificate
ct=certify(s,p,H); ok=chk('certified relative gap',abs(ct.relgap),1e-6,ok); ok=chk('lower bound below upper bound',max(0,-ct.relgap),1e-9,ok);
% 4 a wrong price vector must still give a valid lower bound
w=o; w.w=[0.6;0.3;0.1]; z=eval_goal(solve_goal('wsum',p,H,w),p,H); lb=w.w.'*z.ratio.';
ok=chk('weighted sum at any price is below t*',max(0,lb/r.tmax-1),1e-7,ok);
% 5 weighted sum at the optimal prices reproduces t*
w.w=ct.lambda; z=eval_goal(solve_goal('wsum',p,H,w),p,H); ok=chk('phi(lambda*) equals t*',abs(w.w.'*z.ratio.'/r.tmax-1),1e-6,ok);
% 6 prices are elasticities (central difference in eps_i)
h=0.01; el=zeros(3,1);
for i=1:3
    p1=p; p1.eps(i)=p.eps(i)*(1+h); p2=p; p2.eps(i)=p.eps(i)/(1+h);
    t1=eval_goal(solve_goal('exact',p1,H,o),p1,H); t2=eval_goal(solve_goal('exact',p2,H,o),p2,H);
    el(i)=-(log(t1.tmax)-log(t2.tmax))/(2*log(1+h));
end
fprintf('  lambda* = %s\n  elasticity = %s\n',mat2str(ct.lambda.',4),mat2str(el.',4));
ok=chk('price equals elasticity',max(abs(el-ct.lambda)),5e-3,ok);
% 7 worst-case bounds of Proposition 4
c=eval_goal(solve_goal('weig',p,H,o),p,H); e=eval_goal(solve_goal('eig',p,H,o),p,H);
ok=chk('weighted P-eig within factor M',max(0,c.tmax/(3*r.tmax)-1),1e-9,ok);
ok=chk('P-eig within factor M*ratio',max(0,e.tmax/(3*16*r.tmax)-1),1e-9,ok);
% 8 a perturbed (infeasible) design must be rejected
bad=s; bad.Wk(:,:,1)=0.5*bad.Wk(:,:,1); ok=chk('broken design is rejected',double(getfield(eval_goal(bad,p,H),'valid')),0.5,ok); %#ok<GFLD>
assert(ok,'test_final: at least one check failed'); fprintf('ALL CHECKS PASSED\n');
end
function ok=chk(n,v,tol,ok), g=v<=tol; fprintf('%-45s %.2e (tol %.0e) %s\n',n,v,tol,pf(g)); ok=ok&&g; end
function s=pf(g), if g, s='PASS'; else, s='FAIL'; end, end
