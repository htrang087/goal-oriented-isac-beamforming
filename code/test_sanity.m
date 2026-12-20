function T = test_sanity()
%TEST_SANITY Unit checks of the model code and a small CVX instance.
% Run from code/:  matlab -batch "T=test_sanity;"
% Writes nothing; prints every check with its actual value.
here=fileparts(mfilename('fullpath')); addpath(here);
T=struct;
% ---------- 1. steering derivative vs central finite difference ----------
N=8; th=0.3; h=1e-6;
[a,da]=steering(th,N); ap=steering(th+h,N); am=steering(th-h,N);
T.steer_fd_relerr=norm(da-(ap-am)/(2*h))/norm(da);
fprintf('[1] steering derivative FD rel. error      = %.3e\n',T.steer_fd_relerr);
% ---------- 2. FIM vs Slepian-Bangs with finite-difference dmu ----------
p=zhao_params(); p.N=8; p.K=2; p.Gamma=10*ones(p.K,1);
rng(1,'twister'); L=p.L;
X=(randn(p.N,L)+1i*randn(p.N,L))/sqrt(2); R=X*X'/L;
Fa=build_fim(R,p);
G=@(t) gmat(t,p); dmu=zeros(p.N*L,p.M);
for i=1:p.M
    tp=p.theta; tm=p.theta; tp(i)=tp(i)+h; tm(i)=tm(i)-h;
    dmu(:,i)=reshape((G(tp)-G(tm))*X,[],1)/(2*h);
end
Ffd=(2/p.sigma_s2)*real(dmu'*dmu);
T.fim_fd_relerr=norm(Fa-Ffd,'fro')/norm(Ffd,'fro');
T.fim_sym_err=norm(Fa-Fa.','fro')/norm(Fa,'fro');
fprintf('[2] FIM vs FD Slepian-Bangs rel. error     = %.3e (symmetry %.1e)\n',T.fim_fd_relerr,T.fim_sym_err);
% ---------- 3. linearity and O.B. closed form ----------
R2=X(:,1:4)*X(:,1:4)'/4;
T.fim_lin_err=norm(build_fim(2*R-3*R2,p)-(2*build_fim(R,p)-3*build_fim(R2,p)),'fro')/norm(Fa,'fro');
p32=zhao_params(); Fob=build_fim(p32.PT/p32.N*eye(p32.N),p32);
cf=pi^2*p32.L*p32.PT*p32.N*(p32.N^2-1)*abs(p32.alpha).^2.*cos(p32.theta).^2/(3*p32.sigma_s2);
T.ob_closedform_relerr=max(abs(diag(Fob)-cf)./cf);
fprintf('[3] linearity err = %.1e; O.B. diag vs closed form max rel. err = %.3e\n',T.fim_lin_err,T.ob_closedform_relerr);
% ---------- 4. small CVX instance (N=8, K=2, Gamma=10 dB) ----------
setup_cvx();
Hs=gen_channel(p,7);
meth={'ortho','trace','eig','exact','goal','diag','diag_eps','printed'};
for m=1:numel(meth)
    q=p; mm=meth{m};
    if strcmp(mm,'goal'), q.eps=2*ones(p.M,1); end
    if strcmp(mm,'diag_eps'), q.eps=[1;2;4]; mm='diag'; end
    r=run_case(mm,q,Hs); rows.(meth{m})=r;
end
ex=rows.exact; eg=rows.eig; go=rows.goal;
T.small_exact_status=ex.sol.status; T.small_eig_status=eg.sol.status;
% Schur LMI vs direct inverse: solver t equals max_i [F^-1]_ii
T.schur_vs_inverse_relerr=abs(ex.sol.t-ex.metrics.max_crb)/ex.metrics.max_crb;
% eig: solver value equals lambda_min(F) at returned R
T.eig_vs_lammin_relerr=abs(eg.sol.t-1/eg.metrics.inv_lammin)*eg.metrics.inv_lammin;
% goal with equal eps=2: t* = t_ex/2
T.goal_vs_exact_relerr=abs(go.sol.t-ex.sol.t/2)/(ex.sol.t/2);
% sandwich t_ex <= maxCRB(R_eig) <= 1/lambda_eig <= M t_ex
s=[ex.metrics.max_crb, eg.metrics.max_crb, 1/eg.sol.t, p.M*ex.metrics.max_crb];
T.small_sandwich=s; T.small_sandwich_ok=all(diff(s)>=-1e-6*s(1:end-1));
c=ex.metrics;
T.small_chain_ok=all(c.lb_diag<=c.crb*(1+1e-9)) && all(c.crb<=c.inv_lammin*(1+1e-9));
% P-diag (diagonal-only proxy): solver value equals min_i eps_i [F]_ii at the
% returned R; it maximizes min_i [F]_ii over the same feasible set, so no other
% method's solution can have a larger min_i [F]_ii; predicted <= true CRB.
dg=rows.diag; de=rows.diag_eps; Fd=diag(dg.metrics.F);
T.small_diag_status=dg.sol.status; T.small_diag_eps_status=de.sol.status;
T.diag_t_vs_minFii_relerr=abs(dg.sol.t-min(Fd))/dg.sol.t;
T.diag_eps_t_vs_minepsFii_relerr=abs(de.sol.t-min([1;2;4].*diag(de.metrics.F)))/de.sol.t;
others={'trace','eig','exact'}; mo=zeros(1,3);
for j=1:3, mo(j)=min(diag(rows.(others{j}).metrics.F)); end
T.diag_minFii_vs_others=[min(Fd),mo];
T.diag_maxmin_ok=all(min(Fd)>=mo*(1-1e-6));
T.diag_pred_le_true_ok=all(dg.metrics.lb_diag<=dg.metrics.crb*(1+1e-9));
T.diag_true_ge_exact_ok=dg.metrics.max_crb>=ex.metrics.max_crb*(1-1e-6);
fprintf('[4] small instance: exact %s, eig %s, diag %s, diag(eps=[1,2,4]) %s\n', ...
    ex.sol.status,eg.sol.status,dg.sol.status,de.sol.status);
fprintf('    diag t vs min_i F_ii rel. err            = %.3e\n',T.diag_t_vs_minFii_relerr);
fprintf('    diag(eps) t vs min_i eps_i F_ii rel. err = %.3e\n',T.diag_eps_t_vs_minepsFii_relerr);
fprintf('    min_i F_ii [diag trace eig exact] = [%g %g %g %g] maxmin ok=%d\n',T.diag_minFii_vs_others,T.diag_maxmin_ok);
fprintf('    diag: predicted 1/F_ii <= true CRB ok=%d; true maxCRB >= t_ex ok=%d\n',T.diag_pred_le_true_ok,T.diag_true_ge_exact_ok);
fprintf('    Schur t vs inverse max CRB rel. err      = %.3e\n',T.schur_vs_inverse_relerr);
fprintf('    eig t vs lambda_min(F) rel. err          = %.3e\n',T.eig_vs_lammin_relerr);
fprintf('    goal(eps=2) vs exact/2 rel. err          = %.3e\n',T.goal_vs_exact_relerr);
fprintf('    sandwich [t_ex, maxCRB(eig), 1/lam_eig, M t_ex] = [%g %g %g %g] ok=%d\n',s,T.small_sandwich_ok);
fprintf('    chain 1/F_ii <= CRB_i <= 1/lam_min (exact)  ok=%d\n',T.small_chain_ok);
for m=1:numel(meth)
    mm=rows.(meth{m}).metrics;
    fprintf('    %-8s valid=%d minSINRmargin=%.3g dB powErr=%.1e ranks=%s mineig(R-WcWc^H)=%.2e mineig(R-sumWk)=%.2e\n', ...
        meth{m},mm.valid,mm.min_sinr_margin_dB,mm.perant_power_relerr, ...
        mat2str(mm.rank_Wk'),mm.mineig_RminusWc,mm.mineig_RminusSumWk);
end
T.rows=rows;
end

function G=gmat(th,p)
G=zeros(p.N);
for i=1:p.M
    a=steering(th(i),p.N); G=G+p.alpha(i)*(a*a');
end
end
