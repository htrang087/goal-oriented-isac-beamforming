function run_zhao()
%RUN_ZHAO Scenario of Zhao et al., Figs. 2 and 3: theta=[-45 0 60] deg, K=6, 15 dB.
% One channel (seed of the interim report). Also the ablation of their eq. (16).
setup_cvx([],'sdpt3'); p=zhao_params(); H=gen_channel(p,p.seed); o=isac_options(struct);
nm={'O.B.','B.A.','T.M.','W.T.M.','P-eig','P-exact'}; m={'ortho','ba','wsum','wsum','eig','exact'};
for j=1:6
    q=o; if j==4, q.w=abs(p.alpha).^-2/mean(abs(p.alpha).^-2); end
    if j==1, s=solve_isac('ortho',p,H,o); else, s=solve_goal(m{j},p,H,q); end
    r=eval_goal(s,p,H); r.R=s.R; out{j}=r; %#ok<AGROW>
    fprintf('%-8s %-17s valid %d root-CRB [rad] %s worst %.4f deg, SINR margin %.1e dB\n',nm{j},s.status,r.valid,mat2str(sqrt(r.crb),4),sqrt(max(r.crb))*180/pi,r.sinr_margin_dB);
end
% unequal requirements of the interim report, same targets and channel
p.eps=deg2rad([0.5;1;1]).^2; ng={'W. T.M.','W. P-diag','W. P-eig','P-goal'}; mg={'wsum','wdiag','weig','exact'};
for j=1:4
    s=solve_goal(mg{j},p,H,o); r=eval_goal(s,p,H); r.R=s.R; og{j}=r; %#ok<AGROW>
    fprintf('%-9s t %.4f valid %d root-CRB [deg] %s\n',ng{j},r.tmax,r.valid,mat2str(sqrt(r.crb)*180/pi,4));
end
s1=solve_isac('printed',p,H,o); s2=solve_isac('printed_psd',p,H,o);
ab=struct('printed_status',s1.status,'psd_status',s2.status,'mineig',min(real(eig(s2.R-sum(s2.Wk,3)))), ...
    'rcrb_deg',sqrt(max(diag(build_fim(s2.R,p)\eye(3))))*180/pi);
disp(ab); save_result('zhao',struct('out',{out},'name',{nm},'outg',{og},'nameg',{ng},'delta',[0.5 1 1],'ablation',ab,'p',p));
end
