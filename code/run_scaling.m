function run_scaling()
%RUN_SCALING Solve time of P-goal against N and against K, one thread, 5 channels.
setup_cvx([],'sdpt3'); maxNumCompThreads(1); o=isac_options(struct);
C=[8 6;16 6;24 6;32 6;40 6;32 2;32 4;32 8;32 12]; T=nan(size(C,1),5);
for c=1:size(C,1)
    p=zhao_params(); p.N=C(c,1); p.K=C(c,2); p.Gamma=p.Gamma(1)*ones(p.K,1);
    p.theta=[-1;0;1]*7*(32/p.N)*pi/180; p.eps=deg2rad([0.5;1;1]).^2;
    for s=1:5, H=gen_channel(p,p.seed+s-1); [~,r]=evalc('solve_goal(''exact'',p,H,o)'); if r.success, T(c,s)=r.solve_time; end, end
    fprintf('N=%d K=%d median %.2f s\n',C(c,:),median(T(c,:),'omitnan'));
end
save_result('scaling',struct('C',C,'T',T));
end
