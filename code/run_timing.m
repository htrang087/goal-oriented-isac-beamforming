function run_timing()
%RUN_TIMING Solve time of P-goal, W. P-eig and W. P-diag on the same instances, one thread, 5 channels.
% Same settings as RUN_SCALING. The time includes the CVX modelling step.
setup_cvx([],'sdpt3'); maxNumCompThreads(1); o=isac_options(struct); n={'exact','weig','wdiag'};
C=[16 6;32 6;40 6;32 12]; T=nan(size(C,1),5,numel(n));
for c=0:size(C,1)                                  % c = 0: warm-up, not recorded
    p=zhao_params(); p.N=C(max(c,1),1); p.K=C(max(c,1),2); p.Gamma=p.Gamma(1)*ones(p.K,1);
    p.theta=[-1;0;1]*7*(32/p.N)*pi/180; p.eps=deg2rad([0.5;1;1]).^2;
    for s=1:5, H=gen_channel(p,p.seed+s-1);
        for m=circshift(1:numel(n),s)              % rotate the order of the designs
            [~,r]=evalc('solve_goal(n{m},p,H,o)'); if c>0 && r.success, T(c,s,m)=r.solve_time; end
        end
    end
    if c>0, fprintf('N=%d K=%d median %.2f %.2f %.2f s\n',C(c,:),median(T(c,:,:),2,'omitnan')); end
end
save_result('timing',struct('C',C,'T',T,'name',{n}));
end
