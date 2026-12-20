function run_beampattern()
%RUN_BEAMPATTERN Transmit beampattern P(theta)=a(theta)^H R a(theta).
% D=7 deg, tight target at -D, first channel of the main experiment.
% (a) P-eig does not depend on rho; P-goal for rho=1 and rho=4.
% (b) P-goal at rho=4: the beam of each user and the total.
% (c) share of the power in dedicated sensing beams W_S, 80 designs.
setup_cvx([],'sdpt3'); o=isac_options(struct); p=zhao_params(); p.theta=[-7;0;7]*pi/180;
H=gen_channel(p,p.seed); d=[0.5 1 1;0.5 0.5 0.5;0.5 2 2]; m={'eig','exact','exact'};
nm={'P-eig [2], any \rho','P-exact, \rho = 1','P-exact, \rho = 4'}; th=linspace(-30,30,1801); P=zeros(3,numel(th));
A=zeros(p.N,numel(th)); for k=1:numel(th), A(:,k)=steering(th(k)*pi/180,p.N); end
pat=@(R) 10*log10(real(sum(conj(A).*(R*A),1)));
for j=1:3
    p.eps=deg2rad(d(j,:).').^2; s=solve_goal(m{j},p,H,o); r=eval_goal(s,p,H); assert(r.valid);
    P(j,:)=pat(s.R); rc(j,:)=sqrt(r.crb)*180/pi; %#ok<AGROW>
    if j==3
        bf=recover_rank1(s,p,H); C=bf.WC*bf.WC'; W=bf.WS*bf.WS'; Pc=pat(C); Ps=pat(W); Pu=zeros(p.K,numel(th));
        for k=1:p.K, Pu(k,:)=pat(bf.WC(:,k)*bf.WC(:,k)'); end
        share=[real(trace(C)) real(trace(W))]/p.PT;
    end
end
sens=nan(2,2,20); D=[2.75 7]; rh=[1 4];
for a=1:2, for b=1:2, for c=1:20
    q=p; q.theta=[-1;0;1]*D(a)*pi/180; q.eps=deg2rad([0.5;0.5*rh(b);0.5*rh(b)]).^2; Hc=gen_channel(q,p.seed+c-1);
    [~,sc]=evalc('solve_goal(''exact'',q,Hc,o)'); bc=recover_rank1(sc,q,Hc); rr=eval_goal(sc,q,Hc);
    if rr.valid, sens(a,b,c)=norm(bc.WS,'fro')^2/p.PT; end
end, end, end
save_result('beampattern',struct('th',th,'P',P,'Pc',Pc,'Ps',Ps,'Pu',Pu,'sens',sens,'rcrb',rc,'share',share,'name',{nm}));
plot_beampattern;
end
