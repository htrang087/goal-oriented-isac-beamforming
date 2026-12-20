function demo_requirement(d_before,d_after,live)
%DEMO_REQUIREMENT Change only the requirement of target 1 and re-optimise.
% demo_requirement            solves both cases live (about 12 s)
% demo_requirement(1,0.3)     tries another requirement in degrees
% demo_requirement(1,0.5,false) replays the saved solution (backup)
if nargin<1, d_before=1; end
if nargin<2, d_after=0.5; end
if nargin<3, live=true; end
f=resfile('demo_backup.mat');
if live
    setup_cvx([],'sdpt3'); p=zhao_params(); p.theta=[-7;0;7]*pi/180; H=gen_channel(p,p.seed);
    d=[d_before d_after]; c=cell(1,2);
    for j=1:2
        p.eps=deg2rad([d(j);1;1]).^2;
        fprintf('\nRequirement of target 1: %.2f deg. Solving ... ',d(j));
        [~,s]=evalc('solve_goal(''exact'',p,H,isac_options(struct))');   % keeps messages of SDPT3 off the screen; the status is printed below
        r=eval_goal(s,p,H); ct=certify(s,p,H);
        bf=recover_rank1(s,p,H); m=evaluate_solution(s,bf,p,H);
        c{j}=struct('R',s.R,'rcrb',sqrt(r.crb)*180/pi,'delta',[d(j) 1 1],'t',r.tmax, ...
            'sinr',m.sinr_dB,'lam',ct.lambda,'gap',ct.relgap,'time',s.solve_time,'p',p);
        fprintf('%.1f s, solver status %s\n  t* = %.4f (requirements %s), certified gap %.1e\n',s.solve_time,s.status,r.tmax, ...
            ternary(r.tmax<=1,'met','NOT met'),ct.relgap);
        fprintf('  root-CRB  [%s] deg\n  prices    [%s]\n  SINR      [%s] dB\n',sprintf(' %.3f',c{j}.rcrb), ...
            sprintf(' %.2f',ct.lambda),sprintf(' %.2f',m.sinr_dB));
    end
    if isequal(d,[1 0.5]), save(f,'c'); end
else
    L=load(f); c=L.c; fprintf('Replaying the saved solution.\n');
end
col=[0 0 1;1 0 0]; nm={sprintf('$\\delta_1=%.2g^\\circ$',c{1}.delta(1)),sprintf('$\\delta_1=%.2g^\\circ$',c{2}.delta(1))}; fprintf('t*: %.3f -> %.3f\n',c{1}.t,c{2}.t);
h=figure('Color','w','Units','centimeters','Position',[1 1 34 12],'DefaultTextInterpreter','latex','DefaultLegendInterpreter','latex','DefaultAxesTickLabelInterpreter','latex','DefaultAxesFontSize',19,'DefaultTextFontSize',19,'DefaultLegendFontSize',17); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; b=bar([c{1}.rcrb;c{2}.rcrb].'); hold on; for j=1:2, b(j).FaceColor=col(j,:); end
drawnow; for j=1:2, for i=1:3, r=plot(b(j).XEndPoints(i)+[-.15 .15],c{j}.delta(i)*[1 1],'k-','LineWidth',2.5); end, end
set(gca,'XTickLabel',{'$-7^\circ$','$0^\circ$','$7^\circ$'},'YGrid','on'); xtickangle(0); xlabel('Target'); ylabel('Root-CRB (deg)'); legend([b r],[nm {'Requirement'}],'Location','northwest'); ylim([0 1.7]);
nexttile; hold on; box on; grid on; th=linspace(-20,20,801)*pi/180; for j=1:2
    P=zeros(size(th)); for k=1:numel(th), a=steering(th(k),32); P(k)=real(a'*c{j}.R*a); end
    plot(th*180/pi,10*log10(P),'Color',col(j,:),'LineWidth',1.6); end
xlabel('$\theta$ (deg)'); ylabel('Transmit power (dBm)'); ylim([5 46]); legend(nm,'Location','south');
nexttile; b=bar([c{1}.sinr c{2}.sinr]); for j=1:2, b(j).FaceColor=col(j,:); end
yline(15,'k-','LineWidth',2); set(gca,'YGrid','on'); ylim([0 20]); xtickangle(0); xlabel('User'); ylabel('SINR (dB)');
relayout(h); if ~isequal([d_before d_after],[1 0.5]), return; end      % keep the figure of the slides
exportgraphics(h,fullfile(fileparts(fileparts(mfilename('fullpath'))),'figures','fig_demo.pdf'),'ContentType','vector');
end
function o=ternary(c,a,b), if c, o=a; else, o=b; end, end
