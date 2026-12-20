function plot_beampattern()
%PLOT_BEAMPATTERN Figure of run_beampattern.m from the saved result.
Q=load(resfile('beampattern.mat')); th=Q.th; K=size(Q.Pu,1);
col=[0.84 0.37 0;0.5 0.5 0.5;0 0 0]; ls={'-','--','-'};
cu=[0 .35 .70;.84 .37 0;0 .6 .45;.75 .15 .45;.35 .70 .90;.80 .60 0];
h=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 17.6 7.2]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on; box on; grid on
for j=1:3, plot(th,Q.P(j,:),ls{j},'Color',col(j,:),'LineWidth',1.5); end
marks(); legend(strrep(Q.name,'P-exact','P-goal'),'Location','southoutside','Orientation','horizontal','IconColumnWidth',14);
title('(a) Total pattern','FontWeight','normal');
nexttile; hold on; box on; grid on
for k=1:K, plot(th,Q.Pu(k,:),'-','Color',cu(k,:),'LineWidth',1); end
plot(th,Q.P(3,:),'-','Color','k','LineWidth',1.6); marks();
legend([compose('User %d',1:K),{'Total'}],'Location','southoutside','NumColumns',4,'IconColumnWidth',14);
title('(b) P-goal, \rho = 4: beam of each user','FontWeight','normal');
set(findall(h,'-property','FontName'),'FontName','Times New Roman'); set(findall(h,'-property','FontSize'),'FontSize',8);
relayout(h); exportgraphics(h,fullfile(fileparts(fileparts(mfilename('fullpath'))),'figures','fig_userbeams.png'),'Resolution',300); close(h);
end
function marks()
for x=[-7 0 7], xline(x,'r:','LineWidth',1,'HandleVisibility','off'); end
xlabel('Angle [deg]'); ylabel('Beampattern [dBm]'); xlim([-30 30]); ylim([0 46]);
end
