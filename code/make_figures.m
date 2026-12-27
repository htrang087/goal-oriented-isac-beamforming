function make_figures(which,mode)
%MAKE_FIGURES Every figure of the paper and slides from the saved results.
% One vector PDF per panel, LaTeX text, basic MATLAB colours, no text above the axes:
% the panel letters (a), (b) and the explanations are set in LaTeX below the figure.
% make_figures(names,'slides') writes the same figures with larger text to figures/slides.
all={'beampattern','bars','sinr','users','separation','main','free','conv','mle','mismatch'};
if nargin<1 || isempty(which), which=all; end, which=cellstr(which);
sl=nargin>1 && strcmp(mode,'slides'); restore=onCleanup(@() setappdata(0,'isac_font_scale',1)); %#ok<NASGU>
for j=1:numel(which)
    K=1; if sl, K=1.45; if strcmp(which{j},'bars'), K=1.25; elseif strcmp(which{j},'beampattern'), K=1.15; end, end
    setappdata(0,'isac_font_scale',K); feval(['f_' which{j}]); end
end
function s=sty(n)                                   % one colour, line and marker per design in all figures
T={'O.B.','k','-','none';'B.A.','k',':','none';'T.M.','g','-','s';'T.M.-echo','m','-','v';'P-eig','r','-','o';'P-exact','b','--','d';'P-diag','k','-.','s'; ...
   'P-goal','k','-','^';'T.M.-req','g','-','s';'W. P-eig','m','-','v';'W. P-diag','k','-.','s'};
k=strcmp(T(:,1),n); c=struct('k',[0 0 0],'r',[1 0 0],'b',[0 0 1],'g',[0 0.5 0],'m',[1 0 1]);
s={'Color',c.(T{k,2}),'LineStyle',T{k,3},'Marker',T{k,4},'MarkerFaceColor','w','MarkerSize',5,'LineWidth',1.2,'DisplayName',lab(n)};
end
function t=lab(n)                                   % design name with its source; numbers of the reference list of the paper
R={'O.B.','[4]';'B.A.','[16]';'T.M.','[3]';'T.M.-echo','[4]';'P-eig','[4]';'P-diag','[8]';'T.M.-req','[6]';'P-exact','(variant)';'W. P-eig','(variant)';'W. P-diag','(variant)';'P-goal','(proposed)'};
t=[n ' ' R{strcmp(R(:,1),n),2}]; if fscale>1, t=strrep(t,' (variant)',''); end
end
function t=ticks(n)                                 % the same in two rows for the bar charts
t=cellfun(@(x) regexprep(x,'^(.*) (\S+)$','\\begin{tabular}{c}$1\\\\[-0.5mm]{$2}\\end{tabular}'),cellfun(@lab,n,'uni',0),'uni',0);
end
function [h,ax]=panel(w,t,xl,yl)
% empty axes of w x t cm; all panels of the same size have the same margins
h=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 w t],'DefaultTextInterpreter','latex','DefaultLegendInterpreter','latex','DefaultAxesTickLabelInterpreter','latex', ...
    'DefaultAxesFontSize',9,'DefaultTextFontSize',9,'DefaultLegendFontSize',8,'DefaultLegendFontSizeMode','manual','DefaultAxesLabelFontSizeMultiplier',1);
L=1.4*fscale; B=1.25*fscale; ax=axes('Parent',h,'Units','centimeters','Position',[L B w-L-0.25 t-B-0.2]); hold(ax,'on'); box(ax,'on'); grid(ax,'on'); xlabel(ax,xl); ylabel(ax,yl);
end
function pl(ax,x,y,st,varargin), plot(ax,x,y,st{:},varargin{:}); end
function arrow(h,ax,x,y,type)                      % arrow from (x1,y1) to (x2,y2) in data units, linear axes
q=ax.Position; f=h.Position; X=(q(1)+q(3)*(x-ax.XLim(1))/diff(ax.XLim))/f(3); Y=(q(2)+q(4)*(y-ax.YLim(1))/diff(ax.YLim))/f(4);
if strcmp(type,'arrow'), o={'HeadLength',5,'HeadWidth',5}; else, o={'Head1Length',5,'Head1Width',5,'Head2Length',5,'Head2Width',5}; end, annotation(h,type,X,Y,'LineWidth',0.8,o{:});
end
function ring(ax,x,y,a,b,c), v=linspace(0,2*pi,100); plot(ax,x+a*cos(v),y+b*sin(v),'-','Color',c,'LineWidth',1,'HandleVisibility','off','Clipping','off'); end
function note(ax,x,y,t,varargin), text(ax,x,y,t,'FontSize',8,'HorizontalAlignment','center',varargin{:}); end
function K=fscale(), K=getappdata(0,'isac_font_scale'); if isempty(K), K=1; end, end   % 1 for the paper, larger for the slides
function v=pick(a,b), if fscale>1, v=b; else, v=a; end, end
function d=figdir(), d=fullfile(fileparts(fileparts(mfilename('fullpath'))),'figures'); if fscale>1, d=fullfile(d,'slides'); end, if ~isfolder(d), mkdir(d); end, end
function enlarge(h), o=findall(h,'-property','FontSize'); z=get(o,{'FontSize'}); for j=1:numel(o), o(j).FontSize=z{j}*fscale; end, end
function export_pdf(h,f)                             % vector PDF with exactly the size of the figure window
if ~isMATLABReleaseOlderThan('R2025a'), exportgraphics(h,f,'ContentType','vector','Padding','figure'); return, end
set(h,'Units','centimeters'); p=h.Position(3:4);       % older releases have no option 'Padding'
set(h,'PaperUnits','centimeters','PaperSize',p,'PaperPosition',[0 0 p]); print(h,f,'-dpdf','-vector');
end
function save_pdf(h,n)
if fscale>1, enlarge(h); end
d=figdir; ax=findall(h,'Type','axes'); lg=findall(h,'Type','legend'); for q=lg.', if isprop(q,'IconColumnWidth'), q.IconColumnWidth=16; else, q.ItemTokenSize=[16 18]; end, end   % property since R2024b
for R=[ax.XAxis ax.YAxis], if strcmp(R.Scale,'linear')&&strcmp(R.TickLabelsMode,'auto'), R.TickLabelFormat='$%g$'; end, end   % math minus signs
set(findall(h,'Type','ConstantLine'),'Alpha',1); drawnow; relayout(h); export_pdf(h,fullfile(d,[n '.pdf'])); close(h);
end
function f_beampattern()
% Setting of Zhao et al., Fig. 2.
Q=load(resfile('zhao.mat')); th=-90:0.1:90; A=zeros(32,numel(th)); for k=1:numel(th), A(:,k)=steering(th(k)*pi/180,32); end
pat=@(R) 10*log10(real(sum(conj(A).*(R*A),1))/Q.p.PT);
D={{'O.B.',Q.out{1};'B.A.',Q.out{2};'T.M.',Q.out{3};'T.M.-echo',Q.out{4};'P-eig',Q.out{5};'P-exact',Q.out{6}},{'O.B.',Q.out{1};'P-eig',Q.out{5};'P-exact',Q.out{6};'P-goal',Q.outg{4}}};
for a=1:2
    [h,ax]=panel(8.8,6.4,'$\theta$ (deg)','$P(\theta)/P_T$ (dB)'); d=D{a};
    for j=1:size(d,1), pl(ax,th,pat(d{j,2}.R),sty(d{j,1}),'Marker','none'); end, set(findobj(ax,'DisplayName',lab('O.B.')),'LineStyle','-.');
    xlim(ax,[-90 90]); ylim(ax,[-55 15]); xticks(ax,-90:30:90); xtickangle(ax,0); yticks(ax,-50:10:10); if a==1, legend(ax,'Location','south','NumColumns',2); else, legend(ax,'Location','southeast');
        q=ax.Position; in=axes('Parent',h,'Units','centimeters','Position',[q(1)+0.65 q(2)+0.45 2.35 1.75]); hold(in,'on'); box(in,'on'); grid(in,'on');   % zoom at target 1
        for j=2:size(d,1), pl(in,th,pat(d{j,2}.R),sty(d{j,1}),'Marker','none'); end
        xlim(in,[-51 -33]); ylim(in,[0 12]); xticks(in,[-50 -45 -40 -35]); yticks(in,[0 5 10]); in.FontSize=7; in.XAxis.TickLabelRotation=0;
        g=[pat(Q.out{5}.R);pat(Q.outg{4}.R)]; g=g(:,abs(th+45)<1e-9); fprintf('gain of P-goal over P-eig at -45 deg: %.2f dB\n',diff(g)); arrow(h,in,[-45 -45],g.','doublearrow'); text(in,-39.6,8.6,sprintf('$%.1f$ dB',diff(g)),'FontSize',7);
        plot(ax,[-51 -33 -33 -51 -51],[0 0 12 12 0],'k-','LineWidth',0.6,'HandleVisibility','off'); arrow(h,ax,[-45 -45],[-0.5 -23],'arrow'); end
    save_pdf(h,['fig_beampattern_' 'a'+a-1]);
end
end
function f_bars()
% Setting of Zhao et al., Fig. 3.
Q=load(resfile('zhao.mat')); cc=[0 0 1;1 0 0;0 0 0]; w=0.85/3.2;
E={{Q.out,{'O.B.','B.A.','T.M.','T.M.-echo','P-eig','P-exact'},[0 2.1]},{[Q.out([3 5 6]) Q.outg(1:4)],{'T.M.','P-eig','P-exact','T.M.-req','W. P-diag','W. P-eig','P-goal'},[0 2.05]}};
for a=1:2
    [h,ax]=panel(pick(5.1+2.6*a,7.4+1.8*a),6.4,'','Root-CRB (deg)'); e=E{a}; B=cell2mat(cellfun(@(x) sqrt(x.crb)*180/pi,e{1}(:),'uni',0)); n=size(B,1); b=bar(ax,B,0.85); for i=1:3, b(i).FaceColor=cc(i,:); end
    g=b; t={'Target 1','Target 2','Target 3'};
    if a==2, for j=1:n, for i=1:3, z=plot(ax,j+(i-2)*w+[-.5 .5]*w,Q.delta(i)*[1 1],'k-','LineWidth',1.8); end, end, g=[b z]; t{4}='Requirement $\delta_i$'; end
    set(ax,'XTick',1:n,'XTickLabel',ticks(e{2}),'XGrid','off','XTickLabelRotation',0); ax.XAxis.FontSize=7.6; xlim(ax,[0.4 n+0.6]); ylim(ax,e{3}); legend(ax,g,t,'Location','northeast','NumColumns',a);
    if a==2 || fscale>1, q=cellfun(@(x) strsplit(strrep(lab(x),'(proposed)',pick('(proposed)','(ours)')),' '),e{2},'uni',0); ax.XTickLabel=[]; for j=1:n, text(ax,j,-0.05,q{j},'FontSize',7.6,'HorizontalAlignment','center','VerticalAlignment','top'); end, end
    if a==2, rectangle(ax,'Position',[3.52 0.02 3.96 1.06],'Curvature',0.15,'EdgeColor',[1 0 0],'LineWidth',1); note(ax,1.95,1.22,'All requirements met'); arrow(h,ax,[3.3 3.75],[1.2 1.09],'arrow'); end, save_pdf(h,['fig_bars_' 'a'+a-1]);
end
end
function [M,lo,hi,nv]=sweep(Q,e,K,G,m,d)
% largest root-CRB over the targets divided by d [rad]: mean, minimum, maximum and number above one over the channels
M=nan(numel(G),1); lo=M; hi=M; nv=M; T=cell2mat(cellfun(@(x) x.tag,Q.out(:),'uni',0)); v=cellfun(@(x) x.valid,Q.out(:));
for g=1:numel(G), k=find(T(:,1)==e&T(:,2)==K&T(:,3)==G(g)&T(:,5)==m&v); if numel(k)==Q.nMC, x=max(sqrt(cell2mat(cellfun(@(x) x.crb,Q.out(k),'uni',0)))./d,[],2); M(g)=mean(x); lo(g)=min(x); hi(g)=max(x); nv(g)=sum(x>1); end, end
end
function f_sinr()
% Settings of Zhao et al., Fig. 4: worst target, average over the channels.
Q=load(resfile('sweeps.mat')); G=10:2:30; r=pi/180;
E={{1,{'T.M.-echo','T.M.','P-eig','P-exact'},[2 1 3 4],[1 1 1]*r,'Largest root-CRB (deg)',[0.65 0.95]},{2,{'P-exact','P-eig','P-goal'},[2 1 3],[0.5 1 1]*r,'$\max_i\,\sqrt{\mathrm{CRB}(\theta_i)}/\delta_i$',[0.5 1.1]}};
for a=1:2
    e=E{a}; [h,ax]=panel(8.8,6.4,'SINR target $\Gamma_k$ (dB)',e{5});
    for j=1:numel(e{3}), [M,lo,hi,nv]=sweep(Q,e{1},6,G,e{3}(j),e{4}); fprintf('sinr(%s) %-8s mean %.4f to %.4f, range over all SINR %.4f to %.4f, channels above 1: %s\n','a'+a-1,e{2}{j},M(1),M(end),min(lo),max(hi),mat2str(nv')); pl(ax,G,M,sty(e{2}{j})); end
    if a==2, yline(ax,1,'k:','LineWidth',1.2,'DisplayName','Requirement'); end
    xlim(ax,[10 30]); ylim(ax,e{6}); if a==1, legend(ax,'Location','north','NumColumns',2); else, legend(ax,'Location','east','NumColumns',2); end, save_pdf(h,['fig_sinr_' 'a'+a-1]);
end
end
function f_users()
% Setting of Zhao et al., Fig. 5 (lower part), for P-exact: largest root-CRB, average over the channels.
Q=load(resfile('sweeps.mat')); cc=[0 0 0;0 0 1;1 0 0]; mk='^so'; r=[1 1 1]*pi/180; G=10:2:28; KK=[3 6 8]; va={'bottom','top'}; at=[26 22 18]; tx=[24 19 15]; dy=[0.007 -0.007 0.012];
[h,ax]=panel(8.8,5.6,'SINR target $\Gamma_k$ (dB)','Root-CRB (deg)'); xlim(ax,[10 28]); ylim(ax,[0.67 0.725]); yticks(ax,0.67:0.01:0.72);
for j=1:3
    if KK(j)==6, M=sweep(Q,1,6,G,4,r); else, M=sweep(Q,4,KK(j),G,1,r); end, fprintf('K=%d: %s\n',KK(j),mat2str(M',4));
    plot(ax,G,M,['-' mk(j)],'Color',cc(j,:),'MarkerFaceColor','w','MarkerSize',5,'LineWidth',1.2); y=M(G==at(j)); ring(ax,at(j),y,0.45,0.0028,[0 0 0]); note(ax,tx(j),y+dy(j),sprintf('$K=%d$',KK(j)),'VerticalAlignment',va{1+(dy(j)<0)}); arrow(h,ax,[tx(j)+0.5 at(j)-0.3],[y+dy(j) y+sign(dy(j))*0.0027],'arrow');
end
save_pdf(h,'fig_users');
end
function f_separation()
Q=load(resfile('separation.mat')); k=Q.D<=10;
[h,ax]=panel(8.8,6.4,'Target separation $\Delta$ (deg)','Worst-target CRB (dB)'); plot(ax,Q.D(k),10*log10(Q.mean(k,1)),'k:','LineWidth',1.2,'DisplayName','P-diag [8], predicted'); n={'P-diag','P-eig','P-exact'};
for j=1:3, pl(ax,Q.D(k),10*log10(Q.mean(k,j+1)),sty(n{j})); end, xlim(ax,[1 10]); legend(ax,'Location','northeast'); save_pdf(h,'fig_separation_a');
[h,ax]=panel(8.8,6.4,'Target separation $\Delta$ (deg)','Loss to P-exact (dB)'); for j=1:2, pl(ax,Q.D(k),Q.loss(k,j),sty(n{j})); end, xlim(ax,[1 10]); ylim(ax,[0 8]); legend(ax,'Location','northeast'); save_pdf(h,'fig_separation_b');
end
function f_main()
Q=load(resfile('loss.mat')); L={'eig','P-eig';'exact0','P-exact';'wdiag','W. P-diag';'wsum','T.M.-req';'weig','W. P-eig'};
for d=1:3
    [h,ax]=panel(5.9,5.6,'Requirement ratio $\rho$','Loss to P-goal (dB)');
    for j=1:size(L,1), k=strcmp(Q.name,L{j,1}); pl(ax,Q.rho,squeeze(Q.mean(d,1,:,k)),sty(L{j,2}),'MarkerSize',4); end
    xlim(ax,[1 4]); ylim(ax,[0 8.2]);
    if d==3, e=squeeze(Q.mean(d,1,:,strcmp(Q.name,'eig'))); arrow(h,ax,[3 3],[0.1 e(Q.rho==3)-0.25],'doublearrow'); note(ax,2.35,3.4,{'Loss from','ignoring','requirements'},'FontSize',pick(7,5.2),'BackgroundColor','w','Margin',1); end, save_pdf(h,['fig_main_' 'a'+d-1]);
end
% one legend row for the three panels
h=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 17.6 0.7]); ax=axes('Parent',h,'Position',[0 0 1 1],'XLim',[0 5],'YLim',[0 1],'Visible','off'); hold(ax,'on');
x=pick([0.10 0.82 1.94 3.10 3.92],[0.10 0.98 1.86 2.92 4.02]); for j=1:size(L,1), pl(ax,x(j)+[0 .10 .20],[.5 .5 .5],sty(L{j,2}),'MarkerIndices',2); text(ax,x(j)+.23,.5,lab(L{j,2}),'Interpreter','latex','FontSize',9); end
if fscale>1, enlarge(h); end, export_pdf(h,fullfile(figdir,'fig_main_legend.pdf')); close(h);
end
function f_free()
Q=load(resfile('free.mat')); S=load(resfile('main.mat')); [~,~,X]=main_table(S); cc=[0 0 1;1 0 0;0 0 0]; mk='osd'; k=Q.D<=10; o=@(i) {'Color',cc(i,:),'Marker',mk(i),'MarkerFaceColor','w','MarkerSize',4,'LineWidth',1.2};
[h,ax]=panel(5.9,5.6,pick('Target separation $\Delta$ (deg)','Separation $\Delta$ (deg)'),'Critical ratio $\rho_c$'); t={'Outer target 1','Middle target 2'};
for i=1:2, pl(ax,Q.D(k),median(squeeze(Q.rc(:,i,k)),1),o(i),'DisplayName',t{i}); end
yline(ax,1,'k:','LineWidth',1.2,'DisplayName','$\rho=1$'); xlim(ax,[1 10]); ylim(ax,[0 pick(3.5,7)]); xticks(ax,2:2:10); xtickangle(ax,0); legend(ax,'Location','northeast','FontSize',7); save_pdf(h,'fig_free_a');
for d=1:2
    [h,ax]=panel(5.9,5.6,'Requirement ratio $\rho$','Price $\lambda_i^\star$'); for i=1:3, pl(ax,S.rho,squeeze(mean(X(d,1,:,:,i),4,'omitnan')),o(i),'DisplayName',sprintf('Target %d',i)); end
    xlim(ax,[1 4]); ylim(ax,[0 1.1]); if d==1, legend(ax,'Location','west','FontSize',7); end, save_pdf(h,['fig_free_' 'b'+d-1]);
end
end
function f_conv()
% Relative optimality gap of both methods on one axis.
Q=load(resfile('convergence.mat')); U=cummin(Q.price(:,2)); L=cummax(Q.price(:,1)); [h,ax]=panel(8.8,6.4,'Iteration','Relative gap'); m={'MarkerFaceColor','w','MarkerSize',5,'LineWidth',1.2};
plot(ax,Q.it(:,1),Q.it(:,4)./(1+abs(Q.it(:,5))+abs(Q.it(:,6))),'b-o',m{:}); plot(ax,1:numel(U),(U-L)/Q.t,'r-s',m{:});
set(ax,'YScale','log','YMinorGrid','off','YMinorTick','off'); xlim(ax,[0 35]); ylim(ax,[1e-12 1e6]); yticks(ax,10.^(-12:3:pick(6,3))); legend(ax,{'Interior-point solver','Price iteration'},'Location','northeast'); save_pdf(h,'fig_convergence');
end
function f_mle()
Q=load(resfile('mle.mat')); yl=pick('Largest error / requirement','Error / requirement'); nm={'P-goal','','P-eig'};
[h,ax]=panel(8.8,6.4,'Sensing noise power $\sigma_s^2$ (dBm)',yl);
for a=[3 1]
    pl(ax,Q.noise_dB,squeeze(max(Q.rmse(a,:,:)./Q.delta,[],2)),sty(nm{a}),'DisplayName',[lab(nm{a}) ', ML']);
    pl(ax,Q.noise_dB,squeeze(max(Q.crb(a,:,:)./Q.delta,[],2)),sty(nm{a}),'LineStyle','--','Marker','none','DisplayName',[lab(nm{a}) ', root-CRB']);
end
yline(ax,1,'k:','LineWidth',1.2,'HandleVisibility','off'); set(ax,'YScale','log','YMinorGrid','off','YMinorTick','off'); xlim(ax,[-15 10]); ylim(ax,[pick(0.01,0.0002) 5]); yticks(ax,[0.01 0.02 0.05 0.1 0.2 0.5 1 2 5]); yticklabels(ax,{'$0.01$','$0.02$','$0.05$','$0.1$','$0.2$','$0.5$','$1$','$2$','$5$'}); if fscale>1, yticks(ax,[0.01 0.1 1]); yticklabels(ax,{'$0.01$','$0.1$','$1$'}); end, legend(ax,'Location','southeast','FontSize',7); save_pdf(h,'fig_mle_a');
% (b) average over 20 channels at three noise powers
f={'mle_channels_m10.mat','mle_channels_m5.mat','mle_channels.mat'}; o=[3 2 4 1]; M=zeros(3,4); n={'P-eig','W. P-eig','W. P-diag','P-goal'}; cc=[1 0 0;1 0 1;1 1 1;0 0 0];
for k=1:3, P=load(resfile(f{k})); W=squeeze(max(P.ratio,[],2)); M(k,:)=mean(W(o,:),2); end, disp(M);
[h,ax]=panel(8.8,6.4,'Sensing noise power $\sigma_s^2$ (dBm)',yl); b=bar(ax,M,0.85); for j=1:4, b(j).FaceColor=cc(j,:); end, r=yline(ax,1,'k--','LineWidth',1.2);
set(ax,'XTick',1:3,'XTickLabel',{'$-10$','$-5$','$0$'},'XGrid','off'); xlim(ax,[.5 3.5]); ylim(ax,[0 pick(3,3.8)]); yticks(ax,0:0.5:3); legend(ax,[b r],[cellfun(@lab,n,'uni',0) {'Requirement'}],'Location','north','NumColumns',2); save_pdf(h,'fig_mle_b');
end
function f_mismatch()
Q=load(resfile('mismatch.mat')); L={3,'P-eig';4,'W. P-diag';2,'W. P-eig';1,'P-goal'};
for d=1:2
    [h,ax]=panel(8.8,6.4,'Angle error $\sigma_\theta$ (deg)','$\max_i\,\mathrm{CRB}(\theta_i)/\varepsilon_i$ (dB)'); for j=1:4, z=10*log10(squeeze(Q.T(d,L{j,1},:,:,:))); pl(ax,Q.sig,mean(z(:,:),2,'omitnan'),sty(L{j,2})); end
    if d==1, legend(ax,'Location','northeast'); end, save_pdf(h,['fig_mismatch_' 'a'+d-1]);
end
end
