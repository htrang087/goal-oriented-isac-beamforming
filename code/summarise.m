function summarise()
%SUMMARISE Print and save every number used in the paper and slides.
fid=fopen(resfile('SUMMARY.txt'),'w'); pr=@(varargin) both(fid,varargin{:});
S=load(resfile('main.mat')); [T,V,X]=main_table(S); nm=S.meth;
pr('== MAIN: %d solves, N=32, K=6, %d channels\n',numel(S.out),S.nMC);
o=[]; for j=1:numel(S.out), o=[o;S.out{j}.valid,S.out{j}.sinr_margin_dB,S.out{j}.power_relerr,S.out{j}.mineig_res,S.out{j}.mineig_WS,S.out{j}.relgap,strcmp(S.out{j}.status,'Solved'),S.out{j}.time,S.out{j}.rank_max]; end %#ok<AGROW>
pr('valid %d/%d | Solved %d, Inaccurate/Solved or other %d | worst SINR margin %.2e dB | worst power err %.1e | min eig(R-sumW) %.2e mW | min eig(WsWs) %.2e mW\n', ...
    sum(o(:,1)),size(o,1),sum(o(:,7)),sum(~o(:,7)),min(o(:,2)),max(o(:,3)),min(o(:,4)),min(o(:,5)));
pr('P-goal certified relative gap (method ''exact'' in the code): max %.2e, median %.2e, min %.2e (n=%d) | solve time median %.2f s | max rank %d\n',max(o(:,6)),median(o(:,6),'omitnan'),min(o(:,6)),sum(~isnan(o(:,6))),median(o(:,8)),max(o(:,9)));
for d=1:numel(S.D), for ti=1:2
    pr('\nDelta=%.4g deg, tight target %d. Loss to P-goal, mean of dB values [max] over channels (the paper uses dB of the mean ratio, see LOSS); last columns t* mean, price of targets\n rho',S.D(d),ti); pr('%18s',nm{2:end}); pr('\n');
    for r=1:numel(S.rho)
        te=squeeze(T(d,ti,r,:,1)); pr('%4.2f',S.rho(r));
        for m=2:numel(nm), l=10*log10(squeeze(T(d,ti,r,:,m))./te); pr('   %6.3f [%6.3f]',mean(l,'omitnan'),max(l)); end
        pr('   %.4f  %s\n',mean(te,'omitnan'),mat2str(squeeze(mean(X(d,ti,r,:,:),4,'omitnan')).',2));
    end
end, end
pr('invalid by method: '); for m=1:numel(nm), v=V(:,:,:,:,m); pr('%s %d  ',nm{m},sum(v(:)==0)); end, pr('\n');
Q=load(resfile('zhao.mat')); pr('\n== REPRODUCTION, targets -45 0 60 deg, one channel: root-CRB [rad] | [deg] | beampattern at the targets over P_T [dB]\n');
G=[Q.out Q.outg]; n=[Q.name Q.nameg]; for j=1:numel(G), for i=1:3, a=steering(Q.p.theta(i),Q.p.N); z(i)=10*log10(real(a'*G{j}.R*a)/Q.p.PT); end, pr('%-9s %s | %s | %s\n',n{j},mat2str(sqrt(G{j}.crb),4),mat2str(sqrt(G{j}.crb)*180/pi,4),mat2str(z,3)); end %#ok<AGROW>
pr('requirements 0.5 1 1 deg: t of W. T.M., W. P-diag, W. P-eig, P-goal: %s\n',mat2str(cellfun(@(x) x.tmax,Q.outg),4));
pr('relaxation printed by Zhao: %s; with R>=0 only: %s, min eig(R-sumW) %.2e mW, root-CRB %.4f deg\n',Q.ablation.printed_status,Q.ablation.psd_status,Q.ablation.mineig,Q.ablation.rcrb_deg);
L=load(resfile('loss.mat')); pr('\n== LOSS to P-goal, 10log10 of the mean ratio [dB]; exact0 = P-exact (equal requirements); last columns: channels with all goals met\n');
k=2:numel(L.name); for d=1:3, for t=1:2, pr('Delta=%g, tight target %d\n rho %s | %s\n',L.D(d),t,sprintf('%8s',L.name{k}),sprintf('%7s',L.name{:})); for r=1:numel(L.rho), pr('%4.2f %s | %s\n',L.rho(r),sprintf('%8.3f',L.mean(d,t,r,k)),sprintf('%7d',L.met(d,t,r,:))); end, end, end
pr('worst channel over all cases: %s\n',mat2str(squeeze(max(L.max(:,:,:,k),[],[1 2 3])).',4));
Q=load(resfile('separation.mat')); pr('\n== SEPARATION (500 instances): D, mean loss P-diag, P-eig, worst P-diag, P-eig [dB]\n'); pr('%6.2f %7.3f %7.3f %7.3f %7.3f\n',[Q.D(:) Q.loss Q.lossmax].');
Q=load(resfile('sweeps.mat')); T=cell2mat(cellfun(@(x) x.tag,Q.out(:),'uni',0)); v=cellfun(@(x) x.valid,Q.out(:)); pr('\n== SWEEPS: %d of %d valid; mean root-CRB of targets 1 2 3 [rad]\n',sum(v),numel(v));
[u,~,g]=unique(T(:,[1 5 2 3]),'rows'); for j=1:size(u,1), q=find(g==j&v); pr('exp %d method %d K=%2d SINR %2d dB: %s (%d channels)\n',u(j,:),sprintf('%.5f ',mean(sqrt(cell2mat(cellfun(@(x) x.crb,Q.out(q),'uni',0))),1)),numel(q)); end
Q=load(resfile('free.mat')); pr('\n== FREE REQUIREMENT: rho_c median [min, max], one-solve estimate median; %d of %d ok\n',sum(Q.ok(:)==1),numel(Q.ok));
for i=1:2, for d=1:numel(Q.D), x=Q.rc(:,i,d); pr('tight target %d, D=%5.2f: %.3f [%.3f, %.3f], %.3f\n',i,Q.D(d),median(x,'omitnan'),min(x),max(x),median(Q.lo(:,i,d),'omitnan')); end, end
C=Q.check; pr('check, n=%d: t*/t_free-1 max %.1e at 0.98 rho_c, min %.1e at 1.02 rho_c; price max %.1e and min %.1e\n',size(C,1),max(C(:,1)),min(C(:,2)),max(C(:,3)),min(C(:,4)));
Q=load(resfile('price_rule.mat')); pr('\n== PRICE RULE: %d pairs, %d violations, smallest t*/bound-1 %.1e, slack median %.2f dB, max %.2f dB\n',Q.n,Q.bad,Q.worst,Q.median_dB,Q.max_dB);
Q=load(resfile('unequal.mat')); pr('\n== UNEQUAL SINR (10 dB for 3 users, 20 dB for 3): valid %d/%d, mean t* equal %.4f, unequal %.4f; loss [dB] %s\n equal %s\n unequal %s\n',Q.valid,Q.n,mean(Q.T(1,:,1)),mean(Q.T(2,:,1)),strjoin(Q.meth,' '),mat2str(Q.loss(1,:),3),mat2str(Q.loss(2,:),3));
for f={'mle_channels_m10','mle_channels_m5'}, Q=load(resfile([f{1} '.mat'])); w=squeeze(max(Q.ratio,[],2)); pr('\n== ML at %g dBm, 20 channels: worst error over requirement, mean min max, channels meeting the requirements\n',Q.noise_dBm); for a=1:4, pr('%-6s %.3f %.3f %.3f %d\n',Q.meth{a},mean(w(a,:)),min(w(a,:)),max(w(a,:)),sum(w(a,:)<=1)); end, end
Q=load(resfile('mle_channels.mat')); w=squeeze(max(Q.ratio,[],2)); wr=squeeze(max(Q.rcrb_ratio,[],2)); pr('\n== ML at 0 dBm, 20 channels: worst RMSE/requirement mean [min, max], channels meeting the goals, root-CRB/requirement\n');
for a=1:4, pr('%-6s %.3f [%.3f, %.3f] %d %.3f | P-goal better on %d channels\n',Q.meth{a},mean(w(a,:)),min(w(a,:)),max(w(a,:)),sum(w(a,:)<=1),mean(wr(a,:)),sum(w(1,:)<w(a,:))); end
if isfile(resfile('tradeoff.mat'))
    Q=load(resfile('tradeoff.mat')); [A,B,ref]=trade_table(Q); pr('\n== TRADEOFF: sensing cost in dB relative to sensing-only, mean over channels [feasible/total]\n');
    for c=1:size(Q.NK,1), pr('N=%d K=%d ref t=%.4f: ',Q.NK(c,:),ref(c)); for g=1:numel(Q.G), pr(' %gdB: %.3f [%d/%d]',Q.G(g),A(c,g),B(c,g),Q.nMC); end, pr('\n'); end
    st=cellfun(@(x) x.status,Q.out,'uni',0); [u,~,k]=unique(st); for j=1:numel(u), pr('  status %s: %d\n',u{j},sum(k==j)); end
    for j=1:numel(Q.out), if strcmp(Q.out{j}.status,'Failed'), g=Q.out{j}.tag; pr('  Failed: N=%d K=%d Gamma=%g dB channel %d\n',Q.NK(g(1),:),Q.G(g(2)),g(3)); end, end
end
if isfile(resfile('mismatch.mat'))
    Q=load(resfile('mismatch.mat')); pr('\n== MISMATCH rho=2: mean over channels and errors of 10log10(max ratio at true angle), dB change from sigma=0\n');
    for d=1:numel(Q.D), for m=1:numel(Q.meth), pr('Delta=%g %-6s',Q.D(d),Q.meth{m}); z=10*log10(squeeze(Q.T(d,m,:,:,:))); for s=1:numel(Q.sig), pr('  s=%.2f: %.2f dB',Q.sig(s),mean(z(s,:),'omitnan')); end, pr('\n'); end, end
end
if isfile(resfile('mle.mat'))
    Q=load(resfile('mle.mat')); pr('\n== MLE, %d trials: RMSE / root-CRB per target [deg]\n',Q.nTrial);
    for a=1:3, for n=1:numel(Q.noise_dB), pr('%-6s noise %4g dBm: rmse %s crb %s ratio %s edge %.3f\n',Q.meth{a},Q.noise_dB(n),mat2str(Q.rmse(a,:,n),4),mat2str(Q.crb(a,:,n),4),mat2str(Q.rmse(a,:,n)./Q.crb(a,:,n),3),Q.edge_rate(a,n)); end, end
end
if isfile(resfile('timing.mat'))
    Q=load(resfile('timing.mat')); pr('\n== TIMING (one thread, same instances), median s of P-goal, W. P-eig, W. P-diag\n'); for c=1:size(Q.C,1), pr('N=%d K=%d %.2f %.2f %.2f\n',Q.C(c,:),median(Q.T(c,:,:),2,'omitnan')); end
end
if isfile(resfile('scaling.mat'))
    Q=load(resfile('scaling.mat')); pr('\n== SCALING (one thread), median s\n'); for c=1:size(Q.C,1), pr('N=%d K=%d %.2f\n',Q.C(c,:),median(Q.T(c,:),'omitnan')); end
end
if isfile(resfile('convergence.mat'))
    Q=load(resfile('convergence.mat')); pr('\n== CONVERGENCE t*=%.8f lower=%.8f gap=%.2e, SDPT3 iterations %d\nprice iteration (lower, upper, lambda):\n',Q.t,Q.lower,Q.relgap,size(Q.it,1)-1); for k=1:size(Q.price,1), pr('%2d %.7f %.7f  %s\n',k,Q.price(k,1:2),mat2str(Q.price(k,3:5),4)); end
end
if isfile(resfile('beampattern.mat'))
    Q=load(resfile('beampattern.mat')); pr('\n== BEAMPATTERN Delta=7 deg, channel 1: pattern at -7, 0, 7 deg [dBm] | root-CRB [deg]\n');
    for j=1:3, pr('%-22s %s | %s\n',Q.name{j},mat2str(interp1(Q.th,Q.P(j,:),[-7 0 7]),4),mat2str(Q.rcrb(j,:),3)); end
    pr('P-goal, rho=4, user beams at the targets [dBm]:\n'); for k=1:size(Q.Pu,1), pr('  user %d %s\n',k,mat2str(interp1(Q.th,Q.Pu(k,:),[-7 0 7]),3)); end
    pr('share of P_T in dedicated sensing beams: largest %.1e over %d P-goal designs (Delta 2.75 and 7, rho 1 and 4, 20 channels)\n',max(Q.sens(:)),sum(~isnan(Q.sens(:))));
end
pr('\n== UNIT TESTS: run test_final (price against elasticity, 5.6e-07) and test_identities (FIM against finite differences, 8.4e-11)\n');
fclose(fid);
end
function both(fid,varargin), fprintf(varargin{:}); fprintf(fid,varargin{:}); end
