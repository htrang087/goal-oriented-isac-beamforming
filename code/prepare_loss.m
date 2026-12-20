function prepare_loss()
%PREPARE_LOSS Loss tables from saved designs; no new solve.
% loss.mat: 10 log10 of the mean ratio to P-goal, averaged over the channels.
% P-exact, the equal-requirement design, is the rho=1 design of the same channel.
S=load(resfile('main.mat')); [T,~,~]=main_table(S); nm=[S.meth {'exact0'}]; T(:,:,:,:,6)=nan; R=cell(numel(S.D),S.nMC);
for j=1:numel(S.out), g=S.out{j}.tag; if g(5)==1 && S.rho(g(3))==1, R{g(1),g(4)}=S.out{j}.crb; end, end
for d=1:numel(S.D), for t=1:2, for r=1:numel(S.rho), for c=1:S.nMC
    e=(0.5*S.rho(r)*pi/180)^2*ones(1,3); e(S.tight(t))=(0.5*pi/180)^2; T(d,t,r,c,6)=max(R{d,c}./e);
end, end, end, end
X=T./T(:,:,:,:,1); L=struct('rho',S.rho,'D',S.D,'name',{nm},'mean',squeeze(10*log10(mean(X,4))),'max',squeeze(10*log10(max(X,[],4))),'met',squeeze(sum(T<=1,4)),'nMC',S.nMC);
save_result('loss',L);
end
