function Q=check_prices()
%CHECK_PRICES Global price rule, Proposition 3(c), on the saved P-goal designs.
% From ONE design (t*, lambda*) at eps the rule bounds t* at any other eps':
%   t*(eps') >= t*(eps) / sum_i lambda_i eps'_i/eps_i.
S=load(resfile('main.mat')); [T,~,X]=main_table(S); nr=numel(S.rho); e=zeros(2*nr,3);
for a=1:2, for r=1:nr, d=0.5*S.rho(r)*ones(1,3); d(S.tight(a))=0.5; e((a-1)*nr+r,:)=(d*pi/180).^2; end, end
k=setdiff(1:2*nr,nr+find(S.rho==1)); n=0; bad=0; w=inf; L=[]; St=[];
for d=1:numel(S.D), for c=1:S.nMC
    t=reshape(squeeze(T(d,:,:,c,1)).',[],1); x=reshape(permute(X(d,:,:,c,:),[3 2 5 1 4]),[],3);
    for i=k, for j=setdiff(k,i)
        b=t(i)/sum(x(i,:).*e(j,:)./e(i,:)); g=t(j)/b-1; n=n+1; bad=bad+(g<-1e-8); w=min(w,g); L(end+1)=10*log10(1+g); St(end+1)=d; %#ok<AGROW>
    end, end
end, end
Q=struct('n',n,'bad',bad,'worst',w,'median_dB',median(L),'max_dB',max(L)); save_result('price_rule',Q);
fprintf('price rule: %d pairs, %d violations, smallest t*/bound-1 = %.1e, slack median %.2f dB, max %.2f dB\n',n,bad,w,Q.median_dB,Q.max_dB);
end
