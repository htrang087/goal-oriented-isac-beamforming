function [T,V,X] = main_table(S)
%MAIN_TABLE Arrange RUN_MAIN output: T(D,tight,rho,channel,method) = max_i CRB_i/eps_i.
nm=numel(S.meth); T=nan(numel(S.D),2,numel(S.rho),S.nMC,nm); V=nan(size(T)); X=nan(numel(S.D),2,numel(S.rho),S.nMC,3);
for j=1:numel(S.out)
    r=S.out{j}; g=r.tag; V(g(1),g(2),g(3),g(4),g(5))=r.valid;
    if r.valid, T(g(1),g(2),g(3),g(4),g(5))=r.tmax; end
    if g(5)==1, X(g(1),g(2),g(3),g(4),:)=r.lambda; end
end
k=S.rho==1; T(:,2,k,:,:)=T(:,1,k,:,:); X(:,2,k,:,:)=X(:,1,k,:,:);   % same problem at rho=1
end
