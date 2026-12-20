function ct = certify(sol,p,H)
%CERTIFY Rigorous lower bound on t* from the dual variables of P-goal.
% No optimisation is called: only matrix products and eigenvalues.
%   For every lambda on the simplex and all x_i in R^M,
%     [F^-1]_ii >= 2 x_i(i) - x_i' F x_i.
%   With G = sum_i (lambda_i/eps_i) (adjoint of F at x_i x_i'), weak duality
%     t* >= 2 sum_i lambda_i x_i(i)/eps_i - max_{(R,W)} tr(G R), and
%     max tr(G R) <= q sum(nu) - sigma_c^2 sum_k mu_k beta_k
%   for every nu and mu >= 0 with
%     D(nu) + sum_j mu_j beta_j Q_j - mu_k Q_k - G >= 0 for all k, and
%     D(nu) + sum_j mu_j beta_j Q_j - G >= 0.
% Solver noise is repaired by shifting nu until these inequalities hold.
N=p.N; M=p.M; d=sol.dual; K=numel(d.mu); q=p.PT/N;
lam=zeros(M,1); x=zeros(M,M);
for i=1:M
    Z=(d.Z{i}+d.Z{i}.')/2; s=Z(M+1,M+1);
    lam(i)=d.en(i)*s;                       % multiplier (price) of target i
    x(:,i)=-Z(1:M,M+1)/max(s,realmin);      % scaled x_i ~ (cF)^-1 e_i
end
lam=max(lam,0)/sum(max(lam,0)); x=x*d.c;    % back to the units of F
op=fim_operator(p); G=zeros(N); const=0;
for i=1:M
    if lam(i)==0, continue; end
    g=reshape(x(:,i)*x(:,i).',1,[])*op.B;   % real-linear map, entry order of R(:)
    Gi=reshape(g,N,N).';  G=G+lam(i)/p.eps(i)*(Gi+Gi')/2;
    const=const+2*lam(i)*x(i,i)/p.eps(i);
end
% multipliers of the scaled problem -> original units
S=1/d.e0*d.c;                               % objective scale
nu=abs(S)/q*real(d.nu(:)); mu=zeros(K,1); Q=zeros(N,N,K); beta=zeros(K,1);
for k=1:K
    h=H(k,:)'; Q(:,:,k)=h*h'; beta(k)=p.Gamma(k)/(1+p.Gamma(k));
    mu(k)=max(0,real(d.mu(k)))*S/(q*real(h'*h));
end
best=-Inf; sh=NaN;
for sgn=[-1 1]                              % CVX sign convention of equalities
    A=diag(sgn*nu)-G; for k=1:K, A=A+mu(k)*beta(k)*Q(:,:,k); end
    m=min(real(eig((A+A')/2)));
    for k=1:K, B=A-mu(k)*Q(:,:,k); m=min(m,min(real(eig((B+B')/2)))); end
    shift=max(0,-m)*(1+1e-12);
    lb=const-(q*(sum(sgn*nu)+N*shift)-p.sigma_c2*sum(mu.*beta));
    if lb>best, best=lb; sh=shift; ct.nu=sgn*nu+shift; end
end
F=build_fim(sol.R,p,op); C=F\eye(M); tp=max(diag(C)./p.eps(:));
ct.lambda=lam; ct.mu=mu; ct.lower=best; ct.upper=tp; ct.shift=sh;
ct.relgap=(tp-best)/tp; ct.G=G;
end
