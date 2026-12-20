function sol = solve_goal(method,p,H,opts)
%SOLVE_GOAL All designs of the final study under one common feasible set.
%   Feasible set (same for every method, lifted variables R and W_k):
%     diag(R) = P_T/N,  W_k >= 0,  R - sum_k W_k >= 0,
%     h_k^H W_k h_k - beta_k h_k^H R h_k >= beta_k sigma_c^2,
%     beta_k = Gamma_k/(1+Gamma_k).
%   Methods (E = diag(eps)):
%     'exact'  min t     s.t. [F e_i; e_i' eps_i t] >= 0      (P-goal; P-exact if eps is equal)
%     'weig'   max tau   s.t. E^(1/2) F E^(1/2) >= tau I      (weighted P-eig)
%     'eig'    max tau   s.t. F >= tau I                      (P-eig, Zhao)
%     'wdiag'  max tau   s.t. eps_i F_ii >= tau               (weighted P-diag)
%     'wsum'   min sum_i w_i u_i, [F e_i; e_i' eps_i u_i] >= 0 (weighted sum)
%              w = opts.w (default ones(M,1)/M)
%     'drop'   as 'exact' without the requirement of target opts.skip
%     'free'   min CRB_i/eps_i of target i = opts.skip while the others keep
%              CRB_j/eps_j <= opts.tcap (best accuracy of target i at no cost)
%     'ba'     beampattern matching, Liu et al. 2020, eq. (14), w_c = 1
%   opts.nocomm = true drops the users (sensing-only reference).
%   For 'exact' the dual variables are returned (sol.dual) for CERTIFY.
if nargin<4, opts=struct; end
w=[]; if isfield(opts,'w'), w=opts.w(:); end
skip=0; if isfield(opts,'skip'), skip=opts.skip; end
tcap=NaN; if isfield(opts,'tcap'), tcap=opts.tcap; end
nocomm=isfield(opts,'nocomm') && opts.nocomm;
opts=isac_options(opts); validate_params(p,H);
N=p.N; M=p.M; K=p.K; if nocomm, K=0; end
q=p.PT/N; if isempty(w), w=ones(M,1)/M; end
sol=struct('method',method,'status','NotRun','success',false,'t',NaN, ...
    'bound',NaN,'R',nan(N),'Wk',zeros(N,N,p.K),'solve_time',0,'dual',[]);
op=fim_operator(p); c=1/max(diag(build_fim(q*eye(N),p,op)));
e0=exp(mean(log(p.eps))); en=p.eps(:)/e0;       % normalised requirements
if strcmp(method,'ba')                          % desired pattern: 10 deg beams
    g=(-90:90)*pi/180; Ag=zeros(N,numel(g)); for k=1:numel(g), Ag(:,k)=steering(g(k),N); end
    At=zeros(N,M); for i=1:M, At(:,i)=steering(p.theta(i),N); end
    d0=double(any(abs(g-p.theta(:))<=5*pi/180+1e-9,1)).'; [pa,pb]=find(triu(ones(M),1));
end
timer=tic;
try
cvx_clear
if opts.quiet, cvx_begin sdp quiet; else, cvx_begin sdp; end
    cvx_solver(opts.solver); cvx_precision(opts.precision);
    variable Rn(N,N) hermitian
    if K>0, variable V(N,N,K) hermitian semidefinite
    end
    variable tau
    variable u(M)
    variable bs
    dual variable dnu
    dual variable dmu{K+1}
    dual variable dZ{M}
    expression Fs(M,M)
    Fs=c*q*build_fim(Rn,p,op);
    if any(strcmp(method,{'weig','eig','wdiag'})), maximize(tau)
    elseif strcmp(method,'wsum'), minimize(w.'*u)
    elseif strcmp(method,'ba')
        Pg=real(sum(conj(Ag).*(Rn*Ag),1)).'/N; Pc=sum(conj(At(:,pb)).*(Rn*At(:,pa)),1).'/N;
        minimize(sum_square(bs*d0-Pg)/numel(g)+sum_square_abs(Pc)*2/(M^2-M))
    else, minimize(tau)
    end
    subject to
        dnu : real(diag(Rn))==ones(N,1);
        if K>0, Rn-sum(V,3)>=0; else, Rn>=0; end
        for k=1:K
            h=H(k,:)'; hn=real(h'*h); Q=(h*h')/hn;
            beta=p.Gamma(k)/(1+p.Gamma(k));
            dmu{k} : real(trace(Q*V(:,:,k)))-beta*real(trace(Q*Rn)) ...
                >= beta*p.sigma_c2/(q*hn);
        end
        switch method
            case 'exact'
                for i=1:M
                    ei=zeros(M,1); ei(i)=1;
                    dZ{i} : [Fs,ei;ei.',en(i)*tau]>=0;
                end
            case 'drop'
                for i=setdiff(1:M,skip)
                    ei=zeros(M,1); ei(i)=1;
                    [Fs,ei;ei.',en(i)*tau]>=0;
                end
            case 'free'
                for i=1:M
                    ei=zeros(M,1); ei(i)=1;
                    if i==skip, [Fs,ei;ei.',en(i)*tau]>=0; else, [Fs,ei;ei.',en(i)*tcap*e0/c]>=0; end
                end
            case 'ba'
            case 'wsum'
                for i=1:M
                    ei=zeros(M,1); ei(i)=1;
                    [Fs,ei;ei.',en(i)*u(i)]>=0;
                end
            case 'eig',  Fs-tau*eye(M)>=0;
            case 'weig', D=diag(sqrt(en)); D*Fs*D-tau*eye(M)>=0;
            case 'wdiag', for i=1:M, en(i)*Fs(i,i)>=tau; end
            otherwise, error('Unknown method %s',method);
        end
cvx_end
sol.status=cvx_status; sol.success=ismember(cvx_status,{'Solved','Inaccurate/Solved'});
if sol.success
    sol.R=q*full(Rn); sol.R=(sol.R+sol.R')/2;
    if K>0, sol.Wk=q*full(V); end
    if any(strcmp(method,{'weig','wdiag'})), f=e0/c*1; sol.t=f*cvx_optval; sol.bound=f*cvx_optbnd;
    elseif strcmp(method,'eig'), sol.t=cvx_optval/c; sol.bound=cvx_optbnd/c;
    else, sol.t=c/e0*cvx_optval; sol.bound=c/e0*cvx_optbnd;
    end
    if strcmp(method,'exact')
        d=struct('nu',dnu,'mu',zeros(K,1),'Z',{cell(M,1)},'c',c,'q',q,'e0',e0,'en',en);
        for k=1:K, d.mu(k)=dmu{k}; end
        for i=1:M, d.Z{i}=full(dZ{i}); end
        sol.dual=d;
    end
end
catch ex
    sol.status='Error'; sol.message=ex.message; cvx_clear
end
sol.solve_time=toc(timer);
end
