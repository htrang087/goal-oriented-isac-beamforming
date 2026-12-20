function sol = solve_isac(method,p,H,opts)
%SOLVE_ISAC Corrected SDPs in full_paper.pdf; no randomisation recovery.
% methods: ortho, trace, weighted_trace, eig, exact, goal, diag, printed, printed_psd.
% diag = diagonal-only CRB proxy (ignores target coupling):
%   max s  s.t.  eps_i [F(R_X)]_ii >= s for all i, same constraints as exact;
%   sol.t = s* = min_i eps_i [F]_ii (predicted worst CRB/eps = 1/s*).
% opts.min_Fii (optional, M-vector, original units): extra linear constraints
%   [F]_ii >= min_Fii(i); used only for the P-diag best-case diagnostic.
% printed_psd = printed plus R_X >= 0 (still without R_X - sum W_k >= 0).
% printed isolates the missing PSD constraint; Q convention and I_M are
% corrected so this ablation changes ONLY the covariance constraints.
if nargin<4, opts=struct; end
opts=isac_options(opts); validate_params(p,H);
method=char(lower(string(method)));
assert(ismember(method,{'ortho','trace','weighted_trace','eig','exact','goal','diag','printed','printed_psd'}));
N=p.N; K=p.K; M=p.M; q=p.PT/N;
sol=struct('method',method,'status','NotRun','success',false,'optval',NaN, ...
    't',NaN,'R',nan(N),'Wk',nan(N,N,K),'solve_time',0, ...
    'solver',opts.solver,'message','','slvtol',NaN,'optbound',NaN);
if strcmp(method,'ortho')
    sol.R=q*eye(N); sol.Wk=zeros(N,N,K); sol.status='SensingOnly';
    sol.success=true; sol.solver='none'; return
end
if any(sum(abs(H).^2,2)==0 & p.Gamma(:)>0)
    sol.status='Infeasible'; sol.message='Zero channel with a positive SINR target.'; return
end
if exist('cvx_begin','file')~=2, setup_cvx([],opts.solver); end
op=fim_operator(p); F0=build_fim(q*eye(N),p,op);
c=1/max(diag(F0));
assert(isfinite(c) && c>0,'Invalid FIM normalisation.');
epsRef=median(p.eps); epsNorm=p.eps(:)/epsRef;
weights=ones(M,1);
if strcmp(method,'weighted_trace'), weights=abs(p.alpha(:)).^(-2); end
wn=weights/mean(weights); sol.weights=weights; sol.fim_scale=c;
sol.power_scale=q; sol.eps_scale=epsRef;
timer=tic;
try
    cvx_clear
    if opts.quiet, cvx_begin sdp quiet; else, cvx_begin sdp; end
        cvx_solver(opts.solver)
        cvx_precision(opts.precision)
        variable Rn(N,N) hermitian
        variable V(N,N,K) hermitian semidefinite
        variable tau
        variable u(M)
        expression Fs(M,M)
        Fs=c*q*build_fim(Rn,p,op);
        if ismember(method,{'eig','diag','printed','printed_psd'})
            maximize(tau)
        elseif ismember(method,{'trace','weighted_trace'})
            minimize(wn.'*u)
        else
            minimize(tau)
        end
        subject to
            real(diag(Rn))==ones(N,1);
            if strcmp(method,'printed_psd')
                Rn>=0;
            elseif ~strcmp(method,'printed')
                Rn-sum(V,3)>=0;
            end
            for k=1:K
                h=H(k,:)'; hn=real(h'*h);
                if hn>0
                    Q=(h*h')/hn;
                    beta=p.Gamma(k)/(1+p.Gamma(k));
                    real(trace(Q*V(:,:,k)))-beta*real(trace(Q*Rn)) ...
                        >= beta*p.sigma_c2/(q*hn);
                end
            end
            if isfield(opts,'min_Fii') && ~isempty(opts.min_Fii)
                for i=1:M
                    Fs(i,i)>=c*opts.min_Fii(i);
                end
            end
            if ismember(method,{'eig','printed','printed_psd'})
                tau>=0;
                Fs-tau*eye(M)>=0;
            elseif strcmp(method,'diag')
                tau>=0;
                for i=1:M
                    epsNorm(i)*Fs(i,i)>=tau;
                end
            else
                for i=1:M
                    ei=zeros(M,1); ei(i)=1;
                    if ismember(method,{'trace','weighted_trace'})
                        [Fs,ei;ei.',u(i)]>=0;
                    elseif strcmp(method,'goal')
                        [Fs,ei;ei.',epsNorm(i)*tau]>=0;
                    else
                        [Fs,ei;ei.',tau]>=0;
                    end
                end
            end
    cvx_end
    sol.status=cvx_status; sol.slvtol=cvx_slvtol;
    sol.success=ismember(cvx_status,{'Solved','Inaccurate/Solved'});
    if sol.success
        sol.R=q*full(Rn); sol.R=(sol.R+sol.R')/2;
        sol.Wk=q*full(V);
        if ismember(method,{'eig','printed','printed_psd'}), factor=1/c;
        elseif strcmp(method,'diag'), factor=epsRef/c;
        elseif strcmp(method,'goal'), factor=c/epsRef;
        elseif strcmp(method,'weighted_trace'), factor=c*mean(weights);
        else, factor=c;
        end
        sol.optval=factor*cvx_optval; sol.t=sol.optval;
        sol.optbound=factor*cvx_optbnd;
        sol.scaled_optval=cvx_optval;
    end
catch ex
    sol.status='Error'; sol.message=ex.message;
    sol.error_identifier=ex.identifier;
    cvx_clear
end
sol.solve_time=toc(timer);
end
