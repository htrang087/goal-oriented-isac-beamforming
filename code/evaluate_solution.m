function m = evaluate_solution(sol,bf,p,H,opts)
%EVALUATE_SOLUTION Independent evaluation in original physical units.
if nargin<5, opts=struct; end
opts=isac_options(opts);
m=struct('crb',inf(p.M,1),'rcrb_deg',inf(p.M,1),'max_crb',Inf, ...
    'inv_lammin',Inf,'lb_diag',nan(p.M,1),'ratio_to_goal',inf(p.M,1), ...
    'sinr',nan(p.K,1),'sinr_dB',nan(p.K,1),'min_sinr_margin_dB',NaN, ...
    'sinr_ok',false,'perant_power_relerr',Inf,'rank_Wk',nan(p.K,1), ...
    'rank_ratio_Wk',nan(p.K,1),'mineig_RminusWc',bf.min_eig_residual, ...
    'mineig_RminusSumWk',NaN,'mineig_R',NaN,'mineig_Wk',NaN, ...
    'total_power',NaN,'covariance_relerr',bf.covariance_relerr, ...
    'fim_pd',false,'sensing_valid',false,'valid',false,'binding',false(p.M,1), ...
    'coupling',NaN,'mineig_F',NaN);
if ~sol.success || any(~isfinite(sol.R(:))), return; end
R=sol.R; scale=max(1,norm(R,2));
m.F=build_fim(R,p); fe=real(eig(m.F)); m.fim_rcond=rcond(m.F);
m.mineig_R=min(real(eig(R))); m.total_power=real(trace(R));
m.perant_power_relerr=max(abs(diag(R)-p.PT/p.N))/(p.PT/p.N);
m.fim_pd=min(fe)>0 && m.fim_rcond>1e-12;
% diagonal-only (coupling-free) CRB proxy, i.e. what P-diag "believes",
% and the normalized coupling c = max_{i~=j} |F_ij|/sqrt(F_ii F_jj)
m.lb_diag=1./diag(m.F);
Fn=m.F./sqrt(diag(m.F)*diag(m.F).'); m.F_normalized=Fn;
m.coupling=max([0;abs(Fn(~eye(p.M)))]);
m.mineig_F=min(fe);
if m.fim_pd
    C=m.F\eye(p.M); C=(C+C')/2;
    m.crb=real(diag(C)); m.rcrb_deg=sqrt(m.crb)*180/pi;
    m.max_crb=max(m.crb); m.inv_lammin=1/min(fe);
    m.ratio_to_goal=m.crb./p.eps(:);
end
m.mineig_RminusSumWk=min(real(eig(R-sum(sol.Wk,3))));
mins=zeros(p.K,1);
for k=1:p.K
    v=sort(real(eig((sol.Wk(:,:,k)+sol.Wk(:,:,k)')/2)),'descend');
    mins(k)=min(v); m.rank_Wk(k)=sum(v>opts.rank_tol*max(v(1),eps));
    m.rank_ratio_Wk(k)=max(0,v(2))/max(v(1),eps);
end
m.mineig_Wk=min(mins);
m.sensing_valid=m.fim_pd && m.mineig_R>=-opts.psd_tol*scale;
if bf.valid && ~strcmp(sol.method,'ortho')
    gain=abs(H*bf.WC).^2; desired=diag(gain);
    interf=sum(gain,2)-desired+sum(abs(H*bf.WS).^2,2)+p.sigma_c2;
    m.sinr=desired./interf; m.sinr_dB=10*log10(m.sinr);
    positive=p.Gamma(:)>0;
    margins=m.sinr_dB(positive)-10*log10(p.Gamma(positive));
    if isempty(margins), m.min_sinr_margin_dB=Inf;
    else, m.min_sinr_margin_dB=min(margins);
    end
    m.sinr_ok=all(m.sinr>=p.Gamma(:)*(1-opts.feas_tol)) || ...
        m.min_sinr_margin_dB>=-opts.sinr_tol_dB;
    m.lifted_sinr=zeros(p.K,1);
    for k=1:p.K
        h=H(k,:)'; sig=real(h'*sol.Wk(:,:,k)*h);
        m.lifted_sinr(k)=sig/(real(h'*(R-sol.Wk(:,:,k))*h)+p.sigma_c2);
    end
    m.sinr_recovery_relerr=max(abs(m.sinr-m.lifted_sinr)./max(1,m.lifted_sinr));
end
m.valid=m.sensing_valid && bf.valid && m.perant_power_relerr<=opts.feas_tol;
if ~strcmp(sol.method,'ortho')
    m.valid=m.valid && m.sinr_ok && m.mineig_Wk>=-opts.psd_tol*scale ...
        && m.mineig_RminusSumWk>=-opts.psd_tol*scale;
end
if strcmp(sol.method,'diag') && isfinite(sol.t)
    % active diagonal constraints eps_i [F]_ii = s*
    m.binding=abs(p.eps(:).*diag(m.F)-sol.t)<=opts.objective_tol*abs(sol.t);
end
if strcmp(sol.method,'goal') && isfinite(sol.t)
    m.binding=abs(m.ratio_to_goal-sol.t)<=opts.objective_tol*max(1,abs(sol.t));
end
end
