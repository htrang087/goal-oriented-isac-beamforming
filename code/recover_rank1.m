function bf = recover_rank1(sol,p,H,opts)
%RECOVER_RANK1 Paper (17)-(18). Never hide materially negative eigenvalues.
if nargin<4, opts=struct; end
opts=isac_options(opts);
bf=struct('valid',false,'WC',nan(p.N,p.K),'WS',nan(p.N), ...
    'R_rec',nan(p.N),'min_eig_residual',NaN,'clip_magnitude',NaN, ...
    'covariance_relerr',Inf,'message','Solver did not return a finite solution.');
if ~sol.success || any(~isfinite(sol.R(:))), return; end
WC=zeros(p.N,p.K);
if ~strcmp(sol.method,'ortho')
    for k=1:p.K
        h=H(k,:)'; V=(sol.Wk(:,:,k)+sol.Wk(:,:,k)')/2;
        s=real(h'*V*h);
        if s<=0
            if p.Gamma(k)==0, continue; end
            bf.message='Nonpositive recovered desired-signal power.'; return
        end
        WC(:,k)=V*h/sqrt(s);
    end
end
res=sol.R-WC*WC'; res=(res+res')/2;
[U,D]=eig(res,'vector'); D=real(D);
bf.WC=WC; bf.min_eig_residual=min(D); bf.clip_magnitude=max(0,-min(D));
if min(D)<-opts.psd_tol*max(1,norm(sol.R,2))
    bf.message='Sensing covariance is materially indefinite; no physical WS exists.'; return
end
bf.WS=U*diag(sqrt(max(D,0)));
bf.R_rec=WC*WC'+bf.WS*bf.WS';
bf.covariance_relerr=norm(bf.R_rec-sol.R,'fro')/max(1,norm(sol.R,'fro'));
bf.valid=bf.covariance_relerr<=opts.feas_tol;
bf.message='';
end
