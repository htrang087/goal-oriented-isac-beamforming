function run_mismatch(nErr)
%RUN_MISMATCH Designs of RUN_MAIN re-evaluated when the true angles differ.
% True angle = design angle + N(0,sigma^2), independent per target; no new solve.
if nargin<1, nErr=200; end
S=load(resfile('main.mat')); sig=[0 0.1 0.25 0.5 1]; ri=find(S.rho==2);
T=nan(numel(S.D),numel(S.meth),numel(sig),S.nMC,nErr);
for j=1:numel(S.out)
    r=S.out{j}; g=r.tag; if g(2)~=1 || g(3)~=ri || ~r.valid, continue; end
    p=S.base; p.eps=deg2rad(0.5*[1;2;2]).^2;
    for e=1:nErr
        rs=RandStream('twister','Seed',1000*g(4)+e); z=randn(rs,3,1);
        for s=1:numel(sig)
            p.theta=([-1;0;1]*S.D(g(1))+sig(s)*z)*pi/180;
            C=build_fim(r.R,p)\eye(3); T(g(1),g(5),s,g(4),e)=max(diag(C)./p.eps);
        end
    end
end
save_result('mismatch',struct('T',T,'sig',sig,'D',S.D,'meth',{S.meth},'rho',2));
end
