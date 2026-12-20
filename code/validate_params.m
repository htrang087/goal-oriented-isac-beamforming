function validate_params(p,H)
%VALIDATE_PARAMS Fail early on ambiguous dimensions or invalid units.
assert(p.N>=2 && p.N==fix(p.N),'N must be an integer >=2.');
assert(p.K>=1 && p.K==fix(p.K),'K must be a positive integer.');
assert(p.M>=1 && p.M==fix(p.M),'M must be a positive integer.');
assert(p.PT>0 && p.L>0 && p.sigma_c2>0 && p.sigma_s2>0);
assert(numel(p.theta)==p.M && all(isfinite(p.theta)));
assert(all(abs(p.theta)<pi/2),'Angles must lie strictly within broadside +/-90 deg.');
assert(numel(p.alpha)==p.M && all(isfinite(p.alpha)) && all(abs(p.alpha)>0));
assert(numel(p.Gamma)==p.K && all(isfinite(p.Gamma)) && all(p.Gamma>=0));
assert(numel(p.eps)==p.M && all(isfinite(p.eps)) && all(p.eps>0));
if nargin>1
    assert(isequal(size(H),[p.K,p.N]) && all(isfinite(H(:))), ...
        'H must be K-by-N; its k-th row is h_k^H.');
end
end
