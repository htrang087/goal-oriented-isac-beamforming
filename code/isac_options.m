function o = isac_options(o)
%ISAC_OPTIONS Numerical settings, independent of physical parameters.
if nargin == 0, o = struct; end
d = struct('solver','sdpt3','precision','high','quiet',true, ...
    'psd_tol',2e-6,'feas_tol',2e-5,'sinr_tol_dB',2e-3, ...
    'objective_tol',2e-3,'rank_tol',1e-5);
names = fieldnames(d);
for i=1:numel(names)
    if ~isfield(o,names{i}), o.(names{i})=d.(names{i}); end
end
end
