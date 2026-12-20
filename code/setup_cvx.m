function info = setup_cvx(cvxRoot,solver)
%SETUP_CVX Initialise installed CVX without changing its source files.
here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(cvxRoot)
    cvxRoot=fullfile(fileparts(fileparts(fileparts(here))),'cvx');
end
if nargin<2, solver='sdpt3'; end
if exist('cvx_begin','file')~=2
    assert(isfile(fullfile(cvxRoot,'cvx_setup.m')), ...
        'CVX not found. Pass the installation directory to setup_cvx.');
    addpath(cvxRoot);
    evalc('cvx_setup');
end
% CVX 2.2 Build 9: cvx_version reloads stale callbacks. Rebuild live state
% AFTER collecting the version; never call cvx_version during a solve.
info=evalc('cvx_version');
clear global cvx___
cvx_clear
cvxRoot=fileparts(which('cvx_setup'));
vd=fullfile(cvxRoot,'functions','vec_');
if isfolder(vd), addpath(vd,'-begin'); end
cvx_solver(solver);
end
