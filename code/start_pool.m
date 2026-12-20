function pool = start_pool(nw)
%START_POOL Single-threaded workers, CVX ready on each.
% Number of workers: argument, else environment variable ISAC_WORKERS, else 8.
% feature('numcores') gives the number of physical cores of the machine.
if nargin<1 || isempty(nw)
    nw=str2double(getenv('ISAC_WORKERS')); if isnan(nw), nw=8; end
end
pool=gcp('nocreate');
if isempty(pool) || pool.NumWorkers~=nw
    delete(pool); c=parcluster('Processes');
    if c.NumWorkers<nw, c.NumWorkers=nw; end   % session only, profile not saved
    pool=parpool(c,nw,'IdleTimeout',Inf);
    here=fileparts(mfilename('fullpath')); addpath(here);
    f=parfevalOnAll(@init_worker,0,here); wait(f);
    if ~isempty(f.Error), rethrow(f.Error); end
    fprintf('Pool ready: %d of %d physical cores.\n',pool.NumWorkers,feature('numcores'));
end
end
function init_worker(here)
addpath(here); maxNumCompThreads(1); setup_cvx([],'sdpt3');
warning('off','MATLAB:nearlySingularMatrix');
end
