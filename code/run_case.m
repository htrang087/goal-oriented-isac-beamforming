function row = run_case(method,p,H,opts)
%RUN_CASE Solver status alone never establishes feasibility.
if nargin<4, opts=struct; end
row.params=p;
row.sol=solve_isac(method,p,H,opts);
row.bf=recover_rank1(row.sol,p,H,opts);
row.metrics=evaluate_solution(row.sol,row.bf,p,H,opts);
fprintf('%-15s %-20s %7.2fs valid=%d rootCRB=%g deg\n', ...
    method,row.sol.status,row.sol.solve_time,row.metrics.valid, ...
    sqrt(row.metrics.max_crb)*180/pi);
end
