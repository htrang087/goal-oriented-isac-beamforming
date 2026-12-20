function p = zhao_params()
%ZHAO_PARAMS Table II of full_paper.pdf. Power unit: mW; angle unit: rad.
p.N = 32; p.K = 6; p.M = 3;
p.PT = 10^(30/10); p.L = 64;
p.sigma_c2 = 1; p.sigma_s2 = 1;
p.alpha = [7;3;5]*1e-4*(1+1i);
p.theta = [-45;0;60]*pi/180;
p.Gamma = 10^(15/10)*ones(p.K,1);
p.eps = ones(p.M,1);
p.seed = 20261105;
end
