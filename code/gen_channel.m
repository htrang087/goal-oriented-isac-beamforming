function H = gen_channel(p,seed)
%GEN_CHANNEL H(k,:)=h_k^H, circular complex Gaussian with unit variance.
% Restore the caller's RNG. Generating by columns of h preserves prefixes
% when K is varied at the same seed (paired experiments).
if nargin<2, seed=p.seed; end
old=rng; restore=onCleanup(@() rng(old)); %#ok<NASGU>
rng(seed,'twister');
z=randn(2*p.N,p.K);
hc=(z(1:p.N,:)+1i*z(p.N+1:end,:))/sqrt(2);
H=hc';
end
