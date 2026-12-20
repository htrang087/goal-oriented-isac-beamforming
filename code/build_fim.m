function F = build_fim(R,p,op)
%BUILD_FIM Numeric or CVX-affine real symmetric FIM, full_paper (9).
if nargin<3, op=fim_operator(p); end
F=reshape(real(op.B*R(:)),p.M,p.M);
F=(F+F.')/2;
end
