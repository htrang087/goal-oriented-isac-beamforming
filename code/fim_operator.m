function op = fim_operator(p)
%FIM_OPERATOR Cache the exact real-linear map in paper (9).
op.Ad=zeros(p.N,p.N,p.M);
for i=1:p.M
    [a,da]=steering(p.theta(i),p.N);
    op.Ad(:,:,i)=da*a'+a*da';
end
op.B=complex(zeros(p.M^2,p.N^2));
for j=1:p.M
    for i=1:p.M
        C=(2*p.L/p.sigma_s2)*conj(p.alpha(i))*p.alpha(j)* ...
            (op.Ad(:,:,i)'*op.Ad(:,:,j));
        C=(C+C')/2; % real trace(C*R) for Hermitian R
        op.B(i+(j-1)*p.M,:)=reshape(C.',1,[]);
    end
end
end
