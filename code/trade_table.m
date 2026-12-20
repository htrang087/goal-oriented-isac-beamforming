function [A,B,ref] = trade_table(Q)
%TRADE_TABLE Mean loss in dB against sensing only, and number of feasible channels.
nC=size(Q.NK,1); nG=numel(Q.G); T=nan(nC,nG,Q.nMC); ref=nan(nC,1);
for j=1:numel(Q.out), r=Q.out{j}; g=r.tag; if ~r.valid, continue; end
    if g(2)==0, ref(g(1))=r.tmax; else, T(g(1),g(2),g(3))=r.tmax; end
end
B=sum(~isnan(T),3); A=mean(10*log10(T./ref),3,'omitnan');
end
