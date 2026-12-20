function f = resfile(n)
%RESFILE Full path of a file in ../results.
f=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results',n);
end
