function save_result(name,S)
%SAVE_RESULT Store results with environment information.
S.env=struct('matlab',version,'date',char(datetime),'solver','SDPT3 via CVX','precision','high');
save(fullfile(fileparts(fileparts(mfilename('fullpath'))),'results',[name '.mat']),'-struct','S','-v7');
end
