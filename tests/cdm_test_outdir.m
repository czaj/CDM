function d = cdm_test_outdir(action)
% cdm_test_outdir names the temporary folder the tests write to - the results workbooks
% of the models estimated with Display = 1 - so that a test run leaves nothing next to
% the calling script.
%
%   d = cdm_test_outdir             the folder, created on first use
%   cdm_test_outdir('remove')       deletes it (a diary that writes there is closed first)

persistent outDir

if nargin > 0 && strcmp(action,'remove')
    if ~isempty(outDir) && exist(outDir,'dir') == 7
        if strcmpi(get(0,'Diary'),'on') && strncmpi(get(0,'DiaryFile'),outDir,numel(outDir))
            diary off
        end
        try
            rmdir(outDir,'s');
        catch
            % a workbook still open in Excel, say - the folder is in tempdir anyway
        end
    end
    outDir = [];
    d = '';
    return
end

if isempty(outDir)
    outDir = tempname; % a new folder under tempdir
end
if exist(outDir,'dir') ~= 7
    mkdir(outDir);
end
d = outDir;
end
