function varargout = cdm_test_clean(INPUT,EstimOpt)
% cdm_test_clean is DataCleanCDM as the tests call it: results workbooks go to the
% temporary folder of the test run (cdm_test_outdir) and no log of the screen output is
% started, unless the test sets EstimOpt.OutputDir or EstimOpt.SaveTxtOutput itself.

if ~isfield(EstimOpt,'OutputDir') || isempty(EstimOpt.OutputDir)
    EstimOpt.OutputDir = cdm_test_outdir;
end
if ~isfield(EstimOpt,'SaveTxtOutput')
    EstimOpt.SaveTxtOutput = 0;
end
[varargout{1:max(nargout,1)}] = DataCleanCDM(INPUT,EstimOpt);
end
