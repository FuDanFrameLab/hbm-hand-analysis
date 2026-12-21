function run_hbm(panel)
% RUN_HBM Rebuild the quantitative plots in a clean output directory.
if nargin==0, panel='all'; end
root=fileparts(mfilename('fullpath'));
oldPath=path; oldDir=pwd; oldRng=rng;
guard=onCleanup(@()restoreSession(oldDir,oldPath,oldRng));
cd(root);
addpath('src');
rng(0,'twister');
jobs={'fig4a','ed4a','ed4b','ed3c','ed3b'};
if ~strcmp(panel,'all'), jobs={validatestring(panel,jobs)}; end
for k=1:numel(jobs)
    job=jobs{k};
    cd(root);
    dest=fullfile('results',job);
    if ~isfolder(dest), mkdir(dest); end
    cd(dest);
    fprintf('\nRunning %s\n',job);
    before=findall(groot,'Type','figure');
    cleanup=onCleanup(@()closeNew(before));
    switch job
        case 'fig4a'
            plotThumbIndexDiameterCapability_FINAL('.');
            plotMiddleIndexDiameterCapability_FINAL('.');
            plotRingDiameterCapability_FINAL('.');
        case 'ed4a'
            plotCombinedTransferableWorkspaces_true();
            closure_run_analysis_jiaqu();
            ringFingerWorkspace_octopus();
        case 'ed4b'
            plotIntersectionHeatmap();
        case 'ed3c'
            object_workspace();
        case 'ed3b'
            r=compare_little_finger_workspace_theory_experiment_FINAL(0);
            writetable(r.summaryTable,'ED3b_metrics.csv');
            for kind={'theory','experiment'}
                poly=r.profile.([kind{1} 'Poly']);
                writetable(array2table(poly.Vertices,'VariableNames',{'R_mm','Z_mm'}),...
                    ['ED3b_' kind{1} '.csv']);
            end
            e=r.profile.boundaryError;
            writetable(table(e.Z_mm(:),e.signedError_mm(:),'VariableNames',...
                {'Z_mm','SignedError_mm'}),'ED3b_error.csv');
    end
    clear cleanup
    fprintf('Completed %s\n',job);
end
end
function closeNew(before)
delete(setdiff(findall(groot,'Type','figure'),before));
end
function restoreSession(folder,p,r)
cd(folder); path(p); rng(r);
end