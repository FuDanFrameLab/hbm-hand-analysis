function [S,pct] = hbmSuccess(d,mode)
% Aggregate completed trials from the three Supplementary Fig. 10 worksheets.
T=readtable(hbmData('transfer_trials.csv'),'TextType','string');
d=d(:);
R=T(T.Path==string(mode),:);
assert(height(R)==5*numel(d) && numel(unique(R.TrialID))==height(R),...
    'Unexpected trial count or duplicate trial ID for %s.',mode);
assert(all(ismember(R.Outcome,["Success","Failure"])),...
    'Unrecognized outcome for %s.',mode);
wins=zeros(size(d));
trials=zeros(size(d));
for i=1:numel(d)
    rows=R.Diameter_mm==d(i);
    assert(isequal(sort(R.WithinGroup(rows)),(1:5)'),...
        'Expected five distinct trials for %s at %g mm.',mode,d(i));
    trials(i)=nnz(rows);
    wins(i)=nnz(R.Outcome(rows)=="Success");
end
pct=100*wins./trials;
S=table(d,wins,trials,pct,'VariableNames',...
    {'Diameter_mm','SuccessCount','TotalTrials','SuccessRate_pct'});
end