function exportStates(mode,xyz,d,nMin,nMax,ft,lt,nt)
% Preserve all three plotted masks so that any overlap is detectable.
mask=[ft(:),lt(:),nt(:)];
n=size(xyz,1);
assert(size(mask,1)==n);
states=array2table([xyz d(:) double(mask)],'VariableNames',...
    {'X_mm','Y_mm','Z_mm','Diameter_mm','FT','LT','NT'});
writetable(states,[mode '_states.csv']);
counts=array2table([nMin nMax n sum(mask,1) nnz(sum(mask,2)~=1) 100*mean(ft(:)|lt(:))],...
    'VariableNames',{'nMin','nMax','Total','FT','LT','NT','NonexclusiveOrMissing','Coverage_pct'});
writetable(counts,[mode '_counts.csv']);
disp(counts);
end