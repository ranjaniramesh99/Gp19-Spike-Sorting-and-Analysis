function TR = restrict_trials(TR,t0,tEnd,O)
% Remove trials whose analysis windows extend outside the recording.
pre=max(O.rasterPreMs,-O.spontMs(1));
post=max([O.rasterPostMs,O.respExtraMs,O.maxLatencyMs,100]);
keep=TR.onsetSec-pre/1000>=t0 & TR.onsetSec+(TR.durMs+post)/1000<=tEnd;
TR.info.nExcludedBoundary=sum(~keep);
fprintf('Excluded %d boundary trials.\n',sum(~keep));
assert(any(keep),'No complete stimulus trials inside recording');
fn=fieldnames(TR);
for k=1:numel(fn)
    if ~strcmp(fn{k},'info'), v=TR.(fn{k}); TR.(fn{k})=v(keep); end
end
end
