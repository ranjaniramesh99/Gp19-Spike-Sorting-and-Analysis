%% Small deterministic checks for the upgraded functions (no recording required).
P=sort_defaults(); P.mergeMs=1; P.mergeUm=50;
% A suppresses B, but B must not suppress C once B is rejected.
k=sort_merge_events([10;11;12],[1;1;1],[-30;-20;-10],0,0,P,1000);
assert(isequal(k,[true;false;true]));
assert(isempty(sort_merge_events([],[],[],0,0,P,1000)));
O=ana_defaults(); TR=struct('onsetSec',[0.01;1;1.95],'durMs',[100;100;100],'trial',[1;2;3],'info',struct());
T=restrict_trials(TR,0,2,O); assert(isequal(T.trial,2));
assert(T.info.nExcludedBoundary==2);
fprintf('Upgrade regression checks passed.\n');
