function run_set38_review(resultFile, sortFile)
% Supplementary review of saved Set 38 results; does not rerun sorting.
% Run from Pipeline or call with two explicit MAT-file paths.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(resultFile)
    resultFile = fullfile(here,'analysis_output','ds38_analysis_results.mat');
    if ~isfile(resultFile), resultFile=fullfile(here,'pipeline_output','ds38_analysis_results.mat'); end
end
if nargin < 2 || isempty(sortFile)
    [DS,~]=project_paths(here); sortFile=DS(2).sortFile;
end
assert(isfile(resultFile),'Analysis MAT file not found: %s',resultFile);
L=load(resultFile,'result'); A=L.result;
assert(strcmp(A.tag,'ds38'),'This review is configured for Set 38 only.');
TR=A.TR; ids=find(strcmp({A.units.label},'single')); ids=ids(:);
assert(~isempty(ids),'No putative single units in saved results.');
assert(all(TR.durMs(:)>=200),'This review assumes tones at least 200 ms long.');
assert(all(isfinite(TR.onsetSec(:))) && all(diff(TR.onsetSec(:))>0),'Invalid trial onsets.');
assert(numel(unique(TR.attnDb(~isnan(TR.attnDb))))<=1,'Expected one sound level.');
out=fullfile(fileparts(resultFile),'ds38_review'); if ~isfolder(out), mkdir(out); end
assert(isfile(sortFile),'Sorting MAT file not found: %s',sortFile);
S=load(sortFile,'units','FS','t0','nS','P');
if ~isempty(S)
    assert(numel(S.units)==numel(A.units),'Sorting and analysis unit counts differ.');
    assert(all(TR.onsetSec(:)-.1>=S.t0) && all(TR.onsetSec(:)+.2<=S.t0+(S.nS-1)/S.FS),'Trial windows exceed recording bounds.');
    for u=ids'
        assert(isequal(sort(S.units(u).spikes(:)),sort(A.units(u).spikes(:))),'Saved sorting and analysis spike trains differ.');
    end
end
% ----- 1. Overall sound response: two pre-specified windows -----
% Equal weight for each frequency inside each complete repetition block.
% Paired block means reduce within-block pseudo-replication; exploratory.
rep=TR.rep(:); freq=TR.freqHz(:); reps=unique(rep); freqs=unique(freq);
valid=false(size(reps));
for k=1:numel(reps)
    f=freq(rep==reps(k)); valid(k)=numel(f)==numel(freqs) && isequal(sort(f),freqs);
end
reps=reps(valid); assert(numel(reps)>=3,'Need at least 3 complete frequency repetition blocks.');
N=numel(ids); W=[0 100;0 200]; p=nan(N,2); effect=p; lo=p; hi=p; baseline=p; driven=p;
for i=1:N
    st=sort(A.units(ids(i)).spikeTimesSec(:));
    onset=TR.onsetSec(:); b=zeros(size(onset)); v=zeros(numel(onset),2);
    for t=1:numel(onset)
        b(t)=sum(st>=onset(t)-.1 & st<onset(t))/.1;
        for w=1:2
            v(t,w)=sum(st>=onset(t)+W(w,1)/1000 & st<onset(t)+W(w,2)/1000)/(diff(W(w,:))/1000);
        end
    end
    for w=1:2
        bblock=arrayfun(@(r) mean(b(rep==r)),reps);
        vblock=arrayfun(@(r) mean(v(rep==r,w)),reps);
        delta=vblock-bblock; effect(i,w)=mean(delta);
        baseline(i,w)=mean(bblock); driven(i,w)=mean(vblock);
        if std(delta)==0
            if all(delta==0), p(i,w)=1; lo(i,w)=0; hi(i,w)=0; end
        else
            [~,p(i,w),ci]=ttest(delta,0,'Tail','both'); lo(i,w)=ci(1); hi(i,w)=ci(2);
        end
    end
end
adj=min(1,p*(2*N)); adj(isnan(p))=NaN; sig=adj<.05;
T=table(repmat(ids,2,1),repelem(W(:,2),N),repmat(numel(reps),2*N,1),baseline(:),driven(:),effect(:),lo(:),hi(:),p(:),adj(:),sig(:), ...
    'VariableNames',{'unit','windowEndMs','nCompleteReps','baselineHz','drivenHz','netHz','ci95Low','ci95High','pRaw','pBonferroni','significant'});
writetable(T,fullfile(out,'overall_sound_response.csv')); disp(T);
% ----- 2. All single-unit pairs: one-to-one coincidences and template similarity -----
pairs=nchoosek(ids,2); M=size(pairs,1); vals=nan(M,12);
for k=1:M
    a=pairs(k,1); b=pairs(k,2); ua=A.units(a); ub=A.units(b);
    x=sort(ua.spikeTimesSec(:)); y=sort(ub.spikeTimesSec(:));
    m0=one_match(x,y,1e-8); m2=one_match(x,y,.0002); m5=one_match(x,y,.0005);
    tc=NaN; fc=NaN;
    if ~isempty(S) && isfield(S.units,'tmpl')
        ta=double(S.units(a).tmpl); tb=double(S.units(b).tmpl);
        if isequal(size(ta),size(tb))
            tc=cosine_similarity(ta(:),tb(:));
            fc=cosine_similarity(max(abs(ta),[],2),max(abs(tb),[],2));
        end
    end
    z=sort([x;y]); isi=diff(z); refr=1.5; if ~isempty(S), refr=S.P.refrMs; end
    vals(k,:)=[numel(x),numel(y),hypot(ua.x-ub.x,ua.y-ub.y),m0,m2,m5,m5/max(1,min(numel(x),numel(y))),m5/max(1,numel(x)+numel(y)-m5),tc,fc,100*sum(isi<refr/1000)/max(1,numel(isi)),double(A.C.bestB(a)==A.C.bestB(b))];
end
P=array2table([pairs vals],'VariableNames',{'unitA','unitB','nA','nB','distanceUm','exactMatches','matches02ms','matches05ms','fractionSmaller05ms','jaccard05ms','templateCosine','footprintCosine','combinedRawIsiViolPct','sameSecondSorter'});
writetable(P,fullfile(out,'pair_overlap_review.csv'));
watch=pairs; disp(P(ismember(pairs,watch,'rows'),:));
fig=figure('Color','w','Visible','off','Position',[50 50 1200 700]);
for k=1:size(watch,1)
    a=watch(k,1); b=watch(k,2); if ~all(ismember([a b],ids)), continue; end
    x=sort(A.units(a).spikeTimesSec(:)); y=sort(A.units(b).spikeTimesSec(:));
    edges=-5.05:.1:5.05; c=zeros(1,numel(edges)-1);
    for j=1:numel(x)
        lag=(y(y>=x(j)-.00505 & y<=x(j)+.00505)-x(j))*1000;
        c=c+histcounts(lag,edges);
    end
    subplot(2,size(watch,1),k); bar(edges(1:end-1)+.05,c,1); xlabel('B minus A lag (ms)'); ylabel('Spike pairs'); title(sprintf('U%d vs U%d',a,b)); xline(0,':');
    subplot(2,size(watch,1),k+size(watch,1)); hold on;
    if ~isempty(S) && isfield(S.units,'tmpl')
        ta=S.units(a).tmpl; tb=S.units(b).tmpl; [~,site]=max(max(abs(ta),[],2));
        plot((1:size(ta,2))/S.FS*1000,ta(site,:)); plot((1:size(tb,2))/S.FS*1000,tb(site,:));
        legend(sprintf('U%d',a),sprintf('U%d',b)); xlabel('Time within waveform (ms)'); ylabel('Voltage (uV)'); title(sprintf('Common site %d',site));
    else, text(.1,.5,'Sorting templates unavailable'); axis off; end
end
sgtitle('Set 38: suspicious pairs (diagnostic, not evidence of a synapse)'); exportgraphics(fig,fullfile(out,'overlap_diagnostics.png'),'Resolution',180); close(fig);
% ----- 3. Descriptive summary: retain non-significant estimates -----
R=A.R(ids); Mnet=vertcat(R.tuneNet); bf=[R.bfHz]'; mag=[R.magnitude]'; lat=[R.latencyMs]';
bfpass=logical([R.responsive]'); edge=bf==min(A.F.freqs)|bf==max(A.F.freqs);
Summary=table(ids,bf,edge,mag,lat,bfpass,effect(:,1),effect(:,2),adj(:,1),adj(:,2), ...
 'VariableNames',{'unit','estimatedBFHz','BFatBoundary','estimatedBFNetHz','estimatedLatencyMs','frequencySpecificSignificant','earlyNetHz','toneNetHz','earlyAdjustedP','toneAdjustedP'});
writetable(Summary,fullfile(out,'descriptive_response_summary.csv'));
labels=arrayfun(@(u) sprintf('U%d',u),ids,'UniformOutput',false);
fig=figure('Color','w','Visible','off','Position',[50 50 1300 850]);
subplot(2,3,[1 4]); imagesc(1:numel(A.F.freqs),1:N,Mnet); colorbar; colormap(gca,[linspace(0.15,1,128)' linspace(0.35,1,128)' linspace(0.75,1,128)'; ones(128,1) linspace(1,0.25,128)' linspace(1,0.15,128)']); mx=max(abs(Mnet(:)),[],'omitnan'); if isfinite(mx)&&mx>0, caxis([-mx mx]); end
xt=unique(round(linspace(1,numel(A.F.freqs),6))); set(gca,'XTick',xt,'XTickLabel',compose('%.2g',A.F.freqs(xt)/1000),'YTick',1:N,'YTickLabel',labels); xlabel('Frequency (kHz)'); title('Net tuning (spikes/s; all units)');
subplot(2,3,2); hold on; plot(bf/1000,1:N,'ko'); plot(bf(bfpass)/1000,find(bfpass),'bo','MarkerFaceColor','b'); set(gca,'XScale','log','YTick',1:N,'YTickLabel',labels); xlabel('Estimated BF (kHz)'); title('Open = not BF-significant');
subplot(2,3,3); bar(1:N,mag); set(gca,'XTick',1:N,'XTickLabel',labels); ylabel('Net spikes/s'); title('Descriptive response at BF');
subplot(2,3,5); hold on; for w=1:2
    x=(1:N)'+(w-1.5)*.22; errorbar(x,effect(:,w),effect(:,w)-lo(:,w),hi(:,w)-effect(:,w),'o','DisplayName',sprintf('0-%d ms',W(w,2))); plot(x(sig(:,w)),effect(sig(:,w),w),'k*','HandleVisibility','off');
end
set(gca,'XTick',1:N,'XTickLabel',labels); yline(0,':','HandleVisibility','off'); legend('Location','best'); ylabel('Net spikes/s'); title('Pooled response; * adjusted p < .05');
subplot(2,3,6); plot(1:N,lat,'ko'); set(gca,'XTick',1:N,'XTickLabel',labels); ylabel('Latency (ms)'); title('Descriptive latency; missing omitted'); if all(~isfinite(lat)), ylim([0 100]); text(mean([1 N]),50,'No latency estimates','HorizontalAlignment','center'); end
sgtitle('Set 38: putative single units (exploratory; CIs unadjusted)'); exportgraphics(fig,fullfile(out,'response_summary_review.png'),'Resolution',180); close(fig);
fprintf('\nReview complete: %s\n',out);
end
function m=one_match(a,b,tol)
i=1;j=1;m=0;
while i<=numel(a)&&j<=numel(b)
    if abs(a(i)-b(j))<=tol, m=m+1;i=i+1;j=j+1;
    elseif a(i)<b(j), i=i+1; else, j=j+1; end
end
end
function c=cosine_similarity(a,b)
d=norm(a)*norm(b); c=NaN; if d>0, c=dot(a,b)/d; end
end
