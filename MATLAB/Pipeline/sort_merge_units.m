function out = sort_merge_units(X, clusters, xs, ys, P, FS)
% SORT_MERGE_UNITS  Step 3 (continued): combine clusters that are the same
% neuron, e.g. a neuron between two sites whose spikes were split by which
% site was larger, or a large spike that survived step 2 on two sites.
% Two clusters match if their full-probe templates
%   - peak within P.unitMergeUm of each other,
%   - correlate above P.unitMergeCorr (on sites with real signal),
%   - differ in size by less than a factor 1/0.7,
%   - and pooling them adds no refractory violations (P.mergeViolTol).
% Groups are joined only if EVERY cluster in one matches EVERY cluster in
% the other (complete linkage), best-matching pairs first. This prevents
% chains (1 looks like 2, 2 like 3, ... so 1 and 9 end up together).
xs = xs(:); ys = ys(:);
n = numel(clusters);
Wd = round(P.mergeMs * FS / 1000);
tw = -P.pre:(P.post - 1);
out = struct('spikes', {}, 'tmpl', {}, 'nParts', {});
if n == 0, return; end
T = cell(n, 1); pk = zeros(n, 1); ptp = cell(n, 1);
for i = 1:n
    T{i} = unit_template(X, clusters(i).spikes, tw, 300);
    ptp{i} = max(T{i}, [], 2) - min(T{i}, [], 2);
    [~, pk(i)] = max(ptp{i});
end
ok = false(n); R = -Inf(n);
for i = 1:n
    for j = i+1:n
        if hypot(xs(pk(i)) - xs(pk(j)), ys(pk(i)) - ys(pk(j))) > P.unitMergeUm, continue; end
        ch = (ptp{i} > 0.2 * max(ptp{i})) | (ptp{j} > 0.2 * max(ptp{j}));
        r = corrcoef(reshape(T{i}(ch, :), [], 1), reshape(T{j}(ch, :), [], 1)); r = r(1, 2);
        ratio = max(ptp{i}) / max(ptp{j});
        if ~isfinite(r) || ~isfinite(ratio) || r < P.unitMergeCorr || ratio < 0.7 || ratio > 1/0.7, continue; end
        vComb = isi_viol(dedupe([clusters(i).spikes(:); clusters(j).spikes(:)], Wd), P, FS);
        if vComb > max(isi_viol(clusters(i).spikes, P, FS), isi_viol(clusters(j).spikes, P, FS)) + P.mergeViolTol
            continue;
        end
        ok(i, j) = true; ok(j, i) = true; R(i, j) = r; R(j, i) = r;
    end
end
grp = (1:n)';                                    % group label of each cluster
[ii, jj] = find(triu(ok));
[~, o] = sort(R(sub2ind([n n], ii, jj)), 'descend');
for k = o'
    gi = grp(ii(k)); gj = grp(jj(k));
    if gi == gj, continue; end
    mi = grp == gi; mj = grp == gj;
    if all(all(ok(mi, mj)))
        grp(mj) = gi;
    end
end
[~, ~, g] = unique(grp);
for k = 1:max(g)
    m = find(g == k);
    spk = dedupe(vertcat(clusters(m).spikes), Wd);
    out(k).spikes = spk;
    out(k).tmpl = unit_template(X, spk, tw, 500);
    out(k).nParts = numel(m);
end
end

function v = isi_viol(spk, P, FS)
if numel(spk) < 2, v = 0; return; end
v = mean(diff(sort(spk(:))) / FS * 1000 < P.refrMs);
end

function spk = dedupe(spk, W)
spk = sort(spk(:));
spk = spk([true; diff(spk) >= W]);
end
