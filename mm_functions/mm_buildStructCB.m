function cb = mm_buildStructCB(spec)
%MM_BUILDSTRUCTCB  Structured full-activation codebook (OTFS, DM, MM).
%   A group of n = sum(spec.counts) DDRBs carries one mode pattern (index
%   bits) and, on every DDRB, one symbol of the alphabet (mode) that the
%   pattern assigns to it (symbol bits). OTFS with mixed constellations is
%   the special case of one pattern (bI = 0).
%
%   spec fields
%     name   : legend name
%     alph   : cell array of base alphabets (column vectors, Gray-labelled:
%              symbol k carries the natural binary label of k-1)
%     counts : number of DDRBs per alphabet in every pattern (sum = n)
%     bI     : index bits; L = 2^bI patterns are used
%     pa     : "none"   - all alphabets keep their base power
%              "maxmin" - powers set so that all alphabets have the same
%                         minimum distance (used for rate-matched OTFS)
%     select : "lex"    - first L patterns in lexicographic order (thesis)
%              "greedy" - L patterns by greedy max-min pattern distance
%                         (only if the number of patterns is <= 2e5)
%              "distance" - L patterns whose pairwise pattern distance is
%                         at least the smallest intra-mode distance
%                         (lexicode, mm_selectPatternsDist): an index error
%                         is then never closer than a symbol error
%   The codebook is normalized to unit average energy per DDRB.
%
%   Output: alphabets, patterns (L x n, uint8), bits per group, SE, and the
%   minimum squared Euclidean distance including index (pattern) errors:
%     dmin^2 = min( min_k d_intra(k), min_{patterns l~=l'} sum_i d_inter(p_i, p'_i) )

Q = numel(spec.alph);  c = spec.counts(:).';  n = sum(c);
Mk = cellfun(@numel, spec.alph(:)).';
assert(numel(c) == Q, 'One count per alphabet is required.');
assert(all(abs(log2(Mk) - round(log2(Mk))) < 1e-12), 'Alphabet sizes must be powers of 2.');

% ---- powers and energy normalization ----
dIntraBase = zeros(1,Q);  Ek = zeros(1,Q);
for k = 1:Q
    a = spec.alph{k}(:);
    D = abs(a - a.').^2;  D(1:numel(a)+1:end) = inf;
    dIntraBase(k) = min(D(:));
    Ek(k) = mean(abs(a).^2);
end
if string(spec.pa) == "maxmin"
    amp2 = 1./dIntraBase;            % equal minimum distance for all alphabets
else
    amp2 = ones(1,Q);
end
amp2 = amp2 * n/sum(c.*amp2.*Ek);    % unit average energy per DDRB
alph = cell(1,Q);
for k = 1:Q, alph{k} = sqrt(amp2(k))*spec.alph{k}(:); end
dIntra = amp2.*dIntraBase;

% ---- inter-mode distances (0 on the diagonal: same mode, same symbol) ----
Dint = zeros(Q);
for k = 1:Q
    for l = k+1:Q
        Dint(k,l) = min(abs(alph{k} - alph{l}.').^2, [], 'all');
        Dint(l,k) = Dint(k,l);
    end
end

% ---- patterns ----
Lall = mm_multinom(c);  L = 2^spec.bI;
assert(L <= Lall, '%s: 2^bI = %d exceeds the %d valid patterns.', spec.name, L, Lall);
if string(spec.select) == "distance" && L > 1
    patterns = mm_selectPatternsDist(c, L, Dint, min(dIntra));
    selectUsed = "distance";
elseif string(spec.select) == "greedy" && L > 1 && Lall <= 2e5
    allP = mm_lexPatterns(c, 0:Lall-1);
    pick = zeros(L,1);  pick(1) = 1;  minD = inf(Lall,1);
    for t = 1:L-1
        minD = min(minD, patDist(allP, allP(pick(t),:), Dint));
        [~, pick(t+1)] = max(minD);
    end
    patterns = allP(pick,:);
    selectUsed = "greedy";
else
    patterns = mm_lexPatterns(c, 0:L-1);
    selectUsed = "lex";
end

% ---- minimum distance including index errors ----
if selectUsed == "distance" && L > 8192
    dPat = min(dIntra);  exact = true;     % guaranteed by the selection: pattern distance >= min(dIntra)
else
    [dPat, exact] = minPatternDist(patterns, Dint);
end
cb.name = string(spec.name);
cb.n = n;  cb.Q = Q;  cb.alph = alph;  cb.Mk = Mk;  cb.counts = c;
cb.patterns = patterns;  cb.L = L;  cb.Lall = Lall;  cb.select = selectUsed;
cb.bI = spec.bI;  cb.bS = sum(c.*log2(Mk));  cb.b = cb.bI + cb.bS;  cb.eta = cb.b/n;
cb.dIntra = dIntra;  cb.Dinter = Dint;  cb.dPattern = dPat;
cb.dmin2 = min([dIntra dPat]);  cb.dminExact = exact || min(dIntra) <= dPat;
% bit tables (Gray labels = natural binary of the symbol index)
cb.symBits = cell(1,Q);
for k = 1:Q, cb.symBits{k} = double(dec2bin(0:Mk(k)-1, log2(Mk(k))) - '0'); end
cb.idxBits = double(dec2bin(0:L-1, max(cb.bI,1)) - '0');
if cb.bI == 0, cb.idxBits = zeros(1,0); end
end

function d = patDist(P, p, Dint)
% weighted distance of every row of P to pattern p
Q = size(Dint,1);  d = zeros(size(P,1),1);
for i = 1:size(P,2)
    d = d + Dint(double(P(:,i)) + Q*(double(p(i)) - 1));
end
end

function [dmin, exact] = minPatternDist(P, Dint)
% Minimum weighted distance between two different patterns of the subset.
% Exact (all pairs) for L <= 8192; otherwise exact if a swap of the closest
% pair of modes exists in the subset (then dmin = 2*min Dint), which is the
% smallest possible value for patterns with fixed mode counts.
L = size(P,1);  Q = size(Dint,1);  exact = true;
if L == 1, dmin = inf; return; end
if L <= 8192
    dmin = inf;  P = double(P);
    for s = 1:512:L
        r = s:min(s+511, L);
        D = zeros(numel(r), L);
        for i = 1:size(P,2)
            D = D + Dint(P(r,i) + Q*(P(:,i).' - 1));
        end
        D(sub2ind(size(D), 1:numel(r), r)) = inf;
        dmin = min(dmin, min(D(:)));
    end
    return;
end
off = Dint + diag(inf(1,Q));  lb = min(off(:));
[ka, la] = find(off == lb);
key  = double(P - 1) * (Q.^(0:size(P,2)-1)).';
keyS = sort(key);
found = false;
for t = 1:min(L, 2000)
    p = double(P(t,:));
    for i = 1:numel(p)
        for j = i+1:numel(p)
            if any(ka == p(i) & la == p(j))
                q = p;  q([i j]) = q([j i]);
                kq = (q - 1) * (Q.^(0:numel(q)-1)).';
                idx = find(keyS >= kq, 1);
                if ~isempty(idx) && keyS(idx) == kq, found = true; break; end
            end
        end
        if found, break; end
    end
    if found, break; end
end
dmin = 2*lb;  exact = found;
end
