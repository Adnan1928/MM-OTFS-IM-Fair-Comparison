function [patterns, info] = mm_selectPatternsDist(counts, L, Dint, target)
%MM_SELECTPATTERNSDIST  Mode patterns with a guaranteed minimum pattern distance.
%   patterns = mm_selectPatternsDist(counts, L, Dint, target) returns L mode
%   patterns (L x n, uint8) such that any two of them have the weighted
%   pattern distance
%       d(lambda, lambda') = sum_i Dint(p_i, p'_i)  >=  target,
%   where Dint(k,l) is the smallest squared distance between a symbol of
%   mode k and a symbol of mode l (Dint(k,k) = 0).
%
%   Method (lexicode): all valid patterns are scanned in lexicographic
%   order; a pattern is accepted if it is not too close to any pattern
%   accepted before. After every acceptance, all patterns closer than
%   target are marked as blocked. Two patterns with the same mode counts
%   differ in h >= 2 positions; if h*min(Dint) >= target they can never be
%   too close, so only differences in h <= hmax positions are enumerated.
%   With target = min intra-mode distance, an index error is never more
%   likely (at high SNR) than a symbol error.
%
%   info: number of patterns found, scanned and available.

Q = numel(counts);  n = sum(counts);
off  = Dint + diag(inf(1, Q));
hmax = ceil(target/min(off(:)) - 1e-9) - 1;     % h > hmax positions always cost >= target
assert(Q^n <= 2e8, 'Q^n = %g is too large for the lookup table.', Q^n);

Lall = mm_multinom(counts);
P    = mm_lexPatterns(counts, 0:Lall-1);         % all patterns, lex order
w    = Q.^(0:n-1);
key  = double(P - 1)*w.';                        % base-Q integer key of every pattern

S = cell(1, max(hmax, 1));                       % position subsets and permutations
for h = 2:hmax
    S{h} = struct('sub', nchoosek(1:n, h), 'pm', perms(1:h));
end

blocked = false(Q^n, 1);  acc = zeros(L, 1);  na = 0;
for t = 1:Lall
    if blocked(key(t) + 1), continue; end
    na = na + 1;  acc(na) = t;
    if na == L, break; end
    p = double(P(t, :));  nb = {};
    for h = 2:hmax                                % all patterns differing in h positions
        sub = S{h}.sub;  V = p(sub);
        for r = 1:size(S{h}.pm, 1)
            Vn = V(:, S{h}.pm(r, :));
            ok = all(Vn ~= V, 2);                % every chosen position changes
            if ~any(ok), continue; end
            Vo = V(ok, :);  Vq = Vn(ok, :);  so = sub(ok, :);
            close = sum(Dint(Vo + Q*(Vq - 1)), 2) < target - 1e-9;
            if any(close)
                nb{end+1} = key(t) + sum((Vq(close, :) - Vo(close, :)).*w(so(close, :)), 2); %#ok<AGROW>
            end
        end
    end
    if ~isempty(nb), blocked(vertcat(nb{:}) + 1) = true; end
end
assert(na >= L, 'Only %d patterns with distance >= %.3f exist in the lexicode (need %d).', na, target, L);
patterns = P(acc, :);
info = struct('found', na, 'scanned', t, 'Lall', Lall, 'hmax', hmax);
end
