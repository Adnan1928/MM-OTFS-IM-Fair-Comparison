function [lam, sidx] = mm_detectStruct(Z, cb)
%MM_DETECTSTRUCT  Exact LUT minimum-distance detection for a structured codebook.
%   [lam, sidx] = mm_detectStruct(Z, cb) decides, for every equalized group
%   z_g (rows of Z, Ng x n), the codeword closest to z_g:
%       argmin over patterns lambda and symbols of ||z_g - x||^2.
%   Because the metric is a sum over the DDRBs, it is computed exactly in
%   two steps: (1) for every DDRB and every mode, the closest symbol of that
%   mode and its distance; (2) for every pattern, the sum of the distances
%   of the modes it assigns, and the pattern with the smallest sum.
%   Cost per group: about L*n additions instead of L*prod(M) distance
%   evaluations for an exhaustive LUT search; the decision is identical.

[Ng, n] = size(Z);  Q = cb.Q;
Dm = zeros(Q, Ng, n, 'single');      % distance of the best symbol of mode k
Im = zeros(Q, Ng, n);                % index of that symbol
for k = 1:Q
    a = cb.alph{k};
    d = abs(Z(:) - a.').^2;          % (Ng*n) x M_k
    [dm, im] = min(d, [], 2);
    Dm(k,:,:) = reshape(single(dm), 1, Ng, n);
    Im(k,:,:) = reshape(im, 1, Ng, n);
end
if cb.L == 1
    lam = ones(Ng, 1);
else
    score = zeros(cb.L, Ng, 'single');
    for i = 1:n
        score = score + Dm(cb.patterns(:,i), :, i);
    end
    [~, lam] = min(score, [], 1);
    lam = lam(:);
end
P = double(cb.patterns(lam, :));     % Ng x n decided modes
sidx = zeros(Ng, n);
for i = 1:n
    sidx(:,i) = Im(sub2ind([Q Ng n], P(:,i), (1:Ng).', i*ones(Ng,1)));
end
end
