function [K, dmin2] = mm_neighbors(cb, nSample)
%MM_NEIGHBORS  Average number of nearest neighbours of a structured codebook.
%   [K, dmin2] = mm_neighbors(cb, nSample) draws nSample random codewords
%   and counts, for each, the codewords at the minimum squared distance
%   dmin2 = cb.dmin2 (symbol errors and index errors together). K is the
%   average count. At high SNR the group error rate behaves like
%       K * Q( sqrt(dmin2 / (2 N0)) ),
%   so at equal dmin2 a smaller K means a lower error rate.

dmin2 = cb.dmin2;  tol = 1e-9;  K = 0;  n = cb.n;  Q = cb.Q;
for s = 1:nSample
    [x, lam] = mm_structTx(cb, 1);
    p = double(cb.patterns(lam, :));
    m = zeros(Q, n);  c = ones(Q, n);           % best distance / ties to mode k at DDRB i
    kSym = 0;
    for i = 1:n
        for k = 1:Q
            d = abs(x(i) - cb.alph{k}).^2;
            if k == p(i)
                d(d < tol) = [];                % other symbols of the same mode
                kSym = kSym + nnz(abs(d - dmin2) < tol);
                m(k, i) = 0;  c(k, i) = 1;      % pattern change: keep the symbol
            else
                m(k, i) = min(d);  c(k, i) = nnz(abs(d - m(k, i)) < tol);
            end
        end
    end
    D = zeros(cb.L, 1);  C = ones(cb.L, 1);
    for i = 1:n
        D = D + m(double(cb.patterns(:, i)), i);
        C = C .* c(double(cb.patterns(:, i)), i);
    end
    D(lam) = inf;
    K = K + kSym + sum(C(abs(D - dmin2) < tol));
end
K = K/nSample;
end
