function pat = mm_lexPatterns(counts, ranks)
%MM_LEXPATTERNS  Mode patterns with given rank in lexicographic order.
%   pat = mm_lexPatterns(counts, ranks) returns the mode patterns (one row
%   per rank, entries 1..Q, uint8) whose 0-based ranks in the lexicographic
%   list of all multiset permutations of repelem(1:Q, counts) are given.
%   ranks = 0:L-1 gives the first L patterns, which is the selection rule
%   of the thesis (Table 4.1 for n = 4, counts [2 1 1]).
%   Unranking: at every position, mode k is chosen if the rank is smaller
%   than the number of completions that start with k.

counts = counts(:).';  Q = numel(counts);  n = sum(counts);
r   = double(ranks(:));  R = numel(r);
rem = repmat(counts, R, 1);
pat = zeros(R, n, 'uint8');
for i = 1:n
    done = false(R, 1);
    for k = 1:Q
        can = ~done & rem(:,k) > 0;
        tmp = rem;  tmp(:,k) = tmp(:,k) - 1;
        cnt = mm_multinom(tmp);                 % completions starting with k
        take = can & r < cnt;
        pat(take, i) = k;
        rem(take, k) = rem(take, k) - 1;
        done = done | take;
        skip = can & ~take;
        r(skip) = r(skip) - cnt(skip);
    end
end
end
