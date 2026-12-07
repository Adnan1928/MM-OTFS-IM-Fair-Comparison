%% Fair comparison of OTFS, DM-OTFS-IM and MM-OTFS-IM: SE, minimum distance and BER
% This live script compares the three full-activation delay-Doppler (DD)
% schemes at the *same spectral efficiency (SE)*, the *same energy per bit*
% and with the *same receiver*:
%%
% # *SE*: formulas, and SE versus group size n.
% # *Codebook design and minimum distance*: for every scheme at the fair points, the bits per group, the mode powers, the minimum squared Euclidean distance including index (pattern) errors, and the number of nearest neighbours.
% # *BER*: Monte Carlo simulation over a realistic 3GPP TDL channel with full-frame LMMSE equalization and exact LUT minimum-distance detection. The number of frames per SNR adapts until every curve has enough bit errors, which gives smooth curves.
%%
% Every scheme is used in the strongest design found for it:
%%
% * *OTFS*: two constellations mixed in fixed positions (rate matching) with max-min power allocation.
% * *DM-OTFS-IM*: two modes with the rotation that maximizes the distance between the modes, and patterns selected by greedy max-min pattern distance.
% * *MM-OTFS-IM*: three modes, distance-based pattern selection (any two patterns are at least as far apart as two symbols of one mode) and, where it helps, mixed-order modes with max-min power allocation.
%%
% Required: MATLAB R2021a or later, Communications Toolbox, and the folder
% mm_functions next to this script.

clear; clc; close all;
% Folder of this script (in the Live Editor, mfilename points to a temporary
% file, so the active editor file and the current folder are fallbacks).
baseDir = fileparts(mfilename('fullpath'));
if ~isfolder(fullfile(baseDir, 'mm_functions'))
    try, baseDir = fileparts(matlab.desktop.editor.getActiveFilename); catch, end
end
if ~isfolder(fullfile(baseDir, 'mm_functions')), baseDir = pwd; end
assert(isfolder(fullfile(baseDir, 'mm_functions')), ...
    'Folder mm_functions not found. Set the current folder to the folder of this script.');
addpath(fullfile(baseDir, 'mm_functions'));
rng(2029, 'twister');

%% 1) User settings
% *Base alphabets* (Gray labelled, unit average energy). B(deg): BPSK
% rotated by deg degrees; QP(deg): QPSK with points at 45 + k*90 deg,
% rotated by deg degrees; Q16: 16-QAM.

B   = @(deg) exp(1j*deg2rad(deg))*[1; -1];
QP  = @(deg) exp(1j*deg2rad(deg))*pskmod((0:3).', 4, pi/4, 'gray');
Q16 = qammod((0:15).', 16, 'gray', 'UnitAveragePower', true);
scheme = @(name, alph, counts, bI, pa, select) struct('name', name, 'alph', {alph}, ...
    'counts', counts, 'bI', bI, 'pa', pa, 'select', select);

%%
% *Fair points* (group size n = 16 DDRBs). All schemes of one point carry
% the same number of bits per group. Fields: name, alphabets (modes), DDRBs
% per alphabet in every group, index bits b_I, power allocation ("none" or
% "maxmin"), pattern selection ("greedy" = max-min pattern distance,
% "distance" = pattern distance at least the intra-mode distance, "lex" =
% first patterns in lexicographic order).

P.n = 16;
pts = struct('title', {}, 'schemes', {});
pts(1).title = "29 bits/group, SE = 1.8125 bit/DDRB";
pts(1).schemes = {
    scheme("OTFS: QPSK x13 + BPSK x3 (power-allocated)",     {QP(0), B(0)},        [13 3],   0, "maxmin", "lex")
    scheme("DM-OTFS-IM [8 8]: BPSK 0/90 deg",                {B(0), B(90)},        [8 8],   13, "none",   "greedy")
    scheme("MM-OTFS-IM [6 5 5]: BPSK 0/60/120 deg",          {B(0), B(60), B(120)}, [6 5 5], 13, "none",  "distance")
    };
pts(2).title = "36 bits/group, SE = 2.25 bit/DDRB";
pts(2).schemes = {
    scheme("OTFS: 16QAM x2 + QPSK x14 (power-allocated)",    {Q16, QP(0)},         [2 14],   0, "maxmin", "lex")
    scheme("DM-OTFS-IM [8 8]: QPSK 0/45 deg",                {QP(0), QP(45)},      [8 8],    4, "none",   "greedy")
    scheme("MM-OTFS-IM [4 6 6]: QPSK / BPSK 0 / BPSK 90 deg", {QP(0), B(0), B(90)}, [4 6 6], 16, "maxmin", "distance")
    };

%%
% *SE sweep* (Section 2)

P.nList     = 2:32;         % group sizes
P.modOrders = [2 4];        % symbol order in every mode (BPSK, QPSK)
P.modeList  = [3 4];        % numbers of MM modes

%%
% *Channel* (TR 38.901 TDL, new realization in every frame, perfect CSI)

P.tdlModel  = "TDL-C";      % "TDL-A", "TDL-B" or "TDL-C"
P.DS        = 300e-9;       % RMS delay spread (s)
P.speed_kmh = 500;          % user speed (km/h)
P.fc        = 5e9;          % carrier frequency (Hz)
P.M = 16;  P.N = 16;  P.df = 15e3;   % OTFS frame: M delay bins, N Doppler bins, subcarrier spacing
P.numSinusoids = 48;        % sinusoids per tap (Jakes Doppler spectrum)
P.preTaps = 1;  P.postTaps = 1;      % fractional-delay interpolation taps

%%
% *Monte Carlo* (Section 4). At every SNR, frames are simulated until every
% scheme has at least minErrors bit errors (or maxFrames is reached). The
% sweep stops when every scheme is below minBER. Points with fewer than
% plotMinErrors errors are not plotted (not reliable).

P.snrType       = "EbN0";   % SNR per information bit
P.SNRdB         = 0:2:20;
P.minFrames     = 100;      % frames per SNR, at least
P.maxFrames     = 4000;     % frames per SNR, at most (each frame: M*N/n = 16 groups per scheme)
P.minErrors     = 200;      % bit errors per scheme and SNR before stopping
P.plotMinErrors = 20;       % smallest error count that is plotted
P.minBER        = 1e-6;     % stop the sweep below this BER
P.targetBER     = 1e-3;     % for the SNR summary table
P.numNeighborSamples = 200; % codewords drawn to count nearest neighbours
P.runBER        = true;     % false: SE and distances only

P.saveResults = true;
P.resultsFile = fullfile(baseDir, 'OTFS_DM_MM_FairComparison_results.mat');
P.exportFigs  = false;      % true: save .png and .fig into the folder "figures"

%% 2) Spectral efficiency
% A group of n DDRBs carries b = b_I + b_S bits (index bits plus symbol
% bits), and the SE is
%
% $$\eta = \frac{b}{n} = \frac{b_{\rm I} + b_{\rm S}}{n}\ \ \textrm{bit/DDRB}.$$
%
% *OTFS* (one constellation of order M on every DDRB, no index bits):
%
% $$\eta_{\rm OTFS} = \log_2 M .$$
%
% *Rate-matched OTFS* (constellation k of order M_k on c_k DDRBs in fixed positions):
%
% $$\eta_{\rm OTFS,RM} = \frac{1}{n}\sum_{k} c_k \log_2 M_k .$$
%
% *DM-OTFS-IM* (two disjoint modes on n_1 and n - n_1 DDRBs):
%
% $$\eta_{\rm DM} = \frac{1}{n}\left(\left\lfloor \log_2 \binom{n}{n_1} \right\rfloor + n_1\log_2 M_1 + (n-n_1)\log_2 M_2\right).$$
%
% *MM-OTFS-IM* (N_mode disjoint modes on n_1, ..., n_Nmode DDRBs):
%
% $$\eta_{\rm MM} = \frac{1}{n}\left(\left\lfloor \log_2 \frac{n!}{\prod_{\kappa} n_\kappa!} \right\rfloor + \sum_{\kappa} n_\kappa \log_2 M_\kappa\right).$$
%
% The floor gives the bits that a fixed-length LUT actually carries. Fewer
% index bits are used by keeping L = 2^b_I of the valid patterns; this is
% how the schemes are matched in SE. The plot uses the same order M in all
% modes and mode counts that are as equal as possible. Stars: fair points.

nN = numel(P.nList);  nO = numel(P.modOrders);  nQ = numel(P.modeList);
SEo = zeros(nO, nN);  SEd = zeros(nO, nN);  SEm = nan(nQ, nO, nN);
for iO = 1:nO
    bS = log2(P.modOrders(iO));
    for iN = 1:nN
        n = P.nList(iN);
        SEo(iO,iN) = bS;
        SEd(iO,iN) = (indexBits(n, balancedCounts(n, 2)) + n*bS)/n;
        for iQ = 1:nQ
            if n >= P.modeList(iQ)
                SEm(iQ,iO,iN) = (indexBits(n, balancedCounts(n, P.modeList(iQ))) + n*bS)/n;
            end
        end
    end
end
etaPts = zeros(1, numel(pts));
for p = 1:numel(pts)
    s1 = pts(p).schemes{1};
    etaPts(p) = (sum(s1.counts .* log2(cellfun(@numel, s1.alph))) + s1.bI)/P.n;
end

cols = lines(2 + nQ);
hFig.SE = figure('Name', 'SE versus group size', 'Position', [80 80 540*nO 400]);
tiledlayout(1, nO, 'TileSpacing', 'compact');
for iO = 1:nO
    nexttile; hold on;
    plot(P.nList, SEo(iO,:), '-',  'Color', cols(1,:), 'LineWidth', 1.8, 'DisplayName', 'OTFS');
    plot(P.nList, SEd(iO,:), '--', 'Color', cols(2,:), 'LineWidth', 1.8, 'DisplayName', 'DM-OTFS-IM');
    for iQ = 1:nQ
        plot(P.nList, squeeze(SEm(iQ,iO,:)), '-.', 'Color', cols(2+iQ,:), 'LineWidth', 1.8, ...
            'DisplayName', sprintf('MM-OTFS-IM, %d modes', P.modeList(iQ)));
    end
    if P.modOrders(iO) == 2                  % fair points lie in the BPSK-based range
        plot(P.n*ones(size(etaPts)), etaPts, 'kp', 'MarkerSize', 11, 'MarkerFaceColor', 'y', ...
            'DisplayName', 'Fair points');
    end
    grid on; box on; xlim([P.nList(1) P.nList(end)]);
    ylim([log2(P.modOrders(iO)) - 0.2, max(SEm(:,iO,:), [], 'all') + 0.2]);
    xlabel('Group size n (DDRBs)'); ylabel('SE (bit/DDRB)');
    title(sprintf('%s in every mode', modName(P.modOrders(iO))));
    legend('Location', 'southeast');
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 12);
end

%% 3) Codebook design and minimum distance
% Every codebook has unit average energy per DDRB, so at equal SE every
% scheme also has the same energy per bit, E_b = 1/eta.
%
% *Minimum distance.* It decides the error probability at high SNR and
% includes both error types, a symbol error inside one mode and an index
% (pattern) error:
%
% $$d_{\min}^2 = \min\left( \min_{\kappa}\, d_{{\rm intra},\kappa},\ \min_{\lambda\neq\lambda'} \sum_{i:\,p_i^{(\lambda)}\neq p_i^{(\lambda')}} d_{\rm inter}\big(p_i^{(\lambda)}, p_i^{(\lambda')}\big) \right),$$
%
% where d_inter(k,l) is the smallest distance between a symbol of mode k
% and a symbol of mode l. The smallest index error swaps the modes of two
% DDRBs and costs 2 d_inter.
%
% *Max-min power allocation* (rate-matched OTFS and mixed-order MM): every
% constellation gets the energy that gives all of them the same intra-mode
% distance,
%
% $$E_k \propto \frac{1}{d_{{\rm intra},k}},\qquad \frac{1}{n}\sum_k c_k E_k = 1 .$$
%
% *Pattern selection.* DM: greedy max-min pattern distance. MM: only
% patterns whose distance to every other selected pattern is at least the
% intra-mode distance are kept (lexicode),
%
% $$\sum_{i} d_{\rm inter}\big(p_i^{(\lambda)}, p_i^{(\lambda')}\big) \ \ge\ \min_{\kappa} d_{{\rm intra},\kappa}\quad \textrm{for all } \lambda\neq\lambda' ,$$
%
% so an index error is never closer than a symbol error. This is possible
% for MM because the number of valid patterns, n!/prod(n_k!), is far larger
% than 2^b_I; for DM with two modes it is not.
%
% *Nearest neighbours.* At equal d_min^2 the average number K of codewords
% at distance d_min decides; at high SNR the group error rate is about
%
% $$P_{\rm g} \approx K\, Q\!\left(\sqrt{\frac{d_{\min}^2}{2N_0}}\right).$$

CB = cell(numel(pts), 1);  Knn = cell(numel(pts), 1);
for p = 1:numel(pts)
    fprintf('\n=== %s ===\n', pts(p).title);
    fprintf('%-50s | %4s %4s %4s | %8s | %7s | %7s | %7s | %s\n', 'Scheme', 'b_I', 'b_S', 'b', 'L', 'dmin^2', 'K', 'SE', 'selection');
    for s = 1:numel(pts(p).schemes)
        cb = mm_buildStructCB(pts(p).schemes{s});
        CB{p}(s) = cb;
        Knn{p}(s) = mm_neighbors(cb, P.numNeighborSamples);
        fprintf('%-50s | %4d %4d %4d | %8d | %7.3f | %7.1f | %7.4f | %s\n', cb.name, cb.bI, cb.bS, cb.b, ...
            cb.L, cb.dmin2, Knn{p}(s), cb.eta, cb.select);
    end
    fprintf('Mode details (rotation of the first point, energy per DDRB, DDRBs per group):\n');
    for s = 1:numel(CB{p})
        cb = CB{p}(s);  txt = '';
        for k = 1:cb.Q
            txt = [txt sprintf('  [%d-ary, %5.1f deg, E = %.3f, x%d]', cb.Mk(k), ...
                rad2deg(angle(cb.alph{k}(1))), mean(abs(cb.alph{k}).^2), cb.counts(k))]; %#ok<AGROW>
        end
        fprintf('  %-48s%s\n', cb.name, txt);
    end
end

hFig.dmin = figure('Name', 'Minimum distance and nearest neighbours', 'Position', [80 80 540*numel(pts) 640]);
tiledlayout(2, numel(pts), 'TileSpacing', 'compact');
for row = 1:2
    for p = 1:numel(pts)
        nexttile;
        names = categorical(1:numel(CB{p}), 1:numel(CB{p}), shortNames([CB{p}.name]));
        if row == 1
            bar(names, [CB{p}.dmin2]);  ylabel('d_{min}^2');  title(pts(p).title);
        else
            bar(names, Knn{p});  ylabel('Nearest neighbours K');
        end
        grid on; set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    end
end

%% 4) BER at the fair points
% OTFS frame with zero padding (ZP length = channel guard) over a new TDL
% realization in every frame (Rayleigh taps, Jakes Doppler, fractional
% delays, perfect CSI). All schemes of a fair point see the same channel
% and, because their SE is equal, the same noise variance. The frame is
% equalized with the full LMMSE filter,
%
% $$\mathbf{z} = \left(\mathbf{H}^H\mathbf{H} + N_0\mathbf{I}\right)^{-1}\mathbf{H}^H\mathbf{r},$$
%
% and every group z_g is detected by exact LUT minimum distance,
%
% $$\big(\hat\lambda, \hat{\mathbf{x}}_g\big) = \arg\min_{\lambda,\ \mathbf{x}\in\mathcal{X}(\lambda)} \|\mathbf{z}_g - \mathbf{x}\|^2 .$$
%
% The metric is a sum over the DDRBs, so the best symbol of every mode is
% found per DDRB and then the pattern with the smallest sum (about L n
% additions per group); the decision equals an exhaustive LUT search. The
% BER counts index and symbol bits together.

if P.runBER
    P.Lzp = mm_guardLength(P);
    A   = mm_otfsModMatrix(P.M, P.N, P.Lzp);
    Ntx = size(A, 1);
    Ng  = P.M*P.N/P.n;                         % groups per frame
    nP  = numel(pts);  nSNR = numel(P.SNRdB);
    BER = cell(nP, 1);  ERR = cell(nP, 1);  BITS = cell(nP, 1);
    for p = 1:nP
        BER{p}  = nan(numel(CB{p}), nSNR);
        ERR{p}  = zeros(numel(CB{p}), nSNR);
        BITS{p} = zeros(numel(CB{p}), nSNR);
    end
    FR = zeros(1, nSNR);
    tStart = tic;
    for iS = 1:nSNR
        N0 = zeros(1, nP);
        for p = 1:nP, N0(p) = mm_noiseVar(P.SNRdB(iS), P.snrType, CB{p}(1).eta); end
        f = 0;
        while true
            f = f + 1;
            G  = mm_genTDLChannel(Ntx, P, P.tdlModel, P.speed_kmh);
            H  = G*A;  HH = H'*H;
            for p = 1:nP
                Rc = chol(HH + N0(p)*eye(size(HH)));        % LMMSE: one factorization per point
                for s = 1:numel(CB{p})
                    cb = CB{p}(s);
                    [X, lam, sidx] = mm_structTx(cb, Ng);
                    x = reshape(X.', [], 1);                % groups stacked -> vec(X_DD)
                    r = H*x + sqrt(N0(p)/2)*(randn(size(H,1),1) + 1j*randn(size(H,1),1));
                    z = Rc \ (Rc' \ (H'*r));
                    [lh, sh] = mm_detectStruct(reshape(z, P.n, Ng).', cb);
                    e = mm_structBits(cb, lh, sh) ~= mm_structBits(cb, lam, sidx);
                    ERR{p}(s, iS)  = ERR{p}(s, iS)  + nnz(e);
                    BITS{p}(s, iS) = BITS{p}(s, iS) + numel(e);
                end
            end
            enough = all(cellfun(@(E) all(E(:, iS) >= P.minErrors), ERR));
            if f >= P.maxFrames || (f >= P.minFrames && enough), break; end
        end
        FR(iS) = f;
        line = sprintf('[%s %2d dB | %4d frames | %5.0f s]', P.snrType, P.SNRdB(iS), f, toc(tStart));
        for p = 1:nP
            BER{p}(:, iS) = ERR{p}(:, iS)./BITS{p}(:, iS);
            line = [line sprintf('  |  %s', sprintf('%.2e ', BER{p}(:, iS)))]; %#ok<AGROW>
        end
        disp(line);
        if all(cellfun(@(b) all(b(:, iS) < P.minBER), BER)), break; end
    end
end

%% 5) BER results and summary
% One panel per fair point. Only points with at least plotMinErrors bit
% errors are drawn. The table lists the SE, d_min^2, K and the SNR at the
% target BER (log-linear interpolation between two measured points; NaN if
% the target is not crossed by reliable points).

if P.runBER
    mk = {'o', 's', 'd', '^', 'v', 'x'};
    hFig.BER = figure('Name', 'BER at the fair points', 'Position', [80 80 560*nP 440]);
    tiledlayout(1, nP, 'TileSpacing', 'compact');
    for p = 1:nP
        nexttile;
        for s = 1:numel(CB{p})
            b = BER{p}(s, :);  b(ERR{p}(s, :) < P.plotMinErrors) = NaN;
            semilogy(P.SNRdB, b, ['-' mk{s}], 'LineWidth', 1.6, 'DisplayName', CB{p}(s).name); hold on;
        end
        grid on; box on; ylim([1e-6 1]); xlim([P.SNRdB(1) P.SNRdB(end)]);
        xlabel(sprintf('%s (dB)', strrep(P.snrType, 'N0', '/N_0'))); ylabel('BER');
        title(sprintf('%s | %s, %d km/h', pts(p).title, P.tdlModel, P.speed_kmh));
        legend('Location', 'southwest');
        set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    end

    fprintf('\n%-50s | %8s | %7s | %7s | %s\n', 'Scheme', 'SE', 'dmin^2', 'K', sprintf('%s at BER %.0e', P.snrType, P.targetBER));
    for p = 1:nP
        fprintf('--- %s ---\n', pts(p).title);
        for s = 1:numel(CB{p})
            b = BER{p}(s, :);  b(ERR{p}(s, :) < P.plotMinErrors) = NaN;
            fprintf('%-50s | %8.4f | %7.3f | %7.1f | %6.2f dB\n', CB{p}(s).name, CB{p}(s).eta, ...
                CB{p}(s).dmin2, Knn{p}(s), snrAt(P.SNRdB, b, P.targetBER));
        end
    end
end

%% 6) Save results and figures

if P.saveResults
    vars = {'P', 'pts', 'CB', 'Knn', 'SEo', 'SEd', 'SEm'};
    if P.runBER, vars = [vars, {'BER', 'ERR', 'BITS', 'FR'}]; end
    save(P.resultsFile, vars{:}, '-v7.3');
    fprintf('Saved: %s\n', P.resultsFile);
end
if P.exportFigs
    figDir = fullfile(baseDir, 'figures');
    if ~isfolder(figDir), mkdir(figDir); end
    for fn = string(fieldnames(hFig)).'
        exportgraphics(hFig.(fn), fullfile(figDir, "fig_" + fn + ".png"), 'Resolution', 200);
        savefig(hFig.(fn), fullfile(figDir, "fig_" + fn + ".fig"));
    end
    fprintf('Figures saved in %s\n', figDir);
end

%% Local functions

function c = balancedCounts(n, Q)
% Mode counts as equal as possible.
c = floor(n/Q)*ones(1, Q);
c(1:mod(n, Q)) = c(1:mod(n, Q)) + 1;
end

function bI = indexBits(n, c)
% floor(log2(n!/prod(c!))) without overflow (small offset protects exact powers of 2).
bI = floor((gammaln(n+1) - sum(gammaln(c+1)))/log(2) + 1e-9);
end

function s = modName(M)
switch M
    case 2, s = 'BPSK';
    case 4, s = 'QPSK';
    otherwise, s = sprintf('%d-PSK', M);
end
end

function c = shortNames(names)
% Text before the colon (e.g. "DM-OTFS-IM [8 8]") for bar-chart labels.
c = cellstr(extractBefore(names + ":", ":"));
end

function x = snrAt(snr, ber, target)
% SNR at which the BER falls below the target, by log-linear interpolation
% between the last measured point above and the first measured point
% below the target. NaN entries (unreliable or not simulated) are skipped.
x = NaN;
v = find(~isnan(ber) & ber > 0);
for t = 1:numel(v) - 1
    a = v(t);  b = v(t+1);
    if ber(a) >= target && ber(b) < target
        x = snr(a) + (log10(target) - log10(ber(a))) * (snr(b) - snr(a)) / (log10(ber(b)) - log10(ber(a)));
        return;
    end
end
end
