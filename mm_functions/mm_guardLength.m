function Lg = mm_guardLength(P)
%MM_GUARDLENGTH  Guard length (ZP for OTFS, CP for OFDM) in samples.
%   The guard must cover the whole discrete channel response:
%   preTaps (interpolation pre-cursor) + largest TDL delay + postTaps.
%   It is computed over TDL-A, TDL-B and TDL-C, so that all models and
%   both waveforms use the same frame length.

Ts = 1/(P.M*P.df);
tauMax = 0;
for m = ["TDL-A","TDL-B","TDL-C"]
    tauMax = max(tauMax, max(mm_tdlProfile(m))*P.DS);
end
Lg = P.preTaps + ceil(tauMax/Ts) + P.postTaps;
end
