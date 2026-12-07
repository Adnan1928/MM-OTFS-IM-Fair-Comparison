function [G, ch] = mm_genTDLChannel(Ntx, P, model, speed_kmh)
%MM_GENTDLCHANNEL  One random realization of a time-varying 3GPP TDL channel.
%   [G, ch] = mm_genTDLChannel(Ntx, P, model, speed_kmh) returns the sparse
%   time-domain channel matrix G (Nrx x Ntx), so that the received samples
%   are r = G*s + w for a transmitted block s of Ntx samples.
%
%   Channel model (per call = per frame, independent realization):
%     r[q] = sum_l c[q,l] s[q-l],   c[q,l] = sum_p g_p[q] f_p[l]
%   * Tap delays tau_p = tauNorm_p*DS and powers from TR 38.901 (TDL-A/B/C),
%     powers normalized to sum 1 (average received SNR = transmit SNR).
%   * g_p[q]: Rayleigh fading with the Jakes (Clarke) Doppler spectrum,
%     generated as a sum of P.numSinusoids sinusoids with random angles of
%     arrival and phases. Each tap therefore has a continuous spread of
%     Doppler shifts nu = fD*cos(alpha) and varies within the frame.
%   * f_p[l]: band-limited (sinc) interpolation of the fractional delay
%     tau_p/Ts, truncated to l = 0..Lf-1 and normalized to unit energy.
%     Index l = P.preTaps corresponds to zero delay. Delays are therefore
%     not rounded to the delay grid.
%
%   ch contains the tap delays, powers, maximum Doppler, the gains g_p[q],
%   the filters f_p[l] and the sizes.

Ts  = 1/(P.M*P.df);                        % sampling period (s)
[tauNorm, powdB] = mm_tdlProfile(model);
tau = tauNorm*P.DS;                        % tap delays (s)
pw  = 10.^(powdB/10);  pw = pw/sum(pw);    % normalized tap powers
Np  = numel(tau);
fD  = speed_kmh/3.6*P.fc/physconst('LightSpeed');   % maximum Doppler (Hz)

% ---- fractional-delay filters f_p[l] (Np x Lf) ----
tauS = tau/Ts;                             % delays in samples (fractional)
Lf   = P.preTaps + ceil(max(tauS)) + P.postTaps + 1;
l    = 0:Lf-1;
arg  = l - P.preTaps - tauS;               % Np x Lf
f    = ones(size(arg));
nz   = abs(arg) > 1e-12;
f(nz) = sin(pi*arg(nz))./(pi*arg(nz));     % sinc interpolation
f    = f./sqrt(sum(abs(f).^2, 2));         % unit energy per tap

% ---- Jakes fading g_p[q] (Nrx x Np), sum of sinusoids ----
Nrx = Ntx + Lf - 1;
t   = (0:Nrx-1)*Ts;                        % 1 x Nrx
Ns  = P.numSinusoids;
g   = zeros(Nrx, Np);
for p = 1:Np
    alpha = 2*pi*rand(Ns,1);               % angles of arrival
    phi   = 2*pi*rand(Ns,1);               % initial phases
    g(:,p) = sqrt(pw(p)/Ns) * sum(exp(1j*(2*pi*fD*cos(alpha)*t + phi)), 1).';
end

% ---- time-varying impulse response c[q,l] and channel matrix ----
C  = g*f;                                  % Nrx x Lf
q  = (1:Nrx).';
I = cell(Lf,1); J = I; V = I;
for li = 1:Lf
    k  = q - (li-1);                       % transmitted sample index
    ok = k >= 1 & k <= Ntx;
    I{li} = q(ok); J{li} = k(ok); V{li} = C(ok,li);
end
G = sparse(vertcat(I{:}), vertcat(J{:}), vertcat(V{:}), Nrx, Ntx);

ch = struct('model', string(model), 'tau', tau, 'pow', pw, 'fD', fD, ...
            'Ts', Ts, 'gains', g, 'filters', f, 'Lf', Lf, 'Nrx', Nrx);
end
