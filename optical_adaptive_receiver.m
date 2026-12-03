%% OPTICAL_ADAPTIVE_RECEIVER.m
% Optical Communication Project 1 - Adaptive Receiver for a Fiber Link with
% Drifting Dispersion and Noise (single-channel NRZ-OOK, 10 Gb/s).
%
% HOW TO RUN: put this file alone in a folder, open it in MATLAB (R2016b or
% newer) and press Run.  Everything (link, scenarios, monitor, controllers,
% experiments, plots, tables) is in this one file; the functions are at the
% bottom.  A text copy of all printed results is saved to results_log.txt.
%
% BLOCKS:   Source -> Tx -> Fiber -> PIN -> Filter -> Sampler/Decision
%           Monitor (BER, Q, eye opening, SNR, Prx) -> Controller -> next block
%
% RECEIVERS COMPARED (same scenarios, same bits, same noise seeds):
%   fixed  : generic settings, never changed
%   manual : grid-searched ONCE by hand at the nominal (commissioning) link
%   rule   : rule-based coordinate/pattern search (baseline controller)
%   pso    : Particle Swarm Optimisation (required optimiser), event-triggered
%
% ASSUMPTIONS (stated on purpose, see report notes at the end of this file):
%   * Monitoring is TRAINING-AIDED: the receiver knows the PRBS test pattern
%     (like a BERT / pilot sequence), so BER is COUNTED, not blind.
%   * Q-based BER is an ESTIMATE (Gaussian eye statistics) and is labelled so.
%   * Decision threshold = fraction between measured 0-level and 1-level.
%   * Dispersion: 2nd-order (beta2) only, chirp-free source, no nonlinearity.
%   * Sampling-clock offset ('skew') is modelled as a true fractional delay of the
%     received signal; it gives the sampling-phase parameter something to track.

%% ============================ USER SWITCHES =============================
FAST  = true;    % true  = quick run (smaller windows/swarm)
                 % false = full run (more bits per block, slower)
PLOTS = true;    % false = tables only (no figures)
DEMO  = false;   % true  = open the live interactive demo at the very end

clear functions; close all; clc;
diary off; if exist('results_log.txt','file'), delete('results_log.txt'); end
diary('results_log.txt');
tAll = tic;

p   = default_params(FAST);
cfg = default_cfg(FAST);
print_params(p);

%% ======================= STEP 1: BASELINE LINK CHECK =====================
fprintf('\n=== STEP 1: baseline link, fixed receiver ===\n');
for L = [0 40 80]
    b = make_block(p, L, 1, 0, 0, 42);
    m = process_block(b, p, p.fixed);
    fprintf('L=%3d km | Prx=%6.1f dBm | errors=%5d/%d | Q=%6.2f | est.log10(BER)=%7.2f\n', ...
        L, m.P_dBm, m.errors, p.Nwin, m.Q, m.logber_est);
end

%% ======================= STEP 2: MANUAL TUNING (ONCE) ====================
fprintf('\n=== STEP 2: manual tuning at the nominal link (L=%d km, noise x%.1f) ===\n', ...
    cfg.nom.L, cfg.nom.noise);
bnom      = make_block(p, cfg.nom.L, cfg.nom.noise, 0, 0, 999);
rx_manual = manual_tune(p, bnom);
fprintf('manual: BW=%.2f GHz | thr=%.2f | phase=%.2f   (fixed: BW=%.2f GHz | thr=%.2f | phase=%.2f)\n', ...
    rx_manual.BW/1e9, rx_manual.thr, rx_manual.phase, p.fixed.BW/1e9, p.fixed.thr, p.fixed.phase);

%% ======================= STEP 3: SCENARIOS ===============================
S = make_scenarios(cfg.Nblk);
fprintf('\n=== STEP 3: scenarios (fixed seeds) ===\n');
for s = 1:numel(S)
    fprintf('S%d [%s] %-22s L: %5.1f -> %5.1f km | noise x%.1f -> x%.1f | att drift %.1f dB | skew %+.2f..%+.2f Tb\n', ...
        s, S(s).set, S(s).name, S(s).L(1), S(s).L(end), S(s).noise(1), S(s).noise(end), S(s).att(end), min(S(s).skew), max(S(s).skew));
end
idxTrain = find(strcmp({S.set}, 'train'));
idxTest  = find(strcmp({S.set}, 'test'));

fprintf('\nGenerating channel realisations for the training scenarios...\n');
rawTrain = cell(1, numel(S));
for s = idxTrain, rawTrain{s} = gen_raw(p, S(s)); end

%% ======================= STEP 4: TUNE CONTROLLER ON TRAIN SET ============
fprintf('\n=== STEP 4: controller hyper-parameter tuning (TRAIN scenarios only) ===\n');
ctl = default_ctl(FAST);

% --- rule-based: step scale ---
fprintf('Rule-based: step scale search\n');
bestScore = inf;  bestScale = 1;
for sc = cfg.grid.rule_scale
    c = ctl;  c.rule.scale = sc;
    sc_score = 0;  ev = 0;
    for s = idxTrain
        r = run_receiver(p, c, rawTrain{s}, 'rule', p.fixed);
        sc_score = sc_score + mean(log10(max(r.ber, 0.5/p.Nwin))) / numel(idxTrain);
        ev = ev + sum(r.evals);
    end
    fprintf('  scale=%.2f | mean log10(BER)=%6.3f | evals=%d\n', sc, sc_score, ev);
    if sc_score < bestScore, bestScore = sc_score; bestScale = sc; end
end
ctl.rule.scale = bestScale;
fprintf('  -> chosen rule step scale = %.2f\n', bestScale);

% --- PSO: swarm size, iterations, retune margin ---
fprintf('PSO: [particles iterations margin] search\n');
bestScore = inf;  bestCfg = cfg.grid.pso(1,:);
for g = 1:size(cfg.grid.pso,1)
    c = ctl;
    c.pso.nP = cfg.grid.pso(g,1);  c.pso.nIt = cfg.grid.pso(g,2);  c.pso.margin = cfg.grid.pso(g,3);
    sc_score = 0;  ev = 0;
    for s = idxTrain
        r = run_receiver(p, c, rawTrain{s}, 'pso', p.fixed);
        sc_score = sc_score + mean(log10(max(r.ber, 0.5/p.Nwin))) / numel(idxTrain);
        ev = ev + sum(r.evals);
    end
    fprintf('  [%2d %2d %.1f] | mean log10(BER)=%6.3f | evals=%d\n', ...
        c.pso.nP, c.pso.nIt, c.pso.margin, sc_score, ev);
    if sc_score < bestScore, bestScore = sc_score; bestCfg = cfg.grid.pso(g,:); end
end
ctl.pso.nP = bestCfg(1);  ctl.pso.nIt = bestCfg(2);  ctl.pso.margin = bestCfg(3);
fprintf('  -> chosen PSO: %d particles, %d iterations, margin %.1f decades\n', bestCfg);

%% ======================= STEP 5: RUN ALL RECEIVERS ON ALL SCENARIOS ======
fprintf('\n=== STEP 5: fixed vs manual vs rule-based vs PSO on all scenarios ===\n');
modes  = {'fixed','manual','rule','pso'};
rx0    = struct('fixed', p.fixed, 'manual', rx_manual, 'rule', p.fixed, 'pso', p.fixed);
RES    = cell(1, numel(S));
for s = 1:numel(S)
    if isempty(rawTrain{s}), raw = gen_raw(p, S(s)); else, raw = rawTrain{s}; end
    for k = 1:numel(modes)
        RES{s}.(modes{k}) = run_receiver(p, ctl, raw, modes{k}, rx0.(modes{k}));
    end
    clear raw
end
rawTrain = [];   % free memory

fprintf('\n%-3s %-22s %-7s | %-9s %-9s | %-8s %-7s | %-6s %-8s\n', ...
    '#','scenario','rx','meanlogBER','BER total','blocks>tg','Q(end)','evals','ctrl[s]');
for s = 1:numel(S)
    for k = 1:numel(modes)
        m = summarize(RES{s}.(modes{k}), p);
        fprintf('S%-2d %-22s %-7s | %9.3f %-9s | %7.0f%% %7.2f | %6d %8.3f\n', s, S(s).name, modes{k}, ...
            m.meanlog, fmt_ber(m.ber_all, p.Nwin*numel(RES{s}.(modes{k}).ber)), ...
            100*m.frac_above, m.Q_end, m.evals, m.time);
    end
    fprintf('\n');
end

%% ======================= STEP 6: NOISE-STEP RESPONSE =====================
fprintf('=== STEP 6: noise-step response (detection / recovery) ===\n');
fprintf('%-3s %-7s | detect[blk] recover[blk]  mean BER during recovery\n', '#', 'rx');
for s = find(~isnan([S.event]) & arrayfun(@(q) q.noise(end) > q.noise(1), S))
    for k = 1:numel(modes)
        [dt, rt, bm] = event_metrics(RES{s}.(modes{k}), p, S(s).event);
        fprintf('S%-2d %-7s | %10s %12s  %s\n', s, modes{k}, nan2dash(dt), nan2dash(rt), fmt_ber(bm, p.Nwin));
    end
end

%% ======================= STEP 7: FIBER-LENGTH SWEEP ======================
fprintf('\n=== STEP 7: fiber length sweep, clock skew 0.15 Tb (settled adaptive blocks, counted BER) ===\n');
SW = length_sweep(p, ctl, rx_manual, cfg.Ls, cfg.NsweepBlk);
fprintf('%-6s', 'L[km]'); fprintf(' | %-10s', modes{:}); fprintf('\n');
for i = 1:numel(cfg.Ls)
    fprintf('%-6d', cfg.Ls(i));
    for k = 1:numel(modes), fprintf(' | %-10s', fmt_ber(SW.ber(i,k), SW.Ntot)); end
    fprintf('\n');
end

%% ======================= STEP 8: GENERALIZATION ==========================
fprintf('\n=== STEP 8: generalization (tuned on TRAIN, evaluated on unseen TEST) ===\n');
fprintf('%-7s | %-14s %-14s %-10s\n', 'rx', 'train meanlog', 'test meanlog', 'gap');
for k = 1:numel(modes)
    tr = 0;  te = 0;
    for s = idxTrain, tr = tr + summarize(RES{s}.(modes{k}), p).meanlog / numel(idxTrain); end
    for s = idxTest,  te = te + summarize(RES{s}.(modes{k}), p).meanlog / numel(idxTest);  end
    fprintf('%-7s | %-14.3f %-14.3f %-10.3f\n', modes{k}, tr, te, te - tr);
end
fprintf('(lower = better; a small gap means the tuned controller generalises)\n');

%% ======================= STEP 9: PLOTS ===================================
if PLOTS
    fprintf('\n=== STEP 9: plots ===\n');
    for s = 1:numel(S), plot_scenario(p, S(s), RES{s}, modes, s); end
    plot_length_sweep(p, SW, cfg.Ls, modes);
    plot_tradeoffs(p);
    plot_convergence(p, ctl, S, cfg);
    plot_eyes(p, RES{3}, S(3));
end

fprintf('\n=== DONE in %.1f s ===\n', toc(tAll));
save('results.mat', 'p', 'cfg', 'ctl', 'S', 'RES', 'SW', 'rx_manual');
diary off;

if DEMO, live_demo(p, ctl); end

%% ========================================================================
%                              LOCAL FUNCTIONS
% ========================================================================

% ---------------------------- PARAMETERS --------------------------------
function p = default_params(FAST)
% All link parameters, units, limits and assumptions in one place.
p.Rb      = 10e9;       % bit rate                          [bit/s]
p.lambda  = 1550e-9;    % wavelength                        [m]
p.Ptx_dBm = 0;          % launch (average) power            [dBm]
p.ER_dB   = 10;         % extinction ratio                  [dB]
p.sps     = 16;         % samples per bit                   [-]
p.rise    = 0.3;        % Tx 10-90% edge smoothing          [fraction of Tb]
p.alpha   = 0.2;        % fibre attenuation                 [dB/km]
p.D       = 17;         % chromatic dispersion              [ps/(nm km)]
p.extra_loss_dB = 6;    % connectors/splices/coupling       [dB]
p.R       = 0.9;        % PIN responsivity                  [A/W]
p.Id      = 1e-9;       % dark current                      [A]
p.in_th   = 10e-12;     % thermal noise density (TIA)       [A/sqrt(Hz)]
% --- controlled parameters and hard limits ---
p.lim.BW    = [0.4 1.0] * p.Rb;   % electrical filter 3 dB bandwidth [Hz]
p.lim.thr   = [0.2 0.8];          % threshold, fraction of (mu0..mu1)
p.lim.phase = [0.25 0.75];        % sampling phase, fraction of Tb
p.fixed = struct('BW', 0.7*p.Rb, 'thr', 0.5, 'phase', 0.5);
% --- monitoring / target ---
if FAST, p.Nwin = 2^12; else, p.Nwin = 2^13; end   % bits per measurement window
p.G          = 16;      % guard bits each side of the window (FFT edge effects)
p.BER_target = 1e-3;    % TARGET (counted BER per window); see report note
Nsamp = (p.Nwin + 2*p.G) * p.sps;
p.f   = [0:Nsamp/2-1, -Nsamp/2:-1]' * (p.Rb*p.sps / Nsamp);   % FFT axis [Hz]
end

function cfg = default_cfg(FAST)
cfg.nom.L = 50;  cfg.nom.noise = 1;          % nominal (commissioning) link
if FAST
    cfg.Nblk = 20;  cfg.Ls = [40 60 70 80 90 100];  cfg.NsweepBlk = 5;
    cfg.grid.rule_scale = [0.5 1 2];
    cfg.grid.pso = [8 8 0.7; 12 10 0.7];
else
    cfg.Nblk = 30;  cfg.Ls = 30:10:100;  cfg.NsweepBlk = 6;
    cfg.grid.rule_scale = [0.5 1 2];
    cfg.grid.pso = [8 8 0.7; 12 12 0.7; 12 12 0.3; 16 16 0.7];
end
end

function ctl = default_ctl(FAST)
ctl.seed     = 2026;
ctl.trig_dec = 1;                 % act if est.BER > target/10^trig_dec
ctl.rule.step  = [0.05 0.05 0.04];% [BW/Rb  thr  phase] step sizes
ctl.rule.scale = 1;               % tuned on training scenarios
ctl.pso.nP = 12;  ctl.pso.nIt = 12;  ctl.pso.margin = 0.7;  % tuned
ctl.pso.patience = 4;  ctl.pso.w = 0.7;  ctl.pso.c1 = 1.5;  ctl.pso.c2 = 1.5;
if FAST, ctl.pso.nIt = 10; end
end

function print_params(p)
fprintf('=== PARAMETER TABLE ===\n');
fprintf('Bit rate            %6.1f Gb/s     | Wavelength          %7.1f nm\n', p.Rb/1e9, p.lambda*1e9);
fprintf('Launch power        %6.1f dBm      | Extinction ratio    %7.1f dB\n', p.Ptx_dBm, p.ER_dB);
fprintf('Fibre loss          %6.2f dB/km    | Dispersion D        %7.1f ps/nm/km\n', p.alpha, p.D);
fprintf('Extra loss          %6.1f dB       | Responsivity        %7.2f A/W\n', p.extra_loss_dB, p.R);
fprintf('Dark current        %6.1f nA       | Thermal noise       %7.1f pA/rtHz\n', p.Id*1e9, p.in_th*1e12);
fprintf('Samples/bit         %6d          | Bits per window     %7d\n', p.sps, p.Nwin);
fprintf('Limits: BW %.1f-%.1f GHz | thr %.2f-%.2f | phase %.2f-%.2f Tb | target BER %.0e (counted)\n', ...
    p.lim.BW(1)/1e9, p.lim.BW(2)/1e9, p.lim.thr, p.lim.phase, p.BER_target);
end

% --------------------------- LINK MODEL ---------------------------------
function bits = gen_prbs(N, seed)
% PRBS-15 (x^15 + x^14 + 1). 'seed' picks the start state (repeatable).
reg  = mod(seed-1, 32767) + 1;        % 1..32767 (never all-zero)
bits = zeros(N,1);
for k = 1:N
    msb  = reg >= 16384;
    sec  = mod(floor(reg/8192), 2);
    bits(k) = msb;
    reg  = mod(2*reg, 32768) + double(xor(msb, sec));
end
end

function P = tx_nrz(bits, p)
% NRZ-OOK optical power [W] with finite extinction ratio and edge smoothing.
r    = 10^(-p.ER_dB/10);
Pavg = 1e-3 * 10^(p.Ptx_dBm/10);
P1   = 2*Pavg/(1+r);   P0 = r*P1;     % (P1+P0)/2 = Pavg
x    = repelem(bits(:), p.sps);
P    = P0 + (P1-P0)*x;
k    = max(1, round(p.rise*p.sps));
P    = conv(P, ones(k,1)/k, 'same');
end

function Prx = fiber_channel(P, L_km, p)
% Chromatic dispersion (beta2, chirp-free source) + fibre attenuation.
c     = 299792458;
beta2 = -(p.D*1e-6) * p.lambda^2 / (2*pi*c);          % [s^2/m]
H     = exp(1j * 0.5*beta2 * (L_km*1e3) * (2*pi*p.f).^2);
E     = ifft(fft(sqrt(P(:))) .* H);                   % optical field
Prx   = abs(E).^2 * 10^(-p.alpha*L_km/10);
end

function b = make_block(p, L_km, noise, att_dB, skew, seed)
% One measurement window of the channel + PIN photodiode (stored BEFORE the
% receiver filter, so any filter setting can be applied to the same noise).
% noise : multiplier on the thermal-noise density (receiver-noise scenario)
% att_dB: extra attenuation drift (e.g. connector ageing)
% skew  : sampling-clock timing offset, fraction of Tb (clock wander). Implemented
%         as a true fractional delay exp(-j*2*pi*f*skew*Tb) of the received signal,
%         so the best sampling phase moves to about 0.5 + skew.
G    = p.G;
bits = gen_prbs(p.Nwin + 2*G, seed);
P    = tx_nrz(bits, p);
Prx  = fiber_channel(P, L_km, p) * 10^(-(p.extra_loss_dB + att_dB)/10);
if skew ~= 0
    Prx = real(ifft(fft(Prx) .* exp(-1j*2*pi*p.f*skew/p.Rb)));
end
Fs   = p.Rb * p.sps;   q = 1.602e-19;   N = numel(Prx);
Iph  = p.R * Prx;
sig  = sqrt((2*q*(Iph + p.Id) + (noise*p.in_th)^2) * Fs/2);   % shot + thermal
rng(seed);
i    = Iph + p.Id + sig .* randn(N,1);
b.If   = single(fft(i));
b.bits = bits(G+1 : G+p.Nwin) > 0;
b.P_dBm = 10*log10(max((mean(i) - p.Id)/p.R, 1e-12)/1e-3);
end

function y = apply_filter(If, p, BW)
% Gaussian electrical low-pass, 3 dB bandwidth BW [Hz].
y = real(ifft(If .* 2.^(-0.5*(p.f/BW).^2)));
end

function smp = sample_block(y, p, phase)
% One sample per bit at 'phase' (fraction of Tb), linear interpolation.
pos = phase * p.sps;  i0 = floor(pos);  w = pos - i0;
idx = (p.G + (0:p.Nwin-1)') * p.sps + i0;
smp = (1-w)*y(idx) + w*y(idx+1);
end

% ------------------------------ MONITOR ---------------------------------
function [mu0, mu1, s0, s1] = eye_stats(smp, tb)
mu1 = mean(smp(tb));   mu0 = mean(smp(~tb));
s1  = max(std(smp(tb)), 1e-12);   s0 = max(std(smp(~tb)), 1e-12);
end

function l = qlog10(z)
% log10 of the Gaussian tail 0.5*erfc(z/sqrt(2)), accurate for large z.
z = min(max(z, -20), 1e3);   x = z/sqrt(2);
l = (log(0.5*erfcx(x)) - x.^2) / log(10);
end

function lb = est_logber(mu0, mu1, s0, s1, thr)
% Gaussian BER ESTIMATE for a given threshold (equiprobable bits), log10.
a  = qlog10((mu1 - thr)/s1);   b = qlog10((thr - mu0)/s0);
mx = max(a, b);
lb = mx + log10(0.5*(1 + 10^(min(a,b) - mx)));
end

function [m, y] = process_block(b, p, rx)
% Apply receiver settings to one block; return all monitor metrics.
y   = apply_filter(double(b.If), p, rx.BW);
smp = sample_block(y, p, rx.phase);
[mu0, mu1, s0, s1] = eye_stats(smp, b.bits);
thr = mu0 + rx.thr * (mu1 - mu0);
dec = smp > thr;
m.errors = sum(dec ~= b.bits);
m.ber    = m.errors / p.Nwin;                       % COUNTED BER
m.ci95   = 1.96*sqrt(max(m.ber*(1-m.ber),0)/p.Nwin);% normal-approx. 95% half-width
m.Q      = (mu1 - mu0)/(s1 + s0);                   % Q from eye statistics
m.ber_Q  = 0.5*erfc(m.Q/sqrt(2));                   % Q-based ESTIMATE
m.eye    = ((mu1 - 3*s1) - (mu0 + 3*s0)) / (mu1 - mu0);  % normalised eye opening
m.snr_dB = 10*log10((mu1-mu0)^2 / (s1^2 + s0^2));   % electrical eye SNR
m.P_dBm  = b.P_dBm;                                 % received optical power
m.logber_est = est_logber(mu0, mu1, s0, s1, thr);   % smooth objective (log10)
end

function f = obj_fun(Ifd, p, x, tb)
% Objective for the controllers: Gaussian-estimated log10(BER) for x=[BW/Rb thr phase].
y   = apply_filter(Ifd, p, x(1)*p.Rb);
smp = sample_block(y, p, x(3));
[mu0, mu1, s0, s1] = eye_stats(smp, tb);
f = est_logber(mu0, mu1, s0, s1, mu0 + x(2)*(mu1 - mu0));
end

% ----------------------- PARAMETER HELPERS / LIMITS ---------------------
function [lb, ub] = param_bounds(p)
lb = [p.lim.BW(1)/p.Rb, p.lim.thr(1), p.lim.phase(1)];
ub = [p.lim.BW(2)/p.Rb, p.lim.thr(2), p.lim.phase(2)];
end
function x = clampx(x, p)             % ENGINEERING LIMITS: never leave the box
[lb, ub] = param_bounds(p);   x = min(max(x(:).', lb), ub);
end
function x = rx2x(rx, p), x = [rx.BW/p.Rb, rx.thr, rx.phase]; end
function rx = x2rx(x, p), rx = struct('BW', x(1)*p.Rb, 'thr', x(2), 'phase', x(3)); end

% ---------------------------- CONTROLLERS -------------------------------
function [rx, ev, st] = ctrl_rule(b, p, rx, ctl, st)
% RULE-BASED baseline: coordinate pattern search, 6 evaluations per round.
Ifd = double(b.If);  tb = b.bits;
x   = rx2x(rx, p);   f0 = obj_fun(Ifd, p, x, tb);   ev = 1;
fin = f0;
if f0 > log10(p.BER_target) - ctl.trig_dec          % RULE 1: act only if degraded
    if ~isnan(st.prevf) && fin > st.prevf + 0.5     % RULE 2: channel changed -> big steps
        st.scale = 1;
    end
    steps = ctl.rule.step * ctl.rule.scale * st.scale;
    improved = false;
    for k = 1:3                                     % RULE 3: try +/- on each parameter
        best = x;  bestf = f0;
        for sgn = [-1 1]
            xc = x;  xc(k) = xc(k) + sgn*steps(k);  xc = clampx(xc, p);
            fc = obj_fun(Ifd, p, xc, tb);  ev = ev + 1;
            if fc < bestf, bestf = fc;  best = xc; end
        end
        if bestf < f0 - 1e-3, x = best;  f0 = bestf;  improved = true; end
    end
    if ~improved, st.scale = max(st.scale*0.5, 0.1); end   % RULE 4: shrink step
    rx = x2rx(clampx(x, p), p);
end
st.prevf = f0;
end

function [rx, ev, st] = ctrl_pso(b, p, rx, ctl, st, t)
% PSO controller: event-triggered re-optimisation on the last received block.
Ifd = double(b.If);  tb = b.bits;
x   = rx2x(rx, p);   f_now = obj_fun(Ifd, p, x, tb);   ev = 1;
absThr = log10(p.BER_target) - ctl.trig_dec;
if st.pending
    st.f_ref = f_now;  st.pending = false;  trig = false;   % reference AFTER retune
else
    trig = f_now > absThr && (isnan(st.f_ref) || f_now > st.f_ref + ctl.pso.margin);
    if ~trig && (isnan(st.f_ref) || f_now < st.f_ref), st.f_ref = f_now; end
end
if trig
    [lb, ub] = param_bounds(p);
    rng(ctl.seed + t);                              % repeatable swarm
    fobj = @(xx) obj_fun(Ifd, p, xx, tb);
    [xb, ~, nev] = pso_opt(fobj, lb, ub, x, ctl.pso);
    rx = x2rx(clampx(xb, p), p);
    ev = ev + nev;  st.pending = true;
end
end

function [xb, fb, nev, hist] = pso_opt(fobj, lb, ub, x0, c)
% Particle Swarm Optimisation.
% decision variables : x = [BW/Rb  threshold  phase]
% objective          : minimise log10(estimated BER)  (smooth, no floor)
% constraints        : box limits [lb,ub] enforced by clamping positions
% initialisation     : particle 1 = current setting, others uniform random
% stopping           : nIt iterations OR no gbest gain for 'patience' iterations
D  = numel(lb);   nP = c.nP;   vmax = 0.25*(ub - lb);
X  = repmat(lb, nP, 1) + rand(nP, D) .* repmat(ub - lb, nP, 1);
X(1,:) = min(max(x0(:).', lb), ub);
V  = (2*rand(nP, D) - 1) .* repmat(vmax, nP, 1) * 0.2;
F  = zeros(nP,1);   for i = 1:nP, F(i) = fobj(X(i,:)); end
nev = nP;   PB = X;   PF = F;   [fb, ix] = min(F);   xb = X(ix,:);
hist = [nev, fb];   stall = 0;
for it = 1:c.nIt
    improved = false;
    for i = 1:nP
        V(i,:) = c.w*V(i,:) + c.c1*rand(1,D).*(PB(i,:) - X(i,:)) + c.c2*rand(1,D).*(xb - X(i,:));
        V(i,:) = min(max(V(i,:), -vmax), vmax);
        X(i,:) = min(max(X(i,:) + V(i,:), lb), ub);
        f = fobj(X(i,:));  nev = nev + 1;
        if f < PF(i), PF(i) = f;  PB(i,:) = X(i,:); end
        if f < fb - 1e-6, fb = f;  xb = X(i,:);  improved = true; end
    end
    hist(end+1,:) = [nev, fb]; %#ok<AGROW>
    if improved, stall = 0; else, stall = stall + 1; end
    if stall >= c.patience, break; end
end
end

function rx = manual_tune(p, b)
% "Manual" engineer: coarse grid search ONCE at the commissioning link.
Ifd = double(b.If);  bestf = inf;  rx = p.fixed;
for bw = 0.4:0.1:1.0
    for th = 0.3:0.1:0.7
        for ph = 0.35:0.05:0.65
            f = obj_fun(Ifd, p, [bw th ph], b.bits);
            if f < bestf, bestf = f;  rx = x2rx([bw th ph], p); end
        end
    end
end
end

% --------------------- RECEIVER RUN OVER A SCENARIO ---------------------
function R = run_receiver(p, ctl, raw, mode, rx0)
% Feedback loop: measure block t with the current settings, then the
% controller picks the settings used for block t+1.
Nb = numel(raw);   rx = rx0;
st = struct('scale',1, 'prevf',NaN, 'f_ref',NaN, 'pending',false);
R.ber = zeros(1,Nb); R.errors = zeros(1,Nb); R.Q = R.ber; R.eye = R.ber; R.snr = R.ber;
R.P = R.ber; R.ber_Q = R.ber; R.logest = R.ber; R.evals = R.ber; R.tctl = R.ber;
R.BW = R.ber; R.thr = R.ber; R.phase = R.ber;
for t = 1:Nb
    b = raw{t};
    [m, y] = process_block(b, p, rx);
    R.ber(t) = m.ber;  R.errors(t) = m.errors;  R.Q(t) = m.Q;  R.eye(t) = m.eye;
    R.snr(t) = m.snr_dB;  R.P(t) = m.P_dBm;  R.ber_Q(t) = m.ber_Q;  R.logest(t) = m.logber_est;
    R.BW(t) = rx.BW;  R.thr(t) = rx.thr;  R.phase(t) = rx.phase;
    if t == Nb, R.y_last = y;  R.tb_last = b.bits; end
    tc = tic;  ev = 0;
    switch mode
        case 'rule', [rx, ev, st] = ctrl_rule(b, p, rx, ctl, st);
        case 'pso',  [rx, ev, st] = ctrl_pso(b, p, rx, ctl, st, t);
    end
    R.tctl(t) = toc(tc);  R.evals(t) = ev;
end
end

% ------------------------------ SCENARIOS -------------------------------
function S = make_scenarios(Nb)
% Repeatable scenarios (fixed seeds). 'event' = block index of a step change.
% skew = sampling-clock timing offset (fraction of Tb), see make_block.
t    = 1:Nb;
ramp = @(a, b, t0, t1) a + (b - a) * min(max((t - t0)/(t1 - t0), 0), 1);
e1 = round(0.4*Nb);  e3 = round(0.6*Nb);  e4 = round(0.3*Nb);  e6 = round(0.5*Nb);
z  = zeros(1,Nb);    o = ones(1,Nb);
mk = @(name,set,L,n,a,sk,seed,ev) struct('name',name,'set',set,'L',L,'noise',n,'att',a,'skew',sk,'seed',seed,'event',ev);
% ---- training scenarios (used to tune the controllers) ----
S(1) = mk('Noise step',      'train', 60*o, 1 + 2.5*(t >= e1), z, 0.15*o, 11, e1);
S(2) = mk('Dispersion ramp', 'train', ramp(40, 85, round(0.15*Nb), round(0.85*Nb)), o, z, 0.10*o, 12, NaN);
S(3) = mk('Combined',        'train', ramp(50, 75, round(0.2*Nb), round(0.7*Nb)), 1 + 1*(t >= e3), ...
                                       ramp(0, 1.5, round(0.3*Nb), round(0.9*Nb)), ramp(0, 0.2, 1, Nb), 13, e3);
% ---- unseen scenarios (never used for tuning) ----
S(4) = mk('Noise step (unseen)',  'test', 70*o, 1 + 2*(t >= e4), z, -0.15*o, 14, e4);
S(5) = mk('Ramp down (unseen)',   'test', ramp(85, 45, round(0.1*Nb), round(0.9*Nb)), 1.5*o, z, ramp(0.2, -0.1, 1, Nb), 15, NaN);
S(6) = mk('Oscillation (unseen)', 'test', 65 + 15*sin(2*pi*t/Nb), 1 + 1.5*(t >= e6), ramp(0, 2, 1, Nb), 0.15*sin(4*pi*t/Nb), 16, e6);
end

function raw = gen_raw(p, s)
% Channel realisation of a scenario: identical for every receiver.
Nb = numel(s.L);   raw = cell(1, Nb);
for t = 1:Nb
    raw{t} = make_block(p, s.L(t), s.noise(t), s.att(t), s.skew(t), s.seed*100 + t);
end
end

% ------------------------- ANALYSIS HELPERS -----------------------------
function m = summarize(r, p)
Nb = numel(r.ber);
m.meanlog    = mean(log10(max(r.ber, 0.5/p.Nwin)));
m.ber_all    = sum(r.errors) / (Nb * p.Nwin);
m.frac_above = mean(r.ber > p.BER_target);
m.Q_end      = mean(r.Q(max(1,Nb-2):Nb));
m.evals      = sum(r.evals);
m.time       = sum(r.tctl);
end

function [dt, rt, bm] = event_metrics(r, p, ev)
% detection: first block >= ev where the monitor's estimate exceeds target
% recovery : first block >= ev from which 2 consecutive blocks meet target
Nb = numel(r.ber);   tg = log10(p.BER_target);
d  = find(r.logest(ev:end) > tg, 1);   dt = NaN;  if ~isempty(d), dt = d - 1; end
rt = NaN;
for t = ev:Nb-1
    if all(r.ber(t:t+1) <= p.BER_target), rt = t - ev; break; end
end
if isnan(rt), bm = mean(r.ber(ev:end)); else, bm = mean(r.ber(ev:ev+rt)); end
end

function s = fmt_ber(b, Ntot)
if b == 0, s = sprintf('<%.1e', 3/Ntot); else, s = sprintf('%.2e', b); end
end
function s = nan2dash(v)
if isnan(v), s = 'never'; else, s = sprintf('%d', v); end
end

function SW = length_sweep(p, ctl, rx_manual, Ls, Nb)
modes = {'fixed','manual','rule','pso'};
rx0 = struct('fixed', p.fixed, 'manual', rx_manual, 'rule', p.fixed, 'pso', p.fixed);
SW.ber = zeros(numel(Ls), 4);   SW.Ntot = 3*p.Nwin;
for i = 1:numel(Ls)
    s = struct('L', Ls(i)*ones(1,Nb), 'noise', ones(1,Nb), 'att', zeros(1,Nb), 'skew', 0.15*ones(1,Nb), 'seed', 700 + Ls(i));
    raw = gen_raw(p, s);
    for k = 1:4
        r = run_receiver(p, ctl, raw, modes{k}, rx0.(modes{k}));
        SW.ber(i,k) = sum(r.errors(end-2:end)) / SW.Ntot;     % last 3 (settled) blocks
    end
end
end

% ------------------------------- PLOTS ----------------------------------
function plot_scenario(p, s, R, modes, idx)
col = {[0.5 0.5 0.5], [0.85 0.5 0], [0 0.6 0.2], [0.8 0 0]};
Nb = numel(R.fixed.ber);   t = 1:Nb;
figure('Name', sprintf('S%d %s', idx, s.name), 'Position', [100 60 900 820]);
subplot(5,1,1); yyaxis left; plot(t, s.L, 'k-', 'LineWidth', 1.4); ylabel('L (km)');
yyaxis right; plot(t, s.noise, 'm-', 'LineWidth', 1.4); ylabel('noise (x)'); grid on;
title(sprintf('S%d: %s (%s set)  - channel conditions', idx, s.name, s.set));
subplot(5,1,2); hold on;
for k = 1:4, semilogy(t, max(R.(modes{k}).ber, 0.5/p.Nwin), '-o', 'Color', col{k}, 'LineWidth', 1.2, 'MarkerSize', 3); end
set(gca, 'YScale', 'log'); plot([1 Nb], p.BER_target*[1 1], 'k--');
ylabel('BER (counted)'); legend([modes {'target'}], 'Location', 'eastoutside'); grid on;
subplot(5,1,3); hold on;
for k = 1:4, plot(t, R.(modes{k}).Q, '-', 'Color', col{k}, 'LineWidth', 1.3); end
ylabel('Q-factor'); grid on;
subplot(5,1,4); hold on;
for k = 1:4, plot(t, R.(modes{k}).BW/1e9, '-', 'Color', col{k}, 'LineWidth', 1.3); end
ylabel('Filter BW (GHz)'); grid on;
subplot(5,1,5); hold on;
plot(t, R.pso.thr, '-', 'Color', col{4}, 'LineWidth', 1.3); plot(t, R.pso.phase, '--', 'Color', col{4}, 'LineWidth', 1.3);
plot(t, R.rule.thr, '-', 'Color', col{3}, 'LineWidth', 1.3); plot(t, R.rule.phase, '--', 'Color', col{3}, 'LineWidth', 1.3);
ylabel('thr (solid) / phase (dashed)'); xlabel('Block index (1 block = bits per window)');
legend({'PSO thr','PSO phase','Rule thr','Rule phase'}, 'Location', 'eastoutside'); grid on;
end

function plot_length_sweep(p, SW, Ls, modes)
col = {[0.5 0.5 0.5], [0.85 0.5 0], [0 0.6 0.2], [0.8 0 0]};
figure('Name', 'Length sweep'); hold on;
for k = 1:4
    b = SW.ber(:,k);   z = (b == 0);   b(z) = 3/SW.Ntot;
    plot(Ls, b, '-', 'Color', col{k}, 'LineWidth', 1.4);
    plot(Ls(~z), b(~z), 'o', 'Color', col{k}, 'MarkerFaceColor', col{k}, 'HandleVisibility', 'off');
    plot(Ls(z), b(z), 'v', 'Color', col{k}, 'HandleVisibility', 'off');
end
set(gca, 'YScale', 'log'); plot([Ls(1) Ls(end)], p.BER_target*[1 1], 'k--');
grid on; xlabel('Fibre length (km)'); ylabel('Counted BER (settled blocks)');
legend([modes {'target'}], 'Location', 'northwest');
title('Length sweep (triangles = zero errors, plotted at the 95% upper bound 3/N)');
end

function plot_tradeoffs(p)
bA = make_block(p, 40, 1, 0, 0, 301);   bB = make_block(p, 40, 5, 0, 0, 302);   bC = make_block(p, 75, 1, 0, 0, 303);
blk = {bA, bB, bC};  nm = {'L=40 km, noise x1','L=40 km, noise x5','L=75 km, noise x1'};
col = {[0 0.4 0.8], [0.8 0 0], [0 0.6 0.2]};
figure('Name', 'Parameter trade-offs', 'Position', [100 100 950 380]);
bw = 0.4:0.05:1.0;   th = 0.2:0.05:0.8;
subplot(1,2,1); hold on;
for c = 1:3
    f = arrayfun(@(v) obj_fun(double(blk{c}.If), p, [v 0.5 0.5], blk{c}.bits), bw);
    plot(bw*p.Rb/1e9, f, '-o', 'Color', col{c}, 'MarkerSize', 3, 'LineWidth', 1.3);
end
grid on; xlabel('Filter bandwidth (GHz)'); ylabel('est. log_{10}(BER)  [Gaussian estimate]');
title('BW: noise (wide) vs ISI (narrow)'); legend(nm, 'Location', 'north');
subplot(1,2,2); hold on;
for c = 1:3
    f = arrayfun(@(v) obj_fun(double(blk{c}.If), p, [0.7 v 0.5], blk{c}.bits), th);
    plot(th, f, '-o', 'Color', col{c}, 'MarkerSize', 3, 'LineWidth', 1.3);
end
grid on; xlabel('Threshold (fraction between 0- and 1-level)'); ylabel('est. log_{10}(BER)  [Gaussian estimate]');
title('Threshold vs signal-dependent noise / asymmetric eye'); legend(nm, 'Location', 'north');
end

function plot_convergence(p, ctl, S, cfg)
% Convergence of rule-based vs PSO on the first block after the noise step.
s  = S(1);  t = min(s.event + 1, numel(s.L));
b  = make_block(p, s.L(t), s.noise(t), s.att(t), s.skew(t), s.seed*100 + t);
Ifd = double(b.If);  tb = b.bits;
c2 = ctl;  c2.trig_dec = 100;                         % always act in this demo
rx = p.fixed;  st = struct('scale',1,'prevf',NaN,'f_ref',NaN,'pending',false);
evs = 1;  fs = obj_fun(Ifd, p, rx2x(rx,p), tb);
for k = 1:15
    [rx, ev, st] = ctrl_rule(b, p, rx, c2, st);
    evs(end+1) = evs(end) + ev - 1; %#ok<AGROW>
    fs(end+1)  = obj_fun(Ifd, p, rx2x(rx,p), tb); %#ok<AGROW>
end
[lb, ub] = param_bounds(p);   rng(ctl.seed);
[~, ~, ~, h] = pso_opt(@(xx) obj_fun(Ifd, p, xx, tb), lb, ub, rx2x(p.fixed, p), ctl.pso);
figure('Name', 'Convergence'); hold on;
stairs(evs, fs, '-', 'Color', [0 0.6 0.2], 'LineWidth', 1.6);
stairs(h(:,1), h(:,2), '-', 'Color', [0.8 0 0], 'LineWidth', 1.6);
grid on; xlabel('Objective evaluations (computational effort)'); ylabel('best est. log_{10}(BER)');
legend({'Rule-based','PSO'}, 'Location', 'northeast');
title(sprintf('Convergence after the noise step (L=%g km, noise x%g)', s.L(t), s.noise(t)));
end

function plot_eyes(p, R, s)
figure('Name', 'Eye diagrams', 'Position', [100 100 950 380]);
subplot(1,2,1); draw_eye(R.fixed.y_last, p); title(sprintf('Fixed receiver (end of S3: L=%.0f km, noise x%.0f)', s.L(end), s.noise(end)));
subplot(1,2,2); draw_eye(R.pso.y_last,   p); title('After PSO adaptation (same bits, same noise)');
end
function draw_eye(y, p)
nb = 600;   seg = y(p.G*p.sps + 1 : p.G*p.sps + nb*p.sps);
Y  = reshape(seg, 2*p.sps, []);
plot((0:2*p.sps-1)/p.sps, Y*1e6, 'Color', [0.35 0.5 0.95]);
grid on; xlabel('Time (bit periods)'); ylabel('Photocurrent (\muA)');
end

% ------------------------------ LIVE DEMO -------------------------------
function live_demo(p, ctl)
% Interactive demo: change the channel with the buttons, watch the receiver adapt.
fig = figure('Name', 'Live adaptive receiver', 'Position', [80 60 1000 700]);
setappdata(fig, 'L', 40);  setappdata(fig, 'noise', 1);  setappdata(fig, 'skew', 0);  setappdata(fig, 'stop', false);
uicontrol('Style','pushbutton','String','Noise x2','Position',[10 5 90 28],'Callback',@(~,~) setappdata(fig,'noise',getappdata(fig,'noise')*2));
uicontrol('Style','pushbutton','String','Noise /2','Position',[105 5 90 28],'Callback',@(~,~) setappdata(fig,'noise',max(getappdata(fig,'noise')/2,1)));
uicontrol('Style','pushbutton','String','Length +10 km','Position',[200 5 110 28],'Callback',@(~,~) setappdata(fig,'L',getappdata(fig,'L')+10));
uicontrol('Style','pushbutton','String','Length -10 km','Position',[315 5 110 28],'Callback',@(~,~) setappdata(fig,'L',max(getappdata(fig,'L')-10,0)));
uicontrol('Style','pushbutton','String','Clock skew +0.1','Position',[430 5 110 28],'Callback',@(~,~) setappdata(fig,'skew',min(getappdata(fig,'skew')+0.1,0.2)));
uicontrol('Style','pushbutton','String','Clock skew -0.1','Position',[545 5 110 28],'Callback',@(~,~) setappdata(fig,'skew',max(getappdata(fig,'skew')-0.1,-0.2)));
uicontrol('Style','pushbutton','String','STOP','Position',[660 5 70 28],'Callback',@(~,~) setappdata(fig,'stop',true));
rx = p.fixed;  st = struct('scale',1,'prevf',NaN,'f_ref',NaN,'pending',false);
hb = [];  hq = [];  hw = [];  t = 0;
while ishandle(fig) && ~getappdata(fig,'stop')
    t = t + 1;   L = getappdata(fig,'L');   nz = getappdata(fig,'noise');
    b = make_block(p, L, nz, 0, getappdata(fig,'skew'), 5000 + t);
    [m, y] = process_block(b, p, rx);
    hb(end+1) = max(m.ber, 0.5/p.Nwin); hq(end+1) = m.Q; hw(end+1) = rx.BW/1e9; %#ok<AGROW>
    subplot(2,2,1); draw_eye(y, p);
    title(sprintf('Eye | L=%d km, noise x%g, skew %+.1f Tb', L, nz, getappdata(fig,'skew')));
    subplot(2,2,2); semilogy(hb, 'r-o'); hold on; plot([1 max(2,t)], p.BER_target*[1 1], 'k--'); hold off;
    grid on; xlabel('block'); ylabel('counted BER'); title('BER (dashed = target)');
    subplot(2,2,3); plot(hq, 'b-o'); grid on; xlabel('block'); ylabel('Q'); title('Q-factor');
    subplot(2,2,4); plot(hw, 'g-o'); grid on; xlabel('block'); ylabel('BW (GHz)');
    title(sprintf('thr=%.2f  phase=%.2f', rx.thr, rx.phase));
    drawnow;
    [rx, ~, st] = ctrl_pso(b, p, rx, ctl, st, t);
end
end

%% ============================ NOTES FOR THE REPORT =======================
% * BER: counted from known PRBS bits; Q-based BER is only an estimate.
%   A window with zero errors gives only the 95% upper bound 3/N.
% * Q = (mu1-mu0)/(s1+s0) from eye statistics at the sampling instant.
% * Noise model: signal-dependent shot noise 2q(Iph+Id) and thermal noise
%   (in_th)^2 as white currents, then shaped by the Gaussian receiver filter.
% * Dispersion: H(f)=exp(j*beta2*L*w^2/2), beta2=-D*lambda^2/(2*pi*c).
%   No chirp, no nonlinearity, no PMD -> these are NOT modelled.
% * Controller limits are enforced by clamping (clampx) in every controller.
% * Retuning reuses the last received block (stored before the filter), so
%   the new settings act on the next block (feedback delay = 1 block).
% * Limitation: PSO optimises on one noisy block -> slightly optimistic.
