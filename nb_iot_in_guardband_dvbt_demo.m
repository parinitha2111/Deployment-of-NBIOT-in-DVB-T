function nb_iot_in_guardband_dvbt_demo()
% Two DVB-T carriers at ±Fsep, NB-IoT in the guardband (DC).
% Robust NB-IoT EVM path (LTE Toolbox) + NB power boost + tight LP recovery.

clc; close all;

%% ---------------- User controls ----------------
Fs        = 20e6;       % composite Fs
N         = 262144;     % samples
Fsep      = 4.5e6;        % DVB-T centers (±Fsep)
BW_DVBT   = 8e6;        % DVB-T ~8 MHz
BW_NB     = 180e3;      % NB-IoT ~180 kHz

% === NB-IoT POWER BOOST (raise if lock is still hard) ===
NB_boostdB   = 22;      % try 18 → 20 → 22 → 24 dB
nbPowerBoost = NB_boostdB;

% Mild DVB-T notch near DC helps NB demod
addNotch       = true;
notchBW        = 300e3;     % total notch ~±150 kHz
notchTrans     = 40e3;
notchRipple_dB = 60;

% Tight LP used to *recover NB from composite* before EVM:
lp_pass  = 90e3;            % passband edge
lp_stop  = 250e3;           % stopband edge
lp_rp    = 0.5;             % pass ripple (dB)
lp_rs    = 60;              % stop attenuation (dB)

%% ---------------- Build composite (manual DVB-T + Toolbox NB) ----------------
t = (0:N-1).' / Fs;

% Wideband DVB-T-ish baseband (bandlimited complex noise)
s_dvbt0 = bandlimited_noise(N, Fs, BW_DVBT);
s_dvbt0 = s_dvbt0 / rms(s_dvbt0);

% Optional DC notch (keeps guardband cleaner)
if addNotch
    b_bs = design_notch_dc(Fs, notchBW, notchTrans, notchRipple_dB);
    s_dvbt0 = filter(b_bs,1,s_dvbt0);
    s_dvbt0 = s_dvbt0 / max(rms(real(s_dvbt0)), rms(imag(s_dvbt0)));
end

% Shift to ±Fsep
sL = s_dvbt0 .* exp(+1j*2*pi*(-Fsep)*t);
sR = s_dvbt0 .* exp(+1j*2*pi*(+Fsep)*t);

% --- NB-IoT with LTE Toolbox (preferred for EVM) ---
useLTE = (exist('NBIoTDownlinkWaveformGenerator','class')==8) && ...
         (exist('hNPDSCHEVM','file')==2)            && ...
         (exist('lteNBDLFrameOffset','file')==2);

nb_up  = []; nbInfo = []; ngen = [];
if useLTE
    ngen = NBIoTDownlinkWaveformGenerator;
    ngen.Config.CellRefP = 1;
    ngen.Config.NNCellID = 0;
    ngen.Config.NFrame   = 0;
    ngen.Config.TotSubframes = 10;
    ngen.Config.OperationMode = "Guardband";
    ngen.Config.NPDSCH.StartSubframe = 2;
    ngen.Config.NPDSCH.NRep = 1;
    ngen.Config.Windowing = 3;

    [nbWaveform, ~, nbInfo] = generateWaveform(ngen);

    % Upsample NB to Fs and length-match
    [P,Q] = rat(Fs/nbInfo.SamplingRate);
    nb_up = resample(nbWaveform, P, Q);
    if length(nb_up) >= N
        nb_up = nb_up(1:N,1);
    else
        nb_up = [nb_up; zeros(N-length(nb_up),1)];
    end
    % BOOST
    nb_up = nb_up * db2mag(nbPowerBoost);
else
    % Fallback NB if LTE Toolbox isn't present
    nb_up = bandlimited_noise(N, Fs, BW_NB);
    nb_up = nb_up / rms(nb_up) * db2mag(NB_boostdB);
end

% Composite
x = sL + sR + nb_up;

%% ---------------- PSD + simple auto-markers ----------------
Nw=4096; Nov=Nw/2; Nfft=8192;
[Px,f] = pwelch(x, hamming(Nw), Nov, Nfft, Fs, 'centered');
PdB  = 10*log10(Px+eps);
PdBs = movmean(PdB, 41);

[Fc_neg, Fc_pos] = detect_dvbt_centers(f, PdBs, 1.0e6);
BWnb_Hz          = detect_nb_bw(f, PdBs, 1.0e6, 10);
if ~isfinite(Fc_neg) || ~isfinite(Fc_pos) || Fc_neg>=0 || Fc_pos<=0
    Fc_pos = Fsep; Fc_neg = -Fsep;
end
if ~isfinite(BWnb_Hz) || BWnb_Hz<=0, BWnb_Hz = 180e3; end

Fsep_MHz = mean(abs([Fc_neg Fc_pos]))/1e6;
spanMHz  = max(12, 1.5*Fsep_MHz);

figure('Name','Two DVB-T carriers with NB-IoT in guardband (auto-detected, safe)');
plot(f/1e6, PdB, 'LineWidth',1.6); grid on;
xlabel('Frequency (MHz)'); ylabel('Power Spectral Density (dB/Hz)');
title('Two DVB-T carriers with NB-IoT in guardband (auto-detected, safe)');
xlim([-spanMHz spanMHz]); yl = ylim; ylim([yl(1)-1 yl(2)+1]); yl = ylim; hold on;
plot([Fc_neg Fc_neg]/1e6, yl, 'b--', 'LineWidth',1.2);
plot([Fc_pos Fc_pos]/1e6, yl, 'b--', 'LineWidth',1.2);
text(Fc_neg/1e6, yl(1)+1.2, sprintf('DVB-T (%.2f MHz)', Fc_neg/1e6), ...
     'Color','b','HorizontalAlignment','center','VerticalAlignment','bottom','FontWeight','bold');
text(Fc_pos/1e6, yl(1)+1.2, sprintf('DVB-T (%.2f MHz)', Fc_pos/1e6), ...
     'Color','b','HorizontalAlignment','center','VerticalAlignment','bottom','FontWeight','bold');
BWnb_MHz = BWnb_Hz/1e6;
plot([-BWnb_MHz/2 BWnb_MHz/2], [yl(1)+0.6 yl(1)+0.6], 'r-', 'LineWidth',3);
text(0, yl(1)+2.0, sprintf('NB-IoT (~%.0f kHz)', BWnb_Hz/1e3), ...
     'Color','r','HorizontalAlignment','center','VerticalAlignment','bottom','FontWeight','bold');
hold off;

fprintf('Auto/Final: Fsep ≈ %.3f MHz | NB-IoT BW ≈ %.0f kHz | NB boost = %+g dB\n', ...
        Fsep_MHz, BWnb_Hz/1e3, NB_boostdB);

%% ---------------- NB-IoT recovery + EVM (robust) ----------------
if useLTE
    % 1) Very-narrow LP to reject DVB-T, then resample back to NB Fs
    bLP = design_tight_lp(Fs, lp_pass, lp_stop, lp_rp, lp_rs);
    yNB = filter(bLP,1,x);
    [P2,Q2] = rat(nbInfo.SamplingRate/Fs);
    rxNB = resample(yNB, P2, Q2);

    % 2) Coarse timing
    tofs = lteNBDLFrameOffset(ngen.Config, rxNB);
    if isempty(tofs) || ~isfinite(tofs) || tofs < 0 || tofs >= length(rxNB)
        rxUse = rxNB;
    else
        rxUse = rxNB(1+tofs:end,:);
    end

    % 3) EVM (safe extraction)
    cec = struct('PilotAverage','UserDefined','FreqWindow',13, ...
                 'TimeWindow',9,'InterpType','Cubic','InterpWindow','Centered', ...
                 'InterpWinSize',1,'Reference','NRS');

    try
        [evm,~] = hNPDSCHEVM(ngen.Config, cec, rxUse, nbInfo);
    catch
        % If a particular release throws, just stop quietly
        return;
    end

    % ---- Robust: only use finite values, never index beyond length ----
    vals = extract_evm_values(evm);
    vals = vals(isfinite(vals));
    if ~isempty(vals)
        nshow = min(numel(vals), 10);
        vals  = vals(1:nshow);

        % Labels: use true NPDSCH subframes if available; else 0..(nshow-1)
        sf_labels = 0:nshow-1;
        if isfield(nbInfo,'SubframeChannelTypes')
            ch = nbInfo.SubframeChannelTypes;
            if isstring(ch) || iscellstr(ch) || iscell(ch)
                npdsch_sf = find(strcmpi(ch,'NPDSCH')); % 1-based
            else
                npdsch_sf = [];
            end
            if ~isempty(npdsch_sf)
                % Cap labels length to nshow
                m = min(numel(npdsch_sf), nshow);
                sf_labels = npdsch_sf(1:m) - 1;       % print as 0..9
                % Also trim vals to same length (extra safety)
                vals = vals(1:m);
                nshow = m;
            end
        end

        for k=1:nshow
            fprintf('NB EVM subframe %d: %.3f%%\n', sf_labels(k), vals(k));
        end
        fprintf('Averaged EVM frame 0: %.3f%%\n', mean(vals));

        % Safe surface plotter
        plot_evm_surface_safe(evm);
    end
end
end % ---- main ----


%% ================= Helpers (explicit end) =================
function x = bandlimited_noise(N, Fs, BW)
Xf = (randn(N,1)+1j*randn(N,1))/sqrt(2);
faxis = linspace(-Fs/2, Fs/2, N).';
mask  = abs(faxis) <= BW/2;
Xf(~mask) = 0;
x = ifft(ifftshift(Xf)) * sqrt(N);
end

function b = design_notch_dc(Fs, notchBW, transW, ripple_dB)
Fc1 = (notchBW/2 - transW/2)/(Fs/2);
Fc2 = (notchBW/2 + transW/2)/(Fs/2);
if Fc1<=0, Fc1 = 0.5*Fc2; end
A   = max(40, ripple_dB);
beta = 0.1102*(A-8.7);
dF = (Fc2-Fc1);
L  = max(101, ceil((A-8)/(2.285*2*pi*dF)));
if mod(L,2)==0, L=L+1; end
b  = fir1(L-1, [Fc1 Fc2], 'stop', kaiser(L, beta));
end

function [Fc_neg, Fc_pos] = detect_dvbt_centers(f, PdBs, nb_guard_hz)
Fc_neg = NaN; Fc_pos = NaN;
if nargin<3, nb_guard_hz = 1.0e6; end
PdBn = PdBs - max(PdBs);
idxNeg = (f < -nb_guard_hz);
idxPos = (f >  nb_guard_hz);
try
    [~, locN] = findpeaks(PdBn(idxNeg), 'MinPeakProminence',3,'NPeaks',3);
    [~, locP] = findpeaks(PdBn(idxPos), 'MinPeakProminence',3,'NPeaks',3);
    if ~isempty(locN), i0N = find(idxNeg,1,'first'); Fc_neg = f(i0N+locN(1)-1); end
    if ~isempty(locP), i0P = find(idxPos,1,'first'); Fc_pos = f(i0P+locP(1)-1); end
catch
    if any(idxNeg), [~,iN]=max(PdBn(idxNeg)); Fc_neg=f(find(idxNeg,1,'first')+iN-1); end
    if any(idxPos), [~,iP]=max(PdBn(idxPos)); Fc_pos=f(find(idxPos,1,'first')+iP-1); end
end
end

function BW_Hz = detect_nb_bw(f, PdBs, dc_window_hz, drop_dB)
if nargin<3, dc_window_hz = 1.0e6; end
if nargin<4, drop_dB      = 10;     end
BW_Hz = NaN;
idxNB = abs(f) <= dc_window_hz;
if ~any(idxNB), return; end
[pkVal, pkRel] = max(PdBs(idxNB));
pkIdx = find(idxNB,1,'first') + pkRel - 1;
th = pkVal - drop_dB;
iL = pkIdx; while iL > 1        && PdBs(iL) > th, iL = iL - 1; end
iR = pkIdx; while iR < numel(f) && PdBs(iR) > th, iR = iR + 1; end
BW_Hz = max(0, f(iR) - f(iL));
end

function b = design_tight_lp(Fs, Fp, Fs1, rp_dB, rs_dB)
% Equiripple low-pass with sharp transition (works well for NB recovery)
f = [0, Fp, Fs1, Fs/2] / (Fs/2);
a = [1 1 0 0];
dev = [ (10^(rp_dB/20)-1), 10^(-rs_dB/20) ];
[n,fo,ao,w] = firpmord([Fp Fs1],[1 0],[dev], Fs);
n = max(n, 200);  % ensure enough length
b = firpm(n, fo, ao, w);
end

function vals = extract_evm_values(evmmeas)
% Robustly pull per-subframe EVM (works with vector/struct/cell)
vals = [];
if isempty(evmmeas), return; end
if isfield(evmmeas,'EVMSubframe')
    S = evmmeas.EVMSubframe;
    if isnumeric(S)
        vals = S(:).'; 
        return;
    elseif isstruct(S) && isfield(S,'Overall')
        vals = arrayfun(@(q) q.Overall, S);
        vals = vals(:).';
        return;
    elseif iscell(S)
        % cells may be empty; map safely
        tmp = NaN(1,numel(S));
        for ii=1:numel(S), tmp(ii) = get_overall(S{ii}); end
        vals = tmp(:).';
        return;
    end
end
% Fallback: any numeric field
fn = fieldnames(evmmeas);
for k=1:numel(fn)
    v = evmmeas.(fn{k});
    if isnumeric(v) && ~isempty(v)
        vals = v(:).';
        break;
    end
end
end

function y = get_overall(c)
if isnumeric(c)
    y = c;
elseif isstruct(c) && isfield(c,'Overall')
    y = c.Overall;
else
    y = NaN;
end
end

function plot_evm_surface_safe(evmmeas)
% Safely render the per-symbol EVM surface if present
try
    if ~isfield(evmmeas,'EVMSymbol') || isempty(evmmeas.EVMSymbol), return; end
    E = evmmeas.EVMSymbol;
    if iscell(E)
        idx = find(~cellfun(@isempty, E), 1, 'first');
        if isempty(idx), return; end
        E = E{idx};
    elseif isstruct(E) && isfield(E,'RMS')
        E = E.RMS;
    end
    if isempty(E) || ~isnumeric(E), return; end
    figure('Name','EVM (%)');
    surf(double(E)); shading interp; grid on;
    xlabel('OFDM symbols'); ylabel('Subcarriers'); zlabel('EVM (%)');
    view(42,30);
catch
    % swallow any visualization issues
end
end
