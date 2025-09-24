function dvbt_like_64qam_ofdm_fec_ber
% DVB-T-like OFDM baseband with:
%   - 64-QAM
%   - Inner conv. code (K=7, [171 133]oct), manual puncturing for R∈{1/2..7/8}
%   - Soft Viterbi (unquantized)
%   - Outer RS(204,188)
%   - OFDM 2k-like (NFFT=2048, CP=1/8), perfect CSI
% Outputs:
%   - BER curves: pre-Viterbi, post-Viterbi, post-RS
%   - RMS EVM% vs Eb/N0 (post-EQ, pre-decisions)
%   - TX/RX baseband waveforms (multi-frame) + time-domain plots + PSD views
%
% NOTE (fix): Any OFDM padding is now filled with RANDOM 64-QAM symbols
%             (not zeros), so the TX waveform no longer has a long flat tail.

clear; clc; close all;
rng(42);

%% ---------------- Simulation controls ----------------
M           = 64;                        % 64-QAM
k           = log2(M);
codeRateSel = '3/4';                     % '1/2','2/3','3/4','5/6','7/8'
EbN0dB      = 0:2:24;                    % per information bit
framesPerPt = 20;                        % Monte-Carlo frames per SNR

% OFDM (2k-like)
Nfft  = 2048;
Ng    = Nfft/8;                          % CP = 1/8
NsymPerFrame = 24;                       % minimum OFDM symbols per frame
Lchan = 8;                               % channel taps (<= CP)
pdp   = exp(-(0:Lchan-1)); pdp = pdp/sum(pdp);   % exponential PDP

% RS payload (Transport Stream sizes)
rsMsgLen  = 188;                         % bytes
rsCwLen   = 204;                         % bytes
tsPktsPerFrame = 40;                     % RS codewords per frame

% Optional constellation snapshots (set [] to disable)
snapSNRs = [10 14 20];

%% ---------------- Waveform / Spectrum controls ----------------
makeWaveform      = true;        % generate TX/RX complex waveforms after BER/EVM
wf_numFrames      = 10;          % frames to concatenate into the waveform
wf_EbN0dB         = 16;          % Eb/N0 for the RX waveform
wf_chanBW_Hz      = 8e6;         % 8 MHz DVB-T (Fs = 64/7 MHz for 8 MHz)
saveWAV           = false;       % write dvbt_tx_iq.wav / dvbt_rx_iq.wav (stereo I/Q)
saveMAT           = false;       % write dvbt_txrx_waveform.mat
wavScaleFS        = 0.9;         % WAV headroom
showSpectrumViews = true;        % show PSD viewers
showTimePlots     = true;        % show I/Q time-domain plots (first frame)
% Spectrum viewer styling
spanMHz           = 7.68;        % visible span
rbwHz             = 7.5e3;       % displayed RBW-like setting
samplesPerUpdate  = 1024;        % streaming chunk length

%% ---------------- Trellis + puncturing ----------------
trellis = poly2trellis(7, [171 133]);          % K=7, rate-1/2 (octal)
[punctKeepVec, Rconv] = dvbtPuncture(codeRateSel);

%% ---------------- FEC objects (manual puncture path) ----------------
enc = comm.ConvolutionalEncoder(trellis);
enc.TerminationMethod = 'Terminated';

dec = comm.ViterbiDecoder(trellis);
dec.TerminationMethod = 'Terminated';
dec.InputFormat       = 'Unquantized';
dec.TracebackDepth    = 96;

rsEnc = comm.RSEncoder('CodewordLength',rsCwLen,'MessageLength',rsMsgLen,'BitInput',false);
rsDec = comm.RSDecoder('CodewordLength',rsCwLen,'MessageLength',rsMsgLen,'BitInput',false);

%% ---------------- Derived sizes ----------------
NcpEff = Nfft/(Nfft+Ng);                 % CP energy efficiency
totOFDMsyms    = NsymPerFrame;
bitsSrcPerFrame= rsMsgLen*8*tsPktsPerFrame;

%% ---------------- Precompute per-frame masks ----------------
dummySrcBits = randi([0 1], bitsSrcPerFrame, 1, 'uint8');
dummyRSbytes = rsEncodeFrame(rsEnc, dummySrcBits, rsMsgLen, rsCwLen);
dummyRSbits  = reshape(de2bi(dummyRSbytes,8,'left-msb').', [], 1);
reset(enc);
codedBitsFull_dummy = step(enc, dummyRSbits);             % unpunctured 1/2
Lfull = numel(codedBitsFull_dummy);

keepMaskFull = buildKeepMask(Lfull, punctKeepVec);        % logical column
Lpunc = nnz(keepMaskFull);

% Fixed random interleaver over punctured-coded frame
interleaverIdx = randperm(Lpunc).';
deintIdx       = zeros(Lpunc,1); deintIdx(interleaverIdx) = (1:Lpunc).';

fprintf('DVB-T-like chain | M=%d-QAM | R=%s | Nfft=%d | CP=1/%d | taps=%d\n', ...
    M, codeRateSel, Nfft, (Nfft/Ng), Lchan);
fprintf('Interleaver length = %d bits (per frame)\n', Lpunc);

%% ---------------- Results storage ----------------
nS = numel(EbN0dB);
preVitBER  = zeros(nS,1);
postVitBER = zeros(nS,1);
postRSBER  = zeros(nS,1);
EVMrms     = zeros(nS,1);

% Auto-detected LLR sign for Viterbi (+1 keep; -1 flip)
llrSign = NaN;

%% ---------------- SNR sweep ----------------
for si = 1:nS
    EsN0dB = EbN0dB(si) + 10*log10(k * Rconv * NcpEff);   % Es/N0
    N0 = 10.^(-EsN0dB/10);                                 % Es=1 per SC

    err_pre=0; bits_pre=0; err_post=0; bits_post=0; err_rs=0; bits_rs=0;
    evm_acc=0; sym_cnt=0;

    for fr = 1:framesPerPt
        % -------- Source -> RS --------
        srcBits  = randi([0 1], bitsSrcPerFrame, 1, 'uint8');
        rsBytes  = rsEncodeFrame(rsEnc, srcBits, rsMsgLen, rsCwLen);
        rsBits   = reshape(de2bi(rsBytes,8,'left-msb').', [], 1);

        % -------- Inner conv (1/2) + puncture + interleave --------
        reset(enc); codedFull = step(enc, rsBits);
        codedPunc = codedFull(keepMaskFull);
        codedBitsInt = codedPunc(interleaverIdx);

        % -------- QAM map --------
        padBits = mod(-numel(codedBitsInt), k);
        if padBits>0, codedBitsInt = [codedBitsInt; zeros(padBits,1,'uint8')]; end
        txSymData = qammod(codedBitsInt, M, 'InputType','bit','UnitAveragePower',true);

        % -------- OFDM TX (all tones), **random QAM padding** --------
        LsymData = numel(txSymData);
        Nofdm = ceil(LsymData/Nfft); if Nofdm < totOFDMsyms, Nofdm = totOFDMsyms; end
        Lneed = Nofdm*Nfft;
        txSym = txSymData;
        if Lneed > numel(txSym)
            padSyms = qammod(randi([0 M-1], Lneed - numel(txSym), 1), M, ...
                             'UnitAveragePower', true);
            txSym = [txSym; padSyms];       % <<—— no more all-zero OFDM symbols
        end
        txGrid = reshape(txSym, Nfft, Nofdm);
        txTime = ifft(txGrid, Nfft, 1) * sqrt(Nfft);
        txCP   = [txTime(end-Ng+1:end,:); txTime];

        % -------- Channel + AWGN --------
        rxCP = zeros(size(txCP)); Hf = zeros(Nfft,Nofdm);
        for m = 1:Nofdm
            h=(randn(Lchan,1)+1i*randn(Lchan,1)).*sqrt(pdp(:)/2);
            rxCP(:,m) = filter(h,1,txCP(:,m));
            Hf(:,m)   = fft([h; zeros(Nfft-numel(h),1)], Nfft);
        end
        rxCP = rxCP + sqrt(N0/2) * (randn(size(rxCP))+1i*randn(size(rxCP)));

        % -------- (Optional) First-frame time-domain plots --------
        if showTimePlots && si==1 && fr==1
            figure('Name','DVB-T Waveforms (baseband I/Q)');
            subplot(2,1,1);
            plot(real(txCP(:)),'b'); hold on; plot(imag(txCP(:)),'r'); grid on;
            title('Transmitted waveform (baseband)'); xlabel('Sample'); ylabel('Amp'); legend('I','Q');
            subplot(2,1,2);
            plot(real(rxCP(:)),'b'); hold on; plot(imag(rxCP(:)),'r'); grid on;
            title(sprintf('Received waveform (E_b/N_0=%d dB)',EbN0dB(si)));
            xlabel('Sample'); ylabel('Amp'); legend('I','Q');
        end

        % -------- Rx FFT + EQ --------
        RX    = fft(rxCP(Ng+1:end,:), Nfft, 1)/sqrt(Nfft);
        S_hat = RX ./ Hf;                              % ZF
        postEqVar = N0 ./ max(abs(Hf).^2, eps);

        % -------- EVM (post-EQ, pre-decisions) --------
        Yeq = S_hat(:); Yeq=Yeq(1:LsymData);
        g_ls = (txSymData' * Yeq) / max(txSymData' * txSymData, eps);
        evec = Yeq - g_ls * txSymData;
        evm_acc = evm_acc + sqrt(mean(abs(evec).^2) / max(mean(abs(g_ls*txSymData).^2),eps));
        sym_cnt = sym_cnt + 1;

        if any(EbN0dB(si)==snapSNRs) && fr==1
            figure('Name',sprintf('Constellation @ %d dB',EbN0dB(si)));
            scatter(real(Yeq(1:min(8000,end))), imag(Yeq(1:min(8000,end))), 10, 'filled'); grid on;
            axis equal; xlim([-1.7 1.7]); ylim([-1.7 1.7]);
            title(sprintf('Rx constellation @ %d dB (post-EQ, ZF)',EbN0dB(si)));
            xlabel('In-Phase'); ylabel('Quadrature');
        end

        % -------- Soft demap to LLRs --------
        Y  = reshape(S_hat,1,[]);    % 1×N
        NV = reshape(postEqVar,1,[]);
        llr = qamdemod(Y, M, 'OutputType','llr','UnitAveragePower',true,'NoiseVariance',NV);
        llr = llr(:);
        hardBits = llr < 0;

        % Trim to interleaved punctured length
        hardBits = hardBits(1:numel(codedBitsInt));
        llr      = llr(1:numel(codedBitsInt));

        % PRE-Viterbi BER
        err_pre  = err_pre  + sum(hardBits ~= codedBitsInt);
        bits_pre = bits_pre + numel(codedBitsInt);

        % Deinterleave + depuncture (to 1/2)
        llr_deint = llr(deintIdx);
        depLLR = zeros(Lfull,1); depLLR(keepMaskFull) = llr_deint;

        % LLR polarity auto-detect (once)
        if isnan(llrSign)
            reset(dec); tmp1 = step(dec,  depLLR); tmp1 = tmp1(1:numel(rsBits)); e1 = sum(tmp1~=rsBits);
            reset(dec); tmp2 = step(dec, -depLLR); tmp2 = tmp2(1:numel(rsBits)); e2 = sum(tmp2~=rsBits);
            llrSign = (e1 <= e2)*1 + (e2 < e1)*(-1);
            fprintf('Auto-detected LLR polarity for Viterbi: %s\n', tern(llrSign>0,'+1 (keep as-is)','-1 (flip)'));
        end

        % Viterbi
        reset(dec);
        rxBits_afterVit = step(dec, llrSign*depLLR);
        rxBits_afterVit = rxBits_afterVit(1:numel(rsBits));

        % POST-Viterbi BER
        err_post  = err_post  + sum(rxBits_afterVit ~= rsBits);
        bits_post = bits_post + numel(rsBits);

        % RS decode & POST-RS BER
        rxRSbytes = bi2de(reshape(rxBits_afterVit,8,[]).','left-msb'); rxRSbytes = uint8(rxRSbytes);
        rxSrcBytes = rsDecodeFrame(rsDec, rxRSbytes, rsMsgLen, rsCwLen);
        rxSrcBits  = reshape(de2bi(rxSrcBytes,8,'left-msb').', [], 1);
        err_rs  = err_rs  + sum(rxSrcBits ~= srcBits);
        bits_rs = bits_rs + numel(srcBits);
    end

    preVitBER(si)  = err_pre  / bits_pre;
    postVitBER(si) = err_post / bits_post;
    postRSBER(si)  = err_rs   / bits_rs;
    EVMrms(si)     = 100 * (evm_acc / sym_cnt);

    fprintf('Eb/N0=%2d dB | preVit=%.3e | postVit=%.3e | postRS=%.3e | EVM=%.2f%%%%\n', ...
        EbN0dB(si), preVitBER(si), postVitBER(si), postRSBER(si), EVMrms(si));
end

%% ---------------- Plots: BER / EVM ----------------
figure('Name','DVB-T-like BER'); grid on; hold on;
semilogy(EbN0dB, preVitBER,'-o','LineWidth',1.4);
semilogy(EbN0dB, postVitBER,'-s','LineWidth',1.4);
semilogy(EbN0dB, postRSBER,'-d','LineWidth',1.4);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title(sprintf('DVB-T-like: 64-QAM, R=%s, N_{FFT}=%d, CP=1/%d', codeRateSel, Nfft, Nfft/Ng));
legend('pre-Viterbi','post-Viterbi','post-RS','Location','southwest');

figure('Name','EVM vs Eb/N0'); grid on; hold on;
plot(EbN0dB, EVMrms, '-o', 'LineWidth',1.4);
xlabel('E_b/N_0 (dB)'); ylabel('RMS EVM (%)');
title('RMS EVM (post-EQ, pre-decisions)');

%% ---------------- NEW: TX/RX waveform generation + PSD views ----------------
if makeWaveform
    Fs_ref = 64e6/7;                       % ≈ 9.142857 Msps for 8 MHz channel
    Fs     = Fs_ref * (wf_chanBW_Hz/8e6);

    EsN0dB_wf = wf_EbN0dB + 10*log10(k*Rconv*(Nfft/(Nfft+Ng)));
    N0_wf     = 10.^(-EsN0dB_wf/10);

    txWave = complex([],[]); rxWave = complex([],[]);
    for fr = 1:wf_numFrames
        % Source -> RS
        srcBits  = randi([0 1], bitsSrcPerFrame, 1, 'uint8');
        rsBytes  = rsEncodeFrame(rsEnc, srcBits, rsMsgLen, rsCwLen);
        rsBits   = reshape(de2bi(rsBytes,8,'left-msb').', [], 1);

        % 1/2 encode, puncture, interleave
        reset(enc); codedFull = step(enc, rsBits);
        codedPunc = codedFull(keepMaskFull);
        bitsInt   = codedPunc(interleaverIdx);

        % Map & pack to OFDM grid (RANDOM QAM padding)
        padBits = mod(-numel(bitsInt), k);
        if padBits>0, bitsInt=[bitsInt; zeros(padBits,1,'uint8')]; end
        txSymData = qammod(bitsInt, M, 'InputType','bit','UnitAveragePower',true);
        LsymData  = numel(txSymData);
        Nofdm     = ceil(LsymData/Nfft);
        Lneed     = Nofdm*Nfft;
        txSym     = txSymData;
        if Lneed>numel(txSym)
            padSyms = qammod(randi([0 M-1], Lneed-numel(txSym), 1), M, ...
                             'UnitAveragePower', true);
            txSym = [txSym; padSyms];      % <<—— filled, no silent tail
        end
        txGrid = reshape(txSym,Nfft,Nofdm);
        txTime = ifft(txGrid,Nfft,1)*sqrt(Nfft);
        txCP   = [txTime(end-Ng+1:end,:); txTime];

        % Channel + AWGN
        rxCP = zeros(size(txCP));
        for m=1:Nofdm
            h=(randn(Lchan,1)+1i*randn(Lchan,1)).*sqrt(pdp(:)/2);
            rxCP(:,m) = filter(h,1,txCP(:,m));
        end
        rxCP = rxCP + sqrt(N0_wf/2) * (randn(size(rxCP))+1i*randn(size(rxCP)));

        % Stitch
        txWave = [txWave; txCP(:)];
        rxWave = [rxWave; rxCP(:)];
    end

    fprintf('Waveform: %d frames -> %d complex samples at Fs=%.6f MHz (%.3f ms)\n', ...
        wf_numFrames, numel(txWave), Fs/1e6, 1e3*numel(txWave)/Fs);

    % Save MAT / WAV
    if saveMAT
        meta = struct('Fs',Fs,'M',M,'Nfft',Nfft,'Ng',Ng,'codeRate',codeRateSel, ...
                      'EbN0dB',wf_EbN0dB,'numFrames',wf_numFrames,'chanBW_Hz',wf_chanBW_Hz);
        save('dvbt_txrx_waveform.mat','txWave','rxWave','meta','-v7.3');
        fprintf('Saved: dvbt_txrx_waveform.mat\n');
    end
    if saveWAV
        sc = max([max(abs(real(txWave))), max(abs(imag(txWave))), ...
                  max(abs(real(rxWave))), max(abs(imag(rxWave))), 1]);
        scale = wavScaleFS / sc;
        try
            audiowrite('dvbt_tx_iq.wav',[real(txWave)*scale, imag(txWave)*scale], Fs, 'BitsPerSample', 32);
            audiowrite('dvbt_rx_iq.wav',[real(rxWave)*scale, imag(rxWave)*scale], Fs, 'BitsPerSample', 32);
        catch
            audiowrite('dvbt_tx_iq.wav',[real(txWave)*scale, imag(txWave)*scale], Fs);
            audiowrite('dvbt_rx_iq.wav',[real(rxWave)*scale, imag(rxWave)*scale], Fs);
        end
        fprintf('Saved: dvbt_tx_iq.wav & dvbt_rx_iq.wav\n');
    end

    % Spectrum Analyzer-style PSD views (safe chunking; no overrun)
    if showSpectrumViews
        showDVBTWaveformSpectra(txWave, rxWave, Fs, spanMHz, rbwHz, samplesPerUpdate);
    end
end

end % ======= main =======


%% ======================== Helpers ========================
function [keepVec, rate] = dvbtPuncture(rateStr)
% 0/1 keep vector for puncturing the 1/2 stream interleaved as:
% c0(n), c1(n), c0(n+1), c1(n+1), ...
switch rateStr
    case '1/2', P = [1;1];
    case '2/3', P = [1 1; 1 0];
    case '3/4', P = [1 1 0; 1 0 1];
    case '5/6', P = [1 1 0 1 0; 1 0 1 0 1];
    case '7/8', P = [1 1 0 1 0 1 0; 1 0 1 0 1 0 1];
    otherwise, error('Unsupported rate "%s".', rateStr);
end
keepVec = reshape(P,[],1).';            % column-major flatten (row vector)
Nc = size(P,2); Nones = nnz(P); rate = Nc/Nones;
end

function mask = buildKeepMask(Lfull, keepVec)
rep = ceil(Lfull/numel(keepVec));
mask = repmat(keepVec(:), rep, 1);
mask = mask(1:Lfull) ~= 0;              % logical column
end

function rsBytes = rsEncodeFrame(rsEncObj, srcBits, msgLenBytes, cwLenBytes)
nPkts = numel(srcBits)/(8*msgLenBytes);
assert(abs(nPkts - round(nPkts)) < 1e-9, 'Frame must be multiple of RS message size.');
nPkts = round(nPkts);
srcBytes = bi2de(reshape(srcBits,8,[]).','left-msb'); srcBytes = uint8(srcBytes);
srcBytes = reshape(srcBytes, msgLenBytes, nPkts);
rsBytes  = zeros(cwLenBytes, nPkts, 'uint8');
reset(rsEncObj);
for i=1:nPkts, rsBytes(:,i) = step(rsEncObj, srcBytes(:,i)); end
rsBytes = rsBytes(:);
end

function outBytes = rsDecodeFrame(rsDecObj, inRSbytes, msgLenBytes, cwLenBytes)
nCw = numel(inRSbytes)/cwLenBytes;
assert(abs(nCw - round(nCw))<1e-9,'Bad RS input length.');
nCw = round(nCw);
inRSbytes = reshape(uint8(inRSbytes), cwLenBytes, nCw);
outBytes  = zeros(msgLenBytes, nCw, 'uint8');
reset(rsDecObj);
for i=1:nCw, outBytes(:,i) = step(rsDecObj, inRSbytes(:,i)); end
outBytes = outBytes(:);
end

function out = tern(cond, a, b), out = a; if ~cond, out = b; end, end

%% -------- Spectrum viewer (chunked; new/old analyzer or pwelch) --------
function showDVBTWaveformSpectra(txWave, rxWave, Fs, spanMHz, rbwHz, samplesPerUpdate)
% Try new spectrumAnalyzer -> fallback to dsp.SpectrumAnalyzer -> pwelch

useNew = exist('spectrumAnalyzer','class') == 8;
useDSP = exist('dsp.SpectrumAnalyzer','class') == 8;

nShow = min([numel(txWave), numel(rxWave), samplesPerUpdate*200]);  % cap
txShow = txWave(1:nShow);
rxShow = rxWave(1:nShow);

if useNew || useDSP
    if useNew
        makeSA = @(ttl) spectrumAnalyzer( ...
            'SampleRate', Fs, ...
            'AveragingMethod','exponential','ForgettingFactor',0.85, ...
            'PlotAsTwoSidedSpectrum',true, ...
            'SpectrumType','Power density', ...
            'RBWSource','property','RBW',rbwHz, ...
            'FrequencySpan','Span and center frequency', ...
            'Span',spanMHz*1e6,'CenterFrequency',0, ...
            'YLimits',[-100 -20], ...
            'Title',ttl, ...
            'ShowLegend',true,'ChannelNames',{'Ch1','Ch2'});
        doStep = @(sa, x) sa(x);
        doRelease = @(sa) release(sa);
    else
        makeSA = @(ttl) dsp.SpectrumAnalyzer( ...
            'SampleRate', Fs, ...
            'AveragingMethod','Exponential','ForgettingFactor',0.85, ...
            'PlotAsTwoSidedSpectrum',true, ...
            'SpectrumType','Power density', ...
            'RBWSource','Property','RBW',rbwHz, ...
            'FrequencySpan','Span and center frequency', ...
            'Span',spanMHz*1e6,'CenterFrequency',0, ...
            'YLimits',[-100 -20], ...
            'Title',ttl, ...
            'ShowLegend',true,'ChannelNames',{'Ch1','Ch2'});
        doStep = @(sa, x) step(sa, x); %#ok<DSPSTEP>
        doRelease = @(sa) release(sa);
    end

    % TX
    saTX = makeSA('Transmitted Waveform Power Spectrum');
    streamSA(doStep, saTX, txShow, samplesPerUpdate); doRelease(saTX);

    % RX
    saRX = makeSA('Received Waveform Power Spectrum');
    streamSA(doStep, saRX, rxShow, samplesPerUpdate); doRelease(saRX);

    % TX+RX overlay
    saBoth = makeSA('TX (Ch1) and RX (Ch2) Power Spectrum');
    streamSA(doStep, saBoth, [txShow rxShow], samplesPerUpdate); doRelease(saBoth);

else
    % pwelch fallback
    Nw=8192; Nov=Nw/2; NfftPSD=Nw;
    [Px_tx,f] = pwelch(txShow,Nw,Nov,NfftPSD,Fs,'centered');
    [Px_rx,~] = pwelch(rxShow,Nw,Nov,NfftPSD,Fs,'centered');

    figure('Name','Transmitted Waveform Power Spectrum'); grid on;
    plot(f/1e6,10*log10(Px_tx+eps),'LineWidth',1.2);
    xlabel('Frequency (MHz)'); ylabel('Power density (dB/Hz)');
    xlim([-spanMHz/2 spanMHz/2]); ylim([-100 -20]);

    figure('Name','Received Waveform Power Spectrum'); grid on;
    plot(f/1e6,10*log10(Px_rx+eps),'LineWidth',1.2);
    xlabel('Frequency (MHz)'); ylabel('Power density (dB/Hz)');
    xlim([-spanMHz/2 spanMHz/2]); ylim([-100 -20]);

    figure('Name','TX/RX overlay'); grid on; hold on;
    plot(f/1e6,10*log10(Px_tx+eps),'LineWidth',1.2);
    plot(f/1e6,10*log10(Px_rx+eps),'LineWidth',1.2);
    legend('TX','RX'); xlabel('Frequency (MHz)'); ylabel('Power density (dB/Hz)');
    xlim([-spanMHz/2 spanMHz/2]); ylim([-100 -20]);
end
end

function streamSA(doStep, saObj, x, frameLen)
% Feed analyzer in safe chunks (handles vectors or 2-col matrices).
N = size(x,1);
p = 1;
while p <= N
    q = min(p+frameLen-1, N);
    doStep(saObj, x(p:q,:));
    p = q + 1;
end
end
