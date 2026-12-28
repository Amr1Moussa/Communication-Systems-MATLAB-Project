% Sampling frequency
Fs = 48000;

% Read audio file
[x, Fs] = audioread('audio.aac');

% Number of samples
N = length(x);

% Calculate FFT
X = fftshift(fft(x));

% Frequency axis
f = (-floor(N/2) : ceil(N/2)-1) * (Fs/N);

% Magnitude spectrum
X_mag = abs(X);

% Plot the spectrum
figure;
plot(f, X_mag);
grid on;

xlabel('Frequency (Hz)');
ylabel('Magnitude |X(f)|');
title('Magnitude Spectrum of the Audio Signal');

% Ideal LPF BW=5 kHz
H_LPF = double(abs(f) <= 5000);
% double() converts the logical values (true/false) into numerical values (1/0)

% Apply the filter
Y = X .* H_LPF';
% H is a row vector, so covert it to column vector and .* performs element-by-element multiplication 

% Plot filtered frequency domain
figure;
plot(f, abs(Y));
grid on;
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Filtered Signal - Frequency Domain');

% Return to original FFT arrangement then Inverse FFT
y = real( ifft( ifftshift(Y) ) );

% Plot filtered time-domain signal
t = (0:N-1)/Fs;

figure;
plot(t, y);
grid on;
xlabel('Time (seconds)');
ylabel('Amplitude');
title('Filtered Signal - Time Domain');

% Play filtered audio
disp('Playing filtered message...' );
play_audio(y, Fs, Fs);

% Resample filtered message as intial step for all types of modulation
Fc = 80000;              % the same for all continuous wave modulation
Fs_new = 5 * Fc;      

% why?
% A signal sampled at 48 kHz can only represent frequencies up to 24 kHz (the Nyquist limit, half the sample rate). An 80 kHz carrier can't exist at that rate, so the modulated signal would alias

m_resampled = resample(y, 25, 3);

Fs = Fs_new;

N = length(m_resampled);
t = (0:N-1)' / Fs;

% t holds the time stamps in seconds. (0:N-1)' gives the sample indices 0, 1, 2, …, N-1. Dividing by Fs converts each index into the time that sample occurs


% DOUBLE SIDEBAND MODULATION 

% Carrier
c = cos(2*pi*Fc*t);

% DSB-SC modulation
s_SC = m_resampled .* c;

% DSB-TC modulation
A = 2.5 * max(abs(m_resampled));    % DC bias

s_TC = (A + m_resampled) .*c;

% Plot both 
% Frequency axis
f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N);

% Recreate the 5-kHz ideal LPF for the NEW sampling rate
H_LPF = double(abs(f) <= 5000);

% FFT of both modulated signals
S_SC = fftshift(fft(s_SC));
S_TC = fftshift(fft(s_TC));

% Plot
figure;

subplot(2,1,1);
plot_spec(f, s_SC, 'DSB-SC Spectrum', [-100 100]);

subplot(2,1,2);
plot_spec(f, s_TC, 'DSB-TC Spectrum', [-100 100]);

% DSB-TC Envelope Detection 
env_TC = abs(hilbert(s_TC));       % returns E(t) = A + m(t) 
received_TC = env_TC - A;
% Hilbert return alnalytic signal with magnitude equals the envelope oF s_TC then subtract DC
% is equivalent to the HW chain: diode then RC low-pass then DC blocking                                                                                           

% DSB_SC Envelope detection
env_SC = abs(hilbert(s_SC));
received_SC = env_SC;
% DSB-SC envelope detection loses the original message polarity, as it returns |m(t)|

figure;

subplot(2,1,1);
plot(t, received_TC);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('DSB-TC: Received Message');

subplot(2,1,2);
plot(t, received_SC);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('DSB-SC: Envelope Output');

% play the received signal 
% Downsample to original sampling frequency and play DSB-TC recovered message
play_audio(received_TC, 48000, Fs);

% Play DSB-SC envelope output
disp('Playing DSB-SC...' );
play_audio(received_SC, 48000, Fs);

% Conclusion:
% An envelope detector can be used with DSB-TC, provided there is no overmodulation. DSB-SC requires coherent detection.


SNR_values = [0, 15, 35];

for SNR = SNR_values
    r = add_awgn(s_SC, SNR); 

    % Coherent detection
    demodulated = 2 * r .* cos(2*pi*Fc*t);

    % Ideal low-pass filtering
    X_demod = fftshift(fft(demodulated));   % convert to frequency domain to just multiply the signal with Transfer function of the LPF 
    received = real(ifft(ifftshift(X_demod .* H_LPF)));
    
    % Frequency spectrum
    R = fftshift(fft(received));

    plot_tf(t, received, f, ['Received Signal - SNR = ', num2str(SNR), ' dB'], [f(1) f(end)]/1000);

    % Return to 48 kHz and play 
    disp(['Playing DSB-SC - SNR = ', num2str(SNR), ' dB']);
    play_audio(received, 48000, Fs);
end


% Coherent detection with frequency error (delta f = 100 Hz)
F_error = 80100;       

% Local oscillator
LO = cos(2*pi*F_error*t);

% Coherent detection
v = 2 * s_SC .* LO;

% Ideal LPF
V = fftshift(fft(v));     
received_freq = real(ifft(ifftshift(V .* H_LPF)));

% Calculate error
error_freq = received_freq - m_resampled;

RMSE_freq = sqrt(mean(error_freq.^2));

disp(['Frequency error RMSE = ', num2str(RMSE_freq)]);

% Plot
plot_tf(t, received_freq, f, 'Received Signal with Frequency Error', [f(1) f(end)]/1000);

% Play
disp('Playing DSB-SC with frequency error = 100Hz' );
play_audio(received_freq, 48000, Fs);


% Coherent detection with phase error (Phi_e = 20)
phase_error = 20;

% Local oscillator 
LO_phase = cos(2*pi*Fc*t + deg2rad(phase_error));

% Coherent detection
v_phase = 2 * s_SC .* LO_phase;

% Ideal LPF
V_phase = fftshift(fft(v_phase));
received_phase = real(ifft(ifftshift(V_phase .* H_LPF)));

% Calculate error
error_phase = received_phase - m_resampled;

RMSE_phase = sqrt(mean(error_phase.^2));

disp(['Phase error RMSE = ', num2str(RMSE_phase)]);

% Plot
plot_tf(t, received_phase, f, 'Received Signal with 20 Degree Phase Error', [f(1) f(end)]/1000);

% Play
disp('Playing DSB-SC with phase error = 20' );
play_audio(received_phase, 48000, Fs);

%{ 
expected output is (cos20)m(t) = 0.9397m(t)
- message is slightly attenuated (its amplitude is 94% of the original)
- Its frequency components remain in the same locations
%}


% SINGLE SIDEBAND MODULATION (LSB)

% we already generated DSB-SC (S_SC) previously, pass through ideal BPF
% LSB, so required is frequencies in range [fc-fm : fc] and use abs(f) to keep +ve and -ve frequencies 

Fm = 5000;
H_LSB = double(abs(f) >= Fc-Fm & abs(f) <= Fc);

% apply filter
S_SC = fftshift(fft(s_SC));
S_LSB = S_SC .* H_LSB;

% Return to time domain
s_LSB = real(ifft(ifftshift(S_LSB)));

% plot SSB spectrum
figure;

subplot(2,1,1);
plot_spec(f, s_SC, 'DSB-SC Spectrum', [-100 100]);

subplot(2,1,2);
plot_spec(f, s_LSB, 'SSB-SC (LSB) Spectrum', [-100 100]);

% Coherent detection
demodulated = 4 * s_LSB .* cos(2*pi*Fc*t);

% Ideal LPF with BW = 5 kHz
V = fftshift(fft(demodulated));
received_SSB = real(ifft(ifftshift(V .* H_LPF)));

% plot received waveform and spectrum 
plot_tf(t, received_SSB, f, 'SSB-SC: Received', [-10 10]);

% play
disp('Playing SSB-SC using ideal BPF' );
play_audio(received_SSB, 48000, Fs);



% what if BPF wasn't ideal
% 4th-order Butterworth BPF

Wn = [75000 80000] / (Fs/2);       % normallize f_low and f_high using nequest rate 
[b, a] = butter(4, Wn, 'bandpass');

% Apply the filter
s_LSB_butter = filter(b, a, s_SC);

% plot the filtered spectrum 
S_LSB_butter = fftshift(fft(s_LSB_butter));

figure;
plot_spec(f, s_LSB_butter, 'SSB-SC using Butterworth Filter', [-100 100]);

% Coherent detection
demod_butter = 4 * s_LSB_butter .* cos(2*pi*Fc*t);

% 4th-order Butterworth LPF
[b_lpf, a_lpf] = butter(4, 5000/(Fs/2), 'low');

received_butter = filter(b_lpf, a_lpf, demod_butter);

% plot recieved waveform and spectrum
plot_tf(t, received_butter, f, 'Received - Butterworth SSB', [-10 10]);

disp('Playing SSB-SC using 4th-order Butterworth BPF' );
play_audio(received_butter, 48000, Fs);

% ideal SSB with noise
SNR_values = [0, 15, 35];

for SNR = SNR_values

    % Add noise to SSB-SC signal
    r = add_awgn(s_LSB, SNR);

    % Coherent detection
    demodulated = 4 * r .* cos(2*pi*Fc*t);

    % Ideal LPF
    V = fftshift(fft(demodulated));
    received = real(ifft(ifftshift(V .* H_LPF)));

    % Frequency spectrum
    R = fftshift(fft(received));

    % Plot
    plot_tf(t, received, f, ['SSB-SC Received Signal - SNR = ', num2str(SNR), ' dB'], [-10 10]);

    % Play recovered audio
    disp(['Playing SSB-SC - SNR = ', num2str(SNR), ' dB']);
    play_audio(received, 48000, Fs);

end

% SSB-TC ( m(t)cos(2piFct) + Acos(2piFct) = s(t) + Acos(2piFct))
A = 2.5 * max(abs(m_resampled));
s_SSB_TC = s_LSB + A*cos(2*pi*Fc*t);

% Plot spectrum
S_SSB_TC = fftshift(fft(s_SSB_TC));

figure;
plot_spec(f, s_SSB_TC, 'SSB-TC Spectrum', [-100 100]);

% Envelope detection
env_SSB_TC = abs(hilbert(s_SSB_TC));

% Remove DC component
received_SSB_TC = env_SSB_TC - A;

% Plot
figure;

subplot(2,1,1);
plot(t, received_SSB_TC);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('SSB-TC: Envelope Detector Output');

subplot(2,1,2);
plot(t, m_resampled);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Original Message');

disp('Playing SSB-TC...');
play_audio(received_SSB_TC, 48000, Fs);


% FREQUENCY MODULATION 
% using m_resampled, and same Fc, Fs ...

% Modulation indices
beta_NBFM = 0.2;      % the condition for NBFM beta << 1
beta_WBFM = 5;        % the condition for WBFM beta >> 1

% Frequency sensitivities (kf)
kf_NBFM = beta_NBFM*Fm / max(abs(m_resampled));
kf_WBFM = beta_WBFM*Fm / max(abs(m_resampled));

% integration of m(t) is equivalent to (accumalation*Ts) then multiply by 2pi(kf)
% NBFM
phase_NBFM = 2*pi*Fc*t + 2*pi*kf_NBFM*cumsum(m_resampled)/Fs;
s_NBFM = cos(phase_NBFM);

% WBFM
phase_WBFM = 2*pi*Fc*t + 2*pi*kf_WBFM*cumsum(m_resampled)/Fs;
s_WBFM = cos(phase_WBFM);

% Plot spectra
plot_spec(f, s_NBFM, 'NBFM Spectrum', [-120 120]);
plot_spec(f, s_WBFM, 'WBFM Spectrum', [-120 120]);

% demodulation:
% the chain rule brings the derivative of the phase outside the cosine as an amplitude multiplier.
% derivative is approx. equal to (difference/Ts) 
% then Envelope detection using hilbert
% E(t) = Ac [2pifc + 2pi(kf)m(t)]

% NBFM Demodulation
ds_NBFM = diff(s_NBFM)*Fs;
env_NBFM = abs(hilbert(ds_NBFM));
m_demod_NBFM = env_NBFM/(2*pi*kf_NBFM) - Fc/kf_NBFM;

% WBFM Demodulation
ds_WBFM = diff(s_WBFM)*Fs;
env_WBFM = abs(hilbert(ds_WBFM));
m_demod_WBFM = env_WBFM/(2*pi*kf_WBFM) - Fc/kf_WBFM;

% original vs NBFM
figure;

subplot(2,1,1);
plot(t(1:end-1), m_resampled(1:end-1));
title('Original Message');
grid on;

subplot(2,1,2);
plot(t(1:end-1), m_demod_NBFM);
title('NBFM Demodulated Message');
grid on;

% original vs WBFM
figure;

subplot(2,1,1);
plot(t(1:end-1), m_resampled(1:end-1));
title('Original Message');
grid on;

subplot(2,1,2);
plot(t(1:end-1), m_demod_WBFM);
title('WBFM Demodulated Message');
grid on;

% play both 
disp('Playing NBFM...');
play_audio(m_demod_NBFM, 48000, Fs);

% Play WBFM recovered message
disp('Playing WBFM...');
play_audio(m_demod_WBFM, 48000, Fs);



% HELPER FUNCTIONS

% add noise based on required SNR & retuen received noise
function r = add_awgn(s, SNR_dB)
% ADD_AWGN  Adds white Gaussian noise to a signal at a given SNR (dB).
%   s      : message/transmitted signal (e.g., s_SC)
%   SNR_dB : desired signal-to-noise ratio in dB
%   r      : received noisy signal

    Ps    = mean(abs(s).^2);            % signal power (works for real or complex)
    Pn    = Ps / (10^(SNR_dB/10));      % noise power
    noise = sqrt(Pn) * randn(size(s));  % AWGN
    r     = s + noise;                  % received signal
end


function plot_spec(f, s, title_str, xl)
% Magnitude spectrum (kHz axis)
% xl default is -+ 100kHz
    S = fftshift(fft(s));
    plot(f/1000, abs(S)/length(s)); grid on;
    xlabel('Frequency (kHz)'); ylabel('Magnitude');
    title(title_str); xlim(xl);
end

function plot_tf(t, x, f, name, xl)
% New figure: time domain on top, spectrum below
    figure;
    subplot(2,1,1);
    plot(t, x); grid on;
    xlabel('Time (s)'); ylabel('Amplitude'); title([name ' - time domain']);
    subplot(2,1,2);
    plot_spec(f, x, [name ' - spectrum'], xl);
end

function play_audio(x, Fs_audio, Fs)
% Resample back to the audio rate and play
    x = resample(x, Fs_audio, Fs);
    sound(x, Fs_audio);
    pause(length(x)/Fs_audio + 1);
end

% note: we can use soundsc() to avoid possible clipping)