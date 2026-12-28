% Simulation Parameters

Am = 1;             % Message amplitude (V)
fm = 5;             % Message frequency (Hz)

fp = 100;           % Pulse repetition frequency (Hz) - modualtion sampling rate (must be >= 2fm)
Tp = 1/fp;          % Pulse repetition period (s)

fs = 100000;        % Sampling frequency (Hz) - simulation setting
Ts = 1/fs;          % Sampling interval (s)

D0 = 0.5;           % Reference duty cycle (50%)

duration = 3/fm;    % Three message cycles

t = 0:Ts:duration-Ts;

% Task 1: Message and Reference Pulse Train

% Message Signal
m = Am * sin(2*pi*fm*t);

% Reference Pulse Train

% Generate one pulse every Tp seconds
% each pulse has a fixed 50% duty cycle

reference = double(mod(t, Tp) < D0*Tp);

% Plot Message and Reference Pulse Train

figure;

subplot(2,1,1);
plot(t, m, 'b', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('Original Message Signal');

subplot(2,1,2);
plot(t, reference, 'r', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Reference Pulse Train (50% Duty Cycle)');
ylim([-0.2 1.2]);


% Task 2: Pulse Amplitude Modulation (PAM)

% Define the constant pulse width
D_PAM = 0.3;
Ton_PAM = D_PAM * Tp;

% sampling pulse train
sampling_pulses = double(mod(t, Tp) < Ton_PAM);

% Natural PAM
PAM_natural = sampling_pulses .* m;

% Flat-Top PAM
% pulse amplitude is set to the value of the message at the begining of the pulse(kTp) till (kTp +Ton)
% PAM(t) = m(kTp) for [ kTp < t < kTp +Ton ]

% Sampling instants kTp ; k= 0,1,2.... (duration/Tp)
sample_times = 0:Tp:duration-Tp;

% Sample the message at each pulse instant: m(kTp)
sample_values = Am * sin(2*pi*fm*sample_times);

PAM = zeros(size(sampling_pulses));

for k = 1:length(sample_times)

    % samples belonging to the current pulse [ kTp < t < kTp +Ton ]
    pulse_indices = (t >= sample_times(k)) & (t < sample_times(k) + Ton_PAM);

    % hold the amplitude of the samples inside the pulse to amplitude of the message at kT
    PAM(pulse_indices) = sample_values(k);

end


% Plot PAM Modulation
figure;

subplot(4,1,1);
plot(t, m, 'b', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('Original Message Signal');

subplot(4,1,2);
plot(t, sampling_pulses, 'r', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('Sampling Pulse Train (T_{on} = 0.3T_p)');

subplot(4,1,3);
plot(t, PAM_natural, 'k', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('Natural PAM Signal');

subplot(4,1,4);
plot(t, PAM, 'k', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('Flat-Top PAM Signal');


% PAM Demodulation (Noise-Free)

% Moving average reconstruction filter
% Average over one pulse period

N = round(fs/fp);

h = ones(1,N)/N;

% Apply LPF
PAM_recovered = filter(h, 1, PAM);

% Compensate for filter delay
PAM_recovered = [(1/D_PAM)*PAM_recovered(N:end), zeros(1,N-1)];

% Plot original and recovered messages

figure;

plot(t, m, 'b', 'LineWidth', 1.5);
hold on;
plot(t, PAM_recovered, 'r', 'LineWidth', 1.2);

grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('PAM: Original vs Recovered Message');
legend('Original Message', 'Recovered Message');


% Task 3: Pulse Width Modulation (PWM)

% Define practical duty cycle limits
D_min = 0.1;
D_max = 0.9;

% Initialize PWM signal
PWM = zeros(size(t));

% Sample the message at the beginning of each pulse period
PWM_sample_times = 0:Tp:duration-Tp;

PWM_sample_values = Am * sin(2*pi*fm*PWM_sample_times);

% Generate PWM pulses
for k = 1:length(PWM_sample_times)

    % Normalize message amplitude and map it to duty cycle
    D_k = D_min + ((PWM_sample_values(k) + Am)/(2*Am)) * (D_max - D_min);

    % Calculate the corresponding pulse width
    Ton_PWM = D_k * Tp;

    % Find samples belonging to the current PWM pulse
    pulse_indices = (t >= PWM_sample_times(k)) & (t < PWM_sample_times(k) + Ton_PWM);

    % Generate constant-amplitude pulse
    PWM(pulse_indices) = 1;

end

% Plot PWM Modulation

figure;

subplot(2,1,1);
plot(t, m, 'b', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('Original Message Signal');

subplot(2,1,2);
plot(t, PWM, 'r', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('PWM Signal');
ylim([-0.2 1.2]);


% PWM Demodulation (Noise-Free)

% Number of simulation samples per pulse period
Np = round(fs/fp);

% Initialize recovered message samples
PWM_recovered_samples = zeros(size(PWM_sample_times));

% Measure the pulse width in every period
for k = 1:length(PWM_sample_times)

    % Indices belonging to the current pulse period
    period_indices = (t >= PWM_sample_times(k)) & (t < PWM_sample_times(k) + Tp);

    % Extract the received PWM period
    received_period = PWM(period_indices);

    % Count the number of HIGH samples
    high_samples = sum(received_period);

    % Estimate duty cycle
    D_measured = high_samples / length(received_period);

    % Inverse mapping: Duty cycle -> Message amplitude
    PWM_recovered_samples(k) = 2*Am*(D_measured-D_min)/(D_max-D_min) - Am;

end

% Reconstruct continuous message using linear interpolation
PWM_recovered = interp1(PWM_sample_times, PWM_recovered_samples, t, 'linear', 'extrap');

% Plot Original vs Recovered Message

figure;

plot(t, m, 'b', 'LineWidth', 1.5);
hold on;

plot(t, PWM_recovered, 'r', 'LineWidth', 1.2);

grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('PWM: Original vs Recovered Message');
legend('Original Message', 'Recovered Message');


% Task 4: Pulse Position Modulation (PPM)

% Define constant pulse amplitude and width
A_PPM = 1;
D_PPM = 0.1;
Ton_PPM = D_PPM * Tp;

% Define pulse position limits
tau_min = 0.1 * Tp;
tau_max = 0.8 * Tp;

% Initialize PPM signal
PPM = zeros(size(t));

% Sample the message at the beginning of each period
PPM_sample_times = 0:Tp:duration-Tp;

PPM_sample_values = Am * sin(2*pi*fm*PPM_sample_times);

% Generate PPM pulses
for k = 1:length(PPM_sample_times)

    % Map message amplitude to pulse starting position
    tau_k = tau_min + ...
            ((PPM_sample_values(k) + Am)/(2*Am)) * (tau_max - tau_min);

    % Absolute starting time of the current pulse
    pulse_start = PPM_sample_times(k) + tau_k;

    % Find samples belonging to the current pulse
    pulse_indices = (t >= pulse_start) & (t < pulse_start + Ton_PPM);

    % Generate constant-amplitude pulse
    PPM(pulse_indices) = A_PPM;

end


% Plot PPM Modulation

figure;

subplot(2,1,1);
plot(t, m, 'b', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('Original Message Signal');

subplot(2,1,2);
plot(t, PPM, 'r', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('PPM Signal');
ylim([-0.2 1.2]);


% PPM Demodulation (Noise-Free)

% Initialize recovered message samples
PPM_recovered_samples = zeros(size(PPM_sample_times));

for k = 1:length(PPM_sample_times)

    % Extract the current pulse period
    period_indices = (t >= PPM_sample_times(k)) & ...
                     (t < PPM_sample_times(k) + Tp);

    received_period = PPM(period_indices);

    % Detect the first HIGH sample (pulse leading edge)
    pulse_start_index = find(received_period > 0, 1, 'first');

    % Measure pulse position relative to period beginning
    tau_measured = (pulse_start_index - 1) * Ts;

    % Inverse mapping: Pulse position -> Message amplitude
    PPM_recovered_samples(k) = ...
        2*Am*(tau_measured-tau_min)/(tau_max-tau_min) - Am;

end

% Reconstruct continuous message using linear interpolation
PPM_recovered = interp1(PPM_sample_times, ...
                        PPM_recovered_samples, ...
                        t, 'linear', 'extrap');

% Plot Original vs Recovered Message

figure;

plot(t, m, 'b', 'LineWidth', 1.5);
hold on;

plot(t, PPM_recovered, 'r', 'LineWidth', 1.2);

grid on;
xlabel('Time (s)');
ylabel('Amplitude (V)');
title('PPM: Original vs Recovered Message');
legend('Original Message', 'Recovered Message');


% Task 6: AWGN Channel

SNR_values = [20 10 5 0];

% Store transmitted signals
signals = {PAM, PWM, PPM};

signal_names = {'PAM', 'PWM', 'PPM'};

% Store noisy received signals
received_signals = cell(3, length(SNR_values));

% Store measured channel SNR
measured_channel_SNR = zeros(3, length(SNR_values));

for i = 1:3

    x = signals{i};

    % Average power of transmitted modulated signal
    Px = mean(x.^2);

    for j = 1:length(SNR_values)

        target_SNR = SNR_values(j);

        % Calculate required noise power
        Pn = Px / (10^(target_SNR/10));

        % Generate zero-mean Gaussian noise
        noise = sqrt(Pn) * randn(size(x));

        % Add noise to transmitted signal
        received = x + noise;

        % Store received signal
        received_signals{i,j} = received;

        % Measure actual channel SNR
        measured_channel_SNR(i,j) = 10*log10(sum(x.^2)/sum(noise.^2));

    end

end


% Display Measured Channel SNR

fprintf('\n========== CHANNEL SNR ==========\n');

for i = 1:3

    fprintf('\n%s:\n', signal_names{i});

    for j = 1:length(SNR_values)

        fprintf('Target: %2d dB | Measured: %.2f dB\n', ...
            SNR_values(j), measured_channel_SNR(i,j));

    end

end


% Plot Transmitted and Received Signals at 10 dB

% Select 10 dB noise condition
j = find(SNR_values == 10);

% Plot only the first 50 ms
plot_indices = t <= 0.05;

for i = 1:3

    figure;

    subplot(2,1,1);

    plot(t(plot_indices), signals{i}(plot_indices), 'b', 'LineWidth', 1.2);

    grid on;
    xlabel('Time (s)');
    ylabel('Amplitude');
    title([signal_names{i}, ' Transmitted Signal']);

    subplot(2,1,2);

    plot(t(plot_indices), received_signals{i,j}(plot_indices), 'r', 'LineWidth', 1);

    grid on;
    xlabel('Time (s)');
    ylabel('Amplitude');
    title([signal_names{i}, ' Received Signal (10 dB SNR)']);

end

% Task 7: Demodulation of Noisy Signals

% Store recovered messages for every modulation and SNR
recovered_signals = cell(3, length(SNR_values));

% 1. PAM Demodulation

fc = 20;
filter_order = 6;

% Design Butterworth filter
[z, p, k] = butter(filter_order, fc/(fs/2), 'low');

% Convert to second-order sections
[sos, g] = zp2sos(z, p, k);

for j = 1:length(SNR_values)

    received_PAM = received_signals{1,j};

    % Apply numerically stable zero-phase filtering
    PAM_filtered = filtfilt(sos, g, received_PAM);

    % Compensate for PAM duty cycle
    PAM_recovered_noisy = PAM_filtered / D_PAM;

    recovered_signals{1,j} = PAM_recovered_noisy;

end

% 2. PWM Demodulation

Np = round(fs/fp);

for j = 1:length(SNR_values)

    received_PWM = received_signals{2,j};

    PWM_recovered_samples = zeros(size(PWM_sample_times));

    for k = 1:length(PWM_sample_times)

        % Indices belonging to this pulse period
        period_start = round(PWM_sample_times(k)*fs) + 1;
        period_end = period_start + Np - 1;

        received_period = received_PWM(period_start:period_end);

        % Detect HIGH samples using a threshold
        binary_period = received_period > 0.5;

        % Estimate duty cycle
        D_measured = sum(binary_period) / Np;

        % Recover the original message sample
        PWM_recovered_samples(k) = 2*Am*(D_measured-D_min)/(D_max-D_min) - Am;

    end

    % Reconstruct a continuous-time approximation
    recovered_signals{2,j} = interp1(PWM_sample_times, PWM_recovered_samples, t, 'linear', 'extrap');

end

% 3. PPM Demodulation

Npulse = round(Ton_PPM * fs);

% Allowed pulse-start positions within each period
first_candidate = round(tau_min * fs) + 1;
last_candidate  = round(tau_max * fs) + 1;

for j = 1:length(SNR_values)

    received_PPM = received_signals{3,j};

    PPM_recovered_samples = zeros(size(PPM_sample_times));

    for k = 1:length(PPM_sample_times)

        % Extract the current period
        period_start = round(PPM_sample_times(k)*fs) + 1;
        period_end = period_start + Np - 1;

        received_period = received_PPM(period_start:period_end);

        % Search for the position with the largest window sum
        window_sums = zeros(1, ...
            last_candidate-first_candidate+1);

        for c = first_candidate:last_candidate

            pulse_window = received_period(c:c+Npulse-1);

            window_sums(c-first_candidate+1) = sum(pulse_window);

        end

        % Position corresponding to the maximum window sum
        [~, best_index] = max(window_sums);

        best_start = first_candidate + best_index - 1;

        % Estimate the pulse's time position
        tau_measured = (best_start-1)*Ts;

        % Reverse the transmitter's position mapping
        PPM_recovered_samples(k) = 2*Am*(tau_measured-tau_min)/(tau_max-tau_min) - Am;

    end

    % Reconstruct the message
    recovered_signals{3,j} = interp1( PPM_sample_times, PPM_recovered_samples, t, 'linear', 'extrap');

end

% Task 8: Output SNR and MSE

output_SNR = zeros(3, length(SNR_values));
output_MSE = zeros(3, length(SNR_values));

for i = 1:3

    for j = 1:length(SNR_values)

        original_message = m;
        recovered_message = recovered_signals{i,j};

        error_signal = original_message - recovered_message;

        % Output SNR
        output_SNR(i,j) = 10*log10( ...
            sum(original_message.^2) / sum(error_signal.^2));

        % Mean Squared Error
        output_MSE(i,j) = mean(error_signal.^2);

    end
end

% Display Results

fprintf('\n========== OUTPUT PERFORMANCE ==========\n');

for i = 1:3

    fprintf('\n%s:\n', signal_names{i});

    for j = 1:length(SNR_values)

        fprintf(['Channel SNR: %2d dB | ' ...
                 'Output SNR: %7.2f dB | MSE: %.6f\n'], ...
                 SNR_values(j), ...
                 output_SNR(i,j), ...
                 output_MSE(i,j));

    end
end


% Task 9: Recovered Signals Comparison

j = find(SNR_values == 10);

plot_indices = t <= 0.2;  % Display first 0.2 seconds

figure;

for i = 1:3

    subplot(3,1,i);

    plot(t(plot_indices), m(plot_indices), 'k', 'LineWidth', 1.5);

    hold on;

    plot(t(plot_indices), ...
         recovered_signals{i,j}(plot_indices),'r', 'LineWidth', 1);

    grid on;

    title([signal_names{i} ' Recovery at 10 dB']);
    xlabel('Time (s)');
    ylabel('Amplitude (V)');

    legend('Original Message', 'Recovered Message');

end

% Output SNR vs Channel SNR

figure;

plot(SNR_values, output_SNR(1,:), '-o', 'LineWidth', 1.5, 'MarkerSize', 7);

hold on;

plot(SNR_values, output_SNR(2,:), '-s', 'LineWidth', 1.5, 'MarkerSize', 7);

plot(SNR_values, output_SNR(3,:), '-^', 'LineWidth', 1.5, 'MarkerSize', 7);

grid on;

xlabel('Channel SNR (dB)');
ylabel('Output SNR (dB)');

title('Output SNR vs Channel SNR');

legend('PAM', 'PWM', 'PPM', 'Location', 'best');

% MSE vs Channel SNR

figure;

plot(SNR_values, output_MSE(1,:), '-o', 'LineWidth', 1.5, 'MarkerSize', 7);

hold on;

plot(SNR_values, output_MSE(2,:), '-s', 'LineWidth', 1.5, 'MarkerSize', 7);

plot(SNR_values, output_MSE(3,:), '-^', 'LineWidth', 1.5, 'MarkerSize', 7);

grid on;

xlabel('Channel SNR (dB)');
ylabel('Mean Squared Error');

title('MSE vs Channel SNR');

legend('PAM', 'PWM', 'PPM', 'Location', 'best');