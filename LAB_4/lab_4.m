clc;
clear;
close all;
%%
FLAG_plot_constellations = false;
FLAG_awgn_only  = true;
FLAG_PAPR = 1; % 0 без; 1 clipp+filtr; 2 SLM; 3 PTS

%% снижения PAPR парам
CR_dB = 4;
N_iter = 5;
N_slm = 8;
N_pts = 4;

method_names = {'ничего','клиппирование и фильтрация','SLM','PTS'};
method_name = method_names{FLAG_PAPR+1};

Nfft = 2048;
T = 100e-6;
Fs = Nfft / T;

NumSC = 1600;
NGI = Nfft - NumSC;

GI_left  = 1 : (NGI/2);
GI_right = (Nfft - NGI/2 + 1) : Nfft;
zeros_c = Nfft/2 + 1;
exc_sc = [GI_left, GI_right, zeros_c];

all_sc = -Nfft/2 : (Nfft/2 - 1);
all_sc_shifted = all_sc + Nfft/2 + 1;
int_sc = all_sc_shifted(~ismember(all_sc_shifted, exc_sc));
NumSC_actual = length(int_sc);

M_data  = 16;
M_pilot = 4;
SNR_dB  = 0:2:20;

NumOfdmSymbols = 30;
numRealizations = 100;

pilot_step = 8;
kDataBits  = log2(M_data);
kPilotBits = log2(M_pilot);
CP = Nfft/4;

fd_values = [0];
profiles = {
    struct('name','EPA', 'delays',[0 30 70 90 110 190 410]*1e-9, ...
           'gains',[0 -1 -2 -3 -8 -17.2 -20.8]);
    struct('name','EVA', 'delays',[0 30 150 310 370 710 1090 1730 2510]*1e-9, ...
           'gains',[0 -1.5 -1.4 -3.6 -0.6 -9.1 -7 -12 -16.9]);
    struct('name','ETU', 'delays',[0 50 120 200 230 500 1600 2300 5000]*1e-9, ...
           'gains',[-1 -1 -1 0 0 0 -3 -5 -7]);
};

pilot_idx = 1:pilot_step:NumSC_actual;
data_idx  = setdiff(1:NumSC_actual, pilot_idx);
nPilots = length(pilot_idx);
nDataSymbols = length(data_idx);

totalBits = numRealizations * (NumOfdmSymbols - 1) * nDataSymbols * kDataBits;
Eb = mean(abs(qammod(0:M_data-1, M_data, 'UnitAveragePower', true)).^2) / kDataBits / Nfft;

if FLAG_awgn_only
    num_profiles_to_run = 1;
else
    num_profiles_to_run = length(profiles);
end

%% параметры PAPR CCDF PSD
z = 0:1:12;
CCDF = zeros(size(z));
PSD = zeros(2*Nfft,1);
PAPR = zeros(NumOfdmSymbols,numRealizations);
CCDF_original = zeros(size(z));
PSD_original = zeros(2*Nfft,1);
PAPR_original = zeros(NumOfdmSymbols,numRealizations);

if FLAG_PAPR >= 2
    num_profiles_to_run = 1;
    snr_indices = 1;
else
    snr_indices = 1:length(SNR_dB);
end

for idxP = 1:num_profiles_to_run
    prof = profiles{idxP};
        if FLAG_awgn_only
    prof.name = 'AWGN';
        end
    fprintf('%s\n', prof.name);

    errBits = zeros(numRealizations, length(SNR_dB));
    errBits_noeq = zeros(numRealizations, length(SNR_dB));

    for k = snr_indices
        fprintf('SNR %d дБ\n', SNR_dB(k));
        for r = 1:numRealizations
            %% данные
            bits_tx_data = randi([0 1], nDataSymbols*kDataBits, NumOfdmSymbols);
            mod_data = qammod(bits_tx_data, M_data, 'UnitAveragePower', true, 'InputType', 'bit');

            bits_tx_pil = randi([0 1], nPilots*kPilotBits, NumOfdmSymbols);
            mod_pilots = qammod(bits_tx_pil, M_pilot, 'UnitAveragePower', true, 'InputType', 'bit');

            Sp = zeros(Nfft, NumOfdmSymbols);
            Sp(int_sc(data_idx), :) = mod_data;
            Sp(int_sc(pilot_idx), :) = mod_pilots;
            Sig = ifft(ifftshift(Sp, 1), Nfft, 1);
            %% снижение PAPR
            Sig_original = Sig;

            switch FLAG_PAPR
                case 0

                case 1
                    A = sqrt(mean(abs(Sig).^2,1))*10^(CR_dB/20);
                    for it = 1:N_iter
                        % clipp
                        Sig = Sig.*min(1,A./max(abs(Sig),realmin));
                        %filtr 
                        Sp_clip = fftshift(fft(Sig,Nfft,1),1);
                        Sp_clip(exc_sc,:) = 0;
                        Sig = ifft(ifftshift(Sp_clip,1),Nfft,1);
                    end

                case 2
                    Sig_best = Sig;
                    PAPR_best = max(abs(Sig).^2,[],1)./mean(abs(Sig).^2,1);
                    for u = 2:N_slm
                        phase = 2*randi([0 1],Nfft,1)-1;
                        Sp_slm = Sp.*phase;
                        Sig_slm = ifft(ifftshift(Sp_slm,1),Nfft,1);
                        PAPR_slm = max(abs(Sig_slm).^2,[],1)./mean(abs(Sig_slm).^2,1);
                        idx = PAPR_slm < PAPR_best;
                        Sig_best(:,idx) = Sig_slm(:,idx);
                        PAPR_best(idx) = PAPR_slm(idx);
                    end
                    Sig = Sig_best;

                case 3
                    edges = round(linspace(0,NumSC_actual,N_pts+1));
                    Sig_best = Sig;
                    PAPR_best = max(abs(Sig).^2,[],1)./mean(abs(Sig).^2,1);
                    for b = 2:N_pts
                        idx_block = int_sc(edges(b)+1:edges(b+1));
                        Sp_block = zeros(size(Sp));
                        Sp_block(idx_block,:) = Sp(idx_block,:);
                        Sig_block = ifft(ifftshift(Sp_block,1),Nfft,1);
                        Sig_pts = Sig_best - 2*Sig_block;
                        PAPR_pts = max(abs(Sig_pts).^2,[],1)./mean(abs(Sig_pts).^2,1);
                        idx = PAPR_pts < PAPR_best;
                        Sig_best(:,idx) = Sig_pts(:,idx);
                        PAPR_best(idx) = PAPR_pts(idx);
                    end
                    Sig = Sig_best;
            end

            %% CP + TX
            if FLAG_PAPR < 2
                Sig_with_cp = [Sig(end-CP+1:end, :); Sig];
                Tx_vec = Sig_with_cp(:);
            else
                Tx_vec = Sig(:);
            end

            %% PAPR CCDF PSD 
            if idxP == 1 && k == 1
                power = abs(Sig).^2;
                P_avg = mean(power,1);
                PAPR_dB = 10*log10(power./P_avg);
                PAPR(:,r) = max(PAPR_dB,[],1).';

                for j = 1:length(z)
                    CCDF(j) = CCDF(j) + mean(PAPR_dB(:) > z(j));
                end

                [Pxx,f] = pwelch(Tx_vec,[],[],2*Nfft,Fs,'centered');
                PSD = PSD + Pxx;

                if FLAG_PAPR ~= 0
                    power_original = abs(Sig_original).^2;
                    PAPR_dB_original = 10*log10(power_original./mean(power_original,1));
                    PAPR_original(:,r) = max(PAPR_dB_original,[],1).';
                    for j = 1:length(z)
                        CCDF_original(j) = CCDF_original(j) + mean(PAPR_dB_original(:) > z(j));
                    end
                    if FLAG_PAPR < 2
                        Sig_original_cp = [Sig_original(end-CP+1:end,:); Sig_original];
                        Tx_original = Sig_original_cp(:);
                    else
                        Tx_original = Sig_original(:);
                    end
                    [Pxx_original,~] = pwelch(Tx_original,[],[],2*Nfft,Fs,'centered');
                    PSD_original = PSD_original + Pxx_original;
                end
            end

            % slm tps
            if FLAG_PAPR >= 2
                continue;
            end

            %% канал
            if FLAG_awgn_only
                Rx_vec = Tx_vec;
            else
                rayleighchan = comm.RayleighChannel('SampleRate', Fs, ...
                    'PathDelays', prof.delays, ...
                    'AveragePathGains', prof.gains, ...
                    'MaximumDopplerShift', fd_values(1),...
                    'NormalizePathGains', true);

                Rx_vec = rayleighchan(Tx_vec);
                release(rayleighchan);
            end

            %% шум
            N0 = Eb / (10^(SNR_dB(k)/10));
            noise = sqrt(N0/2) * (randn(size(Rx_vec)) + 1j*randn(size(Rx_vec)));
            Rx_noisy = Rx_vec + noise;

            Rx_Matrix = reshape(Rx_noisy, Nfft+CP, NumOfdmSymbols);

            %% снятие CP + FFT (- послед. символ)
            Sig_rec = Rx_Matrix(CP+1:CP+Nfft, 1:end-1);
            Sp_rec = fftshift(fft(Sig_rec, Nfft, 1), 1);

            %% эквалайзер + демодуляция
            H_pilots = Sp_rec(int_sc(pilot_idx), :) ./ mod_pilots(:, 1:end-1);
            H_est = interp1(pilot_idx(:), H_pilots, 1:NumSC_actual, 'linear', 'extrap');
            Sp_eq = Sp_rec(int_sc(data_idx), :) ./ H_est(data_idx, :);

            rx_bits = qamdemod(Sp_eq, M_data, 'UnitAveragePower', true, 'OutputType', 'bit');
            rx_bits_noeq = qamdemod(Sp_rec(int_sc(data_idx), :), M_data, 'UnitAveragePower', true, 'OutputType', 'bit');

            bits_tx_data_ber = bits_tx_data(:, 1:end-1);
            errBits(r, k) = sum(bits_tx_data_ber(:) ~= rx_bits(:));
            errBits_noeq(r, k) = sum(bits_tx_data_ber(:) ~= rx_bits_noeq(:));

            %% созвездия
            if FLAG_plot_constellations && k == length(SNR_dB) && r == 1

    %                   rx_before = Sp_rec(int_sc(data_idx), :);
    %                   scatterplot(rx_before(:));
    %                   title(sprintf('до ZF (%s)', prof.name));

                scatterplot(Sp_eq(:));
                title(sprintf('после ZF (%s)', prof.name));
                drawnow;
            end
        end
    end

    if FLAG_PAPR >= 2
        break;
    end

    BER_res = sum(errBits, 1) / totalBits;
    BER_res_noeq = sum(errBits_noeq, 1) / totalBits;

    %% BER
    figure();
    subplot(1,2,1);
    hold on;
    grid on;
    semilogy(SNR_dB, BER_res, '-o', 'Color', 'k', 'LineWidth', 1.5);
    xlabel('SNR (дБ)');
    ylabel('BER');
    title(sprintf('с эквалайзером (%s)', prof.name));
    set(gca, 'YScale', 'log');
    ylim([1e-4 1]);
    hold off;

    subplot(1,2,2);
    hold on;
    grid on;
    semilogy(SNR_dB, BER_res_noeq, '--o', 'Color', 'k', 'LineWidth', 1.5);
    xlabel('SNR (дБ)');
    ylabel('BER');
    title(sprintf('без эквалайзера (%s)', prof.name));
    set(gca, 'YScale', 'log');
    ylim([1e-4 1]);
    hold off;
end

%% PAPR
figure();
hold on;
if FLAG_PAPR ~= 0
    plot(1:numel(PAPR_original),PAPR_original(:),'LineWidth',1,'DisplayName','Без обработки');
end
plot(1:numel(PAPR),PAPR(:),'LineWidth',1,'DisplayName',method_name);
legend('Location','best');
grid on;
xlabel('номер символа ofdm');
ylabel('PAPR, дБ');
title('пик-фактор');

%% CCDF
CCDF = CCDF/numRealizations;
figure();
hold on;
if FLAG_PAPR ~= 0
    CCDF_original = CCDF_original/numRealizations;
    semilogy(z,CCDF_original,'-o','LineWidth',1.5,'DisplayName','Без обработки');
end
semilogy(z,CCDF,'-s','LineWidth',1.5,'DisplayName',method_name);
set(gca,'YScale','log');
legend('Location','southwest');
grid on;
xlabel('Порог z, дБ');
ylabel('P(PAPR > z)');
title('CCDF');
xlim([z(1) z(end)]);

%% спектральная плотность мощности
PSD = PSD/numRealizations;
if FLAG_PAPR ~= 0
    PSD_original = PSD_original/numRealizations;
    P_ref = max(PSD_original);
else
    P_ref = max(PSD);
end

figure();
hold on;
if FLAG_PAPR ~= 0
    plot(f/Fs,10*log10(max(PSD_original/P_ref,realmin)),'LineWidth',1.5,'DisplayName','Без обработки');
end
plot(f/Fs,10*log10(max(PSD/P_ref,realmin)),'LineWidth',1.5,'DisplayName',method_name);
legend('Location','best');
grid on;
xlabel('f/F_s');
ylabel('нормированная PSD, дБ');
title('спектральная плотность мощности');
xlim([-0.5 0.5]);

fprintf('\nвсё\n');
