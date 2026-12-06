clc; clear; close all;
s = rng(211);

%%
numFFT = 512;
numGuards = 106;
K_list = [2 3 4];
numSymbols = 100;
bitsPerSubCarrier = 2;
snrdB = 0:2:20;
numRealizations = 20;

L = numFFT-2*numGuards;
numBits = bitsPerSubCarrier*L/2;
step = numFFT/2;

nK = length(K_list);
labels = arrayfun(@(K) sprintf('K = %d',K),K_list,'UniformOutput',false);

Nfft_filter = 16*numFFT;
f_filter = (-Nfft_filter/2:Nfft_filter/2-1)/Nfft_filter;
Nfft_PSD = 2*4*numFFT;
PSD_FBMC = zeros(Nfft_PSD,nK);
PSD_OFDM = zeros(Nfft_PSD,1);
BER_FBMC = zeros(nK,length(snrdB));
BER_OFDM = zeros(1,length(snrdB));
fig1 = figure('Name','импульсная хар-ка');
fig2 = figure('Name','частотная хар-ка');

%% модулияция FBMC
for iK = 1:nK
    K = K_list(iK);
    switch K
        case 2
            HkOneSided = sqrt(2)/2;
        case 3
            HkOneSided = [0.911438 0.411438];
        case 4
            HkOneSided = [0.971960 sqrt(2)/2 0.235147];
    end
    %фильтр
    Hk = [fliplr(HkOneSided) 1 HkOneSided];
    KF = K*numFFT;
    KL = K*L;

    %% хар-ки PHYDYAS
    n = (-KF/2:KF/2-1).';
    g = ones(KF,1);
    for i = 1:K-1
        g = g + 2*HkOneSided(i)*cos(2*pi*i*n/KF);
    end
    figure(fig1); 
    hold on; 
    grid on;
    plot(2*n/KF,g,'LineWidth',1.5);
    xlabel('t/T)'); 
    ylabel('g(t)'); 
    title('импульсная хар-ка');

    figure(fig2); 
    hold on; 
    grid on;
    H = abs(fftshift(fft(g,Nfft_filter)));
    plot(f_filter,20*log10(max(H/max(H),1e-12)),'LineWidth',0.7);
    xlabel('f/F_s'); 
    ylabel('|G(f)|, dB'); 
    title('частотная хар-ка');
    xlim([-0.5 0.5]); 
    ylim([-100 5]);

    %% формир-е сигнала
    numSlots = numSymbols+2*K;
    errBits = zeros(1,length(snrdB));
    for r = 1:numRealizations

        dataSubCarUp = zeros(KL,1);
        inpData = zeros(numBits,numSymbols);
        txSigAll = complex(zeros(KF,numSlots));
        symBuf = complex(zeros(2*KF,1));

        for symIdx = 1:numSlots
            dataSubCar = zeros(L,1);
            if symIdx <= numSymbols
                inpData(:,symIdx) = randi([0 1],numBits,1);
                modData = qammod(inpData(:,symIdx),2^bitsPerSubCarrier,'InputType','bit','UnitAveragePower',true);

                % OQAM
                if rem(symIdx,2)==1
                    dataSubCar(1:2:L) = real(modData);
                    dataSubCar(2:2:L) = 1i*imag(modData);
                else
                    dataSubCar(1:2:L) = 1i*imag(modData);
                    dataSubCar(2:2:L) = real(modData);
                end
            end

            % unsampling  
            dataSubCarUp(1:K:end) = dataSubCar;
            % guard
            dataBitsUpPad = [zeros(numGuards*K,1); dataSubCarUp; zeros(numGuards*K,1)];
            % filtr
            X1 = filter(Hk,1,dataBitsUpPad);
            %задержка
            X = [X1(K:end); zeros(K-1,1)];
            %ifft
            txSymb = fftshift(ifft(X));
            
            % буфер
            symBuf = [symBuf(step+1:end); complex(zeros(step,1))]; 
            symBuf(KF+(1:KF)) = symBuf(KF+(1:KF)) + txSymb;
            txSigAll(:,symIdx) = symBuf(1:KF);
        end

        %непр сигнал 
        txVec = [reshape(txSigAll(1:step,1:end-1),[],1); txSigAll(:,end)];
        %сдвиг спектр на Fs/2
        txVec = txVec .* (-1).^(0:length(txVec)-1).';
        txPSD = txVec((4*K)*step+1:(numSymbols+2*K)*step);
        % psd
        psdStarts = 1:step:(length(txPSD)-KF+1);
        for iPSD = psdStarts
            currSym = txPSD(iPSD:iPSD+KF-1);
            [Pxx,f_PSD] = periodogram(currSym,hann(KF,'periodic'),Nfft_PSD,1,'centered');
            % [Pxx,f_PSD] = pwelch(currSym,[],[],Nfft_PSD,1,'centered');
            PSD_FBMC(:,iK) = PSD_FBMC(:,iK)+Pxx/(numRealizations*numel(psdStarts));
        end
        signalPower = mean(abs(txPSD).^2);

        %% RX FBMC (FFT + согл фильтрация)
        for k = 1:length(snrdB)
            N0 = signalPower/10^(snrdB(k)/10);
            rxVec = txVec + sqrt(N0/2)*(randn(size(txVec))+1i*randn(size(txVec)));
            rxBits = zeros(numBits,numSymbols);
            for symIdx = 1:numSymbols
                % delay буфера KF/step = 2*K OQAM.
                idx = (symIdx+2*K-1)*step+(1:KF);
                % обратно перенос спектра
                rxNsig = rxVec(idx) .* (-1).^(idx(:)-1);

                %fft
                rxf = fft(fftshift(rxNsig));
                %согл filter
                rxfmf = filter(Hk,1,rxf);
                %delay
                rxfmf = [rxfmf(K:end); zeros(K-1,1)];
                % -guard
                rxfmfg = rxfmf(numGuards*K+1:end-numGuards*K);

                % демодOQAM 
                if rem(symIdx,2)
                    r1 = real(rxfmfg(1:2*K:end));
                    r2 = imag(rxfmfg(K+1:2*K:end));
                    rcomb = complex(r1,r2);
                else
                    r1 = imag(rxfmfg(1:2*K:end));
                    r2 = real(rxfmfg(K+1:2*K:end));
                    rcomb = complex(r2,r1);
                end
                rcomb = (1/K)*rcomb;
                rxBits(:,symIdx) = qamdemod(rcomb,2^bitsPerSubCarrier, ...
                    'OutputType','bit','UnitAveragePower',true);
            end
            errBits(k) = errBits(k)+sum(inpData(:)~=rxBits(:));
        end
    end
    BER_FBMC(iK,:) = errBits/(numRealizations*numBits*numSymbols);
    fprintf('FBMC K = %d \n',K);
end
figure(fig1); legend(labels,'Location','best'); hold off;
figure(fig2); legend(labels,'Location','best'); hold off;

%% OFDM
% 2 OQAM = 1 T OFDM.
numSymbolsOFDM = numSymbols/2;
errBits = zeros(1,length(snrdB));
for r = 1:numRealizations
    inpData2 = zeros(bitsPerSubCarrier*L,numSymbolsOFDM);
    txOFDM = complex(zeros(numFFT,numSymbolsOFDM));
    for symIdx = 1:numSymbolsOFDM
        inpData2(:,symIdx) = randi([0 1],bitsPerSubCarrier*L,1);
        modData = qammod(inpData2(:,symIdx),2^bitsPerSubCarrier,'InputType','bit','UnitAveragePower',true);
        %guard
        symOFDM = [zeros(numGuards,1); modData; zeros(numGuards,1)];
        ifftOut = sqrt(numFFT).*ifft(ifftshift(symOFDM));
        %весь tx ofdm
        txOFDM(:,symIdx) = ifftOut;
    end
    txVec = txOFDM(:);
    % psd
    for iPSD = 1:numSymbolsOFDM
        [Pxx,f_PSD] = periodogram(txOFDM(:,iPSD),rectwin(numFFT),Nfft_PSD,1,'centered');
        % [Pxx,f_PSD] = pwelch(txOFDM(:,iPSD),[],[],Nfft_PSD,1,'centered');
        PSD_OFDM = PSD_OFDM+Pxx/(numRealizations*numSymbolsOFDM);
    end
    signalPower = mean(abs(txVec).^2);
    %% RX OFDM 
    for k = 1:length(snrdB)
        N0 = signalPower/10^(snrdB(k)/10);
        rxVec = txVec+sqrt(N0/2)*(randn(size(txVec))+1i*randn(size(txVec)));
        rxMat = reshape(rxVec,numFFT,numSymbolsOFDM);
        rxf = fftshift(fft(rxMat,numFFT,1),1)/sqrt(numFFT);
        rcomb = rxf(numGuards+1:end-numGuards,:);
        rxBits = qamdemod(rcomb,2^bitsPerSubCarrier,'OutputType','bit','UnitAveragePower',true);
        errBits(k) = errBits(k)+sum(inpData2(:)~=rxBits(:));
    end
end
BER_OFDM = errBits/(numRealizations*bitsPerSubCarrier*L*numSymbolsOFDM);

%% PSD
figure('Name','PSD: OFDM and FBMC'); hold on; grid on;
plot(f_PSD,10*log10(max(PSD_OFDM/max(PSD_OFDM),1e-15)),'k','LineWidth',1.5);
for iK = 1:nK
    Pxx = PSD_FBMC(:,iK);
    plot(f_PSD,10*log10(max(Pxx/max(Pxx),1e-15)),'LineWidth',1.3);
end

xlabel('f/F_s');
ylabel('Normalized PSD, dB');
legend([{'OFDM'},strcat('FBMC-OQAM, ',labels)],'Location','best');
xlim([-0.5 0.5]); 
ylim([-120 5]);
hold off;

%% BER
figure(); 
hold on; 
grid on;
semilogy(snrdB,BER_OFDM,'--ok','LineWidth',1.5);
markers = {'s','^','d'};
for iK = 1:nK
    semilogy(snrdB,BER_FBMC(iK,:),['-' markers{iK}],'LineWidth',1.5);
end
xlabel('SNR, dB'); ylabel('BER');
legend([{'OFDM'},strcat('FBMC-OQAM, ',labels)],'Location','best');
set(gca,'YScale','log'); ylim([1e-6 1]); hold off;
rng(s);
