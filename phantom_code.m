%% Setup 
clear; clc; close all;

% Base folder where data is stored
baseFolder = 'C:\Users\Asus\OneDrive\Desktop\Work\Thesis 2025\MATLAB_work\ptm_13';
pulsesFolders = {'2', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27'};
np = [2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50];

% Folder for T1 maps
T1Folder = fullfile(baseFolder, '28');

%% Create or Load Mask
maskFile = 'mask.mat';
if ~isfile(maskFile)
    sampleImageFile = fullfile(baseFolder, pulsesFolders{1}, 'MRIm01.dcm');
    sampleImage = dicomread(sampleImageFile);
    imshow(sampleImage, []);
    title('Draw a polygon ROI');
    h = drawpolygon();
    wait(h);
    mask = createMask(h);
    imshow(mask);
    title('Polygon ROI Mask');
    save(maskFile, 'mask');
    disp('Mask saved as mask.mat');
    info = dicominfo(sampleImageFile);
    spacing = info.PixelSpacing;
else
    load(maskFile, 'mask');
    disp('Loaded existing mask.mat');
    sampleImageFile = fullfile(baseFolder, pulsesFolders{1}, 'MRIm01.dcm');
    info = dicominfo(sampleImageFile);
    spacing = info.PixelSpacing;
end

Mask = double(mask) / max(mask(:));
pixelArea = spacing(1) * spacing(2);
maskAreaPixels = sum(mask(:));
maskArea_mm2 = maskAreaPixels * pixelArea;
fprintf('Mask area = %.2f mm² (%d pixels, %.2f mm²/pixel)\n', maskArea_mm2, maskAreaPixels, pixelArea);

%% ASL constants
alpha = 0.98;
lambda = 1;
T1tissue = 1.5;
T1blood = 1.65;
Linv = 0.010;
offsetE = 0.030;
Linvhalf = 0.005;
slicsthicknesshalf = 0.001;
CI = 5;
PLD = 0.05;
TI = CI + PLD;
np_plat = 50;
Vblood = (Linv * np_plat) / CI;
Li = offsetE - Linvhalf - slicsthicknesshalf - 0.020;
ATT = Li / Vblood;

CBFmean_all = zeros(size(np));
DMmean_all = zeros(size(np));

%% Loop through each pulse folder
for i = 1:length(pulsesFolders)
    folder = fullfile(baseFolder, pulsesFolders{i});
    cbfMeansPerPair = zeros(1, 10);
    dmMeansPerPair = zeros(1, 10);

    for k = 1:10
        labelFile = fullfile(folder, sprintf('MRIm%02d.dcm', k));
        controlFile = fullfile(folder, sprintf('MRIm%02d.dcm', k + 10));
        t1Index = 5 + (k - 1) * 7;
        t1File = fullfile(T1Folder, sprintf('MRIm%02d.dcm', t1Index));

        if ~isfile(labelFile) || ~isfile(controlFile) || ~isfile(t1File)
            cbfMeansPerPair(k) = NaN;
            dmMeansPerPair(k) = NaN;
            continue;
        end

        Label = double(dicomread(labelFile));
        Control = double(dicomread(controlFile));
        T1map = double(dicomread(t1File));
        info = dicominfo(t1File);
        slope = double(info.RescaleSlope);
        T1map = T1map * slope;

        % >>> Apply mask to the T1 map
        Label = Label .* Mask;
        T1map = T1map .* Mask;

        mbASL = Control - Label;
       DmbASL = mbASL ./ max(Control, 1e-6);  % unitless ratio, no scaling

        try
            [CBFmap, ~] = mbASLCBF_func(mbASL, Control, Mask, T1map, TI, ATT, Linv, Li, T1blood, lambda, alpha, CI, np(i));
        catch
            cbfMeansPerPair(k) = NaN;
            dmMeansPerPair(k) = NaN;
            continue;
        end

        CBFmasked = CBFmap .* Mask;
        DMMasked = DmbASL .* Mask;

        cbfMeansPerPair(k) = sum(CBFmasked(:)) / sum(Mask(:));
        dmMeansPerPair(k) = mean(DMMasked(~isnan(DMMasked)));

        if k == 1
            figure('Name', sprintf('np %d Visualization', np, k), 'NumberTitle', 'off');
            subplot(2,3,1); imshow(Control, []); title('Control Image');
            subplot(2,3,2); imshow(Label, []); title('Label Image');
            subplot(2,3,3); imshow(mask, []); title('Mask');
            subplot(2,3,4); imshow(CBFmap, [0 400]); title('CBF Map');
            subplot(2,3,5); imshow(CBFmasked, [0 400]); title('CBF Masked');
            subplot(2,3,6); imshow(DMMasked, [0 10]); title('DmbASL Masked');
        end
    end

    meanCBF = mean(cbfMeansPerPair(~isnan(cbfMeansPerPair)));
    meanDM = mean(dmMeansPerPair(~isnan(dmMeansPerPair)));

    CBFmean_all(i) = meanCBF;
    DMmean_all(i) = meanDM;

    save(fullfile(folder, 'CBF_np_result.mat'), 'cbfMeansPerPair', 'meanCBF', 'np', 'dmMeansPerPair', 'meanDM');
    fprintf('NumPulse = %d, Mean CBF = %.2f, Mean DM = %.2f\n', np(i), meanCBF, meanDM);
end

%% Create Table with Measured Values
T = table(np', CBFmean_all', DMmean_all', ...
    'VariableNames', {'NumPulses', 'CBFmean', 'DMmean'});

%% Plot CBFmean vs NumPulses
figure;
plot(np, CBFmean_all, '-o', 'LineWidth', 2);
xlabel('NumPulses');
ylabel('CBF Mean (ml/100g/min)');
title('CBF Mean vs Number of Pulses');
grid on;

%% Plot DMmean vs NumPulses 
valid_idx = ~isnan(DMmean_all);
DM_interp = interp1(np(valid_idx), DMmean_all(valid_idx), np, 'linear', 'extrap');

figure;
plot(np, DM_interp, '-s', 'LineWidth', 2, 'Color', [0.850 0.325 0.098]);
xlabel('NumPulses');
ylabel('DM Mean');
title('DmbASL Mean vs Number of Pulses');
grid on;

%% Save Results
writetable(T, fullfile(baseFolder, 'CBF_DM_vs_np_summary.csv'));
save(fullfile(baseFolder, 'CBF_DM_vs_np_summary.mat'), ...
    'np', 'CBFmean_all', 'DMmean_all', 'T');

%% Save Workspace
save('workspace.mat');
