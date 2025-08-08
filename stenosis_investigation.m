%% Setup 
clear; clc; close all;

% Base folder where data is stored
baseFolder = 'C:\Users\Asus\OneDrive\Desktop\Work\Thesis 2025\MATLAB_work\phantom_stenosis_1';
offsetFolders = {'22', '23', '24', '25', '29', '30', '31', '32', '33', '34'};
offsetE_values = [0.035, 0.040, 0.045, 0.050, 0.055, 0.060, 0.065, 0.070, 0.075, 0.080];

% Folder for T1 maps
T1Folder = fullfile(baseFolder, '26');

%% Create Mask 
sampleImageFile = fullfile(baseFolder, offsetFolders{1}, 'MRIm01.dcm');
sampleImage = dicomread(sampleImageFile);
info = dicominfo(sampleImageFile);
spacing = info.PixelSpacing;

imshow(sampleImage, []);
title('Draw a polygon ROI');
h = drawpolygon();
wait(h);
mask = createMask(h);
imshow(mask);
title('Polygon ROI Mask');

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
Linvhalf = 0.005;
slicsthicknesshalf = 0.001;
CI = 5;
PLD = 0.05;
TI = CI + PLD;
np = 40;
np_plat = 40;
Vblood = (Linv * np_plat) / CI;

Li_all = zeros(size(offsetE_values));
CBFmean_all = zeros(size(offsetE_values));
DMmean_all = zeros(size(offsetE_values));

%% Loop through each offset folder
for i = 1:length(offsetFolders)
    offsetE = offsetE_values(i);
    folder = fullfile(baseFolder, offsetFolders{i});
    Li = offsetE - Linvhalf - slicsthicknesshalf - 0.010;
    ATT = Li / Vblood;

    cbfMeansPerPair = zeros(1, 10);
    dmMeansPerPair = zeros(1, 10);

    for k = 1:10
        labelFile = fullfile(folder, sprintf('MRIm%02d.dcm', k));
        controlFile = fullfile(folder, sprintf('MRIm%02d.dcm', k + 10));
        t1Index = 5 + (k - 1) * 7;
        t1File = fullfile(T1Folder, sprintf('MRIm%02d.dcm', t1Index));

        Label = double(dicomread(labelFile));
        Control = double(dicomread(controlFile));
        T1map = double(dicomread(t1File));
        info = dicominfo(t1File);
        slope = double(info.RescaleSlope);
        T1map = T1map * slope;

       % >>> Apply mask to the T1 map and Label image
        T1map = T1map .* Mask;
        Label = Label .* Mask;

        mbASL = Control - Label;
        DmbASL = 100.0 * (mbASL ./ Control);

        [CBFmap, ~] = mbASLCBF_func(mbASL, Control, Mask, T1map, TI, ATT, Linv, Li, T1blood, lambda, alpha, CI, np);

        CBFmasked = CBFmap .* Mask;
        DMMasked = DmbASL .* Mask;

        cbfMeansPerPair(k) = sum(CBFmasked(:)) / sum(Mask(:));
        dmMeansPerPair(k) = sum(DMMasked(:)) / sum(Mask(:));

        if k == 1
            figure('Name', sprintf('Offset %.3f Pair %d Visualization', offsetE, k), 'NumberTitle', 'off');
            subplot(2,3,1); imshow(Control, []); title('Control Image');
            subplot(2,3,2); imshow(Label, []); title('Label Image');
            subplot(2,3,3); imshow(mask, []); title('Mask');
            subplot(2,3,4); imshow(CBFmap, [0 400]); title('CBF Map');
            subplot(2,3,5); imshow(CBFmasked, [0 400]); title('CBF Masked');
            subplot(2,3,6); imshow(DMMasked, [0 10]); title('DmbASL Masked');
        end
    end

    meanCBF = mean(cbfMeansPerPair);
    meanDM = mean(dmMeansPerPair);

    Li_all(i) = Li;
    CBFmean_all(i) = meanCBF;
    DMmean_all(i) = meanDM;

    save(fullfile(folder, 'CBF_offset_result.mat'), 'cbfMeansPerPair', 'meanCBF', 'Li', 'offsetE', 'dmMeansPerPair', 'meanDM');
    fprintf('Offset %.3f → Li = %.4f cm, Mean CBF = %.2f, Mean DM = %.2f\n', offsetE, Li, meanCBF, meanDM);
end

%% Theoretical CBF calculations for offsets 0.050
offsetE_theoretical = 0.050; % in cm
offsetE_theoretical = offsetE_theoretical(:)'; % row vector
Li_theoretical = offsetE_theoretical - Linvhalf - slicsthicknesshalf - 0.010;
Li_theoretical = Li_theoretical(:)'; % row vector

height_cm = 2; 
area_cm2 = maskArea_mm2 / 100; % convert mm² to cm²
volume_g = repmat(area_cm2 * height_cm, size(offsetE_theoretical)); % make volume vector
flow_rate_ml_min = 1.85;

CBF_theoretical = (flow_rate_ml_min ./ (volume_g - (5/100*volume_g))) * 100; % ml/100g/min
CBF_theoretical = CBF_theoretical(:)'; % ensure row vector

%% Print theoretical CBF results
fprintf('\nTheoretical CBF Calculations (Flow Rate = %.2f mL/min):\n', flow_rate_ml_min);
for j = 1:length(offsetE_theoretical)
    fprintf('OffsetE = %.3f cm → Li = %.4f cm, Theoretical CBF = %.2f ml/100g/min\n', ...
        offsetE_theoretical(j), Li_theoretical(j), CBF_theoretical(j));
end

%% Create Table with Measured Values (only)
T = table(offsetE_values', Li_all', CBFmean_all', DMmean_all', ...
    'VariableNames', {'OffsetE_cm', 'Li_cm', 'CBFmean', 'DMmean'});

%% Plot CBFmean vs Li (Measured and Theoretical) - APA Style
figure('Color', 'w');
hold on;

plot(Li_all, CBFmean_all, '-o', 'LineWidth', 1.5, 'MarkerSize', 6, 'Color', [0 0 0]); % black
plot(Li_theoretical, CBF_theoretical, 'x', 'MarkerSize', 8, 'LineWidth', 1.5, 'Color', [0.5 0.5 0.5]); % gray

% Add horizontal dotted line at theoretical mark (replace theoretical_CBF_value with your value)
theoretical_CBF_value = 51.93; % assign your theoretical y-value here
yline(theoretical_CBF_value, ':k', 'LineWidth', 1.5);

xlabel('Li (cm)', 'FontName', 'Times New Roman', 'FontSize', 20);
ylabel('CBF Mean (mL/100g/min)', 'FontName', 'Times New Roman', 'FontSize', 20);
legend({'Measured', 'Theoretical'}, 'FontName', 'Times New Roman', 'FontSize', 18, 'Location', 'best');


set(gca, 'FontName', 'Times New Roman', 'FontSize', 20, 'LineWidth', 1);
grid off;
box on;

% Save figure
saveas(gcf, fullfile(baseFolder, 'CBF_vs_Li_APA.tiff'));

%% Plot DMmean vs Li - APA Style
figure('Color', 'w');
plot(Li_all, DMmean_all, '-s', 'LineWidth', 1.5, 'MarkerSize', 6, 'Color', [0 0 0]); % black

xlabel('Li (cm)', 'FontName', 'Times New Roman', 'FontSize', 20);
ylabel('DmbASL Mean (%)', 'FontName', 'Times New Roman', 'FontSize', 20);
title('DmbASL Mean vs. Li', 'FontName', 'Times New Roman', 'FontSize', 20);

set(gca, 'FontName', 'Times New Roman', 'FontSize', 20, 'LineWidth', 1);
grid on;
box on;

% Save figure
saveas(gcf, fullfile(baseFolder, 'DmbASL_vs_Li_APA.tiff'));


%% Save Results
writetable(T, fullfile(baseFolder, 'CBF_DM_vs_Li_summary.csv'));
save(fullfile(baseFolder, 'CBF_DM_vs_Li_summary.mat'), ...
    'offsetE_values', 'Li_all', 'CBFmean_all', 'DMmean_all', ...
    'offsetE_theoretical', 'Li_theoretical', 'CBF_theoretical', 'T');

%% Save Workspace
save('workspace.mat');

