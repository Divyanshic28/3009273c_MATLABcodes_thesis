clear; clc; close all;

%% File path and flow rates
file_path = 'C:\Users\Asus\OneDrive\Desktop\Work\Thesis 2025\MATLAB_work\data';

files = {
    'CBF_DM_vs_np_summary1.csv', 1.0;
    'CBF_DM_vs_np_summary1.5.csv', 1.5;
    'CBF_DM_vs_np_summary2.csv', 2.0;
    'CBF_DM_vs_np_summary2.5.csv', 2.5;
    'CBF_DM_vs_np_summary3.csv', 3.0
};

flow_rates = [files{:,2}];
num_files = length(files);
all_data = {};

%% Load data
for i = 1:num_files
    filename = fullfile(file_path, files{i,1});
    data = readtable(filename);
    all_data{i} = data;
end

%% Plot: CBF vs Number of Pulses
figure('Color', 'white', 'Position', [100, 100, 800, 600]);
colors = lines(num_files);
hold on;

for i = 1:num_files
    plot(all_data{i}.NumPulses, all_data{i}.DMmean, 'o-', ...
        'Color', colors(i,:), 'LineWidth', 2, 'MarkerSize', 6, ...
        'DisplayName', sprintf('Flow Rate = %.1f ml/min', flow_rates(i)));
end

xlabel('Number of Pulses', 'FontSize', 20, 'FontWeight', 'bold');
ylabel('ΔM Mean (ml/100g/min)', 'FontSize', 20, 'FontWeight', 'bold');

% Legend formatting
lgd = legend('Location', 'best');
set(lgd, 'FontSize', 16, 'FontWeight', 'bold', 'Box', 'off', 'Color', 'none');

% Axis formatting
set(gca, 'FontSize', 20, 'FontWeight', 'bold', 'Color', 'white');
grid off;
box off;

hold off;