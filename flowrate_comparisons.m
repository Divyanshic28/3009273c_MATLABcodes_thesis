%% Step 1: Define Flow Rates and Compute Number of Pulses
num_entries = 5;
flow_rate_list = [0.93; 1.45; 1.9; 2.25; 2.7]; % mL/min
time_sec_list = repmat(5, num_entries, 1);
area_cm2_list = repmat(0.00785, num_entries, 1);
Linv_cm_list = repmat(1, num_entries, 1);

time_min = time_sec_list / 60;
num_pulses_list = (flow_rate_list .* time_min) ./ (area_cm2_list .* Linv_cm_list);

results_table = table(flow_rate_list, num_pulses_list, ...
    'VariableNames', {'FlowRate(mL/min)', 'NumPulses'});
disp('--- Step 1 Complete: Number of Pulses Calculated ---');
disp(results_table);

%% Step 2: Define CBF for Set 1 and Compute FlowExp
CBF_list = [89.0406; 98.6062; 111.7035; 116.2966; 127.8217]; % Set 1
radius_mm = 7.9;
slice_thickness_mm = 20;
tissue_density = 1;

area_mm2 = pi * radius_mm^2;
volume_mm3 = area_mm2 * slice_thickness_mm;
volume_mL = volume_mm3 / 1000;
volume_grams = volume_mL * tissue_density;

flow_exp = (volume_grams .* CBF_list) / 100;
results_table.FlowExp = flow_exp;

%% Step 3: Define CBF for Set 2 and Compute FlowExp2
CBF_list2 = [51.9708; 68.2141; 83.9833; 89.6456; 105.6629]; % Set 2
flow_exp2 = (volume_grams .* CBF_list2) / 100;
results_table.FlowExp2 = flow_exp2;

disp('--- Final Results Table ---');
disp(results_table);

%% Step 4: Plot (Journal of Neuroscience Style)
figure('Units', 'inches', 'Position', [1, 1, 3.5, 3]); % Single-column width (3.5 in)

plot(results_table.("FlowRate(mL/min)"), results_table.FlowExp, '-o', ...
    'LineWidth', 2, 'MarkerSize', 6);
hold on;
plot(results_table.("FlowRate(mL/min)"), results_table.FlowExp2, '-s', ...
    'LineWidth', 2, 'MarkerSize', 6);

% Plot 45-degree reference line (y = x)
max_flow = max(results_table.("FlowRate(mL/min)"));
max_y = max([results_table.FlowExp; results_table.FlowExp2]);
line_max = max(max_flow, max_y); % Ensure line spans entire plot

plot([0, line_max], [0, line_max], 'k:', 'LineWidth', 1.5); % black dotted line

hold off;

xlabel('Pump Flow Rate (mL/min)', 'FontName', 'Arial', 'FontSize', 20);
ylabel('MR Flow Rate (mL/min)', 'FontName', 'Arial', 'FontSize', 20);
legend({'MR derived Flow Rate (Based on predicted np)', 'MR derived Flow Rate (Based on observed np)'}, 'Location', 'best', ...
    'FontName', 'Arial', 'FontSize', 18);

xlim([0 inf]);
ylim([0 inf]);

set(gca, 'FontName', 'Arial', 'FontSize', 18);
grid off;
box off;

% Save Figure (300 DPI for journal)
print('Flow_vs_CBF_JNeurosci', '-dtiff', '-r300');
