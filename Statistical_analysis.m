% Data from the table
actual_pump_flow = [0.93, 1.45, 1.90, 2.25, 2.70];
mr_flow_calculated_np = [3.4916, 3.8667, 4.3803, 4.5604, 5.0123];
mr_flow_empirical_np = [2.0379, 2.6749, 3.2933, 3.5153, 4.1434];

% Descriptive statistics (mean and std)
mean_calculated = mean(mr_flow_calculated_np);
std_calculated = std(mr_flow_calculated_np);

mean_empirical = mean(mr_flow_empirical_np);
std_empirical = std(mr_flow_empirical_np);

fprintf('MR (calculated np): Mean = %.3f, STD = %.3f\n', mean_calculated, std_calculated);
fprintf('MR (empirical np): Mean = %.3f, STD = %.3f\n', mean_empirical, std_empirical);

% Linear regression: MR (calculated np) vs actual pump
lm1 = fitlm(actual_pump_flow, mr_flow_calculated_np);
slope1 = lm1.Coefficients.Estimate(2);
intercept1 = lm1.Coefficients.Estimate(1);
r_squared1 = lm1.Rsquared.Ordinary;

fprintf('\nMR (calculated np) vs Actual Pump:\nSlope: %.3f, Intercept: %.3f, R²: %.3f\n',...
    slope1, intercept1, r_squared1);

% Linear regression: MR (empirical np) vs actual pump
lm2 = fitlm(actual_pump_flow, mr_flow_empirical_np);
slope2 = lm2.Coefficients.Estimate(2);
intercept2 = lm2.Coefficients.Estimate(1);
r_squared2 = lm2.Rsquared.Ordinary;

fprintf('\nMR (empirical np) vs Actual Pump:\nSlope: %.3f, Intercept: %.3f, R²: %.3f\n',...
    slope2, intercept2, r_squared2);

% Calculate absolute and percent error
abs_error_calc = abs(mr_flow_calculated_np - actual_pump_flow);
percent_error_calc = abs_error_calc ./ actual_pump_flow * 100;

abs_error_emp = abs(mr_flow_empirical_np - actual_pump_flow);
percent_error_emp = abs_error_emp ./ actual_pump_flow * 100;

fprintf('\nMean abs error (calculated np): %.3f\n', mean(abs_error_calc));
fprintf('Mean percent error (calculated np): %.2f%%\n', mean(percent_error_calc));
fprintf('Mean abs error (empirical np): %.3f\n', mean(abs_error_emp));
fprintf('Mean percent error (empirical np): %.2f%%\n', mean(percent_error_emp));

% Plotting
figure;
hold on;
scatter(actual_pump_flow, mr_flow_calculated_np, 'ro', 'filled');
plot(actual_pump_flow, predict(lm1, actual_pump_flow'), 'r-', 'LineWidth', 2);
scatter(actual_pump_flow, mr_flow_empirical_np, 'bs', 'filled');
plot(actual_pump_flow, predict(lm2, actual_pump_flow'), 'b-', 'LineWidth', 2);
plot(actual_pump_flow, actual_pump_flow, 'k--', 'LineWidth', 1.5); % Ideal line y=x
xlabel('Actual Pump Flow Rate (mL/min)');
ylabel('MR-Derived Flow Rate (mL/min)');
legend('MR (calc np) data', 'MR (calc np) fit', ...
       'MR (emp np) data', 'MR (emp np) fit', ...
       'Ideal y=x', 'Location', 'northwest');
title('Comparison of Actual Pump and MR-Derived Flow Rates');
grid off;

set(gca, 'FontSize', 16);
set(get(gca, 'XLabel'), 'FontSize', 16);
set(get(gca, 'YLabel'), 'FontSize', 16);
set(get(gca, 'Title'), 'FontSize', 16);
set(findobj(gcf, 'Type', 'Legend'), 'FontSize', 10);

hold off;

