%% 📂 Single-script MATLAB figure — ready to export as PDF/EPS
% Use this script to produce a figure sized for one‑column print,
% with high readability on both screen and paper.

% ——— 1. Your raw data (same as before) ———
concentration = [0.04, 0.038, 0.036, 0.034, 0.032, 0.030, ...
                 0.028, 0.026, 0.024, 0.022, 0.020]';
invT1         = [0.0006426, 0.0006196, 0.0006069, 0.0005918, ...
                 0.0005777, 0.0005589, 0.0005430, 0.0005295, ...
                 0.0005105, 0.0004924, 0.0004817]';
std_dev_T1    = [3.49, 4.35, 4.802, 4.97, 5.35, 5.07, ...
                 4.676, 4.78191, 4.744, 4.310, 3.900]';

% ——— 2. Error propagation to get sigma[1/T1] ———
T1           = 1 ./ invT1;
invT1_sd     = std_dev_T1 ./ (T1 .^ 2);

% ——— 3. Linear regression + 95% confidence interval ———
[p, S, mu] = polyfit(concentration, invT1, 1);    
[invT1_fit, delta] = polyval(p, concentration, S, mu);  % delta ≈ half width of CI

lower_ci = invT1_fit - delta;
upper_ci = invT1_fit + delta;

R2 = 1 - (S.normr^2) / (S.df * var(invT1)); 

% ——— 4. Publication-quality figure setup ———
fig = figure;

ax = axes(fig);
hold(ax, 'on');

% Plot confidence interval shading
patch([concentration; flipud(concentration)], ...
      [upper_ci; flipud(lower_ci)], ...
      0.85 * [1 1 1], ...       % light grey shade
      'EdgeColor', 'none', ...
      'FaceAlpha', 0.4);

% Plot regression line
plot(ax, concentration, invT1_fit, '-', ...
    'Color', [0 0 0], ...
    'LineWidth', 1.8);

% Plot data with error bars
e = errorbar(ax, concentration, invT1, invT1_sd, 'o', ...
    'Color', [0 0 0], ...
    'LineStyle', 'none', ...
    'Marker', 'd', ...
    'MarkerSize', 6, ...
    'MarkerEdgeColor', [0 0 0], ...
    'MarkerFaceColor', [1 1 1], ...
    'LineWidth', 1.2, ...
    'CapSize', 5);

% ——— 5. Axes labels, fonts, ticks, grid ———
label_fontsize   = 18;
tick_fontsize    = 18;
legend_fontsize  = 12;

xlabel(ax, 'Concentration (mg/mL)', 'FontName', 'Times', 'FontSize', label_fontsize);
ylabel(ax, '1/T_1 (ms^{-1})',       'FontName', 'Times', 'FontSize', label_fontsize);

% Format axes for clarity in printing
ax.FontName     = 'Times';
ax.FontSize     = tick_fontsize;
ax.LineWidth    = 1.0;
ax.Box          = 'on';

% Add minor ticks and grid lines
ax.XMinorTick = 'off';
ax.YMinorTick = 'off';
ax.XGrid = 'off';  % too busy; grid lines can help but be subtle
ax.YGrid = 'off';
ax.GridAlpha = 0.3;

% Legend
legend(ax, {'Data ± σ', 'Linear Fit', '95% CI'}, ...
       'Location', 'northwest', ...
       'FontSize', legend_fontsize, ...
       'Box', 'off');

% Tight layout, minimal white space
tightFigPadding = 0.03;   % share between paper and plot frame
outerpos = ax.OuterPosition;
ti = ax.TightInset;
left = outerpos(1) + ti(1) + tightFigPadding;
bottom = outerpos(2) + ti(2) + tightFigPadding;
ax_width = outerpos(3) - ti(1) - ti(3) - 2 * tightFigPadding;
ax_height = outerpos(4) - ti(2) - ti(4) - 2 * tightFigPadding;
ax.Position = [left bottom ax_width ax_height];

% ——— 6. Annotations and statistics in upper left corner ———
stats_txt = sprintf('\\itSlope\\rm = %.4g ± %.2g ms^{-1}/(mg/mL)\\newlineR^{2} = %.4f', ...
                    p(1), sqrt(S.normr^2/(S.df))*sqrt(inv(S.R(1,1))^2), R2);
text(min(concentration)*1.05, max(invT1_fit)*0.9, stats_txt, ...
     'Units', 'data', ...
     'FontName', 'Times', ...
     'FontSize', tick_fontsize, ...
     'HorizontalAlignment', 'left');

%% ——— 7. Export final figure ———
print(fig, 'T1_vs_concentration.eps', '-depsc2', '-r300');  % >300 dpi eps (vector)
print(fig, 'T1_vs_concentration.png', '-dpng', '-r600');   % high‑res raster backup

