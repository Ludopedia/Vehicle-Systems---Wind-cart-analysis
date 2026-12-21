% digitize_polar_screenshot.m — Click-to-digitize polar curves from a PDF screenshot
clear; clc;

img_file = 'Images/fig8a_crop.png';
R_cal    = 50.0;   % Use 50.0 for Fig. 8(a) [50 m/s ring], or 12.0 for Fig. 8(b) [labeled 12 deg ring]

img = imread(img_file);
figure('Color', 'w', 'Position', [100, 80, 900, 850]);
imshow(img); hold on;

% 1. Calibration clicks (4 points: Origin, 0°, 90°, 180° on the R_cal ring)
title(sprintf('CALIBRATION: Click 1) Origin (0,0),  2) %.0f @ 0° (top),  3) %.0f @ 90° (right),  4) %.0f @ 180° (bottom)', ...
    R_cal, R_cal, R_cal), 'FontSize', 11);

[xc, yc] = deal(zeros(4, 1));
for k = 1:4
    [xc(k), yc(k)] = ginput(1);
    plot(xc(k), yc(k), 'r+', 'MarkerSize', 10, 'LineWidth', 1.8);
end

x0 = xc(1);  y0 = yc(1);
Ry_px = 0.5 * (hypot(xc(2) - x0, yc(2) - y0) + hypot(xc(4) - x0, yc(4) - y0));
Rx_px = hypot(xc(3) - x0, yc(3) - y0);
fprintf('Calibration radii: Rx = %.1f px, Ry = %.1f px (aspect diff = %.2f%%)\n', ...
    Rx_px, Ry_px, abs(Rx_px - Ry_px)/Ry_px * 100);

% 2. Curve clicks (press Enter / Return when finished)
title('CURVE: Left-click points along the curve center (press ENTER when done)', 'FontSize', 11);
[xp, yp] = deal([]);
while true
    [xi, yi, btn] = ginput(1);
    if isempty(btn), break; end % Enter pressed
    xp(end+1, 1) = xi; %#ok<SAGROW>
    yp(end+1, 1) = yi; %#ok<SAGROW>
    plot(xi, yi, 'yo', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
end

% 3. Convert pixels to polar (phi in deg, val in physical units), accounting for Rx vs Ry
dx_norm = (xp - x0) / Rx_px;
dy_norm = (y0 - yp) / Ry_px;

phi_deg = atan2d(dx_norm, dy_norm);
val_out = R_cal * hypot(dx_norm, dy_norm);

% Sort by increasing phi and print ready-to-paste MATLAB vectors
[phi_deg, idx] = sort(phi_deg);
val_out        = val_out(idx);

fprintf('\nphi_pap = [%s];\n', num2str(round(phi_deg', 1), ' %5.1f,'));
fprintf('val_pap = [%s];\n',   num2str(round(val_out', 2), ' %5.2f,'));